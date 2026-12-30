#pragma once

#include <algorithm>
#include <vector>

#include "sim/mat.hpp"

namespace sim {

template <std::size_t N, std::size_t M>
struct LinearModel {
    Mat<N, N> A;
    Mat<N, M> B;
};

template <std::size_t N, std::size_t M, class F>
LinearModel<N, M> linearize(const F& step, const Vec<N>& x, const Vec<M>& u) {
    return {jacobian<N, N>([&](const Vec<N>& v) { return step(v, u); }, x),
            jacobian<N, M>([&](const Vec<M>& v) { return step(x, v); }, u)};
}

template <std::size_t N, std::size_t M>
struct LqrResult {
    Mat<N, N> P;
    Mat<M, N> K;
    int iterations = 0;
    bool converged = false;
};

// Value iteration on the discrete algebraic Riccati equation. Passing the
// previous P as p0 makes relinearization at each control step cheap.
template <std::size_t N, std::size_t M>
LqrResult<N, M> lqr(const LinearModel<N, M>& m, const Mat<N, N>& Q, const Mat<M, M>& R,
                    const Mat<N, N>& p0, int max_iter = 5000, double tol = 1e-10) {
    LqrResult<N, M> out;
    out.P = p0;
    for (out.iterations = 1; out.iterations <= max_iter; ++out.iterations) {
        const Mat<M, N> BtP = m.B.t() * out.P;
        out.K = solve_spd(R + BtP * m.B, BtP * m.A);
        Mat<N, N> next = Q + m.A.t() * out.P * (m.A - m.B * out.K);
        next = 0.5 * (next + next.t());
        const double change = (next - out.P).max_abs() / std::max(1.0, next.max_abs());
        out.P = next;
        if (change < tol) {
            out.converged = true;
            break;
        }
    }
    return out;
}

template <std::size_t M>
struct Box {
    Vec<M> lo, hi;
    Vec<M> clamp(Vec<M> u) const {
        for (std::size_t i = 0; i < M; ++i) u[i] = std::clamp(u[i], lo[i], hi[i]);
        return u;
    }
};

// Box-constrained linear MPC in error coordinates:
//   e[k+1] = A e[k] + B du[k] + c[k],   lo[k] <= du[k] <= hi[k]
// The Riccati solution is the terminal cost, so the policy equals the
// infinite-horizon LQR whenever no input bound is active.
//
// Solved by accelerated projected gradient (FISTA with adaptive restart).
// Gradients come from an adjoint sweep, which avoids forming the dense
// condensed Hessian.
template <std::size_t N, std::size_t M, std::size_t H>
class Mpc {
public:
    using Inputs = std::array<Vec<M>, H>;
    using Offsets = std::array<Vec<N>, H>;
    using Bounds = std::array<Box<M>, H>;

    struct Result {
        Inputs du;
        int iterations = 0;
        double residual = 0.0;
    };

    void configure(const LinearModel<N, M>& model, const Mat<N, N>& Q, const Mat<M, M>& R,
                   const Mat<N, N>& P) {
        m_ = model;
        Q_ = Q;
        R_ = R;
        P_ = P;
        lipschitz_ = 1.05 * largest_eigenvalue();
    }

    Result solve(const Vec<N>& e0, const Offsets& c, const Bounds& box, int max_iter = 400,
                 double tol = 1e-6) {
        Result res;
        Inputs u = warm_;
        for (std::size_t k = 0; k < H; ++k) u[k] = box[k].clamp(u[k]);
        Inputs y = u;
        double theta = 1.0;
        for (res.iterations = 1; res.iterations <= max_iter; ++res.iterations) {
            const Inputs g = gradient(e0, c, y);
            Inputs next;
            double momentum_dot = 0.0;
            res.residual = 0.0;
            for (std::size_t k = 0; k < H; ++k) {
                next[k] = box[k].clamp(y[k] - (1.0 / lipschitz_) * g[k]);
                for (std::size_t i = 0; i < M; ++i) {
                    momentum_dot += (y[k][i] - next[k][i]) * (next[k][i] - u[k][i]);
                    res.residual = std::max(res.residual, std::fabs(next[k][i] - y[k][i]));
                }
            }
            if (momentum_dot > 0.0) theta = 1.0;
            const double theta_next = 0.5 * (1.0 + std::sqrt(1.0 + 4.0 * theta * theta));
            const double beta = (theta - 1.0) / theta_next;
            for (std::size_t k = 0; k < H; ++k) y[k] = next[k] + beta * (next[k] - u[k]);
            u = next;
            theta = theta_next;
            if (res.residual < tol) break;
        }
        res.du = u;
        for (std::size_t k = 0; k + 1 < H; ++k) warm_[k] = u[k + 1];
        warm_[H - 1] = u[H - 1];
        return res;
    }

private:
    Inputs gradient(const Vec<N>& e0, const Offsets& c, const Inputs& u) const {
        std::array<Vec<N>, H + 1> e;
        e[0] = e0;
        for (std::size_t k = 0; k < H; ++k) e[k + 1] = m_.A * e[k] + m_.B * u[k] + c[k];
        const Mat<N, N> At = m_.A.t();
        const Mat<M, N> Bt = m_.B.t();
        Inputs g;
        Vec<N> lambda = P_ * e[H];
        for (std::size_t k = H; k-- > 0;) {
            g[k] = R_ * u[k] + Bt * lambda;
            lambda = Q_ * e[k] + At * lambda;
        }
        return g;
    }

    double largest_eigenvalue() const {
        Inputs v;
        for (std::size_t k = 0; k < H; ++k)
            for (std::size_t i = 0; i < M; ++i) v[k][i] = 1.0 + 0.1 * static_cast<double>(k + i);
        double eig = 1.0;
        for (int it = 0; it < 60; ++it) {
            double norm = 0.0;
            for (const auto& b : v)
                for (double x : b.a) norm += x * x;
            norm = std::sqrt(norm);
            for (auto& b : v) b *= 1.0 / norm;
            v = gradient(Vec<N>{}, Offsets{}, v);
            eig = 0.0;
            for (const auto& b : v)
                for (double x : b.a) eig += x * x;
            eig = std::sqrt(eig);
        }
        return eig;
    }

    LinearModel<N, M> m_;
    Mat<N, N> Q_, P_;
    Mat<M, M> R_;
    Inputs warm_{};
    double lipschitz_ = 1.0;
};

}  // namespace sim
