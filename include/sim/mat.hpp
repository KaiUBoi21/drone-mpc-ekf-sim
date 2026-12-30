#pragma once

#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>

namespace sim {

template <std::size_t R, std::size_t C>
struct Mat {
    std::array<double, R * C> a{};

    double& operator()(std::size_t r, std::size_t c) { return a[r * C + c]; }
    double operator()(std::size_t r, std::size_t c) const { return a[r * C + c]; }
    double& operator[](std::size_t i) { return a[i]; }
    double operator[](std::size_t i) const { return a[i]; }

    static Mat identity() {
        static_assert(R == C);
        Mat m;
        for (std::size_t i = 0; i < R; ++i) m(i, i) = 1.0;
        return m;
    }

    static Mat diag(const std::array<double, R>& d) {
        static_assert(R == C);
        Mat m;
        for (std::size_t i = 0; i < R; ++i) m(i, i) = d[i];
        return m;
    }

    Mat<C, R> t() const {
        Mat<C, R> m;
        for (std::size_t r = 0; r < R; ++r)
            for (std::size_t c = 0; c < C; ++c) m(c, r) = (*this)(r, c);
        return m;
    }

    Mat& operator+=(const Mat& o) {
        for (std::size_t i = 0; i < R * C; ++i) a[i] += o.a[i];
        return *this;
    }
    Mat& operator-=(const Mat& o) {
        for (std::size_t i = 0; i < R * C; ++i) a[i] -= o.a[i];
        return *this;
    }
    Mat& operator*=(double s) {
        for (double& v : a) v *= s;
        return *this;
    }
    friend Mat operator+(Mat l, const Mat& r) { return l += r; }
    friend Mat operator-(Mat l, const Mat& r) { return l -= r; }
    friend Mat operator*(Mat l, double s) { return l *= s; }
    friend Mat operator*(double s, Mat r) { return r *= s; }

    double max_abs() const {
        double m = 0.0;
        for (double v : a) m = std::fmax(m, std::fabs(v));
        return m;
    }
};

template <std::size_t N>
using Vec = Mat<N, 1>;

template <std::size_t R, std::size_t K, std::size_t C>
Mat<R, C> operator*(const Mat<R, K>& l, const Mat<K, C>& r) {
    Mat<R, C> m;
    for (std::size_t i = 0; i < R; ++i)
        for (std::size_t k = 0; k < K; ++k) {
            const double v = l(i, k);
            for (std::size_t j = 0; j < C; ++j) m(i, j) += v * r(k, j);
        }
    return m;
}

// Solves S X = B for symmetric positive definite S by Cholesky factorization.
template <std::size_t N, std::size_t C>
Mat<N, C> solve_spd(Mat<N, N> s, Mat<N, C> b) {
    for (std::size_t j = 0; j < N; ++j) {
        double d = s(j, j);
        for (std::size_t k = 0; k < j; ++k) d -= s(j, k) * s(j, k);
        if (!(d > 0.0)) throw std::runtime_error("matrix is not positive definite");
        s(j, j) = std::sqrt(d);
        for (std::size_t i = j + 1; i < N; ++i) {
            double v = s(i, j);
            for (std::size_t k = 0; k < j; ++k) v -= s(i, k) * s(j, k);
            s(i, j) = v / s(j, j);
        }
    }
    for (std::size_t c = 0; c < C; ++c) {
        for (std::size_t i = 0; i < N; ++i) {
            for (std::size_t k = 0; k < i; ++k) b(i, c) -= s(i, k) * b(k, c);
            b(i, c) /= s(i, i);
        }
        for (std::size_t i = N; i-- > 0;) {
            for (std::size_t k = i + 1; k < N; ++k) b(i, c) -= s(k, i) * b(k, c);
            b(i, c) /= s(i, i);
        }
    }
    return b;
}

template <std::size_t N, class F>
Vec<N> rk4(const F& f, const Vec<N>& x, double dt) {
    const Vec<N> k1 = f(x);
    const Vec<N> k2 = f(x + 0.5 * dt * k1);
    const Vec<N> k3 = f(x + 0.5 * dt * k2);
    const Vec<N> k4 = f(x + dt * k3);
    return x + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4);
}

template <std::size_t Out, std::size_t In, class F>
Mat<Out, In> jacobian(const F& f, const Vec<In>& x) {
    Mat<Out, In> j;
    for (std::size_t c = 0; c < In; ++c) {
        // Cube root of machine epsilon balances truncation against round-off
        // for a central difference.
        const double h = 6e-6 * std::fmax(1.0, std::fabs(x[c]));
        Vec<In> hi = x, lo = x;
        hi[c] += h;
        lo[c] -= h;
        const Vec<Out> d = f(hi) - f(lo);
        for (std::size_t r = 0; r < Out; ++r) j(r, c) = d[r] / (2.0 * h);
    }
    return j;
}

}  // namespace sim
