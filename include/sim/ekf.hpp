#pragma once

#include <limits>

#include "sim/mat.hpp"

namespace sim {

template <std::size_t N>
class Ekf {
public:
    Ekf(const Vec<N>& x0, const Mat<N, N>& p0) : x(x0), P(p0) {}

    template <class F>
    void predict(const F& step, const Mat<N, N>& Q) {
        const Mat<N, N> A = jacobian<N, N>(step, x);
        x = step(x);
        P = A * P * A.t() + Q;
        P = 0.5 * (P + P.t());
    }

    // Returns the normalized innovation squared, which is chi-squared with Z
    // degrees of freedom when the filter is consistent. A measurement above the
    // gate leaves the state and covariance untouched.
    template <std::size_t Z>
    double update(const Vec<Z>& z, const Mat<Z, N>& H, const Mat<Z, Z>& R,
                  double gate = std::numeric_limits<double>::infinity()) {
        const Vec<Z> y = z - H * x;
        const Mat<Z, N> HP = H * P;
        const Mat<Z, Z> S = HP * H.t() + R;
        const double nis = (y.t() * solve_spd(S, y))[0];
        if (nis > gate) return nis;
        const Mat<N, Z> K = solve_spd(S, HP).t();
        x += K * y;
        // Joseph form stays symmetric positive semidefinite under round-off.
        const Mat<N, N> IKH = Mat<N, N>::identity() - K * H;
        P = IKH * P * IKH.t() + K * R * K.t();
        return nis;
    }

    Vec<N> x;
    Mat<N, N> P;
};

}  // namespace sim
