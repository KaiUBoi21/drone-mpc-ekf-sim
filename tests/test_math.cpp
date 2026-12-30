#include <gtest/gtest.h>

#include "sim/reference_cases.hpp"

using namespace sim;

TEST(ReferenceCases, MatchClosedForm) {
    for (const auto& c : reference_cases())
        EXPECT_NEAR(c.computed, c.exact, c.tolerance * std::fabs(c.exact)) << c.name;
}

TEST(Mat, SolveSpdRecoversKnownVector) {
    const Mat<3, 3> s{{4, 1, 0.5, 1, 3, -0.2, 0.5, -0.2, 2}};
    const Vec<3> x{{1, -2, 3}};
    EXPECT_LT((solve_spd(s, s * x) - x).max_abs(), 1e-12);
}

TEST(Mat, SolveSpdRejectsIndefinite) {
    EXPECT_THROW(solve_spd(Mat<2, 2>{{1, 2, 2, 1}}, Vec<2>{}), std::runtime_error);
}

TEST(Rk4, ErrorFallsWithFourthPowerOfStep) {
    const auto error = [](int n) {
        Vec<2> x{{1, 0}};
        for (int i = 0; i < n; ++i)
            x = rk4([](const Vec<2>& s) { return Vec<2>{{s[1], -s[0]}}; }, x, 1.0 / n);
        return std::hypot(x[0] - std::cos(1.0), x[1] + std::sin(1.0));
    };
    EXPECT_NEAR(std::log2(error(10) / error(20)), 4.0, 0.1);
}

namespace {

LinearModel<2, 1> double_integrator() { return {{{1, 0.1, 0, 1}}, {{0.005, 0.1}}}; }

}  // namespace

TEST(Lqr, SatisfiesRiccatiAndStabilizes) {
    const auto m = double_integrator();
    const auto Q = Mat<2, 2>::diag({1, 0.1});
    const Mat<1, 1> R{{0.05}};
    const auto r = lqr(m, Q, R, Q);
    ASSERT_TRUE(r.converged);
    const auto residual = Q + m.A.t() * r.P * (m.A - m.B * r.K) - r.P;
    EXPECT_LT(residual.max_abs(), 1e-8);
    Vec<2> x{{1, 0}};
    for (int i = 0; i < 200; ++i) x = (m.A - m.B * r.K) * x;
    EXPECT_LT(x.max_abs(), 1e-6);
}

TEST(Mpc, EqualsLqrWhenUnconstrained) {
    const auto m = double_integrator();
    const auto Q = Mat<2, 2>::diag({1, 0.1});
    const Mat<1, 1> R{{0.05}};
    const auto r = lqr(m, Q, R, Q);
    Mpc<2, 1, 15> mpc;
    mpc.configure(m, Q, R, r.P);
    Mpc<2, 1, 15>::Bounds box;
    box.fill({{{-1e6}}, {{1e6}}});
    const Vec<2> x{{1, -0.4}};
    EXPECT_NEAR(mpc.solve(x, {}, box, 20000, 1e-12).du[0][0], -(r.K * x)[0], 1e-7);
}

// A two-step horizon has two decision variables, so a fine grid search gives
// an independent optimum with the bound active.
TEST(Mpc, MatchesGridSearchWhenSaturated) {
    const auto m = double_integrator();
    const auto Q = Mat<2, 2>::diag({1, 0.1});
    const Mat<1, 1> R{{0.05}};
    const auto P = lqr(m, Q, R, Q).P;
    Mpc<2, 1, 2> mpc;
    mpc.configure(m, Q, R, P);
    Mpc<2, 1, 2>::Bounds box;
    box.fill({{{-1.0}}, {{1.0}}});
    const Vec<2> x0{{0.35, 0.1}};
    const auto cost = [&](double a, double b) {
        const auto x1 = m.A * x0 + a * m.B;
        const auto x2 = m.A * x1 + b * m.B;
        return (x1.t() * Q * x1)[0] + (x2.t() * P * x2)[0] + R[0] * (a * a + b * b);
    };
    double best = 1e30, best_a = 0, best_b = 0;
    for (int i = 0; i <= 2000; ++i)
        for (int j = 0; j <= 2000; ++j) {
            const double a = -1 + i * 1e-3, b = -1 + j * 1e-3;
            if (const double c = cost(a, b); c < best) best = c, best_a = a, best_b = b;
        }
    const auto r = mpc.solve(x0, {}, box, 20000, 1e-12);
    EXPECT_NEAR(r.du[0][0], best_a, 1e-3);
    EXPECT_NEAR(r.du[1][0], best_b, 1e-3);
    EXPECT_NEAR(best_a, -1.0, 1e-9);
}
