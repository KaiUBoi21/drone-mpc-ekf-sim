#include <gtest/gtest.h>

#include "sim/simulation.hpp"

using namespace sim;

namespace {

// Pendulum with noisy angle measurements and dropouts.
struct PendulumRun {
    double nis = 0, final_error = 0, final_sigma = 0;
};

PendulumRun run_pendulum(std::uint64_t seed, double dropout) {
    const auto step = [](const Vec<2>& x) {
        return rk4([](const Vec<2>& s) { return Vec<2>{{s[1], -9.81 * std::sin(s[0])}}; }, x, 0.01);
    };
    const double q = 0.02, sigma = 0.05;
    Noise noise(seed);
    Vec<2> x{{1.0, 0.0}};
    Ekf<2> ekf({{1.0 + noise.gauss(0.3), noise.gauss(0.5)}}, Mat<2, 2>::diag({0.09, 0.25}));
    PendulumRun out;
    int updates = 0;
    for (int k = 0; k < 1000; ++k) {
        x = step(x);
        x[1] += noise.gauss(q);
        ekf.predict(step, Mat<2, 2>::diag({0, q * q}));
        if (noise.uniform() < dropout) continue;
        out.nis += ekf.update<1>({{x[0] + noise.gauss(sigma)}}, {{1, 0}}, {{sigma * sigma}});
        ++updates;
    }
    out.nis /= updates;
    out.final_error = std::fabs(ekf.x[0] - x[0]);
    out.final_sigma = std::sqrt(ekf.P(0, 0));
    return out;
}

}  // namespace

TEST(Ekf, InnovationsAreConsistentAcrossSeeds) {
    double nis = 0;
    for (int seed = 1; seed <= 20; ++seed) nis += run_pendulum(seed, 0.2).nis / 20;
    EXPECT_NEAR(nis, 1.0, 0.05);
}

TEST(Ekf, ConvergesFromWrongInitialState) {
    for (int seed = 1; seed <= 20; ++seed) {
        const auto r = run_pendulum(seed, 0.2);
        EXPECT_LT(r.final_error, 4 * r.final_sigma) << seed;
        EXPECT_LT(r.final_sigma, 0.03) << seed;
    }
}

TEST(Ekf, DropoutsIncreaseUncertainty) {
    EXPECT_GT(run_pendulum(1, 0.8).final_sigma, run_pendulum(1, 0.0).final_sigma);
}

// Prior variance 1 and noise variance 1 give S = 2, so the residuals 2 and 6
// have a squared distance of 2 and 18.
TEST(Ekf, GateRejectsAnOutlier) {
    Ekf<1> f(Vec<1>{{0.0}}, Mat<1, 1>::identity());
    const auto one = Mat<1, 1>::identity();
    EXPECT_NEAR(f.update(Vec<1>{{6.0}}, one, one, 10.0), 18.0, 1e-12);
    EXPECT_EQ(f.x[0], 0.0);
    EXPECT_EQ(f.P(0, 0), 1.0);
    EXPECT_NEAR(f.update(Vec<1>{{2.0}}, one, one, 10.0), 2.0, 1e-12);
    EXPECT_NEAR(f.x[0], 1.0, 1e-12);
}
