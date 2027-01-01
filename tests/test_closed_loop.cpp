#include <gtest/gtest.h>

#include <algorithm>

#include "sim/simulation.hpp"

using namespace sim;

namespace {

double max_error(const Summary& s, double from, double to) {
    double m = 0;
    for (const auto& r : s.samples)
        if (r.t >= from && r.t < to) m = std::max(m, r.tracking_error);
    return m;
}

}  // namespace

TEST(Quad, MpcConvergesToReference) {
    for (int seed = 1; seed <= 5; ++seed) {
        Config c;
        c.seed = seed;
        c.gust = 0;
        const auto s = run(c);
        EXPECT_GT(s.samples.front().tracking_error, 1.0);
        EXPECT_LT(max_error(s, 4, 9), 0.35) << seed;
        EXPECT_LT(max_error(s, 12, 16), 0.35) << seed;
    }
}

TEST(Quad, RecoversFromGust) {
    Config c;
    c.gust = 12;
    const auto s = run(c);
    EXPECT_LT(max_error(s, 5, 9), 1.0);
    EXPECT_LT(max_error(s, 13, 16), 0.5);
}

TEST(Quad, NoFixIsFusedDuringOutage) {
    const Config c;
    for (const auto& r : run(c).samples) {
        const double t = r.t - kDt;
        if (t > c.outage_start + 1e-6 && t < c.outage_start + c.outage_length - 1e-6)
            EXPECT_EQ(r.fix, 0.0);
    }
}

TEST(Quad, MpcRespectsThrustBounds) {
    Config c;
    c.offset = 3;
    for (const auto& r : run(c).samples) {
        EXPECT_GE(r.thrust, -1e-9);
        EXPECT_LE(r.thrust, 1 + 1e-9);
    }
}

// Both controllers share the same terminal cost, so they only separate once the
// inputs saturate. A 3.9 m initial offset is enough to tumble the clipped LQR.
TEST(Quad, MpcRecoversFromOffsetThatDefeatsClippedLqr) {
    Config c;
    c.offset = 3;
    EXPECT_LT(max_error(run(c), 6, 9), 0.6);
    c.controller = Controller::kLqr;
    EXPECT_GT(max_error(run(c), 6, 9), 10.0);
}

TEST(Quad, ToleratesSmallMotorLag) {
    Config c;
    c.motor_lag = 0.02;
    const auto s = run(c);
    EXPECT_LT(max_error(s, 12, 16), 0.5);
    EXPECT_NE(s.tracking_rmse, run(Config{}).tracking_rmse);
}

// 60 ms of rotor lag is unstable unless the controller accounts for it.
TEST(Quad, LagCompensationRestoresStability) {
    Config c;
    c.motor_lag = 0.06;
    EXPECT_GT(max_error(run(c), 12, 16), 10.0);
    c.assumed_lag = 0.06;
    EXPECT_LT(max_error(run(c), 12, 16), 0.5);
}

TEST(Quad, GateSurvivesOutlierFixes) {
    for (int seed = 1; seed <= 3; ++seed) {
        Config c;
        c.seed = seed;
        c.outlier = 0.1;
        EXPECT_GT(run(c).estimation_rmse, 1.0) << seed;
        c.gate = 16;
        const auto s = run(c);
        EXPECT_GT(s.rejected, 0) << seed;
        EXPECT_LT(s.estimation_rmse, 0.2) << seed;
        EXPECT_LT(max_error(s, 12, 16), 0.5) << seed;
    }
}

// With no outliers, a loose gate must not throw away good fixes, even the first
// one after the outage.
TEST(Quad, GateAcceptsGoodFixes) {
    for (int seed = 1; seed <= 3; ++seed) {
        Config c;
        c.seed = seed;
        c.gate = 25;
        EXPECT_EQ(run(c).rejected, 0) << seed;
    }
}

TEST(Rocket, GateLandsDespiteOutlierFixes) {
    for (int seed = 1; seed <= 3; ++seed) {
        Config c;
        c.vehicle = Vehicle::kRocket;
        c.seed = seed;
        c.outlier = 0.1;
        c.gate = 16;
        const auto s = run(c);
        ASSERT_TRUE(s.landed) << seed;
        EXPECT_LT(std::fabs(s.touchdown_x), 2.0) << seed;
        EXPECT_LT(std::fabs(s.touchdown_vz), 1.5) << seed;
    }
}

TEST(Rocket, LandsSoftlyAcrossSeedsAndGusts) {
    for (int seed = 1; seed <= 10; ++seed)
        for (double gust : {0.0, 12.0}) {
            Config c;
            c.vehicle = Vehicle::kRocket;
            c.seed = seed;
            c.gust = gust;
            const auto s = run(c);
            ASSERT_TRUE(s.landed) << seed;
            EXPECT_LT(std::fabs(s.touchdown_x), 2.0) << seed;
            EXPECT_LT(std::fabs(s.touchdown_vz), 1.5) << seed;
            EXPECT_LT(std::fabs(s.touchdown_vx), 1.0) << seed;
            EXPECT_LT(std::fabs(s.touchdown_pitch), 0.1) << seed;
        }
}

TEST(Simulation, SameSeedIsReproducible) {
    const auto a = run(Config{}), b = run(Config{});
    EXPECT_EQ(a.samples.back().truth.a, b.samples.back().truth.a);
}
