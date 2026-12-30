#pragma once

#include <string>
#include <vector>

#include "sim/control.hpp"
#include "sim/ekf.hpp"
#include "sim/vehicles.hpp"

namespace sim {

// Cases with closed-form solutions. The validate tool prints them and the unit
// tests assert on them, so the published table cannot drift from the code.
struct ReferenceCase {
    std::string name;
    double computed, exact, tolerance;
};

inline std::vector<ReferenceCase> reference_cases() {
    std::vector<ReferenceCase> out;

    {
        const Quad quad;
        Vec<12> x;
        for (int i = 0; i < 300; ++i)
            x = rk4([&](const Vec<12>& s) { return quad.deriv(s, Vec<4>{}, Vec<3>{}); }, x, 0.01);
        const double tau = quad.mass / quad.drag;
        out.push_back({"Free fall with linear drag, vz at 3 s [m/s]", x[5],
                       -kGravity * tau * (1 - std::exp(-3.0 / tau)), 1e-8});
    }
    {
        // Torque-free symmetric top: the transverse rate rotates in the body
        // frame at (izz - ixx) / ixx * r.
        const Quad quad;
        Vec<12> x;
        x[9] = 0.5;
        x[11] = 2.0;
        for (int i = 0; i < 100; ++i)
            x = rk4([&](const Vec<12>& s) { return quad.deriv(s, Vec<4>{}, Vec<3>{}); }, x, 0.01);
        const double rate = (quad.izz - quad.ixx) / quad.ixx * 2.0;
        out.push_back({"Torque-free precession, roll rate at 1 s [rad/s]", x[9],
                       0.5 * std::cos(rate), 1e-7});
    }
    {
        // Vertical burn: gravity loss is exactly g t, the rest is Tsiolkovsky.
        const Rocket rocket;
        const double m0 = 1200, thrust = 20000, t = 10;
        Vec<7> x{{0, 0, 0, 0, 0, 0, m0}};
        for (int i = 0; i < 1000; ++i)
            x = rk4([&](const Vec<7>& s) { return rocket.deriv(s, {{thrust, 0}}, 0.0); }, x, 0.01);
        const double m1 = m0 - thrust * t / rocket.exhaust_velocity;
        out.push_back({"Vertical burn, vz at 10 s [m/s]", x[3],
                       rocket.exhaust_velocity * std::log(m0 / m1) - kGravity * t, 1e-8});
    }
    {
        // Scalar DARE: b^2 p^2 + (r(1 - a^2) - q b^2) p - q r = 0.
        const double a = 1.1, b = 0.5, q = 2.0, r = 0.3;
        const auto res = lqr<1, 1>({{{a}}, {{b}}}, {{q}}, {{r}}, {{q}});
        const double h = r * (1 - a * a) - q * b * b;
        out.push_back({"Scalar discrete Riccati solution", res.P[0],
                       (-h + std::sqrt(h * h + 4 * b * b * q * r)) / (2 * b * b), 1e-8});
    }
    {
        // Random walk observed directly: the posterior variance satisfies
        // P^2 + q P - q r = 0.
        const double q = 0.04, r = 0.5;
        Ekf<1> kf(Vec<1>{}, {{10.0}});
        for (int i = 0; i < 500; ++i) {
            kf.predict([](const Vec<1>& x) { return x; }, {{q}});
            kf.update<1>({{0.0}}, {{1.0}}, {{r}});
        }
        out.push_back({"Steady-state Kalman variance", kf.P[0],
                       0.5 * (-q + std::sqrt(q * q + 4 * q * r)), 1e-8});
    }
    return out;
}

}  // namespace sim
