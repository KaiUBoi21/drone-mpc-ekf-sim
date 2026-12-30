#pragma once

#include "sim/mat.hpp"

namespace sim {

constexpr double kGravity = 9.80665;

// World frame is z up. Euler angles are ZYX (yaw, pitch, roll).
struct Quad {
    static constexpr std::size_t NX = 12;  // p, v, (roll pitch yaw), body rates
    static constexpr std::size_t NU = 4;   // thrust [N], body torques [N m]

    double mass = 1.0;
    double ixx = 0.010, iyy = 0.010, izz = 0.018;
    double drag = 0.25;  // linear drag [N s/m]

    Vec<NX> deriv(const Vec<NX>& x, const Vec<NU>& u, const Vec<3>& wind) const {
        const double sr = std::sin(x[6]), cr = std::cos(x[6]);
        const double sp = std::sin(x[7]), cp = std::cos(x[7]);
        const double sy = std::sin(x[8]), cy = std::cos(x[8]);
        const double p = x[9], q = x[10], r = x[11];
        const double a = u[0] / mass;

        Vec<NX> d;
        for (int i = 0; i < 3; ++i) d[i] = x[3 + i];
        d[3] = a * (cy * sp * cr + sy * sr) - drag / mass * (x[3] - wind[0]);
        d[4] = a * (sy * sp * cr - cy * sr) - drag / mass * (x[4] - wind[1]);
        d[5] = a * cp * cr - kGravity - drag / mass * (x[5] - wind[2]);
        d[6] = p + (q * sr + r * cr) * sp / cp;
        d[7] = q * cr - r * sr;
        d[8] = (q * sr + r * cr) / cp;
        d[9] = (u[1] + (iyy - izz) * q * r) / ixx;
        d[10] = (u[2] + (izz - ixx) * p * r) / iyy;
        d[11] = (u[3] + (ixx - iyy) * p * q) / izz;
        return d;
    }
};

// Planar powered descent with a gimbaled engine and propellant depletion.
struct Rocket {
    static constexpr std::size_t NX = 7;  // x, z, vx, vz, pitch, pitch rate, mass
    static constexpr std::size_t NU = 2;  // thrust [N], gimbal [rad]

    double lever = 4.0;              // gimbal to center of mass [m]
    double gyration2 = 7.0;          // inertia / mass [m^2]
    double exhaust_velocity = 2600;  // Isp * g0 [m/s]
    double drag = 25.0;              // lateral linear drag [N s/m]

    Vec<NX> deriv(const Vec<NX>& x, const Vec<NU>& u, double wind) const {
        const double m = x[6];
        Vec<NX> d;
        d[0] = x[2];
        d[1] = x[3];
        d[2] = u[0] / m * std::sin(x[4] + u[1]) - drag / m * (x[2] - wind);
        d[3] = u[0] / m * std::cos(x[4] + u[1]) - kGravity;
        d[4] = x[5];
        d[5] = -u[0] * lever * std::sin(u[1]) / (gyration2 * m);
        d[6] = -u[0] / exhaust_velocity;
        return d;
    }
};

}  // namespace sim
