#pragma once

#include <cstdint>
#include <random>
#include <vector>

#include "sim/control.hpp"
#include "sim/ekf.hpp"
#include "sim/vehicles.hpp"

namespace sim {

enum class Vehicle { kQuad = 0, kRocket = 1 };
enum class Controller { kMpc = 0, kLqr = 1 };

struct Config {
    Vehicle vehicle = Vehicle::kQuad;
    Controller controller = Controller::kMpc;
    double gust = 6.0;         // peak of the 1-cosine gust [m/s]
    double noise = 1.0;        // multiplier on every sensor sigma
    double dropout = 0.1;      // probability that a position fix is lost
    double outlier = 0.0;      // probability that a position fix is wildly wrong
    double gate = 0.0;         // reject fixes whose NIS exceeds this, zero accepts all
    double outage_start = 9.0; // guaranteed position outage window [s]
    double outage_length = 1.0;
    double offset = 1.0;       // multiplier on the quad's initial position error
    double motor_lag = 0.0;    // quad rotor time constant [s], unknown to MPC and EKF
    double assumed_lag = 0.0;  // rotor time constant the controller and EKF compensate [s]
    std::uint64_t seed = 1;
};

struct Sample {
    double t;
    Vec<3> truth, estimate, reference, attitude, wind;
    double tracking_error, estimation_error;
    double thrust;  // fraction of maximum
    double fix;     // 1 if a position fix was fused during this step
    double iterations;
};
constexpr int kSampleStride = 21;

struct Summary {
    std::vector<Sample> samples;
    double tracking_rmse = 0.0;
    double estimation_rmse = 0.0;
    double mean_position_nis = 0.0;
    int fixes = 0, rejected = 0;
    double touchdown_vz = 0.0, touchdown_vx = 0.0, touchdown_x = 0.0, touchdown_pitch = 0.0;
    double propellant = 0.0;
    bool landed = false;
};

constexpr double kDt = 0.01;       // physics and EKF prediction period [s]
constexpr int kControlEvery = 2;   // 50 Hz control
constexpr int kFixEvery = 10;      // 10 Hz position fixes
constexpr double kControlDt = kDt * kControlEvery;
constexpr std::size_t kHorizon = 25;

// std::normal_distribution differs between standard libraries. Box-Muller on
// raw engine output keeps native, CI, and WASM runs identical for a given seed.
class Noise {
public:
    explicit Noise(std::uint64_t seed) : engine_(seed) {}
    double uniform() { return (static_cast<double>(engine_() >> 11) + 0.5) * 0x1.0p-53; }
    double gauss(double sigma) {
        const double r = std::sqrt(-2.0 * std::log(uniform()));
        return sigma * r * std::cos(6.283185307179586 * uniform());
    }

private:
    std::mt19937_64 engine_;
};

// Discrete 1-cosine gust (MIL-F-8785C shape) plus first-order Gauss-Markov
// turbulence with a one second correlation time.
class Wind {
public:
    Wind(double peak, double start, double length, const Vec<3>& direction)
        : peak_(peak), start_(start), length_(length), dir_(direction) {}

    Vec<3> step(double t, Noise& noise) {
        const double sigma = 0.1 * peak_;
        const double phi = std::exp(-kDt);
        for (int i = 0; i < 3; ++i)
            turbulence_[i] = phi * turbulence_[i] + noise.gauss(sigma * std::sqrt(1 - phi * phi));
        double gust = 0.0;
        if (t > start_ && t < start_ + length_)
            gust = 0.5 * peak_ * (1.0 - std::cos(6.283185307179586 * (t - start_) / length_));
        return gust * dir_ + turbulence_;
    }

private:
    double peak_, start_, length_;
    Vec<3> dir_, turbulence_;
};

struct Quintic {
    double p0, v0, v1, duration;

    // Position, velocity, acceleration. Ends at the origin with velocity v1.
    Vec<3> at(double t) const {
        if (t >= duration) return {{v1 * (t - duration), v1, 0.0}};
        const double T = duration, s = t / T, a = v0 * T, b = v1 * T;
        const double c3 = -10 * p0 - 6 * a - 4 * b;
        const double c4 = 15 * p0 + 8 * a + 7 * b;
        const double c5 = -6 * p0 - 3 * a - 3 * b;
        return {{p0 + s * (a + s * s * (c3 + s * (c4 + s * c5))),
                 (a + s * s * (3 * c3 + s * (4 * c4 + s * 5 * c5))) / T,
                 s * (6 * c3 + s * (12 * c4 + s * 20 * c5)) / (T * T)}};
    }
};

namespace detail {

inline bool fix_available(const Config& c, double t, Noise& noise) {
    const bool lost = noise.uniform() < c.dropout;
    return !lost && !(t >= c.outage_start && t < c.outage_start + c.outage_length);
}

// Outliers have 100 times the normal sigma, like a multipath position jump.
inline double fix_sigma(const Config& c, double sigma, Noise& noise) {
    return c.outlier > 0 && noise.uniform() < c.outlier ? 100 * sigma : sigma;
}

// Fuses a position fix unless the gate rejects it.
template <std::size_t N, std::size_t Z>
bool fuse(const Config& c, Ekf<N>& ekf, const Vec<Z>& z, const Mat<Z, N>& H, const Mat<Z, Z>& R,
          Summary& out, double& nis) {
    const double gate = c.gate > 0 ? c.gate : std::numeric_limits<double>::infinity();
    const double d2 = ekf.update(z, H, R, gate);
    if (d2 > gate) {
        ++out.rejected;
        return false;
    }
    nis += d2;
    ++out.fixes;
    return true;
}

template <class Mpc, std::size_t N, std::size_t M>
Vec<M> track(Controller type, Mpc& mpc, const Mat<M, N>& K, const Vec<N>& e,
             const typename Mpc::Offsets& c, const typename Mpc::Bounds& box, double& iterations) {
    if (type == Controller::kLqr) {
        iterations = 0;
        return box[0].clamp(-1.0 * (K * e));
    }
    const auto r = mpc.solve(e, c, box);
    iterations = r.iterations;
    return r.du[0];
}

inline double sq(double v) { return v * v; }

inline void finish(Summary& s, double nis) {
    const double n = static_cast<double>(s.samples.size());
    for (const auto& r : s.samples) {
        s.tracking_rmse += sq(r.tracking_error) / n;
        s.estimation_rmse += sq(r.estimation_error) / n;
    }
    s.tracking_rmse = std::sqrt(s.tracking_rmse);
    s.estimation_rmse = std::sqrt(s.estimation_rmse);
    if (s.fixes > 0) s.mean_position_nis = nis / s.fixes;
}

inline double distance(const Vec<3>& a, const Vec<3>& b) {
    return std::sqrt(sq(a[0] - b[0]) + sq(a[1] - b[1]) + sq(a[2] - b[2]));
}

}  // namespace detail

inline Summary run_quad(const Config& cfg) {
    constexpr std::size_t N = Quad::NX, M = Quad::NU, E = N + 3;
    const Quad quad;
    const double weight = quad.mass * kGravity;
    // Inputs are normalized so thrust and torque have comparable curvature.
    const Vec<M> scale{{weight, 0.3, 0.3, 0.08}};
    const Vec<M> u_lo{{0.0, -1.0, -1.0, -1.0}}, u_hi{{2.2, 1.0, 1.0, 1.0}};
    const auto physical = [&](Vec<M> u) {
        for (std::size_t i = 0; i < M; ++i) u[i] *= scale[i];
        return u;
    };
    const auto control_step = [&](const Vec<N>& x, const Vec<M>& u) {
        return rk4([&](const Vec<N>& s) { return quad.deriv(s, physical(u), Vec<3>{}); }, x,
                   kControlDt);
    };

    const Vec<M> hover{{1.0, 0.0, 0.0, 0.0}};
    const auto model = linearize<N, M>(control_step, Vec<N>{}, hover);
    const auto Q = Mat<N, N>::diag({10, 10, 20, 3, 3, 5, 5, 5, 3, 0.2, 0.2, 0.2});
    const auto R = Mat<M, M>::diag({1, 1, 1, 1});
    const auto riccati = lqr(model, Q, R, Q);
    Mpc<N, M, kHorizon> mpc;
    mpc.configure(model, Q, R, riccati.P);

    // Differential flatness gives attitude and thrust from acceleration. The
    // estimated wind acceleration d is fed forward, which removes steady error.
    const auto position = [](double t) {
        const double w = 0.8;
        return std::array<Vec<3>, 3>{
            Vec<3>{{3 * std::sin(w * t), 1.5 * std::sin(2 * w * t), 2 + 0.5 * std::sin(w * t)}},
            Vec<3>{{3 * w * std::cos(w * t), 3 * w * std::cos(2 * w * t), 0.5 * w * std::cos(w * t)}},
            Vec<3>{{-3 * w * w * std::sin(w * t), -6 * w * w * std::sin(2 * w * t),
                    -0.5 * w * w * std::sin(w * t)}}};
    };
    const auto attitude = [&](double t, const Vec<3>& d) {
        const auto r = position(t);
        const Vec<3> a = r[2] - d + (quad.drag / quad.mass) * r[1] + Vec<3>{{0, 0, kGravity}};
        const double n = std::sqrt((a.t() * a)[0]);
        return Vec<3>{{std::asin(-a[1] / n), std::atan2(a[0], a[2]), n}};
    };
    const auto reference = [&](double t, const Vec<3>& d) {
        const auto r = position(t);
        const Vec<3> att = attitude(t, d);
        const Vec<3> rate = (1.0 / 2e-3) * (attitude(t + 1e-3, d) - attitude(t - 1e-3, d));
        Vec<N> x;
        for (int i = 0; i < 3; ++i) {
            x[i] = r[0][i];
            x[3 + i] = r[1][i];
        }
        x[6] = att[0];
        x[7] = att[1];
        x[9] = rate[0];
        x[10] = rate[1] * std::cos(att[0]);
        x[11] = -rate[1] * std::sin(att[0]);
        return std::pair<Vec<N>, Vec<M>>{x, Vec<M>{{quad.mass * att[2] / weight, 0, 0, 0}}};
    };

    Noise noise(cfg.seed);
    Wind wind(cfg.gust, 5.0, 3.0, Vec<3>{{0.8, 0.6, 0.0}});
    const double s_pos = 0.05 * cfg.noise + 1e-6;
    const double s_att = 0.01 * cfg.noise + 1e-6;
    const double s_gyro = 0.02 * cfg.noise + 1e-6;

    Vec<N> x = reference(0.0, Vec<3>{}).first;
    x[0] += 1.0 * cfg.offset;
    x[1] -= 0.7 * cfg.offset;
    x[2] -= 0.5 * cfg.offset;

    Vec<E> xe;
    for (std::size_t i = 0; i < N; ++i) xe[i] = x[i];
    Mat<E, E> P0, Qe;
    for (std::size_t i = 0; i < E; ++i) {
        const double p0 = i < 3 ? 0.1 : i < 6 ? 0.3 : i < 12 ? 0.05 : 0.3;
        P0(i, i) = p0 * p0;
        xe[i] += i < N ? noise.gauss(p0) * std::min(cfg.noise, 1.0) : 0.0;
        // Discrete process noise. The last block is the wind random walk.
        const double q = i < 3 ? 1e-5 : i < 6 ? 4e-3 : i < 9 ? 1e-4 : i < 12 ? 5e-3 : 0.1;
        Qe(i, i) = q * q;
    }
    Ekf<E> ekf(xe, P0);
    Mat<3, E> H_pos;
    Mat<6, E> H_imu;
    for (std::size_t i = 0; i < 3; ++i) H_pos(i, i) = 1.0;
    for (std::size_t i = 0; i < 6; ++i) H_imu(i, 6 + i) = 1.0;
    const auto R_pos = s_pos * s_pos * Mat<3, 3>::identity();
    const auto R_imu = Mat<6, 6>::diag({s_att * s_att, s_att * s_att, s_att * s_att,
                                        s_gyro * s_gyro, s_gyro * s_gyro, s_gyro * s_gyro});

    Summary out;
    double nis = 0.0, iterations = 0.0;
    // Identical rotors with a first-order lag put the same lag on total thrust
    // and on every torque, so it can be applied to u directly.
    const auto response = [](double period, double lag) {
        return lag > 0 ? 1.0 - std::exp(-period / lag) : 1.0;
    };
    const auto follow = [&](const Vec<M>& from, const Vec<M>& to, double lag) {
        return lag > 0 ? from + response(kDt, lag) * (to - from) : to;
    };
    Vec<M> u = hover, applied = hover, modeled = hover;
    const int steps = 1600;
    out.samples.reserve(steps);
    for (int k = 0; k < steps; ++k) {
        const double t = k * kDt;
        if (k % kControlEvery == 0) {
            Vec<N> est;
            Vec<3> d;
            for (std::size_t i = 0; i < N; ++i) est[i] = ekf.x[i];
            for (int i = 0; i < 3; ++i) d[i] = ekf.x[N + i];
            typename Mpc<N, M, kHorizon>::Offsets offsets;
            typename Mpc<N, M, kHorizon>::Bounds bounds;
            const auto now = reference(t, d);
            auto ref = now;
            for (std::size_t j = 0; j < kHorizon; ++j) {
                const auto next = reference(t + (j + 1) * kControlDt, d);
                offsets[j] = control_step(ref.first, ref.second) - next.first;
                for (int i = 0; i < 3; ++i) offsets[j][3 + i] += kControlDt * d[i];
                bounds[j] = {u_lo - ref.second, u_hi - ref.second};
                ref = next;
            }
            u = now.second + detail::track(cfg.controller, mpc, riccati.K, est - now.first, offsets,
                                           bounds, iterations);
            // Overdrive the command so a rotor with the assumed lag reaches the
            // requested input by the end of this control period.
            if (cfg.assumed_lag > 0) {
                u = modeled + (1.0 / response(kControlDt, cfg.assumed_lag)) * (u - modeled);
                for (std::size_t i = 0; i < M; ++i) u[i] = std::clamp(u[i], u_lo[i], u_hi[i]);
            }
        }

        const Vec<3> w = wind.step(t, noise);
        applied = follow(applied, u, cfg.motor_lag);
        modeled = follow(modeled, u, cfg.assumed_lag);
        x = rk4([&](const Vec<N>& s) { return quad.deriv(s, physical(applied), w); }, x, kDt);

        ekf.predict(
            [&](const Vec<E>& s) {
                return rk4(
                    [&](const Vec<E>& v) {
                        Vec<N> xs;
                        for (std::size_t i = 0; i < N; ++i) xs[i] = v[i];
                        const Vec<N> dx = quad.deriv(xs, physical(modeled), Vec<3>{});
                        Vec<E> dv;
                        for (std::size_t i = 0; i < N; ++i) dv[i] = dx[i];
                        for (std::size_t i = 0; i < 3; ++i) dv[3 + i] += v[N + i];
                        return dv;
                    },
                    s, kDt);
            },
            Qe);
        Vec<6> imu;
        for (std::size_t i = 0; i < 6; ++i) imu[i] = x[6 + i] + noise.gauss(i < 3 ? s_att : s_gyro);
        ekf.update(imu, H_imu, R_imu);
        bool fix = false;
        if (k % kFixEvery == 0 && detail::fix_available(cfg, t, noise)) {
            const double sigma = detail::fix_sigma(cfg, s_pos, noise);
            Vec<3> z;
            for (std::size_t i = 0; i < 3; ++i) z[i] = x[i] + noise.gauss(sigma);
            fix = detail::fuse(cfg, ekf, z, H_pos, R_pos, out, nis);
        }

        Sample s;
        s.t = t + kDt;
        s.reference = position(s.t)[0];
        for (int i = 0; i < 3; ++i) {
            s.truth[i] = x[i];
            s.estimate[i] = ekf.x[i];
            s.attitude[i] = x[6 + i];
        }
        s.wind = w;
        s.tracking_error = detail::distance(s.truth, s.reference);
        s.estimation_error = detail::distance(s.truth, s.estimate);
        s.thrust = u[0] / u_hi[0];
        s.fix = fix;
        s.iterations = iterations;
        out.samples.push_back(s);
    }
    detail::finish(out, nis);
    return out;
}

inline Summary run_rocket(const Config& cfg) {
    // The controller treats mass as a slowly varying parameter; the filter
    // carries it as state 6 and the lateral wind acceleration as state 7.
    constexpr std::size_t N = 6, M = Rocket::NU, E = 8;
    const Rocket rocket;
    const double m0 = 1200.0, t_max = 2.2 * m0 * kGravity;
    const Vec<M> scale{{t_max, 0.12}};
    const Vec<M> u_lo{{0.35, -1.0}}, u_hi{{1.0, 1.0}};
    const auto physical = [&](const Vec<M>& u) { return Vec<M>{{u[0] * scale[0], u[1] * scale[1]}}; };
    const auto control_step = [&](const Vec<N>& x, const Vec<M>& u, double mass) {
        return rk4(
            [&](const Vec<N>& s) {
                const auto d = rocket.deriv({{s[0], s[1], s[2], s[3], s[4], s[5], mass}},
                                            physical(u), 0.0);
                return Vec<N>{{d[0], d[1], d[2], d[3], d[4], d[5]}};
            },
            x, kControlDt);
    };

    const Quintic path_x{80.0, -8.0, 0.0, 16.0}, path_z{500.0, -60.0, -0.5, 16.0};
    const auto pitch_thrust = [&](double t, double d) {
        const auto rx = path_x.at(t), rz = path_z.at(t);
        const double ax = rx[2] - d + rocket.drag / m0 * rx[1], az = rz[2] + kGravity;
        return Vec<2>{{std::atan2(ax, az), std::hypot(ax, az)}};
    };
    const auto reference = [&](double t, double d, double mass) {
        const auto rx = path_x.at(t), rz = path_z.at(t);
        const auto pt = pitch_thrust(t, d);
        const double rate =
            (pitch_thrust(t + 1e-3, d)[0] - pitch_thrust(std::max(0.0, t - 1e-3), d)[0]) / 2e-3;
        return std::pair<Vec<N>, Vec<M>>{{{rx[0], rz[0], rx[1], rz[1], pt[0], rate}},
                                         {{pt[1] * mass / t_max, 0.0}}};
    };

    const auto Q = Mat<N, N>::diag({0.02, 0.05, 0.05, 0.1, 5.0, 2.0});
    const auto R = Mat<M, M>::diag({2.0, 0.5});
    Mat<N, N> P = Q;
    Mpc<N, M, kHorizon> mpc;
    Mat<M, N> K;

    Noise noise(cfg.seed);
    Wind wind(cfg.gust, 5.0, 4.0, Vec<3>{{1.0, 0.0, 0.0}});
    const double s_pos = 0.3 * cfg.noise + 1e-6;
    const double s_att = 0.005 * cfg.noise + 1e-6;
    const double s_gyro = 0.01 * cfg.noise + 1e-6;

    Vec<Rocket::NX> x{{85.0, 505.0, -8.0, -60.0, 0.05, 0.0, m0}};
    Vec<E> xe{{85.0, 505.0, -8.0, -60.0, 0.05, 0.0, m0, 0.0}};
    Mat<E, E> P0, Qe;
    const Vec<E> p0{{1.0, 1.0, 0.5, 0.5, 0.02, 0.02, 1.0, 0.05}};
    const Vec<E> q{{1e-4, 1e-4, 2e-3, 2e-3, 1e-5, 1e-4, 1e-3, 0.01}};
    for (std::size_t i = 0; i < E; ++i) {
        P0(i, i) = p0[i] * p0[i];
        Qe(i, i) = q[i] * q[i];
        if (i < 7) xe[i] += noise.gauss(p0[i]) * std::min(cfg.noise, 1.0);
    }
    Ekf<E> ekf(xe, P0);
    Mat<2, E> H_pos, H_imu;
    H_pos(0, 0) = H_pos(1, 1) = H_imu(0, 4) = H_imu(1, 5) = 1.0;
    const auto R_pos = s_pos * s_pos * Mat<2, 2>::identity();
    const auto R_imu = Mat<2, 2>::diag({s_att * s_att, s_gyro * s_gyro});

    Summary out;
    double nis = 0.0, iterations = 0.0;
    Vec<M> u{{0.45, 0.0}};
    for (int k = 0; k < 3000; ++k) {
        const double t = k * kDt;
        if (k % kControlEvery == 0) {
            Vec<N> est;
            for (std::size_t i = 0; i < N; ++i) est[i] = ekf.x[i];
            const double mass = ekf.x[6], d = ekf.x[7];
            const auto now = reference(t, d, mass);
            const auto step = [&](const Vec<N>& s, const Vec<M>& v) { return control_step(s, v, mass); };
            const auto model = linearize<N, M>(step, now.first, now.second);
            const auto riccati = lqr(model, Q, R, P, 5000, 1e-7);
            P = riccati.P;
            K = riccati.K;
            mpc.configure(model, Q, R, P);
            typename Mpc<N, M, kHorizon>::Offsets offsets;
            typename Mpc<N, M, kHorizon>::Bounds bounds;
            auto ref = now;
            for (std::size_t j = 0; j < kHorizon; ++j) {
                const auto next = reference(t + (j + 1) * kControlDt, d, mass);
                offsets[j] = control_step(ref.first, ref.second, mass) - next.first;
                offsets[j][2] += kControlDt * d;
                bounds[j] = {u_lo - ref.second, u_hi - ref.second};
                ref = next;
            }
            u = now.second + detail::track(cfg.controller, mpc, K, est - now.first, offsets, bounds,
                                           iterations);
        }

        const Vec<3> w = wind.step(t, noise);
        x = rk4([&](const Vec<7>& s) { return rocket.deriv(s, physical(u), w[0]); }, x, kDt);

        ekf.predict(
            [&](const Vec<E>& s) {
                return rk4(
                    [&](const Vec<E>& v) {
                        const auto dx = rocket.deriv(
                            {{v[0], v[1], v[2], v[3], v[4], v[5], v[6]}}, physical(u), 0.0);
                        return Vec<E>{{dx[0], dx[1], dx[2] + v[7], dx[3], dx[4], dx[5], dx[6], 0.0}};
                    },
                    s, kDt);
            },
            Qe);
        ekf.update(Vec<2>{{x[4] + noise.gauss(s_att), x[5] + noise.gauss(s_gyro)}}, H_imu, R_imu);
        bool fix = false;
        if (k % kFixEvery == 0 && detail::fix_available(cfg, t, noise)) {
            const double sigma = detail::fix_sigma(cfg, s_pos, noise);
            const Vec<2> z{{x[0] + noise.gauss(sigma), x[1] + noise.gauss(sigma)}};
            fix = detail::fuse(cfg, ekf, z, H_pos, R_pos, out, nis);
        }

        Sample s;
        s.t = t + kDt;
        s.truth = {{x[0], 0.0, x[1]}};
        s.estimate = {{ekf.x[0], 0.0, ekf.x[1]}};
        s.reference = {{path_x.at(s.t)[0], 0.0, path_z.at(s.t)[0]}};
        s.attitude = {{0.0, x[4], 0.0}};
        s.wind = {{w[0], 0.0, 0.0}};
        s.tracking_error = detail::distance(s.truth, s.reference);
        s.estimation_error = detail::distance(s.truth, s.estimate);
        s.thrust = u[0];
        s.fix = fix;
        s.iterations = iterations;
        out.samples.push_back(s);

        if (x[1] <= 0.0) {
            out.landed = true;
            out.touchdown_x = x[0];
            out.touchdown_vx = x[2];
            out.touchdown_vz = x[3];
            out.touchdown_pitch = x[4];
            break;
        }
    }
    out.propellant = m0 - x[6];
    detail::finish(out, nis);
    return out;
}

inline Summary run(const Config& cfg) {
    return cfg.vehicle == Vehicle::kQuad ? run_quad(cfg) : run_rocket(cfg);
}

}  // namespace sim
