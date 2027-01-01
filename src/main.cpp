#include <cstdio>
#include <cstring>
#include <fstream>
#include <stdexcept>
#include <string>

#include "sim/simulation.hpp"

namespace {

int usage() {
    std::fprintf(stderr,
                 "usage: simulate [--vehicle quad|rocket] [--controller mpc|lqr] [--gust M/S]\n"
                 "                [--noise SCALE] [--dropout P] [--outlier P] [--gate NIS]\n"
                 "                [--outage-start S] [--outage-length S] [--offset SCALE]\n"
                 "                [--motor-lag SECONDS] [--assumed-lag SECONDS]\n"
                 "                [--seed N] [--csv FILE]\n");
    return 2;
}

}  // namespace

int main(int argc, char** argv) {
    sim::Config cfg;
    std::string csv;
    try {
        for (int i = 1; i < argc; i += 2) {
            if (i + 1 >= argc) return usage();
            const std::string key = argv[i], value = argv[i + 1];
            if (key == "--vehicle" && (value == "quad" || value == "rocket"))
                cfg.vehicle = value == "quad" ? sim::Vehicle::kQuad : sim::Vehicle::kRocket;
            else if (key == "--controller" && (value == "mpc" || value == "lqr"))
                cfg.controller = value == "mpc" ? sim::Controller::kMpc : sim::Controller::kLqr;
            else if (key == "--gust")
                cfg.gust = std::stod(value);
            else if (key == "--noise")
                cfg.noise = std::stod(value);
            else if (key == "--dropout")
                cfg.dropout = std::stod(value);
            else if (key == "--outlier")
                cfg.outlier = std::stod(value);
            else if (key == "--gate")
                cfg.gate = std::stod(value);
            else if (key == "--outage-start")
                cfg.outage_start = std::stod(value);
            else if (key == "--outage-length")
                cfg.outage_length = std::stod(value);
            else if (key == "--offset")
                cfg.offset = std::stod(value);
            else if (key == "--motor-lag")
                cfg.motor_lag = std::stod(value);
            else if (key == "--assumed-lag")
                cfg.assumed_lag = std::stod(value);
            else if (key == "--seed")
                cfg.seed = std::stoull(value);
            else if (key == "--csv")
                csv = value;
            else
                return usage();
        }
    } catch (const std::logic_error&) {
        return usage();
    }

    const auto s = sim::run(cfg);
    std::printf("tracking RMSE     %.4f m\nestimation RMSE   %.4f m\nposition NIS      %.3f (%d fixes, %d rejected)\n",
                s.tracking_rmse, s.estimation_rmse, s.mean_position_nis, s.fixes, s.rejected);
    if (cfg.vehicle == sim::Vehicle::kRocket)
        std::printf("touchdown         x %.3f m, vx %.3f m/s, vz %.3f m/s, pitch %.4f rad\n"
                    "propellant        %.1f kg\n",
                    s.touchdown_x, s.touchdown_vx, s.touchdown_vz, s.touchdown_pitch, s.propellant);

    if (!csv.empty()) {
        std::ofstream f(csv);
        f << "t,x,y,z,est_x,est_y,est_z,ref_x,ref_y,ref_z,roll,pitch,yaw,wind_x,wind_y,wind_z,"
             "tracking_error,estimation_error,thrust,fix,iterations\n";
        for (const auto& r : s.samples) {
            f << r.t;
            for (const auto* v : {&r.truth, &r.estimate, &r.reference, &r.attitude, &r.wind})
                for (double e : v->a) f << ',' << e;
            f << ',' << r.tracking_error << ',' << r.estimation_error << ',' << r.thrust << ','
              << r.fix << ',' << r.iterations << '\n';
        }
        if (!f) {
            std::fprintf(stderr, "cannot write %s\n", csv.c_str());
            return 1;
        }
    }
    return 0;
}
