#include <vector>

#include "sim/simulation.hpp"

namespace {
std::vector<double> buffer;
}

extern "C" {

int sim_stride() { return sim::kSampleStride; }

// Returns a pointer to [sample count, landed, samples...]. The buffer is valid
// until the next call.
double* sim_run(int vehicle, int controller, double gust, double noise, double dropout, int seed) {
    sim::Config cfg;
    cfg.vehicle = static_cast<sim::Vehicle>(vehicle);
    cfg.controller = static_cast<sim::Controller>(controller);
    cfg.gust = gust;
    cfg.noise = noise;
    cfg.dropout = dropout;
    cfg.seed = static_cast<unsigned>(seed);
    const auto s = sim::run(cfg);

    buffer.clear();
    buffer.push_back(static_cast<double>(s.samples.size()));
    buffer.push_back(s.landed ? 1.0 : 0.0);
    for (const auto& r : s.samples) {
        buffer.push_back(r.t);
        for (const auto* v : {&r.truth, &r.estimate, &r.reference, &r.attitude, &r.wind})
            buffer.insert(buffer.end(), v->a.begin(), v->a.end());
        for (double v : {r.tracking_error, r.estimation_error, r.thrust, r.fix, r.iterations})
            buffer.push_back(v);
    }
    return buffer.data();
}
}
