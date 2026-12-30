#include <cstdio>

#include "sim/reference_cases.hpp"

int main() {
    std::printf("| Case | Computed | Closed form | Relative error |\n|---|---|---|---|\n");
    bool ok = true;
    for (const auto& c : sim::reference_cases()) {
        const double rel = std::fabs(c.computed - c.exact) / std::fabs(c.exact);
        std::printf("| %s | %.9f | %.9f | %.1e |\n", c.name.c_str(), c.computed, c.exact, rel);
        ok = ok && rel < c.tolerance;
    }
    return ok ? 0 : 1;
}
