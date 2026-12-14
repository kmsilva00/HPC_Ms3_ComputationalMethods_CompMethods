// C++ calling the C engine: if this links and passes, the two languages work together.
#include <cmath>
#include <cstdio>
#include <vector>
#include "integrator.h"
#include "hybrid.h"
#include "simulate.h"

namespace {

struct Decay {          // dx/dt = -k x, one event when x drops below a threshold
    double k;
    double threshold;
    int    jumps = 0;
};

}  // namespace

int main()
{
    Decay d{1.0, 0.5};

    HybridSystem hs{};
    hs.n = 1;
    // captureless lambdas convert to plain C function pointers
    hs.flow = [](double, const double x[], double dxdt[], void *ctx) -> int {
        dxdt[0] = -static_cast<Decay *>(ctx)->k * x[0];
        return 0;
    };
    hs.guard = [](double, const double x[], const void *ctx) -> double {
        return static_cast<const Decay *>(ctx)->threshold - x[0];      // crosses 0 when x = 0.5
    };
    hs.jump = [](double, double[], void *ctx) { static_cast<Decay *>(ctx)->jumps++; };
    hs.ctx = &d;

    SimOptions opt{};
    opt.dt = 1e-2; opt.t_end = 1.0; opt.event_tol = 1e-13; opt.max_events = 1;

    std::vector<double> x{1.0};                       // std::vector hands a plain array to C via data()
    double t_event = 0.0;
    SimStats st{};
    const int status = simulate(&hs, x.data(), 0.0, &opt,
                                [](double t, const double[], int is_event, void *user) {
                                    if (is_event) *static_cast<double *>(user) = t;
                                }, &t_event, &st);

    const double exact = std::log(2.0);              // x = e^{-t} reaches 0.5 at t = ln 2
    std::printf("event found at t = %.12f, exact ln 2 = %.12f, error %.1e\n", t_event, exact, std::fabs(t_event - exact));
    std::printf("status %d (1 = stopped at max_events), jumps %d\n", status, d.jumps);

    const bool fail = std::fabs(t_event - exact) > 1e-9 || d.jumps != 1 || status != 1;
    std::printf(fail ? "FAIL\n" : "\nall checks passed\n");
    return fail ? 1 : 0;
}
