// sim.cpp -- my own file, calls the C engine
extern "C" {
#include "model.h"
#include "integrator.h"
}
#include <cstdio>

int main() {
    BoostParams p{24.0, 470e-6, 470e-6, 150, 0.5};  // Vdc, L, C, P, D, in the order of model.h
    RK4Work w;
    if (rk4_work_alloc(&w, 2) != 0) return 1;

    double x[2] = {6.25, 48.05};                      // equilibrium plus a nudge

    //x[0] = i_L, the inductor current, in amps.
    //x[1] = v_C, the capacitor (bus) voltage, in volts.

    double t = 0.0, dt = 1e-6;
    std::printf("t,iL,vC\n");
    for (long k = 0; k < 100000; k++) { //1e-6  * 100000 = 1e-6  * 1e+5 = 0.1s
        if (k % 100 == 0) std::printf("%g,%g,%g\n", t, x[0], x[1]);
        rk4_step(boost_averaged_rhs, t, x, dt, &p, &w);
        t += dt;
        if (x[1] < 1.0) break;        //voltage in capacitor negative, not possible

    }
    rk4_work_free(&w);
}