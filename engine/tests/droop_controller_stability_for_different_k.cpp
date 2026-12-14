extern "C" {
#include "model.h"
#include "integrator.h"
}
#include <cstdio>
#include <cmath>
#include <cstring>

struct DroopParams { double C, P, vstar, k; };

// C dv/dt = -P/v + P/v* - k (v - v*)
// extern "C" so the C function rk4_step can call it through a function pointer
extern "C" int droop_reduced_rhs(double t, const double x[], double dxdt[], void *params) {
    (void)t;
    const DroopParams *p = static_cast<const DroopParams *>(params);
    const double v = x[0];                       // x[0] = v_C [V], the only state
    dxdt[0] = (-p->P / v + p->P / p->vstar - p->k * (v - p->vstar)) / p->C;
    return 0;
}

int main(int argc, char** argv) {
    (void) argv;
    std::fprintf(stderr, "simulating :=: system stability with droop controller stable under different k? \n\n");
    if (argc > 1 && std::strcmp(argv[1], "five") == 0) {
        const double vstar = 48.0, C = 470e-6, P = 150.0;
        const int N = 5;
        const double ks[N] = {0.06, 0.0650, 0.0651, 0.0652, 0.0700};
        DroopParams p[N];
        double v[N];
        for (int j = 0; j < N; j++) { p[j] = {C, P, vstar, ks[j]}; v[j] = vstar - 0.01; }  // 10 mV dip
        RK4Work w;
        if (rk4_work_alloc(&w, 1) != 0) return 1;
        double t = 0.0, dt = 1e-4;
        std::printf("t,k0.06,k0.065,k0.0651,k0.0652,k0.07\n");
        for (long n = 0; n < 100000; n++) {          // 10 s
            if (n % 100 == 0) {                      // print every 10 ms
                std::printf("%g", t);
                for (int j = 0; j < N; j++) std::printf(",%.9g", v[j]);
                std::printf("\n");
            }
            for (int j = 0; j < N; j++) {
                rk4_step(droop_reduced_rhs, t, &v[j], dt, &p[j], &w);
                if (v[j] < 1.0) v[j] = 1.0;
            }
            t += dt;
        }
        rk4_work_free(&w);
        return 0;
    }
    return 0;
}