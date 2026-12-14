extern "C" {
#include "model.h"
#include "integrator.h"
}
#include <cstdio>
#include <cmath>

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
    std::fprintf(stderr, "simulating :=: droop controller which eigenvalues from which k\n\n");
    const double vstar = 48.0, C = 470e-6, P = 150.0;
    std::printf("k,lam_numeric,lam_formula\n");
    for(double k = 0.0; k <= 0.13; k+= 0.002){
        DroopParams p{C, P, vstar, k};
        double xp = vstar + 1e-6, xm = vstar - 1e-6 , fp , fm;
        droop_reduced_rhs(0, &xp, &fp, &p);
        droop_reduced_rhs(0, &xm, &fm, &p);
        const double lam = (fp - fm) / 2e-6;      // 1x1 Jacobian = df/dv by central difference
        std::printf("%g,%g,%g\n", k, lam, -(k - P/(vstar*vstar)) / C);
    }
    return 0;
}