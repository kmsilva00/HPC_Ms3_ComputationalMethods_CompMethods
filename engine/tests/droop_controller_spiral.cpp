extern "C" {
#include "integrator.h"
}
#include <cstdio>
#include <cstdlib>
#include <cmath>

struct P2 { double Vdc, L, C, P, D, vstar, k; };

extern "C" int droop_boost_rhs(double t, const double x[], double dxdt[], void *params) {
    (void)t;
    const P2 *p = static_cast<const P2 *>(params);
    const double i = x[0], v = x[1];
    dxdt[0] = (p->Vdc - p->D * v) / p->L;
    dxdt[1] = (p->D * i - p->P / v - p->k * (v - p->vstar)) / p->C;
    return 0;
}

int main(int argc, char **argv) {
    if (argc < 2) { std::fprintf(stderr, "usage: %s k [T_seconds]\n", argv[0]); return 1; }
    const double k = std::atof(argv[1]);
    const double T = (argc > 2) ? std::atof(argv[2]) : 10.0;
    P2 p{24.0, 470e-6, 470e-6, 150.0, 0.5, 48.0, k};

    const double tr  = (p.P / (p.vstar * p.vstar) - k) / p.C;        // trace of J
    const double det = p.D * p.D / (p.L * p.C);                      // det of J
    std::fprintf(stderr, "k=%g  Re(lambda)=%g /s  omega=%g rad/s\n", k, tr / 2, std::sqrt(det - tr * tr / 4));

    RK4Work w;
    if (rk4_work_alloc(&w, 2) != 0) return 1;
    double x[2] = {6.25, 48.05};                 // equilibrium + 0.05 V nudge
    double t = 0.0, dt = 1e-5;
    const long N = static_cast<long>(T / dt);
    std::printf("t,iL,vC\n");
    for (long n = 0; n < N; n++) {
        if (n % 50 == 0) std::printf("%g,%g,%g\n", t, x[0], x[1]);
        rk4_step(droop_boost_rhs, t, x, dt, &p, &w);
        t += dt;
        if (x[1] < 1.0) break;                   // collapsed
    }
    rk4_work_free(&w);
}