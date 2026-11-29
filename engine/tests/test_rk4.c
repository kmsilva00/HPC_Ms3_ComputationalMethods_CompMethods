#include <math.h>
#include <stdio.h>
#include "integrator.h"

static int decay(double t, const double x[], double dxdt[], void *params)
{
    (void)t; (void)params;
    dxdt[0] = -x[0];
    return 0;
}

static double error_with_steps(int N, RK4Work *w)
{
    double x[1] = {1.0}, t = 0.0, dt = 1.0 / N;
    for (int k = 0; k < N; k++) {
        rk4_step(decay, t, x, dt, NULL, w);
        t += dt;
    }
    return fabs(x[0] - exp(-1.0));
}

int main(void)
{
    RK4Work w;
    if (rk4_work_alloc(&w, 1) != 0) return 1;
    int fails = 0;
    double prev = 0.0;
    printf("%6s %14s %10s\n", "steps", "error at t=1", "ratio");
    for (int N = 10; N <= 80; N *= 2) {
        double e = error_with_steps(N, &w);
        if (N == 10) {
            printf("%6d %14.3e %10s\n", N, e, "-");
            if (fabs(e - 3.332e-7) > 0.01e-7) fails++;
        } else {
            double ratio = prev / e;
            printf("%6d %14.3e %10.2f\n", N, e, ratio);
            if (ratio < 15.0 || ratio > 17.0) fails++;
        }
        prev = e;
    }
    rk4_work_free(&w);
    printf(fails ? "\n%d check(s) failed\n" : "\nall checks passed: halving dt divides the error by ~16 (4th order)\n", fails);
    return fails ? 1 : 0;
}
