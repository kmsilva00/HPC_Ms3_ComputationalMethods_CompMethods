#include <math.h>
#include <stdio.h>
#include "model.h"
#include "integrator.h"

static void one_period(double x[], BoostSwitchedParams *p, int N, int N1, double dt, RK4Work *w)
{
    double t = 0.0;
    for (int k = 0; k < N; k++) {
	p->u = (k < N1) ? 1 : 0;
        rk4_step(boost_switched_rhs, t, x, dt, p, w);
        t += dt;
    }
}

int main(void)
{
    BoostSwitchedParams p = {.Vdc = 24.0, .L = 470e-6, .C = 470e-6, .P = 150.0, .u = 1};
    const double fs = 20e3, D = 0.5;
    const int N = 100, N1 = (int)lround((1.0 - D) * N);
    const double dt = 1.0 / (fs * N);
    RK4Work w;
    if (rk4_work_alloc(&w, 2) != 0) return 1;

    double x[2] = {6.25, 48.0};
    double t = 0.0;
    for (int k = 0; k < N1; k++) { p.u = 1; rk4_step(boost_switched_rhs, t, x, dt, &p, &w); t += dt; }
    printf("after the u=1 half: i = %.9f A, v = %.9f V\n", x[0], x[1]);
    double want_i = 6.25 + p.Vdc * (N1 * dt) / p.L;
    printf("current rise: got %.9f A, exact Vdc*T_on/L = %.9f A\n", x[0] - 6.25, want_i - 6.25);

    double y[2] = {6.25, 48.0};
    for (int k = 0; k < 400; k++) one_period(y, &p, N, N1, dt, &w);
    printf("after 400 periods (20 ms): i = %.6f A, v = %.6f V\n", y[0], y[1]);

    rk4_work_free(&w);
    int fail = fabs(x[0] - want_i) > 1e-9;
    printf(fail ? "\nFAIL\n" : "\nall checks passed\n");
    return fail;
}
