#include <math.h>
#include <stdio.h>
#include "model.h"
#include "integrator.h"
#include "hybrid.h"
#include "events.h"

/* the event: switch off when the current reaches I_PEAK */
typedef struct {
    BoostSwitchedParams p;
    double i_peak;
} PeakCtx;

static int flow(double t, const double x[], double dxdt[], void *ctx)
{
    return boost_switched_rhs(t, x, dxdt, &((PeakCtx *)ctx)->p);
}

static double guard(double t, const double x[], const void *ctx)
{
    (void)t;
    return x[0] - ((const PeakCtx *)ctx)->i_peak;
}

int main(void)
{
    PeakCtx c = {.p = {.Vdc = 24.0, .L = 470e-6, .C = 470e-6, .P = 150.0, .u = 1}, .i_peak = 6.0};
    HybridSystem hs = {.n = 2, .flow = flow, .guard = guard, .jump = NULL, .ctx = &c};
    RK4Work w;
    if (rk4_work_alloc(&w, 2) != 0) return 1;

    const double dt = 5e-6;                          /* deliberately coarse: 5 us steps */
    double x[2] = {5.0, 48.0}, y[2], t = 0.0;

    for (int k = 0; k < 100; k++) {
        double xn[2] = {x[0], x[1]};                 /* try a normal step */
        rk4_step(flow, t, xn, dt, &c, &w);
        printf("t = %5.1f us: i = %.6f A, guard = %+.6f\n", (t + dt) * 1e6, xn[0], guard(t + dt, xn, &c));

        if (guard(t, x, &c) < 0.0 && guard(t + dt, xn, &c) >= 0.0) {   /* detect */
            int nb = 0, ni = 0;
            const double t_bis = t + locate_bisection(&hs, x, t, 0.0, dt, 1e-12, y, &w, &nb);
            const double t_ill = t + locate_illinois(&hs, x, t, 0.0, dt, guard(t, x, &c),
                                                     guard(t + dt, xn, &c), 1e-12, y, &w, &ni);
            const double exact = (c.i_peak - 5.0) * c.p.L / c.p.Vdc;

            printf("\nbisection: %2d tries, t = %.9f us\n", nb, t_bis * 1e6);
            printf("illinois : %2d tries, t = %.9f us\n", ni, t_ill * 1e6);
            printf("exact (i rises at Vdc/L): t = %.9f us\n", exact * 1e6);

            rk4_work_free(&w);
            int fail = fabs(t_bis - exact) > 1e-9 || fabs(t_ill - exact) > 1e-9;
            printf(fail ? "FAIL\n" : "\nall checks passed\n");
            return fail;
        }
        x[0] = xn[0]; x[1] = xn[1]; t += dt;         /* no crossing: accept the step */
    }
    rk4_work_free(&w);
    return 1;
}
