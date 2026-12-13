#include <math.h>
#include <stdio.h>
#include "model.h"
#include "integrator.h"

static const double I_PEAK = 6.0;                    /* switch off when the current reaches 6 A */
static double guard(const double x[2]) { return x[0] - I_PEAK; }

static double guard_after(const double x0[2], double t, double h, BoostSwitchedParams *p, RK4Work *w)
{
    double y[2] = {x0[0], x0[1]};
    rk4_step(boost_switched_rhs, t, y, h, p, w);
    return guard(y);
}

static double locate_bisection(const double x0[2], double t, double lo, double hi, double tolerance,
                               BoostSwitchedParams *p, RK4Work *w, int *tries)
{
    while (hi - lo > tolerance) {
        const double mid = 0.5 * (lo + hi);
        (*tries)++;
        if (guard_after(x0, t, mid, p, w) >= 0.0) hi = mid;
        else lo = mid;
    }
    return hi;
}

static double locate_illinois(const double x0[2], double t, double lo, double hi,
                              double flo, double fhi, double tolerance,
                              BoostSwitchedParams *p, RK4Work *w, int *tries)
{
    while (hi - lo > tolerance) {
        double theta = lo + (hi - lo) * flo / (flo - fhi);
        if (!(theta > lo && theta < hi)) theta = 0.5 * (lo + hi);
        const double value = guard_after(x0, t, theta, p, w);
        (*tries)++;
        if (value == 0.0) return theta;
        if (value > 0.0) { hi = theta; fhi = value; flo *= 0.5; }
        else             { lo = theta; flo = value; fhi *= 0.5; }
    }
    return hi;
}

int main(void)
{
    BoostSwitchedParams p = {.Vdc = 24.0, .L = 470e-6, .C = 470e-6, .P = 150.0, .u = 1};
    RK4Work w;
    if (rk4_work_alloc(&w, 2) != 0) return 1;

    const double dt = 5e-6;                          /* deliberately coarse: 5 us steps */
    double x[2] = {5.0, 48.0}, t = 0.0;

    for (int k = 0; k < 100; k++) {
        double xn[2] = {x[0], x[1]};                 /* try a normal step */
        rk4_step(boost_switched_rhs, t, xn, dt, &p, &w);
        printf("t = %5.1f us: i = %.6f A, guard = %+.6f\n", (t + dt) * 1e6, xn[0], guard(xn));

        if (guard(x) < 0.0 && guard(xn) >= 0.0) {    /* detect: sign changed inside this step */
            int nb = 0, ni = 0;
            const double t_bis = t + locate_bisection(x, t, 0.0, dt, 1e-12, &p, &w, &nb);
            const double t_ill = t + locate_illinois(x, t, 0.0, dt, guard(x), guard(xn), 1e-12, &p, &w, &ni);
            const double exact = (I_PEAK - 5.0) * p.L / p.Vdc;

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
