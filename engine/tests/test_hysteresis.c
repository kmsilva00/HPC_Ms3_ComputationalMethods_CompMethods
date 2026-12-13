#include <math.h>
#include <stdio.h>
#include "model.h"
#include "integrator.h"

static const double I_LO = 6.0, I_HI = 6.5;          /* current band */

static double guard(const double x[2], int u) { return (u == 1) ? x[0] - I_HI : I_LO - x[0]; }

static double guard_after(const double x0[2], double t, double h, BoostSwitchedParams *p, RK4Work *w)
{
    double y[2] = {x0[0], x0[1]};
    rk4_step(boost_switched_rhs, t, y, h, p, w);
    return guard(y, p->u);
}

static double locate_illinois(const double x0[2], double t, double lo, double hi,
                              double flo, double fhi, double tolerance,
                              BoostSwitchedParams *p, RK4Work *w)
{
    while (hi - lo > tolerance) {
        double theta = lo + (hi - lo) * flo / (flo - fhi);
        if (!(theta > lo && theta < hi)) theta = 0.5 * (lo + hi);
        const double value = guard_after(x0, t, theta, p, w);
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

    const double dt = 2e-6, t_end = 2e-3;
    double x[2] = {6.0, 48.0}, t = 0.0, t_last = 0.0;
    const double on_exact = (I_HI - I_LO) * p.L / p.Vdc;   /* u = 1: slope Vdc/L is constant */
    double worst_on = 0.0, i_min = 1e9, i_max = -1e9;
    int events = 0;

    printf("event   time (us)   switch   i (A)      v (V)     interval (us)\n");
    while (t < t_end) {
        double xn[2] = {x[0], x[1]};
        rk4_step(boost_switched_rhs, t, xn, dt, &p, &w);

        if (guard(x, p.u) < 0.0 && guard(xn, p.u) >= 0.0) {
            const double h = locate_illinois(x, t, 0.0, dt, guard(x, p.u), guard(xn, p.u), 1e-13, &p, &w);
	    rk4_step(boost_switched_rhs,t,x,h,&p,&w);
	    t += h;
	    p.u =  1-p.u;
            const double interval = t - t_last;
            if (p.u == 0 && events > 0) worst_on = fmax(worst_on, fabs(interval - on_exact));
            t_last = t;
            events++;
            if (events <= 8)
                printf("%4d   %9.4f   -> u=%d   %.6f   %.6f   %8.4f\n", events, t * 1e6, p.u, x[0], x[1], interval * 1e6);
        } else {
            x[0] = xn[0]; x[1] = xn[1]; t += dt;             /* no event: accept the step */
        }
        i_min = fmin(i_min, x[0]); i_max = fmax(i_max, x[0]);
    }
    printf("...\n%d switching events in %.1f ms, i stayed in [%.9f, %.9f] A, final v = %.4f V\n",
           events, t_end * 1e3, i_min, i_max, x[1]);
    printf("on-time: exact %.6f us, worst error %.2e s\n", on_exact * 1e6, worst_on);

    rk4_work_free(&w);
    int fail = worst_on > 1e-9 || i_max > I_HI + 1e-6 || i_min < I_LO - 1e-6;
    printf(fail ? "FAIL\n" : "\nall checks passed\n");
    return fail;
}
