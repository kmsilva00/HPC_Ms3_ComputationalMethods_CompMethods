#include <math.h>
#include <stdio.h>
#include "model.h"
#include "integrator.h"

typedef enum { MODE_ON, MODE_OFF, MODE_SLIDE } Mode;      /* u = 1, u = 0, sliding */
typedef struct {
    BoostSwitchedParams p;
    double I0, Vref, Rd;
    Mode mode;
} Ctl;

static const char *name(Mode m) { return m == MODE_ON ? "u=1  " : m == MODE_OFF ? "u=0  " : "SLIDE"; }

static double iref(const Ctl *c, double v) { return c->I0 + (c->Vref - v) / c->Rd; }
static double surf(const Ctl *c, const double x[2]) { return x[0] - iref(c, x[1]); }

static double part_A(const Ctl *c, const double x[2])
{ return c->p.Vdc / c->p.L - c->p.P / (c->Rd * c->p.C * x[1]); }
static double part_B(const Ctl *c, const double x[2])
{ return x[0] / (c->Rd * c->p.C) - x[1] / c->p.L; }

static double w_eq(const Ctl *c, const double x[2]) { return -part_A(c, x) / part_B(c, x); }

static int ctl_rhs(double t, const double x[], double dxdt[], void *params)
{
    (void)t;
    Ctl *c = (Ctl *)params;
    const double w = (c->mode == MODE_SLIDE) ? w_eq(c, x) : (c->mode == MODE_OFF ? 1.0 : 0.0);
    dxdt[0] = (c->p.Vdc - w * x[1]) / c->p.L;
    dxdt[1] = (w * x[0] - c->p.P / x[1]) / c->p.C;
    return 0;
}

static double guard(const double x[2], const Ctl *c)
{
    if (c->mode == MODE_ON)  return  surf(c, x);          /* s rises to 0 from below */
    if (c->mode == MODE_OFF) return -surf(c, x);          /* s falls to 0 from above */
    const double w = w_eq(c, x);                          /* sliding lost when w_eq leaves (0, 1) */
    return -fmin(w, 1.0 - w);
}

static double guard_after(const double x0[2], double t, double h, Ctl *c, RK4Work *wk)
{
    double y[2] = {x0[0], x0[1]};
    rk4_step(ctl_rhs, t, y, h, c, wk);
    return guard(y, c);
}

static double locate_illinois(const double x0[2], double t, double lo, double hi,
                              double flo, double fhi, double tolerance, Ctl *c, RK4Work *wk)
{
    while (hi - lo > tolerance) {
        double theta = lo + (hi - lo) * flo / (flo - fhi);
        if (!(theta > lo && theta < hi)) theta = 0.5 * (lo + hi);
        const double value = guard_after(x0, t, theta, c, wk);
        if (value == 0.0) return theta;
        if (value > 0.0) { hi = theta; fhi = value; flo *= 0.5; }
        else             { lo = theta; flo = value; fhi *= 0.5; }
    }
    return hi;
}

static Mode decide_at_surface(const double x[2], const Ctl *c)
{
    const double ds_on  = part_A(c, x);                   /* w = 0 */
    const double ds_off = part_A(c, x) + part_B(c, x);    /* w = 1 */
    if (ds_on > 0.0 && ds_off < 0.0) return MODE_SLIDE;
    return (c->mode == MODE_ON) ? MODE_OFF : MODE_ON;
}

static int run(Ctl *c, double x[2], double *t, double t_end, double dt, RK4Work *wk, int max_print)
{
    int events = 0;
    while (*t < t_end) {
        const double h_try = fmin(dt, t_end - *t);
        double xn[2] = {x[0], x[1]};
        rk4_step(ctl_rhs, *t, xn, h_try, c, wk);
        if (guard(x, c) < 0.0 && guard(xn, c) >= 0.0) {
            const double h = locate_illinois(x, *t, 0.0, h_try, guard(x, c), guard(xn, c), 1e-13, c, wk);
            rk4_step(ctl_rhs, *t, x, h, c, wk);
            *t += h;
            const Mode old = c->mode;
            if (old == MODE_SLIDE) c->mode = (w_eq(c, x) <= 0.5) ? MODE_ON : MODE_OFF;  /* left the line */
            else {
                c->mode = decide_at_surface(x, c);
                if (c->mode == MODE_SLIDE) x[0] = iref(c, x[1]);                         /* snap onto s = 0 */
            }
            if (events < max_print)
                printf("   event %d at t = %10.4f us: %s -> %s   i = %.6f A, v = %.6f V\n",
                       events + 1, *t * 1e6, name(old), name(c->mode), x[0], x[1]);
            events++;
        } else {
            x[0] = xn[0]; x[1] = xn[1]; *t += h_try;
        }
    }
    return events;
}

int main(void)
{
    RK4Work wk;
    if (rk4_work_alloc(&wk, 2) != 0) return 1;
    const BoostSwitchedParams base = {.Vdc = 24.0, .L = 470e-6, .C = 470e-6, .P = 150.0, .u = 1};
    int fail = 0;

    {
        Ctl c = {.p = base, .I0 = 6.25, .Vref = 48.0, .Rd = 1.0, .mode = MODE_ON};
        double x[2] = {5.0, 48.0}, t = 0.0;
        printf("test 1: Rd = 1 ohm, start (5 A, 48 V), 20 ms\n");
        run(&c, x, &t, 20e-3, 5e-6, &wk, 5);
        printf("   final: %s, i = %.9f A, v = %.9f V\n\n", name(c.mode), x[0], x[1]);
        fail |= c.mode != MODE_SLIDE || fabs(x[1] - 48.0) > 1e-6 || fabs(x[0] - 6.25) > 1e-6;
    }

    printf("test 2: start on the line at v = 48.0001 V, measure the decay over 1 ms\n");
    printf("   Rd (ohm)   lambda measured   lambda formula (8)   error\n");
    const double Rds[3] = {1.0, 0.5, 0.2};
    for (int k = 0; k < 3; k++) {
        Ctl c = {.p = base, .I0 = 6.25, .Vref = 48.0, .Rd = Rds[k], .mode = MODE_SLIDE};
        const double d0 = 1e-4;
        double x[2] = {iref(&c, 48.0 + d0), 48.0 + d0}, t = 0.0;
        const double T = (k == 2) ? 0.2e-3 : 1e-3;       /* fast case: shorter window */
        run(&c, x, &t, T, 2e-6, &wk, 0);
        const double lam_meas = log(d0 / (x[1] - 48.0)) / T;
        const double lam_form = (c.p.Vdc / c.Rd) / (c.p.C * 48.0 - c.p.L * 6.25 / c.Rd);
        const double rel = fabs(lam_meas - lam_form) / lam_form;
        printf("   %5.2f      %10.1f /s      %10.1f /s       %.2e\n", c.Rd, lam_meas, lam_form, rel);
        fail |= rel > 1e-3;
    }
    printf("\n");

    {
        Ctl c = {.p = base, .I0 = 6.25, .Vref = 48.0, .Rd = 1.0, .mode = MODE_SLIDE};
        double x[2] = {6.25, 48.0}, t = 0.0;
        printf("test 3: Rd = 1 ohm, sliding at (6.25 A, 48 V), load steps to 180 W, 20 ms\n");
        c.p.P = 180.0;
        run(&c, x, &t, 20e-3, 5e-6, &wk, 5);
        const double v_pred = 48.0 - c.Rd * (180.0 / 24.0 - 6.25);
        printf("   final: %s, i = %.6f A, v = %.6f V   (predicted 7.5 A, %.2f V)\n\n", name(c.mode), x[0], x[1], v_pred);
        fail |= c.mode != MODE_SLIDE || fabs(x[1] - v_pred) > 1e-6;
    }

    {
        Ctl c = {.p = base, .I0 = 6.25, .Vref = 48.0, .Rd = 0.1, .mode = MODE_ON};
        const double x[2] = {6.25, 48.0};
        const double ds_off = part_A(&c, x) + part_B(&c, x);
        printf("test 4: Rd = 0.1 ohm at (6.25 A, 48 V): ds/dt with switch off = %+.1f  -> %s\n",
               ds_off, decide_at_surface(x, &c) == MODE_SLIDE ? "slide" : "cross (no sliding)");
        fail |= decide_at_surface(x, &c) == MODE_SLIDE;
    }

    rk4_work_free(&wk);
    printf(fail ? "\nFAIL\n" : "\nall checks passed\n");
    return fail;
}
