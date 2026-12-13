#include <math.h>
#include <stdio.h>
#include "model.h"
#include "integrator.h"

typedef enum { MODE_ON, MODE_OFF, MODE_SLIDE } Mode;
typedef struct {
    BoostSwitchedParams p;
    double I0, Vref, Rd, Ki;
    Mode mode;
} Ctl;

static const char *name(Mode m) { return m == MODE_ON ? "u=1  " : m == MODE_OFF ? "u=0  " : "SLIDE"; }

static double iref(const Ctl *c, const double x[3]) { return c->I0 + (c->Vref - x[1]) / c->Rd + c->Ki * x[2]; }
static double surf(const Ctl *c, const double x[3]) { return x[0] - iref(c, x); }

static double part_A(const Ctl *c, const double x[3])
{ return c->p.Vdc / c->p.L - c->p.P / (c->Rd * c->p.C * x[1]) - c->Ki * (c->Vref - x[1]); }
static double part_B(const Ctl *c, const double x[3])
{ return x[0] / (c->Rd * c->p.C) - x[1] / c->p.L; }
static double w_eq(const Ctl *c, const double x[3]) { return -part_A(c, x) / part_B(c, x); }

static int ctl_rhs(double t, const double x[], double dxdt[], void *params)
{
    (void)t;
    Ctl *c = (Ctl *)params;
    const double w = (c->mode == MODE_SLIDE) ? w_eq(c, x) : (c->mode == MODE_OFF ? 1.0 : 0.0);
    dxdt[0] = (c->p.Vdc - w * x[1]) / c->p.L;
    dxdt[1] = (w * x[0] - c->p.P / x[1]) / c->p.C;
    dxdt[2] = c->Vref - x[1];                              /* the integrator always runs */
    return 0;
}

static double guard(const double x[3], const Ctl *c)
{
    if (c->mode == MODE_ON)  return  surf(c, x);
    if (c->mode == MODE_OFF) return -surf(c, x);
    const double w = w_eq(c, x);
    return -fmin(w, 1.0 - w);
}

static double guard_after(const double x0[3], double t, double h, Ctl *c, RK4Work *wk)
{
    double y[3] = {x0[0], x0[1], x0[2]};
    rk4_step(ctl_rhs, t, y, h, c, wk);
    return guard(y, c);
}

static double locate_illinois(const double x0[3], double t, double lo, double hi,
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

static Mode decide_at_surface(const double x[3], const Ctl *c)
{
    const double ds_on  = part_A(c, x);
    const double ds_off = part_A(c, x) + part_B(c, x);
    if (ds_on > 0.0 && ds_off < 0.0) return MODE_SLIDE;
    return (c->mode == MODE_ON) ? MODE_OFF : MODE_ON;
}

static int run(Ctl *c, double x[3], double *t, double t_end, double dt, RK4Work *wk, int max_print)
{
    int events = 0;
    while (*t < t_end) {
        const double h_try = fmin(dt, t_end - *t);
        double xn[3] = {x[0], x[1], x[2]};
        rk4_step(ctl_rhs, *t, xn, h_try, c, wk);
        if (guard(x, c) < 0.0 && guard(xn, c) >= 0.0) {
            const double h = locate_illinois(x, *t, 0.0, h_try, guard(x, c), guard(xn, c), 1e-13, c, wk);
            rk4_step(ctl_rhs, *t, x, h, c, wk);
            *t += h;
            const Mode old = c->mode;
            if (old == MODE_SLIDE) c->mode = (w_eq(c, x) <= 0.5) ? MODE_ON : MODE_OFF;
            else {
                c->mode = decide_at_surface(x, c);
                if (c->mode == MODE_SLIDE) x[0] = iref(c, x);
            }
            if (events < max_print)
                printf("   event %d at t = %10.4f us: %s -> %s   i = %.6f A, v = %.6f V\n",
                       events + 1, *t * 1e6, name(old), name(c->mode), x[0], x[1]);
            events++;
        } else {
            x[0] = xn[0]; x[1] = xn[1]; x[2] = xn[2]; *t += h_try;
        }
    }
    return events;
}

static void predicted_roots(const Ctl *c, double *slow, double *fast)
{
    const double istar = c->p.P / c->p.Vdc;
    const double D  = c->p.C * c->Vref - c->p.L * istar / c->Rd;
    const double a1 = (c->p.Vdc / c->Rd - c->p.L * istar * c->Ki) / D;
    const double a0 = c->p.Vdc * c->Ki / D;
    const double disc = sqrt(a1 * a1 - 4.0 * a0);
    *slow = 0.5 * (a1 - disc);
    *fast = 0.5 * (a1 + disc);
}

int main(void)
{
    RK4Work wk;
    if (rk4_work_alloc(&wk, 3) != 0) return 1;
    const BoostSwitchedParams base = {.Vdc = 24.0, .L = 470e-6, .C = 470e-6, .P = 150.0, .u = 1};
    int fail = 0;

    /* test 1: load step 150 -> 180 W, droop only vs droop + integral */
    printf("test 1: sliding at (6.25 A, 48 V), load steps to 180 W, 60 ms\n");
    for (int k = 0; k < 2; k++) {
        Ctl c = {.p = base, .I0 = 6.25, .Vref = 48.0, .Rd = 1.0, .Ki = (k == 0) ? 0.0 : 200.0, .mode = MODE_SLIDE};
        double x[3] = {6.25, 48.0, 0.0}, t = 0.0;
        c.p.P = 180.0;
        run(&c, x, &t, 60e-3, 5e-6, &wk, 0);
        printf("   Ki = %5.1f: final %s, i = %.6f A, v = %.6f V, z = %.6f\n", c.Ki, name(c.mode), x[0], x[1], x[2]);
        if (k == 0) fail |= fabs(x[1] - 46.75) > 1e-6;
        else        fail |= c.mode != MODE_SLIDE || fabs(x[1] - 48.0) > 1e-6 || fabs(x[0] - 7.5) > 1e-6
                         || fabs(x[2] - (7.5 - 6.25) / 200.0) > 1e-8;
    }
    printf("   (z predicted (7.5 - 6.25)/200 = %.6f)\n\n", (7.5 - 6.25) / 200.0);

    /* test 2: slow decay rate against the predicted root */
    {
        Ctl c = {.p = base, .I0 = 6.25, .Vref = 48.0, .Rd = 1.0, .Ki = 200.0, .mode = MODE_SLIDE};
        double slow, fast;
        predicted_roots(&c, &slow, &fast);
        double x[3] = {0.0, 48.0 + 1e-3, 0.0}, t = 0.0;
        x[0] = iref(&c, x);
        run(&c, x, &t, 20e-3, 2e-6, &wk, 0);              /* wait: the fast mode dies out */
        const double d1 = x[1] - 48.0;
        run(&c, x, &t, 40e-3, 2e-6, &wk, 0);
        const double d2 = x[1] - 48.0;
        const double lam = log(d1 / d2) / 20e-3;
        printf("test 2: Rd = 1, Ki = 200, small disturbance on the line\n");
        printf("   predicted roots: %.1f and %.1f per second\n", -slow, -fast);
        printf("   measured slow decay (20 -> 40 ms): %.1f per second\n\n", -lam);
        fail |= fabs(lam - slow) / slow > 1e-3;
    }

    /* test 3: Ki above the bound E/(Rd*L*i*) -> the error grows */
    {
        Ctl c = {.p = base, .I0 = 6.25, .Vref = 48.0, .Rd = 1.0, .Ki = 9000.0, .mode = MODE_SLIDE};
        const double bound = c.p.Vdc / (c.Rd * c.p.L * 6.25);
        double x[3] = {0.0, 48.0 + 1e-4, 0.0}, t = 0.0;
        x[0] = iref(&c, x);
        double peak_early = 0.0, peak_late = 0.0;
        for (int n = 0; n < 400; n++) {                    /* 20 ms in 50 us slices */
            run(&c, x, &t, (n + 1) * 50e-6, 1e-6, &wk, 0);
            const double d = fabs(x[1] - 48.0);
            if (n < 40) peak_early = fmax(peak_early, d);
            if (n >= 360) peak_late = fmax(peak_late, d);
        }
        printf("test 3: Ki = 9000 > bound %.0f: peak error first 2 ms %.2e V, last 2 ms %.2e V -> %s\n",
               bound, peak_early, peak_late, peak_late > peak_early ? "grows (unstable)" : "decays");
        fail |= !(peak_late > peak_early);
    }

    rk4_work_free(&wk);
    printf(fail ? "\nFAIL\n" : "\nall checks passed\n");
    return fail;
}
