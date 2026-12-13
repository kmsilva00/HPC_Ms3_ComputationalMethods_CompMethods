#include <math.h>
#include <stdio.h>
#include "model.h"
#include "integrator.h"

typedef enum { MODE_ON, MODE_OFF, MODE_SLIDE } Mode;     /* u = 1, u = 0, sliding on s = 0 */
typedef struct {
    BoostSwitchedParams p;
    double Iref;
    Mode mode;
} Ctl;

static const char *name(Mode m) { return m == MODE_ON ? "u=1  " : m == MODE_OFF ? "u=0  " : "SLIDE"; }

static int ctl_rhs(double t, const double x[], double dxdt[], void *params)
{
    Ctl *c = (Ctl *)params;
    if (c->mode == MODE_SLIDE) {                         /* equivalent control: 1 - u_eq = E / v */
        const double s_eq = c->p.Vdc / x[1];
        dxdt[0] = (c->p.Vdc - s_eq * x[1]) / c->p.L;     /* = 0: the current stays on the surface */
        dxdt[1] = (s_eq * x[0] - c->p.P / x[1]) / c->p.C;
        return 0;
    }
    c->p.u = (c->mode == MODE_ON) ? 1 : 0;
    return boost_switched_rhs(t, x, dxdt, &c->p);
}

static double guard(const double x[2], const Ctl *c)
{
    if (c->mode == MODE_ON)  return x[0] - c->Iref;      /* current rises up to Iref          */
    if (c->mode == MODE_OFF) return c->Iref - x[0];      /* current falls down to Iref        */
    return c->p.Vdc - x[1];                              /* sliding is lost when v drops to E */
}

static double guard_after(const double x0[2], double t, double h, Ctl *c, RK4Work *w)
{
    double y[2] = {x0[0], x0[1]};
    rk4_step(ctl_rhs, t, y, h, c, w);
    return guard(y, c);
}

static double locate_illinois(const double x0[2], double t, double lo, double hi,
                              double flo, double fhi, double tolerance, Ctl *c, RK4Work *w)
{
    while (hi - lo > tolerance) {
        double theta = lo + (hi - lo) * flo / (flo - fhi);
        if (!(theta > lo && theta < hi)) theta = 0.5 * (lo + hi);
        const double value = guard_after(x0, t, theta, c, w);
        if (value == 0.0) return theta;
        if (value > 0.0) { hi = theta; fhi = value; flo *= 0.5; }
        else             { lo = theta; flo = value; fhi *= 0.5; }
    }
    return hi;
}

static Mode decide_at_surface(const double x[2], const Ctl *c)
{
    const double ds_on  = c->p.Vdc / c->p.L;                 /* u = 1: di/dt = E/L     */
    const double ds_off = (c->p.Vdc - x[1]) / c->p.L;        /* u = 0: di/dt = (E-v)/L */
    if(ds_on > 0.0 && ds_off < 0.0) return MODE_SLIDE;
    return (c->mode == MODE_ON) ? MODE_OFF : MODE_ON;        /* same sign: flip and cross */
}

static int run(Ctl *c, double x[2], double t_end, double dt, RK4Work *w,
               double t_ev[], double v_ev[], int max_print)
{
    double t = 0.0;
    int events = 0;
    while (t < t_end) {
        const double h_try = fmin(dt, t_end - t);
        double xn[2] = {x[0], x[1]};
        rk4_step(ctl_rhs, t, xn, h_try, c, w);
        if (guard(x, c) < 0.0 && guard(xn, c) >= 0.0) {
            const double h = locate_illinois(x, t, 0.0, h_try, guard(x, c), guard(xn, c), 1e-13, c, w);
            rk4_step(ctl_rhs, t, x, h, c, w);
            t += h;
            const Mode old = c->mode;
            if (old == MODE_SLIDE) c->mode = MODE_OFF;           /* left the surface */
            else {
                c->mode = decide_at_surface(x, c);
                if (c->mode == MODE_SLIDE) x[0] = c->Iref;       /* snap exactly onto s = 0 */
            }
            if (events < 8) { t_ev[events] = t; v_ev[events] = x[1]; }
            if (events < max_print)
                printf("   event %d at t = %12.6f us: %s -> %s   i = %.6f A, v = %.6f V\n",
                       events + 1, t * 1e6, name(old), name(c->mode), x[0], x[1]);
            events++;
        } else {
            x[0] = xn[0]; x[1] = xn[1]; t += h_try;
        }
    }
    return events;
}

int main(void)
{
    RK4Work w;
    if (rk4_work_alloc(&w, 2) != 0) return 1;
    const BoostSwitchedParams base = {.Vdc = 24.0, .L = 470e-6, .C = 470e-6, .P = 150.0, .u = 1};
    double t_ev[8], v_ev[8];
    int fail = 0;

    /* case A: Iref = P/E exactly -> sliding voltage is neutral */
    {
        Ctl c = {.p = base, .Iref = 6.25, .mode = MODE_ON};
        double x[2] = {5.0, 48.0};
        printf("case A: Iref = P/E = 6.25 A, start (5 A, 48 V), 10 ms\n");
        run(&c, x, 10e-3, 5e-6, &w, t_ev, v_ev, 8);
        const double t_hit = (6.25 - 5.0) * c.p.L / c.p.Vdc;
        const double v_hit = sqrt(48.0 * 48.0 - 2.0 * c.p.P * t_hit / c.p.C);
        printf("   exact hit: t = %.6f us, v = %.6f V;  v after 10 ms = %.6f V\n\n", t_hit * 1e6, v_hit, x[1]);
        fail |= fabs(t_ev[0] - t_hit) > 1e-11 || fabs(v_ev[0] - v_hit) > 1e-9 || fabs(x[1] - v_hit) > 1e-9;
    }

    /* case B: Iref slightly below P/E -> voltage sinks while sliding, sliding lost at v = E */
    {
        Ctl c = {.p = base, .Iref = 6.2, .mode = MODE_ON};
        double x[2] = {5.0, 48.0};
        printf("case B: Iref = 6.2 A (< P/E), start (5 A, 48 V), 0.4 s\n");
        run(&c, x, 0.4, 5e-6, &w, t_ev, v_ev, 2);
        const double t_hit = (6.2 - 5.0) * c.p.L / c.p.Vdc;
        const double v2_hit = 48.0 * 48.0 - 2.0 * c.p.P * t_hit / c.p.C;
        const double t_exit = t_hit + (v2_hit - 24.0 * 24.0) * c.p.C / (2.0 * (c.p.P - c.p.Vdc * 6.2));
        printf("   exact: slide starts %.6f us, sliding lost at v = 24 V at t = %.6f ms\n\n", t_hit * 1e6, t_exit * 1e3);
        fail |= fabs(t_ev[1] - t_exit) > 1e-9;
    }

    /* case C: start below E -> the surface is reached where it cannot hold: cross, then slide */
    {
        Ctl c = {.p = base, .Iref = 6.25, .mode = MODE_ON};
        double x[2] = {3.0, 20.0};
        printf("case C: Iref = 6.25 A, start (3 A, 20 V) below E = 24 V, 5 ms\n");
        const int n = run(&c, x, 5e-3, 5e-6, &w, t_ev, v_ev, 8);
        printf("   %d events, final mode %s, final (%.6f A, %.6f V)\n", n, name(c.mode), x[0], x[1]);
        fail |= !(n >= 2 && v_ev[0] < 24.0 && c.mode == MODE_SLIDE);
    }

    rk4_work_free(&w);
    printf(fail ? "\nFAIL\n" : "\nall checks passed\n");
    return fail;
}
