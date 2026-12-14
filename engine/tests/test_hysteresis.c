#include <math.h>
#include <stdio.h>
#include "model.h"
#include "hybrid.h"
#include "simulate.h"

/* hysteresis current control: switch off at I_HI, switch on at I_LO */
typedef struct {
    BoostSwitchedParams p;
    double i_lo, i_hi;
} HystCtx;

static int flow(double t, const double x[], double dxdt[], void *ctx)
{
    return boost_switched_rhs(t, x, dxdt, &((HystCtx *)ctx)->p);
}

/* negative before the event, positive after; depends on the switch position */
static double guard(double t, const double x[], const void *ctx)
{
    (void)t;
    const HystCtx *c = ctx;
    return (c->p.u == 1) ? x[0] - c->i_hi : c->i_lo - x[0];
}

static void jump(double t, double x[], void *ctx)
{
    (void)t; (void)x;
    HystCtx *c = ctx;
    c->p.u = 1 - c->p.u;                              /* flip the switch */
}

/* what the test records while the engine runs */
typedef struct {
    const HystCtx *c;
    double on_exact, worst_on, t_last, i_min, i_max;
    int events;
} Record;

static void observe(double t, const double x[], int is_event, void *user)
{
    Record *r = user;
    if (is_event) {
        const double interval = t - r->t_last;
        if (r->c->p.u == 0 && r->events > 0) r->worst_on = fmax(r->worst_on, fabs(interval - r->on_exact));
        r->t_last = t;
        r->events++;
        if (r->events <= 8)
            printf("%4d   %9.4f   -> u=%d   %.6f   %.6f   %8.4f\n",
                   r->events, t * 1e6, r->c->p.u, x[0], x[1], interval * 1e6);
    }
    r->i_min = fmin(r->i_min, x[0]);
    r->i_max = fmax(r->i_max, x[0]);
}

int main(void)
{
    HystCtx c = {.p = {.Vdc = 24.0, .L = 470e-6, .C = 470e-6, .P = 150.0, .u = 1}, .i_lo = 6.0, .i_hi = 6.5};
    HybridSystem hs = {.n = 2, .flow = flow, .guard = guard, .jump = jump, .ctx = &c};
    SimOptions opt = {.dt = 2e-6, .t_end = 2e-3, .event_tol = 1e-13, .max_events = 0};
    Record r = {.c = &c, .on_exact = (c.i_hi - c.i_lo) * c.p.L / c.p.Vdc,
                .worst_on = 0.0, .t_last = 0.0, .i_min = 1e9, .i_max = -1e9, .events = 0};

    double x[2] = {6.0, 48.0};
    printf("event   time (us)   switch   i (A)      v (V)     interval (us)\n");
    SimStats st;
    if (simulate(&hs, x, 0.0, &opt, observe, &r, &st) < 0) return 1;

    printf("...\n%ld switching events in %.1f ms, i stayed in [%.9f, %.9f] A, final v = %.4f V\n",
           st.events, opt.t_end * 1e3, r.i_min, r.i_max, x[1]);
    printf("on-time: exact %.6f us, worst error %.2e s\n", r.on_exact * 1e6, r.worst_on);
    printf("engine: %ld steps, %ld guard evaluations for %ld events\n", st.steps, st.guard_evals, st.events);

    int fail = r.worst_on > 1e-9 || r.i_max > c.i_hi + 1e-6 || r.i_min < c.i_lo - 1e-6;
    printf(fail ? "FAIL\n" : "\nall checks passed\n");
    return fail;
}
