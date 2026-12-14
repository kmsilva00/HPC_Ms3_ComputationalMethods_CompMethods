#include <math.h>
#include <stdio.h>
#include "smc.h"
#include "simulate.h"

typedef struct {
    const SmcCtl *c;
    SmcMode before;
    int events, max_print;
    double t_ev[8], v_ev[8];
} Log;

static void observe(double t, const double x[], int is_event, void *user)
{
    Log *g = user;
    if (is_event) {
        if (g->events < 8) { g->t_ev[g->events] = t; g->v_ev[g->events] = x[1]; }
        if (g->events < g->max_print)
            printf("   event %d at t = %12.6f us: %s -> %s   i = %.6f A, v = %.6f V\n",
                   g->events + 1, t * 1e6, smc_mode_name(g->before), smc_mode_name(g->c->mode), x[0], x[1]);
        g->events++;
    }
    g->before = g->c->mode;
}

static int run(SmcCtl *c, double x[3], double t_end, Log *g)
{
    HybridSystem hs;
    smc_system(&hs, c);
    SimOptions opt = {.dt = 5e-6, .t_end = t_end, .event_tol = 1e-13, .max_events = 0};
    g->c = c;
    g->before = c->mode;
    g->events = 0;
    return simulate(&hs, x, 0.0, &opt, observe, g, NULL);
}

int main(void)
{
    const BoostSwitchedParams base = {.Vdc = 24.0, .L = 470e-6, .C = 470e-6, .P = 150.0, .u = 1};
    int fail = 0;

    {
        SmcCtl c = {.p = base, .I0 = 6.25, .Vref = 48.0, .Gd = 0.0, .Ki = 0.0, .surface = SMC_LINEAR, .mode = SMC_ON};
        double x[3] = {5.0, 48.0, 0.0};
        Log g = {.max_print = 8};
        printf("case A: Iref = P/E = 6.25 A, start (5 A, 48 V), 10 ms\n");
        run(&c, x, 10e-3, &g);
        const double t_hit = (6.25 - 5.0) * c.p.L / c.p.Vdc;
        const double v_hit = sqrt(48.0 * 48.0 - 2.0 * c.p.P * t_hit / c.p.C);
        printf("   exact hit: t = %.6f us, v = %.6f V;  v after 10 ms = %.6f V\n\n", t_hit * 1e6, v_hit, x[1]);
        fail |= fabs(g.t_ev[0] - t_hit) > 1e-11 || fabs(g.v_ev[0] - v_hit) > 1e-9 || fabs(x[1] - v_hit) > 1e-9;
    }

    {
        SmcCtl c = {.p = base, .I0 = 6.2, .Vref = 48.0, .Gd = 0.0, .Ki = 0.0, .surface = SMC_LINEAR, .mode = SMC_ON};
        double x[3] = {5.0, 48.0, 0.0};
        Log g = {.max_print = 2};
        printf("case B: Iref = 6.2 A (< P/E), start (5 A, 48 V), 0.4 s\n");
        run(&c, x, 0.4, &g);
        const double t_hit = (6.2 - 5.0) * c.p.L / c.p.Vdc;
        const double v2_hit = 48.0 * 48.0 - 2.0 * c.p.P * t_hit / c.p.C;
        const double t_exit = t_hit + (v2_hit - 24.0 * 24.0) * c.p.C / (2.0 * (c.p.P - c.p.Vdc * 6.2));
        printf("   exact: slide starts %.6f us, sliding lost at v = 24 V at t = %.6f ms\n\n", t_hit * 1e6, t_exit * 1e3);
        fail |= fabs(g.t_ev[1] - t_exit) > 1e-9;
    }

    {
        SmcCtl c = {.p = base, .I0 = 6.25, .Vref = 48.0, .Gd = 0.0, .Ki = 0.0, .surface = SMC_LINEAR, .mode = SMC_ON};
        double x[3] = {3.0, 20.0, 0.0};
        Log g = {.max_print = 8};
        printf("case C: Iref = 6.25 A, start (3 A, 20 V) below E = 24 V, 5 ms\n");
        run(&c, x, 5e-3, &g);
        printf("   %d events, final mode %s, final (%.6f A, %.6f V)\n", g.events, smc_mode_name(c.mode), x[0], x[1]);
        fail |= !(g.events >= 2 && g.v_ev[0] < 24.0 && c.mode == SMC_SLIDE);
    }

    printf(fail ? "\nFAIL\n" : "\nall checks passed\n");
    return fail;
}
