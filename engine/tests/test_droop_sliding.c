#include <math.h>
#include <stdio.h>
#include "smc.h"
#include "simulate.h"

typedef struct {
    const SmcCtl *c;
    SmcMode before;
    int events, max_print;
} Log;

static void observe(double t, const double x[], int is_event, void *user)
{
    Log *g = user;
    if (is_event) {
        if (g->events < g->max_print)
            printf("   event %d at t = %10.4f us: %s -> %s   i = %.6f A, v = %.6f V\n",
                   g->events + 1, t * 1e6, smc_mode_name(g->before), smc_mode_name(g->c->mode), x[0], x[1]);
        g->events++;
    }
    g->before = g->c->mode;
}

static void run(SmcCtl *c, double x[3], double t_end, double dt, int max_print)
{
    HybridSystem hs;
    smc_system(&hs, c);
    SimOptions opt = {.dt = dt, .t_end = t_end, .event_tol = 1e-13, .max_events = 0};
    Log g = {.c = c, .before = c->mode, .events = 0, .max_print = max_print};
    simulate(&hs, x, 0.0, &opt, observe, &g, NULL);
}

int main(void)
{
    const BoostSwitchedParams base = {.Vdc = 24.0, .L = 470e-6, .C = 470e-6, .P = 150.0, .u = 1};
    int fail = 0;

    {
        SmcCtl c = {.p = base, .I0 = 6.25, .Vref = 48.0, .Gd = 1.0, .Ki = 0.0, .surface = SMC_LINEAR, .mode = SMC_ON};
        double x[3] = {5.0, 48.0, 0.0};
        printf("test 1: Rd = 1 ohm, start (5 A, 48 V), 20 ms\n");
        run(&c, x, 20e-3, 5e-6, 5);
        printf("   final: %s, i = %.9f A, v = %.9f V\n\n", smc_mode_name(c.mode), x[0], x[1]);
        fail |= c.mode != SMC_SLIDE || fabs(x[1] - 48.0) > 1e-6 || fabs(x[0] - 6.25) > 1e-6;
    }

    printf("test 2: start on the line at v = 48.0001 V, measure the decay over 1 ms\n");
    printf("   Rd (ohm)   lambda measured   lambda formula (8)   error\n");
    const double Rds[3] = {1.0, 0.5, 0.2};
    for (int k = 0; k < 3; k++) {
        SmcCtl c = {.p = base, .I0 = 6.25, .Vref = 48.0, .Gd = 1.0 / Rds[k], .Ki = 0.0, .surface = SMC_LINEAR, .mode = SMC_SLIDE};
        const double d0 = 1e-4;
        double x[3] = {0.0, 48.0 + d0, 0.0};
        x[0] = smc_iref(&c, x);
        const double T = (k == 2) ? 0.2e-3 : 1e-3;
        run(&c, x, T, 2e-6, 0);
        const double lam_meas = log(d0 / (x[1] - 48.0)) / T;
        const double lam_form = smc_predicted_rate(&c);
        const double rel = fabs(lam_meas - lam_form) / lam_form;
        printf("   %5.2f      %10.1f /s      %10.1f /s       %.2e\n", Rds[k], lam_meas, lam_form, rel);
        fail |= rel > 1e-3;
    }
    printf("\n");

    {
        SmcCtl c = {.p = base, .I0 = 6.25, .Vref = 48.0, .Gd = 1.0, .Ki = 0.0, .surface = SMC_LINEAR, .mode = SMC_SLIDE};
        double x[3] = {6.25, 48.0, 0.0};
        printf("test 3: Rd = 1 ohm, sliding at (6.25 A, 48 V), load steps to 180 W, 20 ms\n");
        c.p.P = 180.0;
        run(&c, x, 20e-3, 5e-6, 5);
        const double v_pred = 48.0 - (180.0 / 24.0 - 6.25) / c.Gd;
        printf("   final: %s, i = %.6f A, v = %.6f V   (predicted 7.5 A, %.2f V)\n\n", smc_mode_name(c.mode), x[0], x[1], v_pred);
        fail |= c.mode != SMC_SLIDE || fabs(x[1] - v_pred) > 1e-6;
    }

    {
        SmcCtl c = {.p = base, .I0 = 6.25, .Vref = 48.0, .Gd = 10.0, .Ki = 0.0, .surface = SMC_LINEAR, .mode = SMC_ON};
        const double x[3] = {6.25, 48.0, 0.0};
        double on, off;
        smc_slopes(&c, x, &on, &off);
        printf("test 4: Rd = 0.1 ohm at (6.25 A, 48 V): ds/dt with switch off = %+.1f  -> %s\n",
               off, smc_decide(&c, x) == SMC_SLIDE ? "slide" : "cross (no sliding)");
        fail |= smc_decide(&c, x) == SMC_SLIDE;
    }

    printf(fail ? "\nFAIL\n" : "\nall checks passed\n");
    return fail;
}
