#include <math.h>
#include <stdio.h>
#include "smc.h"
#include "simulate.h"

static void run(SmcCtl *c, double x[3], double t0, double t_end, double dt)
{
    HybridSystem hs;
    smc_system(&hs, c);
    SimOptions opt = {.dt = dt, .t_end = t_end, .event_tol = 1e-13, .max_events = 0};
    simulate(&hs, x, t0, &opt, NULL, NULL, NULL);
}

static void predicted_roots(const SmcCtl *c, double *slow, double *fast)
{
    const double istar = c->p.P / c->p.Vdc;
    const double D  = c->p.C * c->Vref - c->p.L * istar * c->Gd;
    const double a1 = (c->p.Vdc * c->Gd - c->p.L * istar * c->Ki) / D;
    const double a0 = c->p.Vdc * c->Ki / D;
    const double disc = sqrt(a1 * a1 - 4.0 * a0);
    *slow = 0.5 * (a1 - disc);
    *fast = 0.5 * (a1 + disc);
}

int main(void)
{
    const BoostSwitchedParams base = {.Vdc = 24.0, .L = 470e-6, .C = 470e-6, .P = 150.0, .u = 1};
    int fail = 0;

    printf("test 1: sliding at (6.25 A, 48 V), load steps to 180 W, 60 ms\n");
    for (int k = 0; k < 2; k++) {
        SmcCtl c = {.p = base, .I0 = 6.25, .Vref = 48.0, .Gd = 1.0, .Ki = (k == 0) ? 0.0 : 200.0,
                    .surface = SMC_LINEAR, .mode = SMC_SLIDE};
        double x[3] = {6.25, 48.0, 0.0};
        c.p.P = 180.0;
        run(&c, x, 0.0, 60e-3, 5e-6);
        printf("   Ki = %5.1f: final %s, i = %.6f A, v = %.6f V, z = %.6f\n", c.Ki, smc_mode_name(c.mode), x[0], x[1], x[2]);
        if (k == 0) fail |= fabs(x[1] - 46.75) > 1e-6;
        else        fail |= c.mode != SMC_SLIDE || fabs(x[1] - 48.0) > 1e-6 || fabs(x[0] - 7.5) > 1e-6
                         || fabs(x[2] - (7.5 - 6.25) / 200.0) > 1e-8;
    }
    printf("   (z predicted (7.5 - 6.25)/200 = %.6f)\n\n", (7.5 - 6.25) / 200.0);

    {
        SmcCtl c = {.p = base, .I0 = 6.25, .Vref = 48.0, .Gd = 1.0, .Ki = 200.0, .surface = SMC_LINEAR, .mode = SMC_SLIDE};
        double slow, fast;
        predicted_roots(&c, &slow, &fast);
        double x[3] = {0.0, 48.0 + 1e-3, 0.0};
        x[0] = smc_iref(&c, x);
        run(&c, x, 0.0, 20e-3, 2e-6);
        const double d1 = x[1] - 48.0;
        run(&c, x, 20e-3, 40e-3, 2e-6);
        const double d2 = x[1] - 48.0;
        const double lam = log(d1 / d2) / 20e-3;
        printf("test 2: Rd = 1, Ki = 200, small disturbance on the line\n");
        printf("   predicted roots: %.1f and %.1f per second\n", -slow, -fast);
        printf("   measured slow decay (20 -> 40 ms): %.1f per second\n\n", -lam);
        fail |= fabs(lam - slow) / slow > 1e-3;
    }

    {
        SmcCtl c = {.p = base, .I0 = 6.25, .Vref = 48.0, .Gd = 1.0, .Ki = 9000.0, .surface = SMC_LINEAR, .mode = SMC_SLIDE};
        const double bound = c.p.Vdc * c.Gd / (c.p.L * 6.25);
        double x[3] = {0.0, 48.0 + 1e-4, 0.0};
        x[0] = smc_iref(&c, x);
        double peak_early = 0.0, peak_late = 0.0;
        for (int n = 0; n < 400; n++) {
            run(&c, x, n * 50e-6, (n + 1) * 50e-6, 1e-6);
            const double d = fabs(x[1] - 48.0);
            if (n < 40) peak_early = fmax(peak_early, d);
            if (n >= 360) peak_late = fmax(peak_late, d);
        }
        printf("test 3: Ki = 9000 > bound %.0f: peak error first 2 ms %.2e V, last 2 ms %.2e V -> %s\n",
               bound, peak_early, peak_late, peak_late > peak_early ? "grows (unstable)" : "decays");
        fail |= !(peak_late > peak_early);
    }

    printf(fail ? "\nFAIL\n" : "\nall checks passed\n");
    return fail;
}
