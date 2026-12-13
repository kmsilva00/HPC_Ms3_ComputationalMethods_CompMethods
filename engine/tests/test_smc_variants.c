#include <math.h>
#include <stdio.h>
#include "smc.h"
#include "simulate.h"

static double measured_rate(SmcCtl *c, double T)
{
    HybridSystem hs;
    smc_system(&hs, c);
    SimOptions opt = {.dt = 2e-6, .t_end = T, .event_tol = 1e-13, .max_events = 0};
    const double d0 = 1e-4;
    double x[3] = {0.0, c->Vref + d0, 0.0};
    x[0] = smc_iref(c, x);
    simulate(&hs, x, 0.0, &opt, NULL, NULL, NULL);
    return log(d0 / (x[1] - c->Vref)) / T;
}

int main(void)
{
    const BoostSwitchedParams base = {.Vdc = 24.0, .L = 470e-6, .C = 470e-6, .P = 150.0, .u = 1};
    const double bound = base.P / (base.Vdc * 48.0);
    int fail = 0;

    printf("bound for the curved surface: Gd > P/(E*Vref) = %.4f A/V\n\n", bound);
    printf("surface   Gd (A/V)   rate measured   rate predicted   verdict\n");
    const SmcSurface surf[2] = {SMC_LINEAR, SMC_CURVED};
    const double gains[2] = {1.0, 0.06};
    for (int s = 0; s < 2; s++)
        for (int g = 0; g < 2; g++) {
            SmcCtl c = {.p = base, .I0 = 6.25, .Vref = 48.0, .Gd = gains[g], .Ki = 0.0,
                        .surface = surf[s], .mode = SMC_SLIDE};
            const double pred = smc_predicted_rate(&c);
            const double meas = measured_rate(&c, 2e-3);
            printf("%-8s  %6.2f     %+10.1f /s    %+10.1f /s     %s\n",
                   s == 0 ? "linear" : "curved", gains[g], meas, pred, meas > 0.0 ? "stable" : "unstable");
            fail |= fabs(meas - pred) > 1e-3 * fabs(pred);
        }

    SmcCtl lin = {.p = base, .I0 = 6.25, .Vref = 48.0, .Gd = 0.06, .surface = SMC_LINEAR, .mode = SMC_SLIDE};
    SmcCtl cur = lin;
    cur.surface = SMC_CURVED;
    fail |= !(smc_predicted_rate(&lin) > 0.0 && smc_predicted_rate(&cur) < 0.0);

    printf(fail ? "\nFAIL\n" : "\nall checks passed\n");
    return fail;
}
