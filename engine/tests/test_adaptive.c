#include <math.h>
#include <stdio.h>
#include "simulate.h"
#include "smc.h"

static int decay(double t, const double x[], double dxdt[], void *ctx)
{
    (void)t; (void)ctx;
    dxdt[0] = -x[0];
    return 0;
}

static double never(double t, const double x[], const void *ctx)
{
    (void)t; (void)x; (void)ctx;
    return -1.0;
}

static void nothing(double t, double x[], void *ctx)
{
    (void)t; (void)x; (void)ctx;
}

int main(void)
{
    int fail = 0;

    printf("test 1: dx/dt = -x from 1 to t = 10, exact e^-10\n");
    printf("   method               steps  rejected   relative error\n");
    HybridSystem hs = {.n = 1, .flow = decay, .guard = never, .jump = nothing, .ctx = NULL};
    const double exact = exp(-10.0);
    double prev = 0.0;
    const double tols[3] = {1e-6, 1e-8, 1e-10};
    for (int k = 0; k < 3; k++) {
        SimOptions o = {.dt = 1e-3, .t_end = 10.0, .event_tol = 1e-12, .adaptive = 1,
                        .atol = 0.0, .rtol = tols[k], .h_min = 1e-12, .h_max = 10.0};
        double x[1] = {1.0};
        SimStats st;
        simulate(&hs, x, 0.0, &o, NULL, NULL, &st);
        const double rel = fabs(x[0] - exact) / exact;
        printf("   adaptive tol %.0e   %6ld  %8ld       %.2e\n", tols[k], st.steps, st.rejected, rel);
        fail |= rel > 1000.0 * tols[k];
        if (k > 0) fail |= !(rel < prev);
        prev = rel;
    }
    {
        SimOptions o = {.dt = 0.05, .t_end = 10.0, .event_tol = 1e-12};
        double x[1] = {1.0};
        SimStats st;
        simulate(&hs, x, 0.0, &o, NULL, NULL, &st);
        printf("   fixed dt = 0.05        %6ld  %8ld       %.2e\n", st.steps, st.rejected, fabs(x[0] - exact) / exact);
    }
    printf("\n");

    printf("test 2: droop + integral sliding, load step to 180 W, 60 ms\n");
    const BoostSwitchedParams base = {.Vdc = 24.0, .L = 470e-6, .C = 470e-6, .P = 180.0, .u = 1};
    for (int k = 0; k < 2; k++) {
        SmcCtl c = {.p = base, .I0 = 6.25, .Vref = 48.0, .Gd = 1.0, .Ki = 200.0, .surface = SMC_LINEAR, .mode = SMC_SLIDE};
        HybridSystem sm;
        smc_system(&sm, &c);
        SimOptions o = {.dt = 5e-6, .t_end = 60e-3, .event_tol = 1e-13};
        if (k == 1) { o.adaptive = 1; o.atol = 1e-10; o.rtol = 1e-10; o.h_min = 1e-12; o.h_max = 1e-3; }
        double x[3] = {6.25, 48.0, 0.0};
        SimStats st;
        simulate(&sm, x, 0.0, &o, NULL, NULL, &st);
        printf("   %-9s steps %6ld, rejected %3ld:  i = %.9f A, v = %.9f V, z = %.9f\n",
               k ? "adaptive" : "fixed", st.steps, st.rejected, x[0], x[1], x[2]);
        fail |= fabs(x[1] - 48.0) > 1e-6 || fabs(x[0] - 7.5) > 1e-6 || fabs(x[2] - 0.00625) > 1e-8;
    }
    printf("\n");

    printf("test 3: Utkin current surface from (3 A, 20 V): cross, then slide, 5 ms\n");
    for (int k = 0; k < 2; k++) {
        SmcCtl c = {.p = {.Vdc = 24.0, .L = 470e-6, .C = 470e-6, .P = 150.0, .u = 1},
                    .I0 = 6.25, .Vref = 48.0, .Gd = 0.0, .Ki = 0.0, .surface = SMC_LINEAR, .mode = SMC_ON};
        HybridSystem sm;
        smc_system(&sm, &c);
        SimOptions o = {.dt = 5e-6, .t_end = 5e-3, .event_tol = 1e-13};
        if (k == 1) { o.adaptive = 1; o.atol = 1e-10; o.rtol = 1e-10; o.h_min = 1e-12; o.h_max = 1e-4; }
        double x[3] = {3.0, 20.0, 0.0};
        SimStats st;
        simulate(&sm, x, 0.0, &o, NULL, NULL, &st);
        printf("   %-9s steps %6ld, rejected %3ld, events %ld:  final %s v = %.6f V\n",
               k ? "adaptive" : "fixed", st.steps, st.rejected, st.events, smc_mode_name(c.mode), x[1]);
        fail |= st.events != 2 || c.mode != SMC_SLIDE || fabs(x[1] - 31.830269) > 1e-5;
    }

    printf(fail ? "\nFAIL\n" : "\nall checks passed\n");
    return fail;
}
