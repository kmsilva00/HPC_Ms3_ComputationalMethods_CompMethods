#include <math.h>
#include <stdio.h>
#include "simulation.h"

static int close_to(double actual, double expected, double tolerance)
{
    return isfinite(actual) && fabs(actual - expected) <= tolerance;
}

int main(void)
{
    int fails = 0;
    BuckBoostBusParams model = {
        .n = 2, .Vdc = {36.0, 28.0}, .L = {400e-6, 400e-6},
        .C = 1320e-6, .P = 130.0
    };
    const double x[3] = {4.43, 4.64, 26.2};
    const double resistance[2] = {0.4, 0.3};
    const double period = 50e-6;
    const double duty1 = 32.0 / 68.0 - 0.4 * x[0] / 36.0;
    const double duty2 = 32.0 / 60.0 - 0.3 * x[1] / 28.0;
    BuckBoostDroopSimulation sim, fine;
    if (buck_boost_droop_init(&sim, model, x, 32.0, resistance, period, 0.5e-6))
        return 1;
    fails += !close_to(sim.duty[0], duty1, 1e-14);
    fails += !close_to(sim.duty[1], duty2, 1e-14);
    fails += sim.model.u[0] != 1 || sim.model.u[1] != 1;
    fails += buck_boost_droop_advance(&sim, duty1 * period) != 0;
    fails += sim.model.u[0] != 0 || sim.model.u[1] != 1;
    fails += !close_to(sim.x[0], x[0] + model.Vdc[0] * duty1 * period / model.L[0], 1e-10);
    fails += buck_boost_droop_advance(&sim, duty2 * period) != 0;
    fails += sim.model.u[0] != 0 || sim.model.u[1] != 0;
    fails += buck_boost_droop_advance(&sim, period) != 0;
    fails += sim.model.u[0] != 1 || sim.model.u[1] != 1;
    fails += !close_to(sim.duty[0], 32.0 / 68.0 - 0.4 * sim.x[0] / 36.0, 1e-14);
    fails += buck_boost_droop_advance(&sim, 0.0) == 0;
    buck_boost_droop_free(&sim);

    const double saturated[3] = {100.0, -100.0, 26.2};
    if (buck_boost_droop_init(&sim, model, saturated, 32.0, resistance, period, 0.5e-6))
        return 1;
    fails += sim.duty[0] != 0.0 || sim.duty[1] != 1.0;
    fails += buck_boost_droop_advance(&sim, period / 2) != 0;
    fails += sim.model.u[0] != 0 || sim.model.u[1] != 1;
    buck_boost_droop_free(&sim);

    if (buck_boost_droop_init(&sim, model, x, 32.0, resistance, period, 1e-6))
        return 1;
    if (buck_boost_droop_init(&fine, model, x, 32.0, resistance, period, 0.25e-6)) {
        buck_boost_droop_free(&sim);
        return 1;
    }
    for (int k = 1; k <= 20; k++) {
        fails += buck_boost_droop_advance(&sim, k * 0.001) != 0;
        fails += buck_boost_droop_advance(&fine, k * 0.001) != 0;
        for (int i = 0; i < 3; i++)
            fails += !close_to(sim.x[i], fine.x[i], 1e-5);
    }
    fails += !close_to(sim.x[2], 26.2, 2.0);
    buck_boost_droop_free(&sim);
    buck_boost_droop_free(&fine);

    BuckBoostBusParams many = {.n = MAX_CONVERTERS, .C = 8 * model.C, .P = 8 * model.P};
    double many_x[MAX_CONVERTERS + 1], many_resistance[MAX_CONVERTERS];
    for (int i = 0; i < many.n; i++) {
        int j = i % 2;
        many.Vdc[i] = model.Vdc[j];
        many.L[i] = model.L[j];
        many_x[i] = x[j];
        many_resistance[i] = resistance[j];
    }
    many_x[many.n] = x[2];
    if (buck_boost_droop_init(&sim, model, x, 32.0, resistance, period, 0.5e-6))
        return 1;
    if (buck_boost_droop_init(&fine, many, many_x, 32.0, many_resistance, period, 0.5e-6)) {
        buck_boost_droop_free(&sim);
        return 1;
    }
    for (int k = 1; k <= 10; k++) {
        fails += buck_boost_droop_advance(&sim, k * 0.0001) != 0;
        fails += buck_boost_droop_advance(&fine, k * 0.0001) != 0;
        fails += !close_to(fine.x[many.n], sim.x[2], 1e-8);
        for (int i = 0; i < many.n; i++) {
            fails += !close_to(fine.x[i], sim.x[i % 2], 1e-8);
            fails += fine.model.u[i] != sim.model.u[i % 2];
        }
    }
    buck_boost_droop_free(&sim);
    buck_boost_droop_free(&fine);

    many.n = MAX_CONVERTERS + 1;
    fails += buck_boost_droop_init(&sim, many, many_x, 32.0, many_resistance,
                                   period, 0.5e-6) == 0;

    double vdc[32], inductance[32], dynamic_x[33], dynamic_resistance[32];
    int switches[32] = {0};
    BuckBoostDroopParams dynamic = {
        .n = 32, .Vdc = vdc, .L = inductance,
        .C = 16 * model.C, .P = 16 * model.P, .u = switches
    };
    for (int i = 0; i < dynamic.n; i++) {
        int j = i % 2;
        vdc[i] = model.Vdc[j];
        inductance[i] = model.L[j];
        dynamic_x[i] = x[j];
        dynamic_resistance[i] = resistance[j];
    }
    dynamic_x[32] = x[2];
    if (buck_boost_droop_init_dynamic(&fine, dynamic, dynamic_x, 32.0,
                                      dynamic_resistance, period, 0.5e-6)) return 1;
    if (buck_boost_droop_init(&sim, model, x, 32.0, resistance, period, 0.5e-6)) {
        buck_boost_droop_free(&fine);
        return 1;
    }
    vdc[0] = 100.0;
    inductance[0] = 1.0;
    dynamic_x[0] = 0.0;
    dynamic_resistance[0] = 0.0;
    fails += switches[0] != 0;
    for (int k = 1; k <= 10; k++) {
        fails += buck_boost_droop_advance(&sim, k * 50e-6) != 0;
        fails += buck_boost_droop_advance(&fine, k * 50e-6) != 0;
        fails += !close_to(fine.x[32], sim.x[2], 1e-8);
        for (int i = 0; i < 32; i++) {
            fails += !close_to(fine.x[i], sim.x[i % 2], 1e-8);
            fails += fine.model.u[i] != sim.model.u[i % 2];
        }
    }
    buck_boost_droop_free(&sim);
    buck_boost_droop_free(&fine);

    printf(fails ? "%d droop check(s) failed\n" : "all droop checks passed\n", fails);
    return fails != 0;
}
