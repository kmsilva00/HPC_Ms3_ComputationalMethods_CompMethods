#include <limits.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "simulation.h"
#include "droop_scenario.h"

int main(int argc, char **argv)
{
    int heterogeneous = 0, load_step = 0, converters = 16;
    double duration = 0.04;
    for (int i = 1; i < argc; i++) {
        if (strcmp(argv[i], "--heterogeneous") == 0) heterogeneous = 1;
        else if (strcmp(argv[i], "--load-step") == 0) load_step = 1;
        else if (strncmp(argv[i], "--converters=", 13) == 0) {
            char *end;
            long n = strtol(argv[i] + 13, &end, 10);
            if (*end || end == argv[i] + 13 || n < 1 || n >= INT_MAX) {
                fprintf(stderr, "Invalid converter count\n");
                return 1;
            }
            converters = (int)n;
        }
        else if (strncmp(argv[i], "--duration=", 11) == 0) {
            char *end;
            duration = strtod(argv[i] + 11, &end);
            if (*end || end == argv[i] + 11 || !isfinite(duration) || duration < 0.0) {
                fprintf(stderr, "Invalid simulation duration\n");
                return 1;
            }
        }
        else {
            fprintf(stderr, "Usage: %s [--heterogeneous] [--load-step] "
                    "[--converters=N] [--duration=seconds]\n", argv[0]);
            return 1;
        }
    }
    size_t n = (size_t)converters;
    BuckBoostDroopParams model = {.n = converters, .C = converters * 660e-6,
                                  .P = converters * 65.0};
    model.Vdc = calloc(n, sizeof(*model.Vdc));
    model.L = calloc(n, sizeof(*model.L));
    double *x = calloc(n + 1, sizeof(*x));
    double *resistance = calloc(n, sizeof(*resistance));
    if (!model.Vdc || !model.L || !x || !resistance) {
        fprintf(stderr, "Could not allocate converter scenario\n");
        free(model.Vdc); free(model.L); free(x); free(resistance);
        return 1;
    }
    for (int i = 0; i < converters; i++)
        droop_converter(i, heterogeneous, &model.Vdc[i], &model.L[i], &x[i], &resistance[i]);
    x[converters] = 26.2;

    BuckBoostDroopSimulation sim;
    int status = buck_boost_droop_init_dynamic(&sim, model, x, 32.0, resistance, 50e-6, 0.5e-6);
    free(model.Vdc); free(model.L); free(x); free(resistance);
    if (status) {
        fprintf(stderr, "Could not initialize converter simulation\n");
        return 1;
    }
    printf("time_s");
    for (int i = 0; i < model.n; i++) printf(",current%d_A", i + 1);
    printf(",bus_voltage_V");
    for (int i = 0; i < model.n; i++) printf(",switch%d", i + 1);
    putchar('\n');

    for (unsigned long long k = 0;; k++) {
        double sample_time = fmin((double)k * 5e-6, duration);
        if (load_step && sample_time >= DROOP_LOAD_STEP_TIME) {
            if (buck_boost_droop_advance(&sim, DROOP_LOAD_STEP_TIME)) {
                fprintf(stderr, "Simulation failed at load change\n");
                buck_boost_droop_free(&sim);
                return 1;
            }
            sim.model.P = DROOP_LOAD_STEP_POWER(converters);
            load_step = 0;
        }
        if (buck_boost_droop_advance(&sim, sample_time)) {
            fprintf(stderr, "Simulation failed at t=%g s\n", sim.t);
            buck_boost_droop_free(&sim);
            return 1;
        }
        printf("%.9g", sim.t);
        for (int i = 0; i < model.n; i++) printf(",%.9g", sim.x[i]);
        printf(",%.9g", sim.x[model.n]);
        for (int i = 0; i < model.n; i++) printf(",%d", sim.model.u[i]);
        putchar('\n');
        if (sample_time == duration) break;
    }
    buck_boost_droop_free(&sim);
    if (fflush(stdout) == EOF) {
        fprintf(stderr, "Could not write simulation output\n");
        return 1;
    }
    return 0;
}
