#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include "bus.h"
#include "config.h"
#include "simulate.h"
#ifdef _OPENMP
#include <omp.h>
#endif

#ifndef ENGINE_GIT_COMMIT
#define ENGINE_GIT_COMMIT "unknown"
#endif

typedef struct {
    BusAvg bus;
    double rhs_time;
    long rhs_calls;
} BigCtx;

static double wall_time(void)
{
    struct timespec ts;
    timespec_get(&ts, TIME_UTC);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

static int flow(double t, const double x[], double dxdt[], void *ctx)
{
    BigCtx *c = ctx;
    const double t0 = wall_time();
    const int r = bus_avg_rhs(t, x, dxdt, &c->bus);
    c->rhs_time += wall_time() - t0;
    c->rhs_calls++;
    return r;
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

int main(int argc, char **argv)
{
    Config cfg;
    config_init(&cfg);
    for (int a = 1; a < argc; a++) {
        const int ok = strchr(argv[a], '=') ? config_set_line(&cfg, argv[a]) : config_read_file(&cfg, argv[a]);
        if (ok != 0) { fprintf(stderr, "cannot use argument '%s'\n", argv[a]); return 2; }
    }
    const int m = (int)config_long(&cfg, "m", 20000);
    const double P_each = config_double(&cfg, "P_each", 65.0);
    const long steps = config_long(&cfg, "steps", 2000);
    const double dt = config_double(&cfg, "dt", 1e-6);
    const double kick = config_double(&cfg, "kick", 0.05);
    const long threads = config_long(&cfg, "threads", 0);
    if (config_report_unused(&cfg)) return 2;
#ifdef _OPENMP
    if (threads > 0) omp_set_num_threads((int)threads);
    const int used = omp_get_max_threads();
#else
    (void)threads;
    const int used = 1;
#endif

    BusConv *conv = malloc((size_t)m * sizeof *conv);
    double *x = malloc(((size_t)m + 1) * sizeof *x);
    if (!conv || !x) { fprintf(stderr, "out of memory\n"); return 1; }
    bus_spread(conv, m, CONV_BUCKBOOST, 36.0, 28.0, 0.4, 0.3, 400e-6, 32.0);
    BigCtx ctx = {.bus = {.m = m, .conv = conv, .C = m * 660e-6, .P = m * P_each, .vmin = 0.0}};
    for (int j = 0; j < m; j++) x[j] = P_each / 32.0;
    x[m] = 32.0;
    if (bus_equilibrium(&ctx.bus, x, 1e-13, 100) < 0) { fprintf(stderr, "no rest point\n"); return 1; }
    x[m] += kick;

    SimOptions opt = {.dt = dt, .t_end = steps * dt, .event_tol = 1e-13};
    HybridSystem hs = {.n = m + 1, .flow = flow, .guard = never, .jump = nothing, .ctx = &ctx};
    SimStats st;
    const double w0 = wall_time();
    simulate(&hs, x, 0.0, &opt, NULL, NULL, &st);
    const double wall = wall_time() - w0;

    double isum = 0.0;
    for (int j = 0; j < m; j++) isum += x[j];
    printf("commit %s\n", ENGINE_GIT_COMMIT);
    printf("%d converters, %ld steps, %d threads\n", m, st.steps, used);
    printf("wall %.3f s, of which inside the right-hand side %.3f s (%.1f%%)\n",
           wall, ctx.rhs_time, 100.0 * ctx.rhs_time / wall);
    printf("%.1f us per step, %.2f ns per converter per step\n", 1e6 * wall / st.steps, 1e9 * wall / st.steps / m);
    printf("final v = %.15f V, sum of coil currents = %.12f A\n", x[m], isum);
    free(x);
    free(conv);
    return 0;
}
