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
    double v_stop;
} BusCtx;

static int flow(double t, const double x[], double dxdt[], void *ctx)
{
    return bus_avg_rhs(t, x, dxdt, &((BusCtx *)ctx)->bus);
}

static double collapse(double t, const double x[], const void *ctx)
{
    (void)t;
    const BusCtx *c = ctx;
    return c->v_stop - x[c->bus.m];
}

static void nothing(double t, double x[], void *ctx)
{
    (void)t; (void)x; (void)ctx;
}

typedef struct {
    double P0, v0, P_crit;
    int runs;
    long steps;
    int ok;
} Row;

static int survives(const BusAvg *base, const double x0[], double P, const SimOptions *opt, double *x, long *steps)
{
    BusCtx ctx = {.bus = *base, .v_stop = 1.0};
    ctx.bus.P = P;
    for (int k = 0; k <= base->m; k++) x[k] = x0[k];
    HybridSystem hs = {.n = base->m + 1, .flow = flow, .guard = collapse, .jump = nothing, .ctx = &ctx};
    SimStats st;
    const int status = simulate(&hs, x, 0.0, opt, NULL, NULL, &st);
    *steps += st.steps;
    return status == 0;
}

static Row one_start(const BusAvg *base, double P0, double P_hi, double tol, double v_guess, const SimOptions *opt)
{
    Row r = {.P0 = P0};
    const int m = base->m;
    double *buf = malloc(2 * ((size_t)m + 1) * sizeof(double));
    if (!buf) return r;
    double *x0 = buf, *x = buf + m + 1;
    BusAvg b = *base;
    b.P = P0;
    for (int j = 0; j < m; j++) x0[j] = P0 / (m * v_guess);
    x0[m] = v_guess;
    if (bus_equilibrium(&b, x0, 1e-13, 100) < 0) { free(buf); return r; }
    r.v0 = x0[m];
    double lo = P0, hi = P_hi;
    r.runs = 1;
    if (survives(base, x0, hi, opt, x, &r.steps)) {
        lo = hi;
    } else {
        while (hi - lo > tol) {
            const double mid = 0.5 * (lo + hi);
            r.runs++;
            if (survives(base, x0, mid, opt, x, &r.steps)) lo = mid; else hi = mid;
        }
    }
    r.P_crit = lo;
    r.ok = 1;
    free(buf);
    return r;
}

static double wall_time(void)
{
#ifdef _OPENMP
    return omp_get_wtime();
#else
    return (double)clock() / CLOCKS_PER_SEC;
#endif
}

int main(int argc, char **argv)
{
    Config cfg;
    config_init(&cfg);
    for (int a = 1; a < argc; a++) {
        const int ok = strchr(argv[a], '=') ? config_set_line(&cfg, argv[a]) : config_read_file(&cfg, argv[a]);
        if (ok != 0) { fprintf(stderr, "cannot use argument '%s'\n", argv[a]); return 2; }
    }

    const int m = (int)config_long(&cfg, "m", 2);
    const char *type = config_string(&cfg, "type", "buckboost");
    const double E_first  = config_double(&cfg, "E_first", 36.0);
    const double E_last   = config_double(&cfg, "E_last", 28.0);
    const double Rd_first = config_double(&cfg, "Rd_first", 0.4);
    const double Rd_last  = config_double(&cfg, "Rd_last", 0.3);
    const double L   = config_double(&cfg, "L", 400e-6);
    const double Cj  = config_double(&cfg, "Cj", 660e-6);
    const double Vnl = config_double(&cfg, "Vnl", 32.0);
    const double vmin = config_double(&cfg, "vmin", 0.0);
    const double P0_lo = config_double(&cfg, "P0_lo", 10.0);
    const double P0_hi = config_double(&cfg, "P0_hi", 340.0);
    const long   n0    = config_long(&cfg, "n0", 100);
    const double P_hi  = config_double(&cfg, "P_hi", 343.2);
    const double tol   = config_double(&cfg, "tol", 0.01);
    const long threads = config_long(&cfg, "threads", 0);

    SimOptions opt = {0};
    opt.dt         = config_double(&cfg, "dt", 1e-6);
    opt.t_end      = config_double(&cfg, "t_end", 0.3);
    opt.event_tol  = 1e-13;
    opt.max_events = 1;
    opt.adaptive   = (int)config_long(&cfg, "adaptive", 1);
    opt.atol       = config_double(&cfg, "atol", 1e-9);
    opt.rtol       = config_double(&cfg, "rtol", 1e-9);
    opt.h_min      = config_double(&cfg, "h_min", 1e-12);
    opt.h_max      = config_double(&cfg, "h_max", 1e-4);
    const char *path = config_string(&cfg, "out", "stepmap.csv");

    if (config_report_unused(&cfg)) return 2;
    if (m < 1 || n0 < 1) { fprintf(stderr, "need m >= 1 and n0 >= 1\n"); return 2; }
    if (strcmp(type, "boost") != 0 && strcmp(type, "buckboost") != 0) {
        fprintf(stderr, "type must be boost or buckboost\n");
        return 2;
    }
#ifdef _OPENMP
    if (threads > 0) omp_set_num_threads((int)threads);
#else
    (void)threads;
#endif

    BusConv *conv = malloc((size_t)m * sizeof *conv);
    Row *rows = malloc((size_t)n0 * sizeof *rows);
    if (!conv || !rows) { fprintf(stderr, "out of memory\n"); return 1; }
    bus_spread(conv, m, strcmp(type, "boost") == 0 ? CONV_BOOST : CONV_BUCKBOOST,
               E_first, E_last, Rd_first, Rd_last, L, Vnl);
    const BusAvg base = {.m = m, .conv = conv, .C = m * Cj, .P = 0.0, .vmin = vmin};

    int used = 1;
    const double w0 = wall_time();
    #pragma omp parallel
    {
#ifdef _OPENMP
        #pragma omp single
        used = omp_get_num_threads();
#endif
        #pragma omp for schedule(dynamic)
        for (long k = 0; k < n0; k++) {
            const double P0 = (n0 > 1) ? P0_lo + (P0_hi - P0_lo) * k / (n0 - 1) : P0_lo;
            rows[k] = one_start(&base, P0, P_hi, tol, Vnl, &opt);
        }
    }
    const double wall = wall_time() - w0;

    FILE *f = fopen(path, "w");
    if (!f) { fprintf(stderr, "cannot write %s\n", path); return 1; }
    fprintf(f, "# stepmap, engine commit %s\n", ENGINE_GIT_COMMIT);
    config_write(&cfg, f, "# ");
    fprintf(f, "P0,v0,P_crit,runs,steps\n");
    long runs = 0, steps = 0, failed = 0;
    double sum = 0.0;
    for (long k = 0; k < n0; k++) {
        const Row *r = &rows[k];
        fprintf(f, "%.6f,%.6f,%.6f,%d,%ld\n", r->P0, r->v0, r->P_crit, r->runs, r->steps);
        runs += r->runs;
        steps += r->steps;
        failed += !r->ok;
        sum += r->P_crit;
    }
    fclose(f);

    printf("commit %s\n", ENGINE_GIT_COMMIT);
    printf("%ld starting loads from %g W to %g W, %d %s converters, %d threads\n", n0, P0_lo, P0_hi, m, type, used);
    printf("%ld simulations, %ld steps, %ld starting loads without a rest point, %.3f s wall\n", runs, steps, failed, wall);
    for (long k = 0; k < n0; k += (n0 > 4 ? n0 / 4 : 1))
        printf("   from P0 = %8.3f W (v = %.4f V): largest survivable step to %.3f W\n",
               rows[k].P0, rows[k].v0, rows[k].P_crit);
    printf("sum of all P_crit %.9f W\n", sum);
    free(rows);
    free(conv);
    return 0;
}
