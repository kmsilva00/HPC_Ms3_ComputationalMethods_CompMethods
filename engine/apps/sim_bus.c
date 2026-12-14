#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include "bus.h"
#include "config.h"
#include "output.h"
#include "simulate.h"

#ifndef ENGINE_GIT_COMMIT
#define ENGINE_GIT_COMMIT "unknown"
#endif

typedef struct {
    BusAvg bus;
    double v_stop;
} BusCtx;

static double wall_time(void)
{
    struct timespec ts;
    timespec_get(&ts, TIME_UTC);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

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
    CsvOut *out;
    const BusAvg *bus;
    double tail_from, tail_vmin, tail_vmax;
    double v_mid, v_prev, t_first_up, t_last_up;
    long ups;
    double imin_seen;
} Watch;

static void observe(double t, const double x[], int is_event, void *user)
{
    Watch *w = user;
    const int m = w->bus->m;
    const double v = x[m];
    double row[4] = {v, 0.0, x[0], x[0]};
    for (int j = 0; j < m; j++) {
        row[1] += (1.0 - bus_duty(&w->bus->conv[j], x[j])) * x[j];
        row[2] = fmin(row[2], x[j]);
        row[3] = fmax(row[3], x[j]);
    }
    csv_row(w->out, t, row, 0, is_event);
    w->imin_seen = fmin(w->imin_seen, row[2]);
    if (t >= w->tail_from) {
        w->tail_vmin = fmin(w->tail_vmin, v);
        w->tail_vmax = fmax(w->tail_vmax, v);
        if (w->v_prev < w->v_mid && v >= w->v_mid) {
            if (w->ups == 0) w->t_first_up = t;
            w->t_last_up = t;
            w->ups++;
        }
    }
    w->v_prev = v;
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
    const double P   = config_double(&cfg, "P", 130.0);
    const double P0  = config_double(&cfg, "P0", P);
    const double kick = config_double(&cfg, "kick", 0.05);
    const double vmin = config_double(&cfg, "vmin", 0.0);
    const double R_load = config_double(&cfg, "R_load", 0.0);
    const double I_load = config_double(&cfg, "I_load", 0.0);
    const double P_src  = config_double(&cfg, "P_src", 0.0);
    const double E_s    = config_double(&cfg, "E_s", 0.0);
    const double R_s    = config_double(&cfg, "R_s", 0.0);

    SimOptions opt = {0};
    opt.dt         = config_double(&cfg, "dt", 1e-6);
    opt.t_end      = config_double(&cfg, "t_end", 0.3);
    opt.adaptive   = (int)config_long(&cfg, "adaptive", 0);
    opt.atol       = config_double(&cfg, "atol", 1e-9);
    opt.rtol       = config_double(&cfg, "rtol", 1e-9);
    opt.h_min      = config_double(&cfg, "h_min", 1e-12);
    opt.h_max      = config_double(&cfg, "h_max", 1e-4);
    const char *path = config_string(&cfg, "out", "bus.csv");
    const long every = config_long(&cfg, "every", 10);
    const double tail = config_double(&cfg, "tail", 0.2);
    const double v_stop = config_double(&cfg, "v_stop", vmin > 0.0 ? -1e300 : 1.0);

    if (config_report_unused(&cfg)) return 2;
    if (m < 1) { fprintf(stderr, "need m >= 1\n"); return 2; }
    if (strcmp(type, "boost") != 0 && strcmp(type, "buckboost") != 0) {
        fprintf(stderr, "type must be boost or buckboost\n");
        return 2;
    }

    BusConv *conv = malloc((size_t)m * sizeof *conv);
    double *x = malloc(((size_t)m + 1) * sizeof *x);
    if (!conv || !x) { fprintf(stderr, "out of memory\n"); return 1; }
    bus_spread(conv, m, strcmp(type, "boost") == 0 ? CONV_BOOST : CONV_BUCKBOOST,
               E_first, E_last, Rd_first, Rd_last, L, Vnl);

    BusCtx ctx = {.bus = {.m = m, .conv = conv, .C = m * Cj, .P = P0, .vmin = vmin,
                          .G_load = R_load > 0.0 ? 1.0 / R_load : 0.0, .I_load = I_load, .P_src = P_src,
                          .E_s = E_s, .G_s = R_s > 0.0 ? 1.0 / R_s : 0.0},
                  .v_stop = v_stop};
    for (int j = 0; j < m; j++) x[j] = P0 / (m * Vnl);
    x[m] = Vnl;
    const int it = bus_equilibrium(&ctx.bus, x, 1e-13, 100);
    if (it < 0) { fprintf(stderr, "no rest point found at P0 = %g W\n", P0); return 1; }
    const double v_start = x[m];

    ctx.bus.P = P;
    double *y = malloc(((size_t)m + 1) * sizeof *y);
    if (!y) { fprintf(stderr, "out of memory\n"); return 1; }
    for (int k = 0; k <= m; k++) y[k] = x[k];
    const int it_P = bus_equilibrium(&ctx.bus, y, 1e-13, 100);
    const double v_rest = (it_P >= 0) ? y[m] : v_start;
    x[m] += kick;

    CsvOut out;
    if (csv_open(&out, path, 4, every) != 0) { fprintf(stderr, "cannot write %s\n", path); return 1; }
    char line[256];
    snprintf(line, sizeof line, "sim_bus, engine commit %s", ENGINE_GIT_COMMIT);
    csv_comment(&out, line);
    config_write(&cfg, out.f, "# ");
    csv_columns(&out, "t,v,i_out,i_min,i_max,mode,event");

    opt.event_tol = 1e-13;
    opt.max_events = 1;
    HybridSystem hs = {.n = m + 1, .flow = flow, .guard = collapse, .jump = nothing, .ctx = &ctx};
    Watch w = {.out = &out, .bus = &ctx.bus, .tail_from = opt.t_end * (1.0 - tail),
               .tail_vmin = 1e300, .tail_vmax = -1e300, .v_mid = v_rest, .v_prev = x[m], .imin_seen = 1e300};
    observe(0.0, x, 0, &w);
    SimStats st;
    const double w0 = wall_time();
    const int status = simulate(&hs, x, 0.0, &opt, observe, &w, &st);
    if (status < 0) return 1;
    const double wall = wall_time() - w0;
    csv_close(&out);

    printf("commit %s\n", ENGINE_GIT_COMMIT);
    printf("%d %s converters, start at rest for P0 = %g W: v = %.6f V (Newton %d iterations)\n",
           m, type, P0, v_start, it);
    if (it_P >= 0) printf("rest point at P = %g W: v = %.6f V\n", P, v_rest);
    else           printf("no rest point at P = %g W\n", P);
    printf("t_end %.6g s, %ld steps, %ld rejected, %.3f s wall\n", st.t, st.steps, st.rejected, wall);
    if (status == 1) {
        printf("collapse: v fell to %.3g V at t = %.6f ms\n", v_stop, st.t * 1e3);
    } else {
        printf("last %.0f%% of the run: v in [%.4f, %.4f] V", tail * 100.0, w.tail_vmin, w.tail_vmax);
        if (w.ups > 1 && w.tail_vmax - w.tail_vmin > 1e-3)
            printf(", oscillation %.3f Hz", (w.ups - 1) / (w.t_last_up - w.t_first_up));
        printf("\n");
    }
    printf("lowest coil current seen %.4f A\n", w.imin_seen);
    free(y);
    free(x);
    free(conv);
    return 0;
}
