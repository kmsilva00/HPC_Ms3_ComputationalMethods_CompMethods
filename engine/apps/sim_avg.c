#include <stdio.h>
#include <string.h>
#include <time.h>
#include "config.h"
#include "output.h"
#include "simulate.h"
#include "model.h"

#ifndef ENGINE_GIT_COMMIT
#define ENGINE_GIT_COMMIT "unknown"
#endif

typedef struct {
    BoostParams p;
    double v_stop;
} AvgCtx;

static int flow(double t, const double x[], double dxdt[], void *ctx)
{
    return boost_averaged_rhs(t, x, dxdt, &((AvgCtx *)ctx)->p);
}

static double collapse(double t, const double x[], const void *ctx)
{
    (void)t;
    return ((const AvgCtx *)ctx)->v_stop - x[1];
}

static void nothing(double t, double x[], void *ctx)
{
    (void)t; (void)x; (void)ctx;
}

typedef struct {
    CsvOut *out;
    double vmin_seen, vmax_seen, imin_seen, imax_seen;
    double tail_vmin, tail_vmax, tail_from;
    double v_mid, v_prev, t_first_up, t_last_up;
    long ups;
} Watch;

static void write_row(double t, const double x[], int is_event, void *user)
{
    Watch *w = user;
    csv_row(w->out, t, x, 0, is_event);
    if (x[1] < w->vmin_seen) w->vmin_seen = x[1];
    if (x[1] > w->vmax_seen) w->vmax_seen = x[1];
    if (x[0] < w->imin_seen) w->imin_seen = x[0];
    if (x[0] > w->imax_seen) w->imax_seen = x[0];
    if (t >= w->tail_from) {
        if (x[1] < w->tail_vmin) w->tail_vmin = x[1];
        if (x[1] > w->tail_vmax) w->tail_vmax = x[1];
        if (w->v_prev < w->v_mid && x[1] >= w->v_mid) {
            if (w->ups == 0) w->t_first_up = t;
            w->t_last_up = t;
            w->ups++;
        }
    }
    w->v_prev = x[1];
}

int main(int argc, char **argv)
{
    Config cfg;
    config_init(&cfg);
    for (int a = 1; a < argc; a++) {
        const int ok = strchr(argv[a], '=') ? config_set_line(&cfg, argv[a]) : config_read_file(&cfg, argv[a]);
        if (ok != 0) { fprintf(stderr, "cannot use argument '%s'\n", argv[a]); return 2; }
    }

    AvgCtx ctx;
    BoostParams p;
    p.Vdc  = config_double(&cfg, "E", 24.0);
    p.L    = config_double(&cfg, "L", 470e-6);
    p.C    = config_double(&cfg, "C", 470e-6);
    p.P    = config_double(&cfg, "P", 150.0);
    p.vmin = config_double(&cfg, "vmin", 0.0);
    p.D    = config_double(&cfg, "D", 0.5);

    double x[2];
    x[0] = config_double(&cfg, "i0", p.P / p.Vdc);
    x[1] = config_double(&cfg, "v0", p.Vdc / p.D + 0.05);

    SimOptions opt = {0};
    opt.dt    = config_double(&cfg, "dt", 1e-6);
    opt.t_end = config_double(&cfg, "t_end", 0.2);
    opt.adaptive   = (int)config_long(&cfg, "adaptive", 0);
    opt.atol       = config_double(&cfg, "atol", 1e-9);
    opt.rtol       = config_double(&cfg, "rtol", 1e-9);
    opt.h_min      = config_double(&cfg, "h_min", 1e-12);
    opt.h_max      = config_double(&cfg, "h_max", 1e-4);
    const char *path = config_string(&cfg, "out", "averaged.csv");
    const long every = config_long(&cfg, "every", 10);
    const double tail = config_double(&cfg, "tail", 0.2);
    ctx.v_stop = config_double(&cfg, "v_stop", p.vmin > 0.0 ? -1e300 : 1.0);
    ctx.p = p;

    if (config_report_unused(&cfg)) return 2;
    if (p.vmin <= 0.0 && x[1] <= 0.0) { fprintf(stderr, "v0 <= 0 needs vmin > 0\n"); return 2; }

    CsvOut out;
    if (csv_open(&out, path, 2, every) != 0) { fprintf(stderr, "cannot write %s\n", path); return 1; }
    char line[256];
    snprintf(line, sizeof line, "sim_avg, engine commit %s", ENGINE_GIT_COMMIT);
    csv_comment(&out, line);
    config_write(&cfg, out.f, "# ");
    csv_columns(&out, "t,i,v,mode,event");

    opt.event_tol = 1e-13;
    opt.max_events = 1;
    HybridSystem hs = {.n = 2, .flow = flow, .guard = collapse, .jump = nothing, .ctx = &ctx};
    Watch w = {&out, x[1], x[1], x[0], x[0], 1e300, -1e300, opt.t_end * (1.0 - tail),
               p.Vdc / p.D, x[1], 0.0, 0.0, 0};
    csv_row(&out, 0.0, x, 0, 0);
    SimStats st;
    const clock_t c0 = clock();
    const int status = simulate(&hs, x, 0.0, &opt, write_row, &w, &st);
    if (status < 0) return 1;
    const double cpu = (double)(clock() - c0) / CLOCKS_PER_SEC;
    csv_close(&out);

    printf("commit %s\n", ENGINE_GIT_COMMIT);
    printf("t_end %.6g s, %ld steps, %.3f s cpu\n", st.t, st.steps, cpu);
    printf("range v [%.4f, %.4f] V, i [%.4f, %.4f] A\n", w.vmin_seen, w.vmax_seen, w.imin_seen, w.imax_seen);
    if (status == 1) {
        printf("collapse: v fell to %.3g V at t = %.6f ms\n", ctx.v_stop, st.t * 1e3);
    } else {
        printf("last %.0f%% of the run: v in [%.4f, %.4f] V", tail * 100.0, w.tail_vmin, w.tail_vmax);
        if (w.ups > 1) printf(", oscillation %.3f Hz", (w.ups - 1) / (w.t_last_up - w.t_first_up));
        printf("\n");
    }
    printf("final i = %.6f A, v = %.6f V\n", x[0], x[1]);
    return 0;
}
