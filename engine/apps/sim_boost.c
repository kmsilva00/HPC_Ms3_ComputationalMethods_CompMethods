#include <stdio.h>
#include <string.h>
#include <time.h>
#include "config.h"
#include "output.h"
#include "simulate.h"
#include "smc.h"

#ifndef ENGINE_GIT_COMMIT
#define ENGINE_GIT_COMMIT "unknown"
#endif

typedef struct {
    CsvOut *out;
    const SmcCtl *c;
} Writer;

static void write_row(double t, const double x[], int is_event, void *user)
{
    Writer *w = user;
    csv_row(w->out, t, x, (int)w->c->mode, is_event);
}

static void usage(const char *prog)
{
    fprintf(stderr, "usage: %s [config-file] [key=value ...]\n", prog);
}

int main(int argc, char **argv)
{
    Config cfg;
    config_init(&cfg);
    for (int a = 1; a < argc; a++) {
        if (strcmp(argv[a], "-h") == 0 || strcmp(argv[a], "--help") == 0) { usage(argv[0]); return 0; }
        const int ok = strchr(argv[a], '=') ? config_set_line(&cfg, argv[a]) : config_read_file(&cfg, argv[a]);
        if (ok != 0) { fprintf(stderr, "cannot use argument '%s'\n", argv[a]); usage(argv[0]); return 2; }
    }

    SmcCtl c = {0};
    c.p.Vdc  = config_double(&cfg, "E", 24.0);
    c.p.L    = config_double(&cfg, "L", 470e-6);
    c.p.C    = config_double(&cfg, "C", 470e-6);
    c.p.P    = config_double(&cfg, "P", 150.0);
    c.p.vmin = config_double(&cfg, "vmin", 0.0);
    c.Vref   = config_double(&cfg, "Vref", 48.0);
    c.I0     = config_double(&cfg, "I0", c.p.P / c.p.Vdc);
    c.Gd     = config_double(&cfg, "Gd", 1.0);
    c.Ki     = config_double(&cfg, "Ki", 0.0);
    const char *surface = config_string(&cfg, "surface", "linear");
    if (strcmp(surface, "linear") == 0) c.surface = SMC_LINEAR;
    else if (strcmp(surface, "curved") == 0) c.surface = SMC_CURVED;
    else { fprintf(stderr, "surface must be linear or curved, not '%s'\n", surface); return 2; }

    double x[3];
    x[0] = config_double(&cfg, "i0", 0.0);
    x[1] = config_double(&cfg, "v0", 48.0);
    x[2] = config_double(&cfg, "z0", 0.0);

    SimOptions opt = {0};
    opt.dt         = config_double(&cfg, "dt", 2e-6);
    opt.t_end      = config_double(&cfg, "t_end", 20e-3);
    opt.event_tol  = config_double(&cfg, "event_tol", 1e-13);
    opt.max_events = config_long(&cfg, "max_events", 10000000);
    opt.adaptive   = (int)config_long(&cfg, "adaptive", 0);
    opt.atol       = config_double(&cfg, "atol", 1e-9);
    opt.rtol       = config_double(&cfg, "rtol", 1e-9);
    opt.h_min      = config_double(&cfg, "h_min", 1e-12);
    opt.h_max      = config_double(&cfg, "h_max", 1e-4);
    const char *path = config_string(&cfg, "out", "trajectory.csv");
    const long every = config_long(&cfg, "every", 1);

    if (config_report_unused(&cfg)) return 2;
    if (c.p.vmin <= 0.0 && x[1] <= 0.0) { fprintf(stderr, "v0 <= 0 needs vmin > 0\n"); return 2; }

    c.mode = (smc_s(&c, x) < 0.0) ? SMC_ON : SMC_OFF;

    CsvOut out;
    if (csv_open(&out, path, 3, every) != 0) { fprintf(stderr, "cannot write %s\n", path); return 1; }
    char line[256];
    snprintf(line, sizeof line, "sim_boost, engine commit %s", ENGINE_GIT_COMMIT);
    csv_comment(&out, line);
    config_write(&cfg, out.f, "# ");
    csv_columns(&out, "t,i,v,z,mode,event");

    HybridSystem hs;
    smc_system(&hs, &c);
    Writer w = {&out, &c};
    csv_row(&out, 0.0, x, (int)c.mode, 0);

    SimStats st;
    const clock_t t0 = clock();
    const int status = simulate(&hs, x, 0.0, &opt, write_row, &w, &st);
    const double cpu = (double)(clock() - t0) / CLOCKS_PER_SEC;
    csv_close(&out);

    if (status < 0) { fprintf(stderr, "out of memory\n"); return 1; }
    printf("commit %s\n", ENGINE_GIT_COMMIT);
    printf("t_end %.6g s, %ld steps, %ld rejected, %ld events, %ld guard evaluations, %.3f s cpu\n",
           st.t, st.steps, st.rejected, st.events, st.guard_evals, cpu);
    printf("final %s i = %.9f A, v = %.9f V, z = %.9f\n", smc_mode_name(c.mode), x[0], x[1], x[2]);
    printf("wrote %ld rows to %s\n", out.rows, path);
    if (status == 1) { fprintf(stderr, "stopped: max_events reached\n"); return 3; }
    return 0;
}
