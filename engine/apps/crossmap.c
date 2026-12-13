#include <stdio.h>
#include <string.h>
#include <time.h>
#include "config.h"
#include "simulate.h"
#include "smc.h"

#ifndef ENGINE_GIT_COMMIT
#define ENGINE_GIT_COMMIT "unknown"
#endif

typedef struct {
    int crossings;
    int slid;
    double t_slide;
} Outcome;

static Outcome run_one(SmcCtl base, double i0, double v0, const SimOptions *opt, long max_cross)
{
    Outcome o = {0, 0, 0.0};
    SmcCtl c = base;
    double x[3] = {i0, v0, 0.0};
    c.mode = (smc_s(&c, x) < 0.0) ? SMC_ON : SMC_OFF;
    HybridSystem hs;
    smc_system(&hs, &c);
    SimOptions one = *opt;
    one.max_events = 1;
    double t = 0.0;
    while (t < opt->t_end) {
        SimStats st;
        const int status = simulate(&hs, x, t, &one, NULL, NULL, &st);
        t = st.t;
        if (status != 1) break;
        if (c.mode == SMC_SLIDE) { o.slid = 1; o.t_slide = t; break; }
        if (++o.crossings >= max_cross) break;
    }
    return o;
}

int main(int argc, char **argv)
{
    Config cfg;
    config_init(&cfg);
    for (int a = 1; a < argc; a++) {
        const int ok = strchr(argv[a], '=') ? config_set_line(&cfg, argv[a]) : config_read_file(&cfg, argv[a]);
        if (ok != 0) { fprintf(stderr, "cannot use argument '%s'\n", argv[a]); return 2; }
    }

    SmcCtl c = {0};
    c.p.Vdc  = config_double(&cfg, "E", 24.0);
    c.p.L    = config_double(&cfg, "L", 470e-6);
    c.p.C    = config_double(&cfg, "C", 470e-6);
    c.p.P    = config_double(&cfg, "P", 150.0);
    c.p.vmin = config_double(&cfg, "vmin", 10.0);
    c.Vref   = config_double(&cfg, "Vref", 48.0);
    c.I0     = config_double(&cfg, "I0", c.p.P / c.p.Vdc);
    c.Gd     = config_double(&cfg, "Gd", 1.0);
    c.Ki     = config_double(&cfg, "Ki", 0.0);
    const char *surface = config_string(&cfg, "surface", "linear");
    c.surface = strcmp(surface, "curved") == 0 ? SMC_CURVED : SMC_LINEAR;

    const double i_lo = config_double(&cfg, "i_lo", -10.0);
    const double i_hi = config_double(&cfg, "i_hi", 30.0);
    const long   ni   = config_long(&cfg, "ni", 100);
    const double v_lo = config_double(&cfg, "v_lo", 5.0);
    const double v_hi = config_double(&cfg, "v_hi", 90.0);
    const long   nv   = config_long(&cfg, "nv", 100);
    const long chunk  = config_long(&cfg, "chunk", 0);
    const long chunks = config_long(&cfg, "chunks", 1);
    const long max_cross = config_long(&cfg, "max_cross", 200);

    SimOptions opt = {0};
    opt.dt        = config_double(&cfg, "dt", 2e-6);
    opt.t_end     = config_double(&cfg, "t_max", 20e-3);
    opt.event_tol = config_double(&cfg, "event_tol", 1e-12);
    opt.adaptive   = (int)config_long(&cfg, "adaptive", 0);
    opt.atol       = config_double(&cfg, "atol", 1e-9);
    opt.rtol       = config_double(&cfg, "rtol", 1e-9);
    opt.h_min      = config_double(&cfg, "h_min", 1e-12);
    opt.h_max      = config_double(&cfg, "h_max", 1e-4);
    const char *path = config_string(&cfg, "out", "crossmap.csv");

    if (config_report_unused(&cfg)) return 2;
    if (strcmp(surface, "linear") != 0 && strcmp(surface, "curved") != 0) {
        fprintf(stderr, "surface must be linear or curved\n");
        return 2;
    }
    if (chunk < 0 || chunk >= chunks) { fprintf(stderr, "need 0 <= chunk < chunks\n"); return 2; }

    FILE *f = fopen(path, "w");
    if (!f) { fprintf(stderr, "cannot write %s\n", path); return 1; }
    fprintf(f, "# crossmap, engine commit %s, chunk %ld of %ld\n", ENGINE_GIT_COMMIT, chunk, chunks);
    config_write(&cfg, f, "# ");
    fprintf(f, "i0,v0,crossings,slid,t_slide\n");

    const clock_t c0 = clock();
    long done = 0, slid = 0;
    int most = 0;
    for (long k = chunk; k < ni * nv; k += chunks) {
        const long a = k / nv, b = k % nv;
        const double i0 = (ni > 1) ? i_lo + (i_hi - i_lo) * a / (ni - 1) : i_lo;
        const double v0 = (nv > 1) ? v_lo + (v_hi - v_lo) * b / (nv - 1) : v_lo;
        const Outcome o = run_one(c, i0, v0, &opt, max_cross);
        fprintf(f, "%.6g,%.6g,%d,%d,%.6e\n", i0, v0, o.crossings, o.slid, o.t_slide);
        done++;
        slid += o.slid;
        if (o.crossings > most) most = o.crossings;
    }
    fclose(f);
    printf("commit %s\n", ENGINE_GIT_COMMIT);
    printf("chunk %ld of %ld: %ld starts, %ld slid, max crossings %d, %.3f s cpu\n",
           chunk, chunks, done, slid, most, (double)(clock() - c0) / CLOCKS_PER_SEC);
    return 0;
}
