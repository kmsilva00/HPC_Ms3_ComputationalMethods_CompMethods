#ifndef SIMULATE_H
#define SIMULATE_H

#include "hybrid.h"

#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
    double dt;
    double t_end;
    double event_tol;
    long   max_events;
    int    adaptive;
    double atol;
    double rtol;
    double h_min;
    double h_max;
} SimOptions;

typedef struct {
    long   steps;
    long   events;
    long   guard_evals;
    long   rejected;
    double t;
} SimStats;

typedef void (*observer_fn)(double t, const double x[], int is_event, void *user);

int simulate(const HybridSystem *hs, double x[], double t0, const SimOptions *opt,
             observer_fn observe, void *user, SimStats *stats);

#ifdef __cplusplus
}
#endif

#endif
