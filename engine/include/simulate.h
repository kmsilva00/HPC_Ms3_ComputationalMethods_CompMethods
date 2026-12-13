#ifndef SIMULATE_H
#define SIMULATE_H

#include "hybrid.h"

#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
    double dt;          /* nominal RK4 step (s)                       */
    double t_end;       /* stop time (s)                              */
    double event_tol;   /* event location accuracy (s)                */
    long   max_events;  /* safety cap against endless switching; 0 = none */
} SimOptions;

typedef struct {
    long   steps;       /* accepted RK4 steps (not counting event steps) */
    long   events;      /* jumps performed                               */
    long   guard_evals; /* guard evaluations spent locating events       */
    double t;           /* time reached                                  */
} SimStats;

/* Called after every accepted step (is_event = 0) and after every jump (is_event = 1). */
typedef void (*observer_fn)(double t, const double x[], int is_event, void *user);

/* Advance x from t0 to opt->t_end. x is updated in place.
   Returns 0 on success, -1 if memory allocation failed, 1 if max_events was reached. */
int simulate(const HybridSystem *hs, double x[], double t0, const SimOptions *opt,
             observer_fn observe, void *user, SimStats *stats);

#ifdef __cplusplus
}
#endif

#endif
