#ifndef EVENTS_H
#define EVENTS_H

#include "hybrid.h"

#ifdef __cplusplus
extern "C" {
#endif

/* Find the step length h in (lo, hi] at which the guard crosses zero, starting from (t, x0).
   g_lo, g_hi : guard values at h = lo (< 0) and h = hi (>= 0)
   tol        : stop when the bracket is narrower than tol (seconds)
   y          : scratch array of size hs->n
   evals      : if not NULL, incremented once per guard evaluation
   Returns h such that the guard is >= 0 there (the event has happened). */
double locate_bisection(const HybridSystem *hs, const double x0[], double t,
                        double lo, double hi, double tol,
                        double y[], RK4Work *w, int *evals);

double locate_illinois(const HybridSystem *hs, const double x0[], double t,
                       double lo, double hi, double g_lo, double g_hi, double tol,
                       double y[], RK4Work *w, int *evals);

#ifdef __cplusplus
}
#endif

#endif
