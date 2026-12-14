#include "events.h"

/* guard value after one RK4 step of length h from (t, x0); x0 is not changed */
static double guard_after(const HybridSystem *hs, const double x0[], double t, double h,
                          double y[], RK4Work *w, int *evals)
{
    for (int j = 0; j < hs->n; j++) y[j] = x0[j];
    rk4_step(hs->flow, t, y, h, hs->ctx, w);
    if (evals) (*evals)++;
    return hs->guard(t + h, y, hs->ctx);
}

double locate_bisection(const HybridSystem *hs, const double x0[], double t,
                        double lo, double hi, double tol,
                        double y[], RK4Work *w, int *evals)
{
    while (hi - lo > tol) {
        const double mid = 0.5 * (lo + hi);
        if (guard_after(hs, x0, t, mid, y, w, evals) >= 0.0) hi = mid;
        else lo = mid;
    }
    return hi;
}

double locate_illinois(const HybridSystem *hs, const double x0[], double t,
                       double lo, double hi, double g_lo, double g_hi, double tol,
                       double y[], RK4Work *w, int *evals)
{
    while (hi - lo > tol) {
        double h = lo + (hi - lo) * g_lo / (g_lo - g_hi);         /* straight-line guess */
        if (!(h > lo && h < hi)) h = 0.5 * (lo + hi);             /* stay strictly inside */
        const double g = guard_after(hs, x0, t, h, y, w, evals);
        if (g == 0.0) return h;                                   /* exactly on the event */
        if (g > 0.0) { hi = h; g_hi = g; g_lo *= 0.5; }           /* lo survived: halve it */
        else         { lo = h; g_lo = g; g_hi *= 0.5; }           /* hi survived: halve it */
    }
    return hi;
}
