#include <math.h>
#include <stdlib.h>
#include "simulate.h"
#include "events.h"

int simulate(const HybridSystem *hs, double x[], double t0, const SimOptions *opt,
             observer_fn observe, void *user, SimStats *stats)
{
    const int n = hs->n;
    RK4Work w;
    if (rk4_work_alloc(&w, n) != 0) return -1;
    double *buf = malloc(2 * (size_t)n * sizeof(double));         /* xn and scratch, one block */
    if (buf == NULL) { rk4_work_free(&w); return -1; }
    double *xn = buf, *y = buf + n;

    SimStats st = {0, 0, 0, t0};
    double t = t0;
    int status = 0;

    while (t < opt->t_end) {
        const double h_try = fmin(opt->dt, opt->t_end - t);
        for (int j = 0; j < n; j++) xn[j] = x[j];
        rk4_step(hs->flow, t, xn, h_try, hs->ctx, &w);            /* 1. try a full step */

        const double g0 = hs->guard(t, x, hs->ctx);
        const double g1 = hs->guard(t + h_try, xn, hs->ctx);
        if (g0 < 0.0 && g1 >= 0.0) {                              /* 2. detect          */
            int evals = 0;
            const double h = locate_illinois(hs, x, t, 0.0, h_try, g0, g1,
                                             opt->event_tol, y, &w, &evals);   /* 3. locate */
            rk4_step(hs->flow, t, x, h, hs->ctx, &w);             /* 4. step exactly to it */
            t += h;
            hs->jump(t, x, hs->ctx);                              /* 5. jump            */
            st.events++;
            st.guard_evals += evals;
            if (observe) observe(t, x, 1, user);
            if (opt->max_events > 0 && st.events >= opt->max_events) { status = 1; break; }
        } else {
            for (int j = 0; j < n; j++) x[j] = xn[j];             /* no event: accept   */
            t += h_try;
            st.steps++;
            if (observe) observe(t, x, 0, user);
        }
    }

    st.t = t;
    if (stats) *stats = st;
    free(buf);
    rk4_work_free(&w);
    return status;
}
