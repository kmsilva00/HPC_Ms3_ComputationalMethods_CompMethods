#include <math.h>
#include <stdlib.h>
#include "simulate.h"
#include "events.h"

static double scaled_error(int n, const double two[], const double one[], double atol, double rtol)
{
    double err = 0.0;
    for (int j = 0; j < n; j++) {
        const double e = fabs(two[j] - one[j]) / 15.0 / (atol + rtol * fabs(two[j]));
        if (e > err) err = e;
    }
    return err;
}

int simulate(const HybridSystem *hs, double x[], double t0, const SimOptions *opt,
             observer_fn observe, void *user, SimStats *stats)
{
    const int n = hs->n;
    RK4Work w;
    if (rk4_work_alloc(&w, n) != 0) return -1;
    double *buf = malloc(3 * (size_t)n * sizeof(double));
    if (buf == NULL) { rk4_work_free(&w); return -1; }
    double *xn = buf, *y = buf + n, *x1 = buf + 2 * n;

    SimStats st = {.t = t0};
    double t = t0;
    double h = opt->dt;
    int status = 0;

    while (t < opt->t_end) {
        const double h_try = fmin(h, opt->t_end - t);
        double h_next = h;
        for (int j = 0; j < n; j++) xn[j] = x[j];

        if (opt->adaptive) {
            rk4_step(hs->flow, t, xn, 0.5 * h_try, hs->ctx, &w);
            rk4_step(hs->flow, t + 0.5 * h_try, xn, 0.5 * h_try, hs->ctx, &w);
            for (int j = 0; j < n; j++) x1[j] = x[j];
            rk4_step(hs->flow, t, x1, h_try, hs->ctx, &w);
            const double err = scaled_error(n, xn, x1, opt->atol, opt->rtol);
            const double factor = (err > 0.0) ? 0.9 * pow(err, -0.2) : 5.0;
            if (err > 1.0 && h_try > opt->h_min) {
                h = fmax(opt->h_min, h_try * fmax(0.2, factor));
                st.rejected++;
                continue;
            }
            h_next = fmin(opt->h_max, h_try * fmin(5.0, factor));
        } else {
            rk4_step(hs->flow, t, xn, h_try, hs->ctx, &w);
        }

        const double g0 = hs->guard(t, x, hs->ctx);
        const double g1 = hs->guard(t + h_try, xn, hs->ctx);
        if (g0 < 0.0 && g1 >= 0.0) {
            int evals = 0;
            const double h_ev = locate_illinois(hs, x, t, 0.0, h_try, g0, g1, opt->event_tol, y, &w, &evals);
            rk4_step(hs->flow, t, x, h_ev, hs->ctx, &w);
            t += h_ev;
            hs->jump(t, x, hs->ctx);
            h = opt->dt;
            st.events++;
            st.guard_evals += evals;
            if (observe) observe(t, x, 1, user);
            if (opt->max_events > 0 && st.events >= opt->max_events) { status = 1; break; }
        } else {
            for (int j = 0; j < n; j++) x[j] = xn[j];
            t += h_try;
            st.steps++;
            h = h_next;
            if (observe) observe(t, x, 0, user);
        }
    }

    st.t = t;
    if (stats) *stats = st;
    free(buf);
    rk4_work_free(&w);
    return status;
}
