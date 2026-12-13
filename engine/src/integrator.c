#include <stdlib.h>
#include "integrator.h"

enum { RK4_PARALLEL_MIN = 4096 };

int rk4_work_alloc(RK4Work *w, int n)
{
    w->n = n;
    w->k1 = malloc(5 * (size_t)n * sizeof(double));
    if (w->k1 == NULL) return -1;
    w->k2 = w->k1 + n;
    w->k3 = w->k2 + n;
    w->k4 = w->k3 + n;
    w->tmp = w->k4 + n;
    return 0;
}

void rk4_work_free(RK4Work *w)
{
    free(w->k1);
    w->k1 = w->k2 = w->k3 = w->k4 = w->tmp = NULL;
}

static void stage(int n, double out[], const double x[], double a, const double k[])
{
    if (n >= RK4_PARALLEL_MIN) {
        #pragma omp parallel for
        for (int j = 0; j < n; j++) out[j] = x[j] + a * k[j];
    } else {
        for (int j = 0; j < n; j++) out[j] = x[j] + a * k[j];
    }
}

static void combine(int n, double x[], double dt, const RK4Work *w)
{
    const double *k1 = w->k1, *k2 = w->k2, *k3 = w->k3, *k4 = w->k4;
    if (n >= RK4_PARALLEL_MIN) {
        #pragma omp parallel for
        for (int j = 0; j < n; j++) x[j] += dt / 6.0 * (k1[j] + 2.0 * k2[j] + 2.0 * k3[j] + k4[j]);
    } else {
        for (int j = 0; j < n; j++) x[j] += dt / 6.0 * (k1[j] + 2.0 * k2[j] + 2.0 * k3[j] + k4[j]);
    }
}

void rk4_step(rhs_fn f, double t, double x[], double dt, void *params, RK4Work *w)
{
    const int n = w->n;
    f(t, x, w->k1, params);
    stage(n, w->tmp, x, 0.5 * dt, w->k1);
    f(t + 0.5 * dt, w->tmp, w->k2, params);
    stage(n, w->tmp, x, 0.5 * dt, w->k2);
    f(t + 0.5 * dt, w->tmp, w->k3, params);
    stage(n, w->tmp, x, dt, w->k3);
    f(t + dt, w->tmp, w->k4, params);
    combine(n, x, dt, w);
}
