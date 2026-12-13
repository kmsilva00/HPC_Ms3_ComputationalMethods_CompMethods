#include <stdlib.h>
#include <stdint.h>
#include "integrator.h"

int rk4_work_alloc(RK4Work *w, int n)
{
    if (n < 1 || (size_t)n > SIZE_MAX / (5 * sizeof(double))) {
        w->k1 = NULL;
        return -1;
    }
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


void rk4_step(rhs_fn f, double t, double x[], double dt, void *params, RK4Work *w)
{
    const int n = w->n;

    f(t,x,w->k1, params);

    for (int j = 0; j < n; j++) w->tmp[j] = x[j] + 0.5 * dt * w->k1[j];
    f(t + 0.5 * dt, w->tmp, w->k2, params);

    for (int j = 0; j < n; j++) w->tmp[j] = x[j] + 0.5 * dt * w->k2[j];
    f(t + 0.5 * dt, w->tmp, w->k3, params);

    for (int j = 0; j < n; j++) w->tmp[j] = x[j] + dt * w->k3[j];
    f(t +  dt, w->tmp, w->k4, params);

    for (int j = 0; j < n; j++)
    x[j] += dt / 6.0 * (w->k1[j] + 2.0 * w->k2[j] + 2.0 * w->k3[j] + w->k4[j]);
}
