#ifndef INTEGRATOR_H
#define INTEGRATOR_H

#ifdef __cplusplus
extern "C" {
#endif

typedef int (*rhs_fn)(double t, const double x[], double dxdt[], void *params);

typedef struct {
    int n;                               /* length of the state */
    double *k1, *k2, *k3, *k4, *tmp;
} RK4Work;

int  rk4_work_alloc(RK4Work *w, int n);
void rk4_work_free(RK4Work *w);
void rk4_step(rhs_fn f, double t, double x[], double dt, void *params, RK4Work *w);

#ifdef __cplusplus
}
#endif

#endif
