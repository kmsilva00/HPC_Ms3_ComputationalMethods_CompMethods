#include <math.h>
#include <stdio.h>
#include <gsl/gsl_odeiv2.h>
#include "model.h"
#include "integrator.h"

int main(void)
{
    BoostParams p = {.Vdc = 24.0, .L = 470e-6, .C = 470e-6, .P = 150.0, .D = 0.5};
    const double dt = 100e-6;
    RK4Work w;
    if (rk4_work_alloc(&w, 2) != 0) return 1;
    gsl_odeiv2_system sys = {boost_averaged_rhs, NULL, 2 ,&p};

    gsl_odeiv2_step *s = gsl_odeiv2_step_alloc(gsl_odeiv2_step_rk4,2);

    double g[2] = {6.0, 47.0}, gerr[2];


    gsl_odeiv2_step_apply(s, 0.0, dt, g, gerr, NULL, NULL, &sys);
    double one[2] = {6.0, 47.0};
    rk4_step(boost_averaged_rhs, 0.0, one, dt, &p, &w);

    double two[2] = {6.0, 47.0};
    rk4_step(boost_averaged_rhs, 0.0, two, 0.5 * dt, &p, &w);
    rk4_step(boost_averaged_rhs, 0.5 * dt, two, 0.5 * dt, &p, &w);


    printf("GSL rk4, one call       : i = %.12f  v = %.12f\n", g[0], g[1]);
    printf("ours, one step of dt    : i = %.12f  v = %.12f   diff %.2e\n", one[0], one[1], fabs(one[1] - g[1]));
    printf("ours, two steps of dt/2 : i = %.12f  v = %.12f   diff %.2e\n", two[0], two[1], fabs(two[1] - g[1]));
    printf("GSL's error estimate    : %.2e A, %.2e V\n", gerr[0], gerr[1]);

    gsl_odeiv2_step_free(s);
    rk4_work_free(&w);
    int fail = fabs(two[0] - g[0]) > 1e-12 || fabs(two[1] - g[1]) > 1e-12;
    printf(fail ? "\nFAIL\n" : "\nall checks passed\n");
    return fail;
}


