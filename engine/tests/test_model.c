#include <math.h>
#include <stdio.h>
#include "model.h"

static int check(const char *what, double got, double want, double tol)
{
    int ok = fabs(got - want) <= tol;
    printf("%-28s got %12.4f  want %12.4f  %s\n", what, got, want, ok ? "ok" : "FAIL");
    return ok ? 0 : 1;
}

int main(void)
{
    BoostParams p = {.Vdc = 24.0, .L = 470e-6, .C = 470e-6, .P = 150.0, .D = 0.5};
    double dxdt[2];
    int fails = 0;

    double rest[2] = {6.25, 48.0};
    boost_averaged_rhs(0.0, rest, dxdt, &p);
    fails += check("rest point: di/dt", dxdt[0], 0.0, 1e-9);
    fails += check("rest point: dv/dt", dxdt[1], 0.0, 1e-9);

    double off[2] = {6.0, 47.0};
    boost_averaged_rhs(0.0, off, dxdt, &p);
    fails += check("(6 A, 47 V): di/dt", dxdt[0], 1063.8298, 1e-3);
    fails += check("(6 A, 47 V): dv/dt", dxdt[1], -407.4242, 1e-3);

    printf(fails ? "\n%d check(s) failed\n" : "\nall checks passed\n", fails);
    return fails ? 1 : 0;
}
