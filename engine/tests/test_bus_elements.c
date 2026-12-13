#include <math.h>
#include <stdio.h>
#include "bus.h"

int main(void)
{
    int fail = 0;
    BusConv conv[2];
    bus_spread(conv, 2, CONV_BUCKBOOST, 36.0, 28.0, 0.4, 0.3, 400e-6, 32.0);
    BusAvg b = {.m = 2, .conv = conv, .C = 1320e-6, .P = 300.0,
                .G_load = 1.0 / 10.0, .I_load = 2.0, .P_src = 100.0, .E_s = 30.0, .G_s = 1.0 / 0.5};

    double x[3] = {5.0, 5.0, 25.0};
    const int it = bus_equilibrium(&b, x, 1e-13, 100);
    const double v = x[2];
    double out = 0.0;
    for (int j = 0; j < 2; j++) out += (1.0 - bus_duty(&conv[j], x[j])) * x[j];
    const double balance = v * out - b.P - v * v * b.G_load - v * b.I_load + b.P_src + v * (b.E_s - v) * b.G_s;
    printf("all five elements on: rest point v = %.6f V after %d Newton iterations\n", v, it);
    printf("   converters %.4f W, CPL -%.1f W, resistor -%.4f W, current -%.4f W, P source +%.1f W, V source %+.4f W\n",
           v * out, b.P, v * v * b.G_load, v * b.I_load, b.P_src, v * (b.E_s - v) * b.G_s);
    printf("   power balance error %.1e W\n", balance);
    fail |= it < 0 || fabs(balance) > 1e-9;

    double J[9], f0[3], f1[3], worst = 0.0;
    bus_jacobian(&b, x, J);
    bus_avg_rhs(0.0, x, f0, &b);
    for (int j = 0; j < 3; j++) {
        double xp[3] = {x[0], x[1], x[2]};
        const double h = 1e-6 * fmax(1.0, fabs(x[j]));
        xp[j] += h;
        bus_avg_rhs(0.0, xp, f1, &b);
        for (int i = 0; i < 3; i++)
            worst = fmax(worst, fabs((f1[i] - f0[i]) / h - J[i * 3 + j]) / fmax(1.0, fabs(J[i * 3 + j])));
    }
    printf("Jacobian on paper vs finite differences, all elements on: largest relative difference %.1e\n", worst);
    fail |= worst > 1e-4;

    const double expect = (b.P - b.P_src - v * v * b.G_load) / (b.C * v * v) - b.G_s / b.C;
    printf("bus diagonal %.6f, formula (P - P_src - P_R)/(C v^2) - G_s/C = %.6f\n", J[8], expect);
    fail |= fabs(J[8] - expect) > 1e-6 * fabs(expect);

    printf(fail ? "\nFAIL\n" : "\nall checks passed\n");
    return fail;
}
