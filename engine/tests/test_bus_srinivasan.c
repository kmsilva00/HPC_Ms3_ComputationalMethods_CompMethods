#include <math.h>
#include <stdio.h>
#include <gsl/gsl_eigen.h>
#include "bus.h"

static void eigen(int n, const double J[], double re[], double im[])
{
    gsl_matrix *A = gsl_matrix_alloc(n, n);
    gsl_vector_complex *ev = gsl_vector_complex_alloc(n);
    gsl_eigen_nonsymm_workspace *w = gsl_eigen_nonsymm_alloc(n);
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) gsl_matrix_set(A, i, j, J[i * n + j]);
    gsl_eigen_nonsymm(A, ev, w);
    for (int k = 0; k < n; k++) {
        re[k] = GSL_REAL(gsl_vector_complex_get(ev, k));
        im[k] = GSL_IMAG(gsl_vector_complex_get(ev, k));
    }
    gsl_eigen_nonsymm_free(w);
    gsl_vector_complex_free(ev);
    gsl_matrix_free(A);
}

static int dominant(int n, const double re[], const double im[])
{
    int best = 0;
    for (int k = 1; k < n; k++)
        if (re[k] > re[best] || (re[k] == re[best] && im[k] > im[best])) best = k;
    return best;
}

static double max_real(BusAvg *b, double x[])
{
    double J[9], re[3], im[3];
    bus_equilibrium(b, x, 1e-13, 50);
    bus_jacobian(b, x, J);
    eigen(3, J, re, im);
    return re[dominant(3, re, im)];
}

int main(void)
{
    int fail = 0;
    const double Vnl = 32.0;
    BusConv conv[2] = {
        {.type = CONV_BUCKBOOST, .E = 36.0, .L = 400e-6, .kOL = Vnl / (36.0 + Vnl), .Rd = 0.4},
        {.type = CONV_BUCKBOOST, .E = 28.0, .L = 400e-6, .kOL = Vnl / (28.0 + Vnl), .Rd = 0.3},
    };
    BusAvg b = {.m = 2, .conv = conv, .C = 2 * 660e-6, .P = 130.0, .vmin = 0.0};

    printf("Srinivasan & Kwasinski 2020, Fig. 1 with m = 2 buck-boost converters\n");
    printf("   kOL = %.6f and %.6f (paper rounds them to 0.471 and 0.533)\n\n", conv[0].kOL, conv[1].kOL);

    double x[3] = {130.0 / 32.0, 130.0 / 32.0, 32.0};
    const int it = bus_equilibrium(&b, x, 1e-13, 50);
    double J[9], Jfd[9], f0[3], f1[3];
    printf("rest point at P = 130 W (Newton, %d iterations)\n", it);
    printf("   v = %.6f V, i1 = %.6f A, i2 = %.6f A\n", x[2], x[0], x[1]);
    const double i1 = bus_rest_current(&conv[0], x[2]), i2 = bus_rest_current(&conv[1], x[2]);
    printf("   paper formula (17) at this v: i1 = %.6f A, i2 = %.6f A\n", i1, i2);
    printf("   power the converters deliver at this v: %.9f W\n", bus_rest_power(&b, x[2]));
    printf("   output currents %.4f A + %.4f A, inductor current ratio i1/i2 = %.4f\n\n",
           (1 - bus_rest_duty(&conv[0], x[2])) * x[0], (1 - bus_rest_duty(&conv[1], x[2])) * x[1], x[0] / x[1]);
    fail |= it < 0 || fabs(i1 - x[0]) > 1e-9 || fabs(i2 - x[1]) > 1e-9 || fabs(bus_rest_power(&b, x[2]) - 130.0) > 1e-7;

    bus_jacobian(&b, x, J);
    bus_avg_rhs(0.0, x, f0, &b);
    double worst = 0.0;
    for (int j = 0; j < 3; j++) {
        double xp[3] = {x[0], x[1], x[2]};
        const double h = 1e-6 * fmax(1.0, fabs(x[j]));
        xp[j] += h;
        bus_avg_rhs(0.0, xp, f1, &b);
        for (int i = 0; i < 3; i++) {
            Jfd[i * 3 + j] = (f1[i] - f0[i]) / h;
            worst = fmax(worst, fabs(Jfd[i * 3 + j] - J[i * 3 + j]) / fmax(1.0, fabs(J[i * 3 + j])));
        }
    }
    printf("Jacobian on paper vs finite differences: largest relative difference %.1e\n\n", worst);
    fail |= worst > 1e-4;

    const double P[8]      = {130, 170, 210, 240, 270, 300, 330, 342};
    const double paper[8][2] = {{-717.7, 693.9}, {-656.6, 759.9}, {-581.7, 819.4}, {-512.1, 858.5},
                                {-424.4, 890.0}, {-306.1, 906.4}, {-125.2, 881.8}, {-13.9, 837.7}};
    printf("Table 4, dominant eigenvalue pair\n");
    printf("     P      v (V)       ours                    paper              largest difference\n");
    for (int k = 0; k < 8; k++) {
        b.P = P[k];
        bus_equilibrium(&b, x, 1e-13, 50);
        double re[3], im[3];
        bus_jacobian(&b, x, J);
        eigen(3, J, re, im);
        const int d = dominant(3, re, im);
        const double dre = re[d] - paper[k][0], dim = im[d] - paper[k][1];
        printf("   %4.0f  %8.4f   %7.1f +- j%6.1f    %7.1f +- j%6.1f    %.3f\n",
               P[k], x[2], re[d], im[d], paper[k][0], paper[k][1], fmax(fabs(dre), fabs(dim)));
        fail |= fabs(dre) > 0.06 || fabs(dim) > 0.06;
    }

    conv[0].Rd = 0.02;
    conv[1].Rd = 0.015;
    b.P = 130.0;
    x[0] = x[1] = 130.0 / 32.0; x[2] = 32.0;
    bus_equilibrium(&b, x, 1e-13, 50);
    bus_jacobian(&b, x, J);
    double re[3], im[3];
    eigen(3, J, re, im);
    printf("\ndroop too small (Rd = 0.02 and 0.015), 130 W: eigenvalues");
    for (int k = 0; k < 3; k++) printf("  %.1f%+.1fj", re[k], im[k]);
    printf("\n   paper: 5 +- j973 and -86\n");
    const int d = dominant(3, re, im);
    fail |= fabs(re[d] - 5.0) > 0.5 || fabs(fabs(im[d]) - 973.0) > 0.5;

    conv[0].Rd = 0.4;
    conv[1].Rd = 0.3;
    double lo = 330.0, hi = 360.0;
    x[0] = x[1] = 15.0; x[2] = 15.0;
    b.P = lo;
    max_real(&b, x);
    for (int k = 0; k < 40; k++) {
        double y[3] = {x[0], x[1], x[2]};
        b.P = 0.5 * (lo + hi);
        if (max_real(&b, y) < 0.0) { lo = b.P; x[0] = y[0]; x[1] = y[1]; x[2] = y[2]; }
        else hi = b.P;
    }
    double pmax = 0.0, vmax = 0.0;
    for (int k = 1; k < 320000; k++) {
        const double v = 1e-4 * k;
        const double p = bus_rest_power(&b, v);
        if (p > pmax) { pmax = p; vmax = v; }
    }
    printf("\nstability lost at P = %.2f W (v = %.3f V), paper: stable until 342 W\n", lo, x[2]);
    printf("most power the bus can deliver at all: %.2f W at v = %.3f V\n", pmax, vmax);
    fail |= lo < 342.0 || lo > 344.0 || pmax < lo;

    printf(fail ? "\nFAIL\n" : "\nall checks passed\n");
    return fail;
}
