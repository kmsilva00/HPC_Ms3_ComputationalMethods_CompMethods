#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <gsl/gsl_eigen.h>
#include "bus.h"
#include "config.h"

#ifndef ENGINE_GIT_COMMIT
#define ENGINE_GIT_COMMIT "unknown"
#endif

typedef struct {
    int n;
    double *J;
    gsl_matrix *A;
    gsl_vector_complex *ev;
    gsl_eigen_nonsymm_workspace *w;
} Eig;

static int eig_init(Eig *e, int n)
{
    e->n = n;
    e->J = malloc((size_t)n * n * sizeof(double));
    e->A = gsl_matrix_alloc(n, n);
    e->ev = gsl_vector_complex_alloc(n);
    e->w = gsl_eigen_nonsymm_alloc(n);
    return (e->J && e->A && e->ev && e->w) ? 0 : -1;
}

static void eig_free(Eig *e)
{
    free(e->J);
    gsl_matrix_free(e->A);
    gsl_vector_complex_free(e->ev);
    gsl_eigen_nonsymm_free(e->w);
}

static double dominant(Eig *e, const BusAvg *b, const double x[], double *imag)
{
    const int n = e->n;
    bus_jacobian(b, x, e->J);
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) gsl_matrix_set(e->A, i, j, e->J[i * n + j]);
    gsl_eigen_nonsymm(e->A, e->ev, e->w);
    double re = -1e300, im = 0.0;
    for (int k = 0; k < n; k++) {
        const gsl_complex z = gsl_vector_complex_get(e->ev, k);
        if (GSL_REAL(z) > re || (GSL_REAL(z) == re && GSL_IMAG(z) > im)) { re = GSL_REAL(z); im = GSL_IMAG(z); }
    }
    *imag = im;
    return re;
}

int main(int argc, char **argv)
{
    Config cfg;
    config_init(&cfg);
    for (int a = 1; a < argc; a++) {
        const int ok = strchr(argv[a], '=') ? config_set_line(&cfg, argv[a]) : config_read_file(&cfg, argv[a]);
        if (ok != 0) { fprintf(stderr, "cannot use argument '%s'\n", argv[a]); return 2; }
    }
    const int m = (int)config_long(&cfg, "m", 2);
    const char *type = config_string(&cfg, "type", "buckboost");
    const double E_first  = config_double(&cfg, "E_first", 36.0);
    const double E_last   = config_double(&cfg, "E_last", 28.0);
    const double Rd_first = config_double(&cfg, "Rd_first", 0.4);
    const double Rd_last  = config_double(&cfg, "Rd_last", 0.3);
    const double L   = config_double(&cfg, "L", 400e-6);
    const double Cj  = config_double(&cfg, "Cj", 660e-6);
    const double Vnl = config_double(&cfg, "Vnl", 32.0);
    const double P   = config_double(&cfg, "P", 300.0);
    const double R_load = config_double(&cfg, "R_load", 0.0);
    const double I_load = config_double(&cfg, "I_load", 0.0);
    const double P_src  = config_double(&cfg, "P_src", 0.0);
    const double E_s    = config_double(&cfg, "E_s", 0.0);
    const double R_s    = config_double(&cfg, "R_s", 0.0);
    if (config_report_unused(&cfg)) return 2;
    if (m < 1 || m > 2000) { fprintf(stderr, "need 1 <= m <= 2000 (dense eigenvalues)\n"); return 2; }
    if (strcmp(type, "boost") != 0 && strcmp(type, "buckboost") != 0) {
        fprintf(stderr, "type must be boost or buckboost\n");
        return 2;
    }

    BusConv *conv = malloc((size_t)m * sizeof *conv);
    double *x = malloc(((size_t)m + 1) * sizeof *x);
    if (!conv || !x) { fprintf(stderr, "out of memory\n"); return 1; }
    bus_spread(conv, m, strcmp(type, "boost") == 0 ? CONV_BOOST : CONV_BUCKBOOST,
               E_first, E_last, Rd_first, Rd_last, L, Vnl);
    BusAvg b = {.m = m, .conv = conv, .C = m * Cj, .P = P, .vmin = 0.0,
                .G_load = R_load > 0.0 ? 1.0 / R_load : 0.0, .I_load = I_load, .P_src = P_src,
                .E_s = E_s, .G_s = R_s > 0.0 ? 1.0 / R_s : 0.0};

    double pmax = 0.0, vpmax = 0.0;
    for (int k = 1; k < 400000; k++) {
        const double v = Vnl * k / 400000.0;
        const double p = bus_rest_power(&b, v);
        if (p > pmax) { pmax = p; vpmax = v; }
    }

    printf("commit %s\n", ENGINE_GIT_COMMIT);
    printf("%d %s converters, constant-power load %g W", m, type, P);
    if (R_load > 0.0) printf(", resistor %g ohm", R_load);
    if (I_load != 0.0) printf(", constant current %g A", I_load);
    if (P_src != 0.0) printf(", constant-power source %g W", P_src);
    if (R_s > 0.0) printf(", voltage source %g V behind %g ohm", E_s, R_s);
    printf("\n");
    printf("largest constant-power load with a rest point: %.2f W (at v = %.3f V)\n", pmax, vpmax);

    for (int j = 0; j < m; j++) x[j] = P / (m * Vnl);
    x[m] = Vnl;
    const int it = (P < pmax) ? bus_equilibrium(&b, x, 1e-13, 200) : -1;
    if (it < 0) {
        printf("no rest point at P = %g W: the bus collapses\n", P);
        free(x); free(conv);
        return 0;
    }
    const double v = x[m];
    double out = 0.0, imin = x[0], imax = x[0];
    for (int j = 0; j < m; j++) {
        out += (1.0 - bus_duty(&conv[j], x[j])) * x[j];
        imin = fmin(imin, x[j]);
        imax = fmax(imax, x[j]);
    }
    printf("rest point: v = %.4f V, converters deliver %.2f W, coil currents %.3f .. %.3f A\n",
           v, v * out, imin, imax);
    printf("power balance at the bus (W, + = into the bus):\n");
    printf("   converters %9.2f\n", v * out);
    printf("   CPL        %9.2f\n", -P);
    if (R_load > 0.0) printf("   resistor   %9.2f\n", -v * v / R_load);
    if (I_load != 0.0) printf("   current    %9.2f\n", -v * I_load);
    if (P_src != 0.0) printf("   P source   %9.2f\n", P_src);
    if (R_s > 0.0) printf("   V source   %9.2f\n", v * (E_s - v) / R_s);

    double coil = 0.0;
    double *J = malloc(((size_t)m + 1) * ((size_t)m + 1) * sizeof(double));
    if (!J) return 1;
    bus_jacobian(&b, x, J);
    for (int j = 0; j < m; j++) coil += J[j * (m + 1) + j];
    free(J);
    printf("bus diagonal of the Jacobian (1/s, negative damps):\n");
    printf("   CPL        %+9.1f\n", P / (b.C * v * v));
    if (R_load > 0.0) printf("   resistor   %+9.1f\n", -b.G_load / b.C);
    if (I_load != 0.0) printf("   current    %+9.1f\n", 0.0);
    if (P_src != 0.0) printf("   P source   %+9.1f\n", -P_src / (b.C * v * v));
    if (R_s > 0.0) printf("   V source   %+9.1f\n", -b.G_s / b.C);
    printf("coil diagonals add up to %+.1f, so the trace is %+.1f\n", coil, coil + bus_element_slope(&b, v) / b.C + P / (b.C * v * v));

    Eig e;
    if (eig_init(&e, m + 1) != 0) { fprintf(stderr, "out of memory\n"); return 1; }
    double im;
    const double re = dominant(&e, &b, x, &im);
    printf("dominant eigenvalue %.1f +- j%.1f: %s\n", re, fabs(im), re < 0.0 ? "stable" : "UNSTABLE");

    double lo = P, hi = -1.0;
    for (double p = P + 1.0; p < pmax; p += 1.0) {
        b.P = p;
        if (bus_equilibrium(&b, x, 1e-13, 200) < 0) break;
        if (dominant(&e, &b, x, &im) >= 0.0) { hi = p; break; }
        lo = p;
    }
    if (re >= 0.0) {
        printf("already unstable at the requested load\n");
    } else if (hi < 0.0) {
        printf("stays stable up to the largest load with a rest point\n");
    } else {
        double *y = malloc(((size_t)m + 1) * sizeof *y);
        if (!y) return 1;
        for (int k = 0; k < 40; k++) {
            for (int j = 0; j <= m; j++) y[j] = x[j];
            b.P = 0.5 * (lo + hi);
            if (bus_equilibrium(&b, y, 1e-13, 200) >= 0 && dominant(&e, &b, y, &im) < 0.0) lo = b.P; else hi = b.P;
        }
        free(y);
        printf("stability lost when the constant-power load reaches %.2f W\n", lo);
    }
    eig_free(&e);
    free(x);
    free(conv);
    return 0;
}
