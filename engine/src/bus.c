#include <math.h>
#include <stdlib.h>
#include "bus.h"
#include "model.h"

enum { BUS_BLOCK = 1024 };

static double off_voltage(const BusConv *c, double v)
{
    return (c->type == CONV_BOOST ? c->E : 0.0) - v;
}

static double spread(double first, double last, int j, int m)
{
    return (m > 1) ? first + (last - first) * j / (m - 1) : first;
}

void bus_spread(BusConv conv[], int m, ConvType type, double E_first, double E_last,
                double Rd_first, double Rd_last, double L, double Vnl)
{
    for (int j = 0; j < m; j++) {
        BusConv *c = &conv[j];
        c->type = type;
        c->E  = spread(E_first, E_last, j, m);
        c->Rd = spread(Rd_first, Rd_last, j, m);
        c->L  = L;
        c->kOL = (type == CONV_BOOST) ? 1.0 - c->E / Vnl : Vnl / (c->E + Vnl);
    }
}

double bus_duty(const BusConv *c, double i)
{
    return fmin(1.0, fmax(0.0, c->kOL - c->Rd * i / c->E));
}

double bus_rest_duty(const BusConv *c, double v)
{
    return (c->type == CONV_BOOST) ? 1.0 - c->E / v : v / (c->E + v);
}

double bus_rest_current(const BusConv *c, double v)
{
    return c->E * (c->kOL - bus_rest_duty(c, v)) / c->Rd;
}

double bus_element_current(const BusAvg *b, double v)
{
    return -v * b->G_load - b->I_load + b->P_src / v + (b->E_s - v) * b->G_s;
}

double bus_element_slope(const BusAvg *b, double v)
{
    return -b->G_load - b->P_src / (v * v) - b->G_s;
}

double bus_rest_power(const BusAvg *b, double v)
{
    double out = bus_element_current(b, v);
    for (int j = 0; j < b->m; j++)
        out += (1.0 - bus_rest_duty(&b->conv[j], v)) * bus_rest_current(&b->conv[j], v);
    return v * out;
}

static double block(const BusAvg *b, const double x[], double dxdt[], int j0, int j1)
{
    const double v = x[b->m];
    double out = 0.0;
    for (int j = j0; j < j1; j++) {
        const BusConv *c = &b->conv[j];
        const double d = bus_duty(c, x[j]);
        dxdt[j] = (d * c->E + (1.0 - d) * off_voltage(c, v)) / c->L;
        out += (1.0 - d) * x[j];
    }
    return out;
}

int bus_avg_rhs(double t, const double x[], double dxdt[], void *ctx)
{
    (void)t;
    const BusAvg *b = ctx;
    const int m = b->m;
    const int nb = (m + BUS_BLOCK - 1) / BUS_BLOCK;
    double out = 0.0;
    if (nb > 1) {
        double partial[nb];
        #pragma omp parallel for schedule(static)
        for (int k = 0; k < nb; k++)
            partial[k] = block(b, x, dxdt, k * BUS_BLOCK, (k + 1) * BUS_BLOCK < m ? (k + 1) * BUS_BLOCK : m);
        for (int k = 0; k < nb; k++) out += partial[k];
    } else {
        out = block(b, x, dxdt, 0, m);
    }
    dxdt[m] = (out + bus_element_current(b, x[m]) - boost_load_current(b->P, b->vmin, x[m])) / b->C;
    return 0;
}

static void arrow(const BusAvg *b, const double x[], int j, double *diag, double *col, double *row)
{
    const BusConv *c = &b->conv[j];
    const double v = x[b->m];
    const double d = bus_duty(c, x[j]);
    const double dd = (d > 0.0 && d < 1.0) ? -c->Rd / c->E : 0.0;
    *diag = (c->E - off_voltage(c, v)) * dd / c->L;
    *col = -(1.0 - d) / c->L;
    *row = (1.0 - d - x[j] * dd) / b->C;
}

static double corner(const BusAvg *b, double v)
{
    const double load_slope = (v >= b->vmin) ? -b->P / (v * v) : b->P / (b->vmin * b->vmin);
    return (bus_element_slope(b, v) - load_slope) / b->C;
}

void bus_jacobian(const BusAvg *b, const double x[], double J[])
{
    const int m = b->m, n = m + 1;
    for (int k = 0; k < n * n; k++) J[k] = 0.0;
    for (int j = 0; j < m; j++) arrow(b, x, j, &J[j * n + j], &J[j * n + m], &J[m * n + j]);
    J[m * n + m] = corner(b, x[m]);
}

int bus_equilibrium(BusAvg *b, double x[], double tol, int max_iter)
{
    const int m = b->m;
    double *f = malloc(((size_t)m + 1) * sizeof(double));
    if (!f) return -1;
    int status = -1;
    for (int it = 1; it <= max_iter; it++) {
        bus_avg_rhs(0.0, x, f, b);
        double num = -f[m], den = corner(b, x[m]);
        for (int j = 0; j < m; j++) {
            double diag, col, row;
            arrow(b, x, j, &diag, &col, &row);
            if (diag == 0.0) { free(f); return -1; }
            num += row * f[j] / diag;
            den -= row * col / diag;
        }
        const double dv = num / den;
        double worst = fabs(dv) / fmax(1.0, fabs(x[m] + dv));
        for (int j = 0; j < m; j++) {
            double diag, col, row;
            arrow(b, x, j, &diag, &col, &row);
            const double di = (-f[j] - col * dv) / diag;
            x[j] += di;
            worst = fmax(worst, fabs(di) / fmax(1.0, fabs(x[j])));
        }
        x[m] += dv;
        if (!isfinite(worst)) break;
        if (worst < tol) { status = it; break; }
    }
    free(f);
    return status;
}
