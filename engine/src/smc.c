#include <math.h>
#include "smc.h"

static double droop(const SmcCtl *c, const double x[])
{
    return c->I0 + c->Gd * (c->Vref - x[1]) + c->Ki * x[2];
}

double smc_iref(const SmcCtl *c, const double x[])
{
    const double r = droop(c, x);
    return (c->surface == SMC_CURVED) ? x[1] / c->Vref * r : r;
}

double smc_s(const SmcCtl *c, const double x[])
{
    return x[0] - smc_iref(c, x);
}

static void iref_gradient(const SmcCtl *c, const double x[], double *a, double *b)
{
    if (c->surface == SMC_CURVED) {
        *a = droop(c, x) / c->Vref - x[1] / c->Vref * c->Gd;
        *b = x[1] / c->Vref * c->Ki;
    } else {
        *a = -c->Gd;
        *b = c->Ki;
    }
}

static void parts(const SmcCtl *c, const double x[], double *A, double *B)
{
    double a, b;
    iref_gradient(c, x, &a, &b);
    const double E = c->p.Vdc, L = c->p.L, C = c->p.C;
    const double iload = boost_load_current(c->p.P, c->p.vmin, x[1]);
    *A = E / L + a * iload / C - b * (c->Vref - x[1]);
    *B = -x[1] / L - a * x[0] / C;
}

void smc_slopes(const SmcCtl *c, const double x[], double *ds_on, double *ds_off)
{
    double A, B;
    parts(c, x, &A, &B);
    *ds_on = A;
    *ds_off = A + B;
}

double smc_w_eq(const SmcCtl *c, const double x[])
{
    double A, B;
    parts(c, x, &A, &B);
    return -A / B;
}

SmcMode smc_decide(const SmcCtl *c, const double x[])
{
    double on, off;
    smc_slopes(c, x, &on, &off);
    if (on > 0.0 && off < 0.0) return SMC_SLIDE;
    return (c->mode == SMC_ON) ? SMC_OFF : SMC_ON;
}

double smc_predicted_rate(const SmcCtl *c)
{
    const double x[3] = {c->I0, c->Vref, 0.0};
    double a, b;
    iref_gradient(c, x, &a, &b);
    const double E = c->p.Vdc, L = c->p.L, C = c->p.C;
    return -E * a / (C * c->Vref + L * c->I0 * a);
}

const char *smc_mode_name(SmcMode m)
{
    return m == SMC_ON ? "u=1  " : m == SMC_OFF ? "u=0  " : "SLIDE";
}

static int flow(double t, const double x[], double dxdt[], void *ctx)
{
    (void)t;
    const SmcCtl *c = ctx;
    const double w = (c->mode == SMC_SLIDE) ? smc_w_eq(c, x) : (c->mode == SMC_OFF ? 1.0 : 0.0);
    dxdt[0] = (c->p.Vdc - w * x[1]) / c->p.L;
    dxdt[1] = (w * x[0] - boost_load_current(c->p.P, c->p.vmin, x[1])) / c->p.C;
    dxdt[2] = c->Vref - x[1];
    return 0;
}

static double guard(double t, const double x[], const void *ctx)
{
    (void)t;
    const SmcCtl *c = ctx;
    if (c->mode == SMC_ON)  return  smc_s(c, x);
    if (c->mode == SMC_OFF) return -smc_s(c, x);
    const double w = smc_w_eq(c, x);
    return -fmin(w, 1.0 - w);
}

static void jump(double t, double x[], void *ctx)
{
    (void)t;
    SmcCtl *c = ctx;
    if (c->mode == SMC_SLIDE) {
        c->mode = (smc_w_eq(c, x) <= 0.5) ? SMC_ON : SMC_OFF;
        return;
    }
    c->mode = smc_decide(c, x);
    if (c->mode == SMC_SLIDE) x[0] = smc_iref(c, x);
}

void smc_system(HybridSystem *hs, SmcCtl *c)
{
    hs->n = 3;
    hs->flow = flow;
    hs->guard = guard;
    hs->jump = jump;
    hs->ctx = c;
}
