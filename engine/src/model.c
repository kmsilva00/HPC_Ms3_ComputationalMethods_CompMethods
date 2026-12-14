#include "model.h"

double boost_load_current(double P, double vmin, double v)
{
    if (v >= vmin) return P / v;
    return v * P / (vmin * vmin);
}

int boost_averaged_rhs(double t, const double x[], double dxdt[], void *params)
{
    (void)t;
    const BoostParams *p = (const BoostParams *)params;
    const double iL = x[0], vC = x[1];
    dxdt[0] = (p->Vdc - p->D * vC) / p->L;
    dxdt[1] = (p->D * iL - boost_load_current(p->P, p->vmin, vC)) / p->C;
    return 0;
}

int boost_switched_rhs(double t, const double x[], double dxdt[], void *params)
{
    (void)t;
    const BoostSwitchedParams *p = (const BoostSwitchedParams *)params;
    const double iL = x[0], vC = x[1];
    const double s = 1.0 - p->u;
    dxdt[0] = (p->Vdc - s * vC) / p->L;
    dxdt[1] = (s * iL - boost_load_current(p->P, p->vmin, vC)) / p->C;
    return 0;
}
