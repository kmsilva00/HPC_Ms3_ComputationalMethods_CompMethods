#include <stddef.h>
#include "model.h"

int boost_averaged_rhs(double t, const double x[], double dxdt[], void *params){
	(void)t;
	const BoostParams *p =(const BoostParams *)params;

	const double iL = x[0];
	const double vC = x[1];

	dxdt[0] = (p->Vdc - p->D * vC) / p->L;
	dxdt[1] = (p->D * iL - p->P / vC) / p->C;
	return 0;
}


int boost_switched_rhs(double t, const double x[], double dxdt[], void *params){
        (void)t;
        const BoostSwitchedParams *p =(const BoostSwitchedParams *)params;

        const double iL = x[0];
        const double vC = x[1];

	const double s = 1.0 - p->u;
        dxdt[0] = (p->Vdc - s * vC) / p->L;
        dxdt[1] = (s * iL - p->P / vC) / p->C;
        return 0;
}

int boost_bus_rhs(double t, const double x[], double dxdt[], void *params)
{
    (void)t;
    const BoostBusParams *p = params;
    const double v = x[p->n];
    double bus_current = -p->P / v;
    for (int i = 0; i < p->n; i++) {
        const double s = 1.0 - p->u[i];
        dxdt[i] = (p->Vdc[i] - s * v) / p->L[i];
        bus_current += s * x[i];
    }
    dxdt[p->n] = bus_current / p->C;
    return 0;
}

static void buck_boost_rhs(const double x[], double dxdt[],
                           int n, const double Vdc[], const double L[],
                           double C, double P, const double duty[], const int u[])
{
    const double v = x[n];
    double bus_current = -P / v;
    for (int i = 0; i < n; i++) {
        const double on = duty ? duty[i] : u[i];
        const double off = 1.0 - on;
        dxdt[i] = (on * Vdc[i] - off * v) / L[i];
        bus_current += off * x[i];
    }
    dxdt[n] = bus_current / C;
}

int buck_boost_bus_rhs(double t, const double x[], double dxdt[], void *params)
{
    (void)t;
    const BuckBoostBusParams *p = params;
    buck_boost_rhs(x, dxdt, p->n, p->Vdc, p->L, p->C, p->P, NULL, p->u);
    return 0;
}

int buck_boost_averaged_rhs(double t, const double x[], double dxdt[], void *params)
{
    (void)t;
    const BuckBoostAveragedParams *p = params;
    buck_boost_rhs(x, dxdt, p->bus.n, p->bus.Vdc, p->bus.L,
                   p->bus.C, p->bus.P, p->duty, NULL);
    return 0;
}

int buck_boost_droop_rhs(double t, const double x[], double dxdt[], void *params)
{
    (void)t;
    const BuckBoostDroopParams *p = params;
    buck_boost_rhs(x, dxdt, p->n, p->Vdc, p->L, p->C, p->P, NULL, p->u);
    return 0;
}
