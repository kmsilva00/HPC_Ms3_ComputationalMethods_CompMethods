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
