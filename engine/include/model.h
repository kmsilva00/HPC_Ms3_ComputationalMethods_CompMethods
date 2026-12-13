#ifndef MODEL_H
#define MODEL_H

#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
    double Vdc;
    double L;
    double C;
    double P;
    double D;
    double vmin;
} BoostParams;

typedef struct {
    double Vdc;
    double L;
    double C;
    double P;
    int u;
    double vmin;
} BoostSwitchedParams;

double boost_load_current(double P, double vmin, double v);
int boost_averaged_rhs(double t, const double x[], double dxdt[], void *params);
int boost_switched_rhs(double t, const double x[], double dxdt[], void *params);

#ifdef __cplusplus
}
#endif

#endif
