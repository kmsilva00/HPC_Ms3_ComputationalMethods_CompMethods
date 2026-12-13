#ifndef MODEL_H
#define MODEL_H

#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
    double Vdc;  /* source voltage [V]          */
    double L;    /* coil inductance [H]         */
    double C;    /* capacitance [F]             */
    double P;    /* constant-power load [W]     */
    double D;    /* duty ratio: average of 1-u  */
} BoostParams;



typedef struct {
    double Vdc, L, C, P;  /* same meaningas above */
    int u;                /* switch: 1 = coil to ground, 0 = coil to C */
} BoostSwitchedParams;

int boost_switched_rhs(double t, const double x[], double dxdt[], void *params);
int boost_averaged_rhs(double t, const double x[], double dxdt[], void *params);

#ifdef __cplusplus
}
#endif

#endif
