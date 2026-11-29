#ifndef MODEL_H
#define MODEL_H

typedef struct {
    double Vdc;  /* source voltage [V]          */
    double L;    /* coil inductance [H]         */
    double C;    /* capacitance [F]             */
    double P;    /* constant-power load [W]     */
    double D;    /* duty ratio: average of 1-u  */
} BoostParams;

int boost_averaged_rhs(double t, const double x[], double dxdt[], void *params);

#endif
