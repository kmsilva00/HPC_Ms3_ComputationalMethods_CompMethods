#ifndef MODEL_H
#define MODEL_H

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

#define MAX_CONVERTERS 16

typedef struct {
    int n;
    double Vdc[MAX_CONVERTERS], L[MAX_CONVERTERS];
    double C, P;
    int u[MAX_CONVERTERS];
} ConverterBusParams;

typedef ConverterBusParams BoostBusParams;
typedef ConverterBusParams BuckBoostBusParams;

typedef struct {
    BuckBoostBusParams bus;
    double duty[MAX_CONVERTERS];
} BuckBoostAveragedParams;

typedef struct {
    int n;
    double *Vdc, *L;
    double C, P;
    int *u;
} BuckBoostDroopParams;

/* State: n inductor currents followed by the shared bus voltage. */
int boost_bus_rhs(double t, const double x[], double dxdt[], void *params);
int buck_boost_bus_rhs(double t, const double x[], double dxdt[], void *params);
/* duty is the fraction of time the switch is on, as in paper 3. */
int buck_boost_averaged_rhs(double t, const double x[], double dxdt[], void *params);
int buck_boost_droop_rhs(double t, const double x[], double dxdt[], void *params);

#endif
