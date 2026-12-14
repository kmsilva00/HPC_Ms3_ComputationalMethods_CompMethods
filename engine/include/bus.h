#ifndef BUS_H
#define BUS_H

#ifdef __cplusplus
extern "C" {
#endif

typedef enum { CONV_BOOST, CONV_BUCKBOOST } ConvType;

typedef struct {
    ConvType type;
    double E;
    double L;
    double kOL;
    double Rd;
} BusConv;

typedef struct {
    int m;
    const BusConv *conv;
    double C;
    double P;
    double vmin;
    double G_load;
    double I_load;
    double P_src;
    double E_s;
    double G_s;
} BusAvg;

void   bus_spread(BusConv conv[], int m, ConvType type, double E_first, double E_last,
                  double Rd_first, double Rd_last, double L, double Vnl);
double bus_duty(const BusConv *c, double i);
double bus_rest_duty(const BusConv *c, double v);
double bus_rest_current(const BusConv *c, double v);
double bus_rest_power(const BusAvg *b, double v);
double bus_element_current(const BusAvg *b, double v);
double bus_element_slope(const BusAvg *b, double v);
int    bus_avg_rhs(double t, const double x[], double dxdt[], void *ctx);
void   bus_jacobian(const BusAvg *b, const double x[], double J[]);
int    bus_equilibrium(BusAvg *b, double x[], double tol, int max_iter);

#ifdef __cplusplus
}
#endif

#endif
