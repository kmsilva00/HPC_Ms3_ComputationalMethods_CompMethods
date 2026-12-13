#ifndef SMC_H
#define SMC_H

#include "model.h"
#include "hybrid.h"

#ifdef __cplusplus
extern "C" {
#endif

typedef enum { SMC_ON, SMC_OFF, SMC_SLIDE } SmcMode;
typedef enum { SMC_LINEAR, SMC_CURVED } SmcSurface;

typedef struct {
    BoostSwitchedParams p;
    double I0;
    double Vref;
    double Gd;
    double Ki;
    SmcSurface surface;
    SmcMode mode;
} SmcCtl;

void   smc_system(HybridSystem *hs, SmcCtl *c);
double smc_iref(const SmcCtl *c, const double x[]);
double smc_s(const SmcCtl *c, const double x[]);
void   smc_slopes(const SmcCtl *c, const double x[], double *ds_on, double *ds_off);
double smc_w_eq(const SmcCtl *c, const double x[]);
SmcMode smc_decide(const SmcCtl *c, const double x[]);
double smc_predicted_rate(const SmcCtl *c);
const char *smc_mode_name(SmcMode m);

#ifdef __cplusplus
}
#endif

#endif
