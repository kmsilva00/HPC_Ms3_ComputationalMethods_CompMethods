#ifndef PWM_H
#define PWM_H

#include "model.h"
#include "integrator.h"

#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
    BoostSwitchedParams p;
    int N;
    int N1;
    double T;
    double dt;
    RK4Work w;
} PwmBoost;

int  pwm_init(PwmBoost *b, BoostSwitchedParams p, double fs, double D, int N);
void pwm_free(PwmBoost *b);
void pwm_period(void *ctx, const double in[], double out[]);

#ifdef __cplusplus
}
#endif

#endif
