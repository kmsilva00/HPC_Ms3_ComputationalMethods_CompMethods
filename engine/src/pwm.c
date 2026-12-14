#include <math.h>
#include "pwm.h"

int pwm_init(PwmBoost *b, BoostSwitchedParams p, double fs, double D, int N)
{
    b->p = p;
    b->N = N;
    b->N1 = (int)lround((1.0 - D) * N);
    b->T = 1.0 / fs;
    b->dt = 1.0 / (fs * N);
    return rk4_work_alloc(&b->w, 2);
}

void pwm_free(PwmBoost *b)
{
    rk4_work_free(&b->w);
}

void pwm_period(void *ctx, const double in[], double out[])
{
    PwmBoost *b = ctx;
    out[0] = in[0];
    out[1] = in[1];
    double t = 0.0;
    for (int k = 0; k < b->N; k++) {
        b->p.u = (k < b->N1) ? 1 : 0;
        rk4_step(boost_switched_rhs, t, out, b->dt, &b->p, &b->w);
        t += b->dt;
    }
}
