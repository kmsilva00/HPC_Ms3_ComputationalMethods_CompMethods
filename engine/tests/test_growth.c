#include <math.h>
#include <stdio.h>
#include "model.h"
#include "integrator.h"

#define MAXPEAKS 64

int main(void)
{
    BoostParams p = {.Vdc = 24.0, .L = 470e-6, .C = 470e-6, .P = 150.0, .D = 0.5};
    const double v_rest = p.Vdc / p.D;            /* 48 V   */
    const double i_rest = p.P / p.Vdc;            /* 6.25 A */
    const double dt = 0.5e-6, t_end = 0.040;      /* 0.5 us steps for 40 ms */
    const long steps = lround(t_end / dt);


    double x[2] = {i_rest, v_rest + 0.05};
    double t = 0.0;
    RK4Work w;
    if(rk4_work_alloc(&w,2) !=0)return 1;

    double tp[MAXPEAKS], ap[MAXPEAKS];
    int npk = 0;
    double d_prev2 = 0.0, d_prev1 = x[1] - v_rest;
    for (long k = 0; k < steps; k++) {
        rk4_step(boost_averaged_rhs,t,x,dt,&p,&w);
	t += dt;
        double d = x[1] - v_rest;                 /* voltage deviation from rest */
        if (k >= 1 && d_prev1 > d_prev2 && d_prev1 > d && d_prev1 > 0 && npk < MAXPEAKS) {
            tp[npk] = t - dt;
            ap[npk] = d_prev1;
            npk++;
        }
        d_prev2 = d_prev1;
        d_prev1 = d;
    }
    rk4_work_free(&w);

    double st = 0, sy = 0, stt = 0, sty = 0;
    for (int j = 0; j < npk; j++) {
        double y = log(ap[j]);
        st += tp[j]; sy += y; stt += tp[j] * tp[j]; sty += tp[j] * y;
    }
    double growth = (npk * sty - st * sy) / (npk * stt - st * st);
    double freq = (npk - 1) / (tp[npk - 1] - tp[0]);

    printf("peaks found        : %d (last one %.3f V above rest)\n", npk, ap[npk - 1]);
    printf("growth rate        : %8.3f /s   (prediction 69.260)\n", growth);
    printf("oscillation freq.  : %8.3f Hz   (prediction 168.955)\n", freq);
    int fails = (fabs(growth - 69.26) > 0.5) + (fabs(freq - 168.955) > 0.5);
    printf(fails ? "\n%d check(s) failed\n" : "\nall checks passed\n", fails);
    return fails ? 1 : 0;
}
