#include <stdio.h>
#include "model.h"
#include "integrator.h"

typedef struct {
    BoostSwitchedParams p;
    int N, N1;
    double dt;
    RK4Work w;
} PeriodCtx;

static void period_map(PeriodCtx *c, const double in[2], double out[2])
{
    out[0] = in[0];
    out[1] = in[1];
    double t = 0.0;
    for (int k = 0; k < c->N; k++) {
        c->p.u = (k < c->N1) ? 1 : 0;
        rk4_step(boost_switched_rhs, t, out, c->dt, &c->p, &c->w);
        t += c->dt;
    }
}

static void watch(PeriodCtx *c, double i0, double v0)
{
    double x[2] = {i0, v0};
    printf("start        : i = %.6f A, v = %.6f V\n", x[0], x[1]);
    for (int k = 1; k <= 5; k++) {
        period_map(c,x,x);
        printf("after %d x 50us: i = %.6f A, v = %.6f V\n", k, x[0], x[1]);
    }
    printf("\n");
}

int main(void)
{
    PeriodCtx c = {.p = {.Vdc = 24.0, .L = 470e-6, .C = 470e-6, .P = 150.0, .u = 1},
                   .N = 100, .N1 = 50, .dt = 50e-6 / 100};
    if (rk4_work_alloc(&c.w, 2) != 0) return 1;

    watch(&c, 6.25, 48.0);              /* the middle of the ripple */
    watch(&c, 5.61133366, 48.07751047); /* the point test_shooting found */

    const double nudge = 0.001;
    double s0[2] = {6.25, 48.0},         e0[2];   /* original start   */
    double sa[2] = {6.25 + nudge, 48.0}, ea[2];   /* a bit more current */
    double sb[2] = {6.25, 48.0 + nudge}, eb[2];   /* a bit more voltage */
    period_map(&c, s0, e0);
    period_map(&c, sa, ea);
    period_map(&c, sb, eb);

    printf("end from original start : i = %.6f, v = %.6f\n", e0[0], e0[1]);
    printf("end with +0.001 A start : i = %.6f, v = %.6f\n", ea[0], ea[1]);
    printf("end with +0.001 V start : i = %.6f, v = %.6f\n", eb[0], eb[1]);

    const double di_per_dA = (ea[0] - e0[0]) / nudge;
    const double dv_per_dA = (ea[1] - e0[1]) / nudge;
    const double di_per_dV = (eb[0] - e0[0]) / nudge;
    const double dv_per_dV = (eb[1] - e0[1]) / nudge;


    printf("\nend change per unit of start change:\n");
    printf("  current +1 A -> end current %+.6f A, end voltage %+.6f V\n", di_per_dA, dv_per_dA);
    printf("  voltage +1 V -> end current %+.6f A, end voltage %+.6f V\n", di_per_dV, dv_per_dV);

    const double G0 = e0[0] - s0[0];
    const double G1 = e0[1] - s0[1];
    printf("\nmiss from the original start: %+.6f A, %+.6f V\n", G0, G1);

    const double a  = di_per_dA - 1.0, b = di_per_dV;
    const double cc = dv_per_dA,       d = dv_per_dV - 1.0;

    const double det = a * d - b * cc;
    const double move_i = (-G0 * d + b * G1) / det;
    const double move_v = (-a * G1 + cc * G0) / det;
    printf("move the start by        : %+.6f A, %+.6f V\n", move_i, move_v);

    double s1[2] = {s0[0] + move_i, s0[1] + move_v}, e1[2];
    period_map(&c, s1, e1);
    printf("new start                : i = %.6f, v = %.6f\n", s1[0], s1[1]);
    printf("miss from the new start  : %+.2e A, %+.2e V\n", e1[0] - s1[0], e1[1] - s1[1]);



    rk4_work_free(&c.w);
    return 0;
}
