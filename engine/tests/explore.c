#include <stdio.h>
#include "model.h"
#include "integrator.h"
#include <math.h>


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



    const double i_ss = s1[0], v_ss = s1[1];      /* steady point from prev stp */
    double y[2] = {i_ss, v_ss + 0.01};            /* 0.01 V too high */
    printf("\nstep 5: start 0.01 V above the steady point\n");
    printf("period   current error    voltage error    error size\n");
    const double size0 = 0.01;
    double size = size0;
    for (int k = 1; k <= 400; k++) {
        period_map(&c, y, y);
        const double di = y[0] - i_ss;
        const double dv = y[1] - v_ss;

        size = sqrt(di * di + dv * dv);
        if (k <= 3 || k % 30 == 0)
            printf("%4d   %+12.6f A   %+12.6f V   %10.6f\n", k, di, dv, size);
    }
    printf("growth per period = (size after 400 / size at start)^(1/400) = %.6f\n",
           pow(size / size0, 1.0 / 400));


    double q0[2] = {i_ss, v_ss},         f0[2];
    double qa[2] = {i_ss + nudge, v_ss}, fa[2];
    double qb[2] = {i_ss, v_ss + nudge}, fb[2];
    period_map(&c, q0, f0);
    period_map(&c, qa, fa);
    period_map(&c, qb, fb);
    const double m00 = (fa[0] - f0[0]) / nudge, m01 = (fb[0] - f0[0]) / nudge;
    const double m10 = (fa[1] - f0[1]) / nudge, m11 = (fb[1] - f0[1]) / nudge;
    printf("\nstep 6: four numbers at the steady point\n");
    printf("  M = [ %+.6f  %+.6f ]\n      [ %+.6f  %+.6f ]\n", m00, m01, m10, m11);
    printf("  check: M times the start error (0, 0.01) = (%+.6f, %+.6f)\n", m01 * 0.01, m11 * 0.01);

    const double detM  = m00 * m11 - m01 * m10;
    const double tr    = m00 + m11;
    const double r     = sqrt(detM);
    const double theta = acos(tr / (2.0 * r));
    printf("  det = %.6f, trace = %.6f\n", detM, tr);
    printf("  stretch per period r = %.6f, turn per period theta = %.6f rad\n", r, theta);
    printf("  growth = %.2f per second, oscillation = %.2f Hz\n",
           log(r) / 50e-6, theta / (2.0 * acos(-1.0) * 50e-6));


    rk4_work_free(&c.w);
    return 0;
}
