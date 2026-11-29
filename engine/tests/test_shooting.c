#include <math.h>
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

static void period_jacobian(PeriodCtx *c, const double x[2], const double Fx[2], double M[2][2])
{
    for (int j = 0; j < 2; j++) {
        const double h = 1e-7 * fmax(1.0, fabs(x[j]));
        double xp[2] = {x[0], x[1]};
        xp[j] += h;                       /* nudge component j only */
        double Pp[2];
        period_map(c, xp, Pp);
        for (int i = 0; i < 2; i++) {
	    M[i][j] = (Pp[i] - Fx[i])/h; 
        }
    }
}

int main(void)
{
    PeriodCtx c = {.p = {.Vdc = 24.0, .L = 470e-6, .C = 470e-6, .P = 150.0, .u = 1}};
    const double fs = 20e3, D = 0.5, T = 1.0 / fs;
    c.N = 100;
    c.N1 = (int)lround((1.0 - D) * c.N);
    c.dt = T / c.N;
    if (rk4_work_alloc(&c.w, 2) != 0) return 1;

    double x[2] = {6.25, 48.0};
    double M[2][2];
    for (int it = 0; it < 20; it++) {
        double Px[2];
        period_map(&c, x, Px);
        const double G0 = Px[0] - x[0], G1 = Px[1] - x[1];
        printf("iter %d: i = %.10f, v = %.10f, |G| = %.3e\n", it, x[0], x[1], hypot(G0, G1));
        if (hypot(G0, G1) < 1e-11) break;

        period_jacobian(&c, x, Px, M);
        const double a = M[0][0] - 1.0, b = M[0][1];
        const double cc = M[1][0], d = M[1][1] - 1.0;
        const double det = a * d - b * cc;
	const double dx0 = (-G0*d+b*G1) / det;
	const double dx1 =(-a*G1+cc*G0) / det;
        x[0] += dx0;
        x[1] += dx1;
    }

    double Px[2];
    period_map(&c, x, Px);
    period_jacobian(&c, x, Px, M);
    const double tr  = M[0][0] + M[1][1];
    const double dtm = M[0][0] * M[1][1] - M[0][1] * M[1][0];
    const double disc = tr * tr / 4.0 - dtm;
    printf("\nmonodromy: trace = %.12f, det = %.12f, disc = %.3e\n", tr, dtm, disc);
    double growth = 0.0, freq = 0.0;
    if (disc < 0.0) {                     /* complex pair mu = r e^{+-i theta} */
        const double r = sqrt(dtm);
        const double theta = atan2(sqrt(-disc), tr / 2.0);
        printf("|mu| = %.9f, theta = %.9f rad per period\n", r, theta);
	growth = log(r) / T;
	freq = theta / (2.0* acos(-1.0) *T); // use acos(-1.0) because has no pi

    }
    printf("growth = %.3f /s, frequency = %.3f Hz\n", growth, freq);

    double y[2] = {x[0], x[1]};
    for (int k = 0; k < 400; k++) period_map(&c, y, y);
    printf("\nafter 400 periods from the periodic start: i = %.6f, v = %.6f\n", y[0], y[1]);

    rk4_work_free(&c.w);
    int fail = fabs(x[0] - 5.61133366) > 1e-6 || fabs(x[1] - 48.07751047) > 1e-6
            || fabs(growth - 69.27) > 0.05 || fabs(freq - 168.95) > 0.05;
    printf(fail ? "\nFAIL\n" : "\nall checks passed\n");
    return fail;
}
