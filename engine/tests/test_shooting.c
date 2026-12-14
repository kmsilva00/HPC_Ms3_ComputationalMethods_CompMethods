#include <math.h>
#include <stdio.h>
#include "pwm.h"
#include "shooting.h"

int main(void)
{
    PwmBoost b;
    const BoostSwitchedParams p = {.Vdc = 24.0, .L = 470e-6, .C = 470e-6, .P = 150.0, .u = 1};
    if (pwm_init(&b, p, 20e3, 0.5, 100) != 0) return 1;
    Shooter s;
    if (shoot_init(&s, 2, pwm_period, &b) != 0) return 1;

    double x[2] = {6.25, 48.0};
    for (int it = 0; it < 20; it++) {
        const double g = shoot_residual(&s, x);
        printf("iter %d: i = %.10f, v = %.10f, |G| = %.3e\n", it, x[0], x[1], g);
        if (g < 1e-11) break;
        if (shoot_update(&s, x) != 0) return 1;
    }

    double Px[2], M[4];
    pwm_period(&b, x, Px);
    shoot_jacobian(&s, x, Px, M);
    const Floquet2 f = floquet_2x2(M, b.T);
    printf("\nmonodromy: trace = %.12f, det = %.12f, disc = %.3e\n", f.trace, f.det, f.disc);
    if (f.disc < 0.0) printf("|mu| = %.9f, theta = %.9f rad per period\n", f.r, f.theta);
    printf("growth = %.3f /s, frequency = %.3f Hz\n", f.growth, f.freq);

    double y[2] = {x[0], x[1]};
    for (int k = 0; k < 400; k++) pwm_period(&b, y, y);
    printf("\nafter 400 periods from the periodic start: i = %.6f, v = %.6f\n", y[0], y[1]);

    shoot_free(&s);
    pwm_free(&b);
    int fail = fabs(x[0] - 5.61133366) > 1e-6 || fabs(x[1] - 48.07751047) > 1e-6
            || fabs(f.growth - 69.27) > 0.05 || fabs(f.freq - 168.95) > 0.05;
    printf(fail ? "\nFAIL\n" : "\nall checks passed\n");
    return fail;
}
