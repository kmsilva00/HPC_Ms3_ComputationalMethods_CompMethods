#include <math.h>
#include <stdlib.h>
#include "shooting.h"

int shoot_init(Shooter *s, int n, period_fn map, void *ctx)
{
    s->n = n;
    s->map = map;
    s->ctx = ctx;
    s->buf = malloc((4 * (size_t)n + 2 * (size_t)n * n) * sizeof(double));
    if (!s->buf) return -1;
    s->Fx = s->buf;
    s->G  = s->Fx + n;
    s->xp = s->G + n;
    s->Pp = s->xp + n;
    s->M  = s->Pp + n;
    s->A  = s->M + n * n;
    return 0;
}

void shoot_free(Shooter *s)
{
    free(s->buf);
    s->buf = NULL;
}

double shoot_residual(Shooter *s, const double x[])
{
    s->map(s->ctx, x, s->Fx);
    double sum = 0.0;
    for (int j = 0; j < s->n; j++) {
        s->G[j] = s->Fx[j] - x[j];
        sum += s->G[j] * s->G[j];
    }
    return sqrt(sum);
}

void shoot_jacobian(Shooter *s, const double x[], const double Fx[], double M[])
{
    const int n = s->n;
    for (int j = 0; j < n; j++) {
        const double h = 1e-7 * fmax(1.0, fabs(x[j]));
        for (int k = 0; k < n; k++) s->xp[k] = x[k];
        s->xp[j] += h;
        s->map(s->ctx, s->xp, s->Pp);
        for (int i = 0; i < n; i++) M[i * n + j] = (s->Pp[i] - Fx[i]) / h;
    }
}

int solve_dense(int n, double A[], double b[])
{
    for (int k = 0; k < n; k++) {
        int p = k;
        for (int i = k + 1; i < n; i++)
            if (fabs(A[i * n + k]) > fabs(A[p * n + k])) p = i;
        if (A[p * n + k] == 0.0) return -1;
        if (p != k) {
            for (int j = 0; j < n; j++) { const double t = A[k * n + j]; A[k * n + j] = A[p * n + j]; A[p * n + j] = t; }
            const double t = b[k]; b[k] = b[p]; b[p] = t;
        }
        for (int i = k + 1; i < n; i++) {
            const double f = A[i * n + k] / A[k * n + k];
            for (int j = k; j < n; j++) A[i * n + j] -= f * A[k * n + j];
            b[i] -= f * b[k];
        }
    }
    for (int k = n - 1; k >= 0; k--) {
        double sum = b[k];
        for (int j = k + 1; j < n; j++) sum -= A[k * n + j] * b[j];
        b[k] = sum / A[k * n + k];
    }
    return 0;
}

int shoot_update(Shooter *s, double x[])
{
    const int n = s->n;
    shoot_jacobian(s, x, s->Fx, s->M);
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) s->A[i * n + j] = s->M[i * n + j] - (i == j ? 1.0 : 0.0);
        s->G[i] = -s->G[i];
    }
    if (solve_dense(n, s->A, s->G) != 0) return -1;
    for (int j = 0; j < n; j++) x[j] += s->G[j];
    return 0;
}

Floquet2 floquet_2x2(const double M[4], double T)
{
    Floquet2 f;
    f.trace = M[0] + M[3];
    f.det = M[0] * M[3] - M[1] * M[2];
    f.disc = f.trace * f.trace / 4.0 - f.det;
    if (f.disc < 0.0) {
        f.r = sqrt(f.det);
        f.theta = atan2(sqrt(-f.disc), f.trace / 2.0);
    } else {
        f.r = fabs(f.trace / 2.0) + sqrt(f.disc);
        f.theta = 0.0;
    }
    f.growth = log(f.r) / T;
    f.freq = f.theta / (2.0 * acos(-1.0) * T);
    return f;
}
