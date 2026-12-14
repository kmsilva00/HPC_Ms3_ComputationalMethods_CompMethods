#ifndef SHOOTING_H
#define SHOOTING_H

#ifdef __cplusplus
extern "C" {
#endif

typedef void (*period_fn)(void *ctx, const double in[], double out[]);

typedef struct {
    int n;
    period_fn map;
    void *ctx;
    double *buf;
    double *Fx, *G, *xp, *Pp, *M, *A;
} Shooter;

typedef struct {
    double trace, det, disc;
    double r, theta;
    double growth, freq;
} Floquet2;

int    shoot_init(Shooter *s, int n, period_fn map, void *ctx);
void   shoot_free(Shooter *s);
double shoot_residual(Shooter *s, const double x[]);
void   shoot_jacobian(Shooter *s, const double x[], const double Fx[], double M[]);
int    shoot_update(Shooter *s, double x[]);
int    solve_dense(int n, double A[], double b[]);
Floquet2 floquet_2x2(const double M[4], double T);

#ifdef __cplusplus
}
#endif

#endif
