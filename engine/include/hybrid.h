#ifndef HYBRID_H
#define HYBRID_H

#include "integrator.h"   /* rhs_fn */

#ifdef __cplusplus
extern "C" {
#endif

/* A hybrid system in the sense of Goebel, Sanfelice and Teel:
     flow map  f : how x moves between events      -> flow
     flow set  C : where flowing is allowed         -> guard(t, x) < 0
     jump set  D : where an event happens           -> guard(t, x) crosses 0
     jump map  g : what an event does               -> jump (change mode, may reset x)
   The current mode and all parameters live in ctx. The engine never looks inside ctx. */
typedef struct {
    int n;                                                        /* state size              */
    rhs_fn flow;                                                  /* f, called as flow(t, x, dxdt, ctx) */
    double (*guard)(double t, const double x[], const void *ctx); /* < 0 while flowing       */
    void   (*jump)(double t, double x[], void *ctx);              /* g                       */
    void *ctx;
} HybridSystem;

#ifdef __cplusplus
}
#endif

#endif
