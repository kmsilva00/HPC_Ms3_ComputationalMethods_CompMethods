#ifndef DROOP_SCENARIO_H
#define DROOP_SCENARIO_H

#include <math.h>
#include "model.h"

#define DROOP_LOAD_STEP_TIME 123.4e-6
#define DROOP_LOAD_STEP_POWER(n) (72.5 * (n))

static void droop_converter(int i, int heterogeneous, double *Vdc, double *L,
                            double *current, double *resistance)
{
    double variation = heterogeneous ? 0.01 * (i % 16 - 7) : 0.0;
    if (heterogeneous && i >= 16) variation += 0.005 * sin((double)i);
    *Vdc = (i % 2 == 0 ? 36.0 : 28.0) * (1.0 + variation);
    *L = 400e-6 * (1.0 + variation);
    *current = (i % 2 == 0 ? 4.43 : 4.64) + variation;
    *resistance = (i % 2 == 0 ? 0.4 : 0.3) * (1.0 + variation);
}

#endif
