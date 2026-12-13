#ifndef SIMULATION_H
#define SIMULATION_H

#include "integrator.h"
#include "model.h"

typedef struct {
    BoostSwitchedParams model;
    double x[2];
    double t, max_step;
    double period, duty, next_switch;
    unsigned long long cycle;
    RK4Work work;
} BoostSimulation;

/* duty is the fraction of each period for which u = 1. */
int boost_simulation_init(BoostSimulation *sim, BoostSwitchedParams model,
                          const double x[2], double period, double duty,
                          double max_step);
int boost_simulation_advance(BoostSimulation *sim, double end_time);
void boost_simulation_free(BoostSimulation *sim);

typedef struct {
    /* sigma = i - current_bias + gain * (v - voltage_ref) */
    double voltage_ref, current_bias, gain, hysteresis;
} ConverterSlidingControl;

typedef ConverterSlidingControl BoostSlidingControl;
typedef ConverterSlidingControl BuckBoostSlidingControl;

typedef struct {
    ConverterBusParams model;
    ConverterSlidingControl control[MAX_CONVERTERS];
    double x[MAX_CONVERTERS + 1], t, max_step, event_tolerance;
    rhs_fn rhs;
    RK4Work work;
} ConverterBusSimulation;

typedef ConverterBusSimulation BoostBusSimulation;
typedef ConverterBusSimulation BuckBoostBusSimulation;

int boost_bus_simulation_init(BoostBusSimulation *sim, BoostBusParams model,
                              const BoostSlidingControl control[], const double x[],
                              double max_step, double event_tolerance);
int boost_bus_simulation_advance(BoostBusSimulation *sim, double end_time);
void boost_bus_simulation_free(BoostBusSimulation *sim);

int buck_boost_bus_simulation_init(BuckBoostBusSimulation *sim, BuckBoostBusParams model,
                                   const BuckBoostSlidingControl control[], const double x[],
                                   double max_step, double event_tolerance);
int buck_boost_bus_simulation_advance(BuckBoostBusSimulation *sim, double end_time);
void buck_boost_bus_simulation_free(BuckBoostBusSimulation *sim);

typedef struct {
    BuckBoostDroopParams model;
    double *x, *trial, t, max_step, period, next_period;
    double no_load_voltage, *resistance, *duty, *next_off;
    unsigned long long cycle;
    RK4Work work;
} BuckBoostDroopSimulation;

int buck_boost_droop_init(BuckBoostDroopSimulation *sim, BuckBoostBusParams model,
                          const double x[], double no_load_voltage,
                          const double resistance[], double period, double max_step);
/* Copies Vdc, L, x and resistance; switch states are initialized from droop. */
int buck_boost_droop_init_dynamic(BuckBoostDroopSimulation *sim, BuckBoostDroopParams model,
                                  const double x[], double no_load_voltage,
                                  const double resistance[], double period, double max_step);
int buck_boost_droop_advance(BuckBoostDroopSimulation *sim, double end_time);
void buck_boost_droop_free(BuckBoostDroopSimulation *sim);

#endif