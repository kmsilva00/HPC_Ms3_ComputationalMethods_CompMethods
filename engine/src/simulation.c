#include <math.h>
#include <limits.h>
#include <stdlib.h>
#include <string.h>
#include "simulation.h"

int boost_simulation_init(BoostSimulation *sim, BoostSwitchedParams model,
                          const double x[2], double period, double duty,
                          double max_step)
{
    if (!isfinite(model.Vdc) || !isfinite(model.L) || model.L <= 0.0 ||
        !isfinite(model.C) || model.C <= 0.0 || !isfinite(model.P) ||
        !isfinite(x[0]) || !isfinite(x[1]) || x[1] <= 0.0 ||
        !isfinite(period) || period <= 0.0 || !isfinite(duty) ||
        duty < 0.0 || duty > 1.0 || !isfinite(max_step) || max_step <= 0.0)
        return -1;

    sim->model = model;
    sim->model.u = duty > 0.0;
    sim->x[0] = x[0];
    sim->x[1] = x[1];
    sim->t = 0.0;
    sim->period = period;
    sim->duty = duty;
    sim->max_step = max_step;
    sim->cycle = 0;
    sim->next_switch = (duty == 0.0 || duty == 1.0) ? INFINITY : duty * period;
    return rk4_work_alloc(&sim->work, 2);
}

int boost_simulation_advance(BoostSimulation *sim, double end_time)
{
    if (!isfinite(end_time) || end_time < sim->t) return -1;

    while (sim->t < end_time) {
        double next = fmin(end_time, fmin(sim->t + sim->max_step, sim->next_switch));
        if (next <= sim->t) return -1;

        double x[2] = {sim->x[0], sim->x[1]};
        rk4_step(boost_switched_rhs, sim->t, x, next - sim->t, &sim->model, &sim->work);
        if (!isfinite(x[0]) || !isfinite(x[1]) || x[1] <= 0.0) return -1;
        sim->x[0] = x[0];
        sim->x[1] = x[1];
        sim->t = next;

        if (sim->t == sim->next_switch) {
            sim->model.u = !sim->model.u;
            if (sim->model.u) {
                sim->cycle++;
                sim->next_switch = (double)sim->cycle * sim->period + sim->duty * sim->period;
            } else {
                sim->next_switch = (double)(sim->cycle + 1) * sim->period;
            }
        }
    }
    return 0;
}

void boost_simulation_free(BoostSimulation *sim)
{
    rk4_work_free(&sim->work);
}

static double sliding_surface(const ConverterBusSimulation *sim, int i, const double x[])
{
    const ConverterSlidingControl *c = &sim->control[i];
    return x[i] - c->current_bias + c->gain * (x[sim->model.n] - c->voltage_ref);
}

static double sliding_guard(const ConverterBusSimulation *sim, int i, const double x[])
{
    double surface = sliding_surface(sim, i, x);
    return (sim->model.u[i] ? surface : -surface) - sim->control[i].hysteresis;
}

static int bus_simulation_init(ConverterBusSimulation *sim, ConverterBusParams model,
                               const ConverterSlidingControl control[], const double x[],
                               double max_step, double event_tolerance, rhs_fn rhs)
{
    if (model.n < 1 || model.n > MAX_CONVERTERS || !isfinite(model.C) || model.C <= 0.0 ||
        !isfinite(model.P) || !isfinite(x[model.n]) || x[model.n] <= 0.0 ||
        !isfinite(max_step) || max_step <= 0.0 || !isfinite(event_tolerance) ||
        event_tolerance <= 0.0 || event_tolerance >= max_step)
        return -1;
    for (int i = 0; i < model.n; i++) {
        if (!isfinite(model.Vdc[i]) || !isfinite(model.L[i]) || model.L[i] <= 0.0 ||
            !isfinite(x[i]) || !isfinite(control[i].voltage_ref) ||
            !isfinite(control[i].current_bias) || !isfinite(control[i].gain) ||
            !isfinite(control[i].hysteresis) || control[i].hysteresis <= 0.0)
            return -1;
    }

    sim->model = model;
    sim->rhs = rhs;
    sim->t = 0.0;
    sim->max_step = max_step;
    sim->event_tolerance = event_tolerance;
    for (int i = 0; i <= model.n; i++) sim->x[i] = x[i];
    for (int i = 0; i < model.n; i++) {
        sim->control[i] = control[i];
        sim->model.u[i] = sliding_surface(sim, i, sim->x) <= 0.0;
    }
    return rk4_work_alloc(&sim->work, model.n + 1);
}

static int bus_simulation_advance(ConverterBusSimulation *sim, double end_time)
{
    if (!isfinite(end_time) || end_time < sim->t) return -1;

    while (sim->t < end_time) {
        for (int i = 0; i < sim->model.n; i++) {
            if (sliding_guard(sim, i, sim->x) >= 0.0)
                sim->model.u[i] = !sim->model.u[i];
        }

        double h = fmin(sim->max_step, end_time - sim->t);
        double trial[MAX_CONVERTERS + 1];
        for (int i = 0; i <= sim->model.n; i++) trial[i] = sim->x[i];
        rk4_step(sim->rhs, sim->t, trial, h, &sim->model, &sim->work);
        for (int i = 0; i <= sim->model.n; i++)
            if (!isfinite(trial[i])) return -1;
        if (trial[sim->model.n] <= 0.0) return -1;

        double first = h;
        int event = -1;
        for (int i = 0; i < sim->model.n; i++) {
            if (sliding_guard(sim, i, trial) < 0.0) continue;
            double lo = 0.0, hi = h;
            while (hi - lo > sim->event_tolerance) {
                double mid = lo + (hi - lo) / 2.0;
                double y[MAX_CONVERTERS + 1];
                for (int j = 0; j <= sim->model.n; j++) y[j] = sim->x[j];
                rk4_step(sim->rhs, sim->t, y, mid, &sim->model, &sim->work);
                if (sliding_guard(sim, i, y) >= 0.0) hi = mid;
                else lo = mid;
            }
            if (event < 0 || hi < first) {
                first = hi;
                event = i;
            }
        }

        if (sim->t + first <= sim->t) return -1;
        if (event >= 0) {
            for (int i = 0; i <= sim->model.n; i++) trial[i] = sim->x[i];
            rk4_step(sim->rhs, sim->t, trial, first, &sim->model, &sim->work);
            for (int i = 0; i <= sim->model.n; i++)
                if (!isfinite(trial[i])) return -1;
            if (trial[sim->model.n] <= 0.0) return -1;
        }
        for (int i = 0; i <= sim->model.n; i++) sim->x[i] = trial[i];
        sim->t = event < 0 && h == end_time - sim->t ? end_time : sim->t + first;
        if (event >= 0) {
            sim->model.u[event] = !sim->model.u[event];
            for (int i = 0; i < sim->model.n; i++) {
                if (i != event && sliding_guard(sim, i, sim->x) >= 0.0)
                    sim->model.u[i] = !sim->model.u[i];
            }
        }
    }
    return 0;
}

int boost_bus_simulation_init(BoostBusSimulation *sim, BoostBusParams model,
                              const BoostSlidingControl control[], const double x[],
                              double max_step, double event_tolerance)
{
    return bus_simulation_init(sim, model, control, x, max_step, event_tolerance, boost_bus_rhs);
}

int boost_bus_simulation_advance(BoostBusSimulation *sim, double end_time)
{
    return bus_simulation_advance(sim, end_time);
}

void boost_bus_simulation_free(BoostBusSimulation *sim)
{
    rk4_work_free(&sim->work);
}

int buck_boost_bus_simulation_init(BuckBoostBusSimulation *sim, BuckBoostBusParams model,
                                   const BuckBoostSlidingControl control[], const double x[],
                                   double max_step, double event_tolerance)
{
    return bus_simulation_init(sim, model, control, x, max_step, event_tolerance, buck_boost_bus_rhs);
}

int buck_boost_bus_simulation_advance(BuckBoostBusSimulation *sim, double end_time)
{
    return bus_simulation_advance(sim, end_time);
}

void buck_boost_bus_simulation_free(BuckBoostBusSimulation *sim)
{
    rk4_work_free(&sim->work);
}

static void droop_start_period(BuckBoostDroopSimulation *sim)
{
    for (int i = 0; i < sim->model.n; i++) {
        double vdc = sim->model.Vdc[i];
        double duty = sim->no_load_voltage / (vdc + sim->no_load_voltage)
                    - sim->resistance[i] * sim->x[i] / vdc;
        sim->duty[i] = fmax(0.0, fmin(1.0, duty));
        sim->model.u[i] = sim->duty[i] > 0.0;
        sim->next_off[i] = sim->duty[i] > 0.0 && sim->duty[i] < 1.0
                         ? sim->t + sim->duty[i] * sim->period : INFINITY;
    }
}

int buck_boost_droop_init(BuckBoostDroopSimulation *sim, BuckBoostBusParams model,
                          const double x[], double no_load_voltage,
                          const double resistance[], double period, double max_step)
{
    if (model.n < 1 || model.n > MAX_CONVERTERS) return -1;
    BuckBoostDroopParams dynamic = {
        model.n, model.Vdc, model.L, model.C, model.P, model.u
    };
    return buck_boost_droop_init_dynamic(sim, dynamic, x, no_load_voltage,
                                        resistance, period, max_step);
}

int buck_boost_droop_init_dynamic(BuckBoostDroopSimulation *sim, BuckBoostDroopParams model,
                                  const double x[], double no_load_voltage,
                                  const double resistance[], double period, double max_step)
{
    if (!sim || model.n < 1 || model.n == INT_MAX || !model.Vdc || !model.L ||
        !x || !resistance || !isfinite(model.C) || model.C <= 0.0 ||
        !isfinite(model.P) || !isfinite(x[model.n]) || x[model.n] <= 0.0 ||
        !isfinite(no_load_voltage) || no_load_voltage <= 0.0 ||
        !isfinite(period) || period <= 0.0 || !isfinite(max_step) || max_step <= 0.0)
        return -1;
    for (int i = 0; i < model.n; i++) {
        if (!isfinite(model.Vdc[i]) || model.Vdc[i] <= 0.0 ||
            !isfinite(model.L[i]) || model.L[i] <= 0.0 || !isfinite(x[i]) ||
            !isfinite(resistance[i]) || resistance[i] < 0.0)
            return -1;
    }

    memset(sim, 0, sizeof(*sim));
    size_t n = (size_t)model.n;
    sim->model.n = model.n;
    sim->model.C = model.C;
    sim->model.P = model.P;
    sim->model.Vdc = calloc(n, sizeof(*sim->model.Vdc));
    sim->model.L = calloc(n, sizeof(*sim->model.L));
    sim->model.u = calloc(n, sizeof(*sim->model.u));
    sim->x = calloc(n + 1, sizeof(*sim->x));
    sim->trial = calloc(n + 1, sizeof(*sim->trial));
    sim->resistance = calloc(n, sizeof(*sim->resistance));
    sim->duty = calloc(n, sizeof(*sim->duty));
    sim->next_off = calloc(n, sizeof(*sim->next_off));
    if (!sim->model.Vdc || !sim->model.L || !sim->model.u || !sim->x || !sim->trial ||
        !sim->resistance || !sim->duty || !sim->next_off ||
        rk4_work_alloc(&sim->work, model.n + 1)) {
        buck_boost_droop_free(sim);
        return -1;
    }
    sim->t = 0.0;
    sim->cycle = 0;
    sim->period = period;
    sim->next_period = period;
    sim->max_step = max_step;
    sim->no_load_voltage = no_load_voltage;
    for (int i = 0; i <= model.n; i++) sim->x[i] = x[i];
    for (int i = 0; i < model.n; i++) {
        sim->model.Vdc[i] = model.Vdc[i];
        sim->model.L[i] = model.L[i];
        sim->resistance[i] = resistance[i];
    }
    droop_start_period(sim);
    return 0;
}

int buck_boost_droop_advance(BuckBoostDroopSimulation *sim, double end_time)
{
    if (!isfinite(end_time) || end_time < sim->t) return -1;
    while (sim->t < end_time) {
        double next = fmin(end_time, fmin(sim->t + sim->max_step, sim->next_period));
        for (int i = 0; i < sim->model.n; i++)
            next = fmin(next, sim->next_off[i]);
        if (next <= sim->t) return -1;

        double *x = sim->trial;
        for (int i = 0; i <= sim->model.n; i++) x[i] = sim->x[i];
        rk4_step(buck_boost_droop_rhs, sim->t, x, next - sim->t, &sim->model, &sim->work);
        for (int i = 0; i <= sim->model.n; i++)
            if (!isfinite(x[i])) return -1;
        if (x[sim->model.n] <= 0.0) return -1;
        for (int i = 0; i <= sim->model.n; i++) sim->x[i] = x[i];
        sim->t = next;

        for (int i = 0; i < sim->model.n; i++) {
            if (sim->t == sim->next_off[i]) {
                sim->model.u[i] = 0;
                sim->next_off[i] = INFINITY;
            }
        }
        if (sim->t == sim->next_period) {
            sim->cycle++;
            sim->next_period = (double)(sim->cycle + 1) * sim->period;
            droop_start_period(sim);
        }
    }
    return 0;
}

void buck_boost_droop_free(BuckBoostDroopSimulation *sim)
{
    rk4_work_free(&sim->work);
    free(sim->model.Vdc);
    free(sim->model.L);
    free(sim->model.u);
    free(sim->x);
    free(sim->trial);
    free(sim->resistance);
    free(sim->duty);
    free(sim->next_off);
}