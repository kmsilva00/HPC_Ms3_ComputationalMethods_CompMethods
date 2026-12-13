#include <math.h>
#include <stdio.h>
#include <gsl/gsl_errno.h>
#include <gsl/gsl_odeiv2.h>
#include "simulation.h"

/* Paper 3's circuit equations, evaluated with the current switch states. */
static int paper_rhs(double t, const double x[], double dx[], void *params)
{
    (void)t;
    const BuckBoostBusParams *p = params;
    double output_current = 0.0;
    for (int i = 0; i < p->n; i++) {
        if (p->u[i]) {
            dx[i] = p->Vdc[i] / p->L[i];
        } else {
            dx[i] = -x[p->n] / p->L[i];
            output_current += x[i];
        }
    }
    dx[p->n] = (output_current - p->P / x[p->n]) / p->C;
    return GSL_SUCCESS;
}

static int compare(int n, double max_step)
{
    BuckBoostBusParams model = {.n = n, .C = n * 660e-6, .P = n * 65.0};
    double initial[MAX_CONVERTERS + 1], resistance[MAX_CONVERTERS];
    for (int i = 0; i < n; i++) {
        model.Vdc[i] = i % 2 == 0 ? 36.0 : 28.0;
        model.L[i] = 400e-6;
        initial[i] = (i % 2 == 0 ? 4.43 : 4.64) + 0.01 * i;
        resistance[i] = (i % 2 == 0 ? 0.4 : 0.3) + 0.001 * i;
    }
    initial[n] = 26.2;

    BuckBoostDroopSimulation sim;
    if (buck_boost_droop_init(&sim, model, initial, 32.0, resistance, 50e-6, max_step)) {
        fprintf(stderr, "Could not initialize %d-converter simulation\n", n);
        return 1;
    }
    BuckBoostBusParams reference_model = model;
    gsl_odeiv2_system system = {paper_rhs, NULL, (size_t)n + 1, &reference_model};
    gsl_odeiv2_driver *driver = gsl_odeiv2_driver_alloc_y_new(
        &system, gsl_odeiv2_step_rk8pd, 0.1e-6, 1e-12, 1e-12);
    if (!driver) {
        fprintf(stderr, "Could not allocate GSL driver\n");
        buck_boost_droop_free(&sim);
        return 1;
    }

    double ref[MAX_CONVERTERS + 1], t = 0.0;
    for (int i = 0; i <= n; i++) ref[i] = initial[i];
    double max_current_error = 0.0, max_voltage_error = 0.0, max_duty_error = 0.0;
    double max_edge_error = 0.0;
    int transitions = 0, failed = 0;

    for (int sample = 1; sample <= 40 && !failed; sample++) {
        double sample_time = sample * 100e-6;
        while (sim.t < sample_time) {
            double next_period = sim.next_period;
            double next = fmin(sample_time, next_period);
            for (int i = 0; i < n; i++) {
                reference_model.u[i] = sim.model.u[i];
                next = fmin(next, sim.next_off[i]);
            }
            if (next <= sim.t) {
                fprintf(stderr, "PWM event did not advance time at %.17g s\n", sim.t);
                failed = 1;
                break;
            }

            int status = gsl_odeiv2_driver_apply(driver, &t, next, ref);
            if (status != GSL_SUCCESS) {
                fprintf(stderr, "GSL failed at %.17g s: %s\n", t, gsl_strerror(status));
                failed = 1;
                break;
            }
            if (buck_boost_droop_advance(&sim, next)) {
                fprintf(stderr, "Switched simulation failed at %.17g s\n", sim.t);
                failed = 1;
                break;
            }
            for (int i = 0; i <= n; i++) {
                if (!isfinite(ref[i]) || !isfinite(sim.x[i])) {
                    fprintf(stderr, "Non-finite state at %.17g s\n", t);
                    failed = 1;
                    break;
                }
                double error = fabs(ref[i] - sim.x[i]);
                if (i == n) max_voltage_error = fmax(max_voltage_error, error);
                else max_current_error = fmax(max_current_error, error);
            }
            int changed = 0;
            for (int i = 0; i < n; i++) {
                if (reference_model.u[i] != sim.model.u[i]) {
                    transitions++;
                    changed = 1;
                }
                if (next == next_period) {
                    double duty = 32.0 / (model.Vdc[i] + 32.0)
                                - resistance[i] * ref[i] / model.Vdc[i];
                    duty = fmax(0.0, fmin(1.0, duty));
                    max_duty_error = fmax(max_duty_error, fabs(duty - sim.duty[i]));
                    if (duty > 0.0 && duty < 1.0) {
                        max_edge_error = fmax(max_edge_error,
                                              fabs(sim.next_off[i] - (t + duty * sim.period)));
                        if (!sim.model.u[i] || !isfinite(sim.next_off[i])) failed = 1;
                    } else if (sim.model.u[i] != (duty > 0.0) || !isinf(sim.next_off[i])) {
                        failed = 1;
                    }
                }
            }
            if (changed && gsl_odeiv2_driver_reset(driver) != GSL_SUCCESS) {
                fprintf(stderr, "Could not reset GSL at switch transition\n");
                failed = 1;
            }
        }
        if (sample == 20 && !failed) {
            sim.model.P = reference_model.P = n * 90.0;
            if (gsl_odeiv2_driver_reset(driver) != GSL_SUCCESS) {
                fprintf(stderr, "Could not reset GSL after load change\n");
                failed = 1;
            }
        }
    }

    printf("%2d converters, max step %.2g us: current %.3e A, voltage %.3e V, "
           "duty %.3e, edge %.3e s, transitions %d\n",
           n, max_step * 1e6, max_current_error, max_voltage_error, max_duty_error,
           max_edge_error, transitions);
    if (transitions < 120 * n || max_current_error > 1e-8 ||
        max_voltage_error > 1e-8 || max_duty_error > 1e-9 || max_edge_error > 1e-12)
        failed = 1;
    gsl_odeiv2_driver_free(driver);
    buck_boost_droop_free(&sim);
    return failed;
}

int main(void)
{
    gsl_set_error_handler_off();
    int failed = 0;
    failed |= compare(2, 1e-6);
    failed |= compare(2, 0.25e-6);
    failed |= compare(16, 1e-6);
    failed |= compare(16, 0.25e-6);
    printf(failed ? "switched GSL comparison failed\n" : "switched GSL comparison passed\n");
    return failed;
}
