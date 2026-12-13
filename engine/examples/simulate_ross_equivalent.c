#include <limits.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <ross.h>

#include "droop_scenario.h"
#include "integrator.h"

enum { REPORT = 0, ADVANCE = 1 };
static const double period = 50e-6, max_step = 0.5e-6, sample_step = 5e-6;
static double duration = 0.04;
static unsigned int heterogeneous, load_step, converters = 16;
static double *samples;
static int capacity, columns, local_count;

typedef struct {
    int kind, rank;
    double time, voltage, bus_current, inverse_inductance;
    double next_off;
} Message;

typedef struct {
    double Vdc, L, current, resistance, next_off;
    int on;
} Converter;

typedef struct {
    Converter *local;
    Message *reports;
    double capacitance, power;
    double t, voltage, bus_current, inverse_inductance, next_period, next_sample;
    unsigned long long cycle, sample_index;
    int sample_count, received, finished;
    RK4Work work;
} State;

static void send(tw_lp *lp, tw_lpid destination, const Message *message)
{
    tw_event *event = tw_event_new(destination, 1.0, lp);
    *(Message *)tw_event_data(event) = *message;
    tw_event_send(event);
}

static int count_for_rank(unsigned int rank)
{
    return 1 + (int)((converters - 1 - rank) / tw_nnodes());
}

static void start_period(State *s, Converter *c)
{
    double duty = 32.0 / (c->Vdc + 32.0) - c->resistance * c->current / c->Vdc;
    duty = fmax(0.0, fmin(1.0, duty));
    c->on = duty > 0.0;
    c->next_off = duty > 0.0 && duty < 1.0 ? s->t + duty * period : INFINITY;
}

static void record_sample(State *s, tw_lp *lp)
{
    if (s->sample_count >= capacity) tw_error(TW_LOC, "Sample buffer is full");
    double *row = samples + (size_t)s->sample_count * columns;
    if (lp->gid == 0) {
        row[0] = s->t;
        row[1] = s->voltage;
    }
    for (int i = 0; i < local_count; i++) {
        row[2 + i] = s->local[i].current;
        row[2 + local_count + i] = s->local[i].on;
    }
    s->sample_count++;
}

static int equivalent_rhs(double t, const double x[], double dx[], void *params)
{
    (void)t;
    const State *s = params;
    /* x contains bus voltage, off-state current and the voltage integral. */
    dx[0] = (x[1] - s->power / x[0]) / s->capacitance;
    dx[1] = -s->inverse_inductance * x[0];
    dx[2] = x[0];
    return 0;
}

static void integrate_to(State *s, double end, tw_lp *lp)
{
    while (s->t < end) {
        double next = fmin(end, fmin(s->t + max_step, s->next_sample));
        double h = next - s->t;
        if (!(h > 0.0)) tw_error(TW_LOC, "Simulation time did not advance");
        double y[3] = {s->voltage, s->bus_current, 0.0};
        rk4_step(equivalent_rhs, s->t, y, h, s, &s->work);
        if (!isfinite(y[0]) || y[0] <= 0.0 || !isfinite(y[1]) || !isfinite(y[2]))
            tw_error(TW_LOC, "Invalid equivalent bus state");
        for (int i = 0; i < local_count; i++) {
            Converter *c = &s->local[i];
            c->current += c->on ? h * c->Vdc / c->L : -y[2] / c->L;
            if (!isfinite(c->current)) tw_error(TW_LOC, "Invalid converter current");
        }
        s->voltage = y[0];
        s->bus_current = y[1];
        s->t = next;
        if (s->t == s->next_sample && s->t != end) {
            record_sample(s, lp);
            s->sample_index++;
            s->next_sample = (double)s->sample_index * sample_step;
        }
    }
}

static void report(State *s, tw_lp *lp)
{
    Message m = {.kind = REPORT, .rank = (int)lp->gid, .next_off = INFINITY};
    for (int i = 0; i < local_count; i++) {
        Converter *c = &s->local[i];
        if (!c->on) {
            m.bus_current += c->current;
            m.inverse_inductance += 1.0 / c->L;
        }
        m.next_off = fmin(m.next_off, c->next_off);
    }
    send(lp, 0, &m);
}

static void init(State *s, tw_lp *lp)
{
    s->local = calloc((size_t)local_count, sizeof(*s->local));
    s->reports = NULL;
    if (lp->gid == 0) s->reports = calloc(tw_nnodes(), sizeof(*s->reports));
    if (!s->local || (lp->gid == 0 && !s->reports))
        tw_error(TW_LOC, "Could not allocate converter state");
    s->capacitance = converters * 660e-6;
    s->power = converters * 65.0;
    s->voltage = 26.2;
    s->next_period = period;
    s->sample_index = 1;
    s->next_sample = sample_step;
    if (rk4_work_alloc(&s->work, 3)) tw_error(TW_LOC, "Could not allocate RK4 workspace");
    for (int i = 0; i < local_count; i++) {
        Converter *c = &s->local[i];
        int global = (int)lp->gid + i * (int)tw_nnodes();
        droop_converter(global, heterogeneous != 0, &c->Vdc, &c->L,
                        &c->current, &c->resistance);
        start_period(s, c);
    }
    record_sample(s, lp);
    s->finished = duration == 0.0;
    report(s, lp);
}

static void advance(State *s, const Message *m, tw_lp *lp)
{
    s->voltage = m->voltage;
    s->bus_current = m->bus_current;
    s->inverse_inductance = m->inverse_inductance;
    integrate_to(s, m->time, lp);
    for (int i = 0; i < local_count; i++) {
        Converter *c = &s->local[i];
        if (s->t == c->next_off) {
            c->on = 0;
            c->next_off = INFINITY;
        }
        if (s->t == s->next_period) start_period(s, c);
    }
    if (s->t == s->next_period) {
        s->cycle++;
        s->next_period = (double)(s->cycle + 1) * period;
    }
    if (load_step && s->t == DROOP_LOAD_STEP_TIME)
        s->power = DROOP_LOAD_STEP_POWER(converters);
    if (s->t == s->next_sample || s->t == duration) {
        record_sample(s, lp);
        if (s->t == s->next_sample) {
            s->sample_index++;
            s->next_sample = (double)s->sample_index * sample_step;
        }
    }
    s->finished = s->t == duration;
    report(s, lp);
}

static void event(State *s, tw_bf *bf, Message *m, tw_lp *lp)
{
    (void)bf;
    if (m->kind == ADVANCE) {
        advance(s, m, lp);
        return;
    }
    s->reports[m->rank] = *m;
    if (++s->received != (int)tw_nnodes()) return;
    if (s->finished) return;

    s->received = 0;
    Message next = {.kind = ADVANCE, .time = fmin(duration, s->next_period),
                    .voltage = s->voltage};
    if (load_step && s->t < DROOP_LOAD_STEP_TIME)
        next.time = fmin(next.time, DROOP_LOAD_STEP_TIME);
    for (unsigned int rank = 0; rank < tw_nnodes(); rank++) {
        next.bus_current += s->reports[rank].bus_current;
        next.inverse_inductance += s->reports[rank].inverse_inductance;
        next.time = fmin(next.time, s->reports[rank].next_off);
    }
    if (!(next.time > s->t)) tw_error(TW_LOC, "Next physical event is not in the future");
    for (unsigned int rank = 0; rank < tw_nnodes(); rank++) send(lp, rank, &next);
}

static void finish(State *s, tw_lp *lp)
{
    (void)lp;
    if (!s->finished) tw_error(TW_LOC, "Simulation stopped before its physical end time");
    rk4_work_free(&s->work);
    free(s->local);
    free(s->reports);
}

static tw_peid map(tw_lpid gid)
{
    return (tw_peid)gid;
}

static tw_lptype lp_type = {
    (init_f)init, NULL, (event_f)event, NULL, NULL, (final_f)finish,
    (map_f)map, sizeof(State)
};

static const tw_optdef options[] = {
    TWOPT_GROUP("Event-driven buck-boost model"),
    TWOPT_DOUBLE("duration", duration, "physical simulation duration in seconds"),
    TWOPT_UINT("converters", converters, "number of converters"),
    TWOPT_UINT("heterogeneous", heterogeneous, "vary converter parameters and initial states"),
    TWOPT_UINT("load-step", load_step, "change the load at 123.4 microseconds"),
    TWOPT_END()
};

static const double *sample_for(const double *gathered, const int displacements[],
                                int row, unsigned int rank)
{
    int stride = 2 + 2 * count_for_rank(rank);
    return gathered + displacements[rank] + (size_t)row * stride;
}

static void write_output(int count, const double *gathered, const int displacements[])
{
    FILE *output = fopen("buck_boost_ross_equivalent.csv", "w");
    if (!output) tw_error(TW_LOC, "Could not open equivalent simulation output");
    fprintf(output, "time_s");
    for (unsigned int i = 0; i < converters; i++) fprintf(output, ",current%u_A", i + 1);
    fprintf(output, ",bus_voltage_V");
    for (unsigned int i = 0; i < converters; i++) fprintf(output, ",switch%u", i + 1);
    fputc('\n', output);
    for (int row = 0; row < count; row++) {
        const double *values = sample_for(gathered, displacements, row, 0);
        fprintf(output, "%.9g", values[0]);
        for (unsigned int i = 0; i < converters; i++) {
            unsigned int rank = i % tw_nnodes();
            values = sample_for(gathered, displacements, row, rank);
            fprintf(output, ",%.9g", values[2 + i / tw_nnodes()]);
        }
        values = sample_for(gathered, displacements, row, 0);
        fprintf(output, ",%.9g", values[1]);
        for (unsigned int i = 0; i < converters; i++) {
            unsigned int rank = i % tw_nnodes();
            values = sample_for(gathered, displacements, row, rank);
            fprintf(output, ",%d", (int)values[2 + count_for_rank(rank) + i / tw_nnodes()]);
        }
        fputc('\n', output);
    }
    int failed = ferror(output);
    if (fclose(output)) failed = 1;
    if (failed) tw_error(TW_LOC, "Could not write equivalent simulation output");
}

int main(int argc, char **argv)
{
    tw_opt_add(options);
    g_tw_synchronization_protocol = CONSERVATIVE;
    tw_init(&argc, &argv);
    if (converters < 1 || converters > (unsigned int)(INT_MAX / 4))
        tw_error(TW_LOC, "Converter count is invalid or too large for MPI output");
    if (tw_nnodes() < 1 || tw_nnodes() > converters)
        tw_error(TW_LOC, "MPI ranks must not exceed the converter count");
    if (g_tw_synchronization_protocol != SEQUENTIAL &&
        g_tw_synchronization_protocol != CONSERVATIVE)
        tw_error(TW_LOC, "Only sequential and conservative scheduling are supported");
    if (g_tw_synchronization_protocol == SEQUENTIAL && tw_nnodes() != 1)
        tw_error(TW_LOC, "Sequential scheduling requires one MPI rank");
    size_t total_columns = 2 * ((size_t)converters + tw_nnodes());
    if (!isfinite(duration) || duration < 0.0 ||
        total_columns > INT_MAX / 2 ||
        duration / sample_step > (double)(INT_MAX / total_columns - 2))
        tw_error(TW_LOC, "Invalid duration or too many samples for MPI collection");
    local_count = count_for_rank(g_tw_mynode);
    columns = 2 * local_count + 2;
    capacity = (int)ceil(duration / sample_step) + 2;
    samples = calloc((size_t)capacity * columns, sizeof(*samples));
    if (!samples) tw_error(TW_LOC, "Could not allocate sample buffer");

    /* ROSS time counts coordination rounds, not physical simulation time. */
    g_tw_lookahead = 1.0;
    g_tw_ts_end = 1e12;
    tw_define_lps(1, sizeof(Message));
    tw_lp_settype(0, &lp_type);
    tw_run();

    State *state = g_tw_lp[0]->cur_state;
    int min_count, max_count;
    MPI_Allreduce(&state->sample_count, &min_count, 1, MPI_INT, MPI_MIN, MPI_COMM_ROSS);
    MPI_Allreduce(&state->sample_count, &max_count, 1, MPI_INT, MPI_MAX, MPI_COMM_ROSS);
    if (min_count != max_count) tw_error(TW_LOC, "Ranks produced different sample counts");
    int *counts = NULL, *displacements = NULL;
    double *gathered = NULL;
    if (g_tw_mynode == 0) {
        counts = calloc(tw_nnodes(), sizeof(*counts));
        displacements = calloc(tw_nnodes(), sizeof(*displacements));
        if (!counts || !displacements) tw_error(TW_LOC, "Could not allocate MPI counts");
        int total = 0;
        for (unsigned int rank = 0; rank < tw_nnodes(); rank++) {
            counts[rank] = min_count * (2 + 2 * count_for_rank(rank));
            displacements[rank] = total;
            total += counts[rank];
        }
        gathered = calloc((size_t)total, sizeof(*gathered));
        if (!gathered) tw_error(TW_LOC, "Could not allocate gathered samples");
    }
    MPI_Gatherv(samples, min_count * columns, MPI_DOUBLE, gathered, counts,
                displacements, MPI_DOUBLE, 0, MPI_COMM_ROSS);
    if (g_tw_mynode == 0) {
        write_output(min_count, gathered, displacements);
        printf("Model event payload size: %zu bytes\n", sizeof(Message));
    }
    free(gathered);
    free(counts);
    free(displacements);
    free(samples);
    tw_end();
    return 0;
}
