from __future__ import annotations

import time
from dataclasses import dataclass
import numpy as np

from .partition import PartitionedSystem, partitioned_rk4_step
from .simulate import (IllinoisRootFinder, LinearInterpolationRootFinder,
                       RootFinder)


@dataclass
class PartitionedResult:
    """Local trajectory returned by one rank of `simulate_partitioned`."""

    t: np.ndarray
    local_state: np.ndarray
    v_bus: np.ndarray
    q: np.ndarray
    converter_ids: np.ndarray
    n_steps: int
    n_events: int
    events_per_converter: np.ndarray
    wall: float
    n_rhs_evaluations: int
    n_guard_evaluations: int
    n_event_localizations: int


class _PartitionedControllerBank:
    def __init__(self, system, controllers):
        self.system = system
        self.sys = system.sys
        self.controllers = sorted(
            controllers,
            key=lambda controller: int(np.min(controller.idx)),
        )
        self.local_ids = system.local_converter_ids
        self.position = {
            int(converter_id): position
            for position, converter_id in enumerate(self.local_ids)
        }

        covered = []
        self.controller_positions = []
        for controller in self.controllers:
            ids = np.asarray(controller.idx, dtype=np.int64)
            if ids.ndim != 1 or ids.size == 0:
                raise ValueError("controller idx must be a non-empty one-dimensional array")
            try:
                positions = np.asarray(
                    [self.position[int(converter_id)] for converter_id in ids],
                    dtype=np.int64,
                )
            except KeyError as exc:
                raise ValueError(
                    f"controller contains non-local converter {exc.args[0]}"
                ) from None
            covered.extend(ids.tolist())
            self.controller_positions.append(positions)

        if sorted(covered) != sorted(self.local_ids.tolist()):
            raise ValueError(
                "local controllers must cover every locally owned converter "
                "exactly once"
            )
        self.events = np.zeros(system.n_local_converters, dtype=np.int64)
        self.guard_evaluations = 0
        self._guard_entries = []

    def initial_switches(self, local_state, v_bus):
        x = self.system.state_for_local_controllers(local_state, v_bus)
        q = np.zeros(self.system.n_local_converters)
        for controller, positions in zip(
            self.controllers, self.controller_positions
        ):
            initial = np.asarray(controller.initial_q(0.0, x, self.sys), float)
            if initial.shape != (positions.size,):
                raise ValueError("controller initial_q returned an invalid shape")
            q[positions] = initial
        return q

    def guards(self, t, local_state, u, v_bus):
        self.guard_evaluations += sum(
            controller.idx.size for controller in self.controllers
        )
        x = self.system.state_for_local_controllers(local_state, v_bus)
        guard_parts = []
        converter_parts = []
        entries = []
        start = 0
        for controller, positions in zip(
            self.controllers, self.controller_positions
        ):
            guard = controller.guard(t, x, u[positions], self.sys)
            if guard is None:
                continue
            guard = np.asarray(guard, dtype=float)
            if guard.shape != (positions.size,):
                raise ValueError("controller guard returned an invalid shape")
            if not np.isfinite(guard).all():
                raise ValueError("controller guard returned a non-finite value")
            stop = start + guard.size
            guard_parts.append(guard)
            converter_parts.append(np.asarray(controller.idx, dtype=np.int64))
            entries.append((controller, positions, slice(start, stop)))
            start = stop
        self._guard_entries = entries
        if not guard_parts:
            return np.zeros(0), np.zeros(0, dtype=np.int64)
        return np.concatenate(guard_parts), np.concatenate(converter_parts)

    def _apply_guard_mask(self, t, local_state, u, v_bus, mask):
        x = self.system.state_for_local_controllers(local_state, v_bus)
        count = 0
        for controller, positions, guard_slice in self._guard_entries:
            controller_mask = mask[guard_slice]
            if controller_mask.any():
                new_q = np.asarray(
                    controller.jump(
                        t, x, u[positions], controller_mask, self.sys
                    ),
                    dtype=float,
                )
                if new_q.shape != (positions.size,):
                    raise ValueError("controller jump returned an invalid shape")
                u[positions] = new_q
                self.events[positions[controller_mask]] += 1
                count += int(controller_mask.sum())
        return count

    def jump_state_events(
        self, t, local_state, u, v_bus, selected_converters=()
    ):
        guard, converter_ids = self.guards(t, local_state, u, v_bus)
        mask = guard >= 0
        if selected_converters:
            mask |= np.isin(converter_ids, tuple(selected_converters))
        return self._apply_guard_mask(
            t, local_state, u, v_bus, mask
        )

    def next_time_event(self, t, u):
        next_time = np.inf
        for controller, positions in zip(
            self.controllers, self.controller_positions
        ):
            event_times = controller.next_event_time(t, u[positions])
            if event_times is not None:
                event_times = np.asarray(event_times, dtype=float)
                if event_times.size:
                    next_time = min(next_time, float(event_times.min()))
        return next_time

    def jump_time_events(self, t, local_state, u, v_bus, tolerance):
        x = self.system.state_for_local_controllers(local_state, v_bus)
        count = 0
        for controller, positions in zip(
            self.controllers, self.controller_positions
        ):
            event_times = controller.next_event_time(
                t - tolerance, u[positions]
            )
            if event_times is None:
                continue
            event_times = np.asarray(event_times, dtype=float)
            if event_times.shape != (positions.size,):
                raise ValueError("controller next_event_time returned an invalid shape")
            mask = event_times <= t + tolerance
            if mask.any():
                previous = u[positions].copy()
                new_q = np.asarray(
                    controller.jump(t, x, previous, mask, self.sys),
                    dtype=float,
                )
                if new_q.shape != (positions.size,):
                    raise ValueError("controller jump returned an invalid shape")
                changed = new_q != previous
                u[positions] = new_q
                self.events[positions[changed]] += 1
                count += int(changed.sum())
        return count


def _allgather(system, value):
    comm = system.comm
    if comm is None:
        return [value]
    allgather = getattr(comm, "allgather", None)
    if not callable(allgather):
        raise ValueError(
            "simulate_partitioned requires comm.allgather for event coordination"
        )
    return allgather(value)


def _global_min(system, local_value):
    return float(min(_allgather(system, float(local_value))))


def simulate_partitioned(
    system: PartitionedSystem,
    controllers,
    t_end,
    local_state=None,
    v_bus=0.0,
    dt=1e-6,
    record_dt=None,
    event_tolerance=1e-12,
    event_iterations=8,
    root_finder: RootFinder | None = None,
    max_events_per_step=50,
):
    """Run an event-synchronized partitioned simulation.

    Every rank must call this function with the same ``t_end`` and ``dt``.
    Events within ``event_tolerance`` of the earliest event are grouped, and
    controller jump maps are applied in ascending minimum converter-ID order.
    Local controllers may inspect their owned converter states and the common
    bus; other converter states in their controller view are zero placeholders.
    Supervisors and topology-changing actions are not supported by this
    prototype.
    """
    if not np.isfinite(t_end) or t_end < 0:
        raise ValueError("t_end must be finite and non-negative")
    if not np.isfinite(dt) or dt <= 0:
        raise ValueError("dt must be finite and positive")
    if not np.isfinite(event_tolerance) or event_tolerance < 0:
        raise ValueError("event_tolerance must be finite and non-negative")
    if record_dt is not None and (not np.isfinite(record_dt) or record_dt <= 0):
        raise ValueError("record_dt must be finite and positive")
    if max_events_per_step < 1:
        raise ValueError("max_events_per_step must be positive")
    if root_finder is None:
        root_finder = LinearInterpolationRootFinder(event_iterations)
    if type(root_finder) not in (
        LinearInterpolationRootFinder,
        IllinoisRootFinder,
    ):
        raise ValueError(
            "partitioned simulation requires a built-in fixed-iteration "
            "root finder"
        )
    iterations = getattr(root_finder, "iterations", None)
    if not isinstance(iterations, (int, np.integer)):
        raise ValueError("root_finder must expose an integer iterations budget")
    if iterations < 0:
        raise ValueError("root-finder iterations must be non-negative")

    if local_state is None:
        state = np.zeros((system.n_local_converters, 3))
    else:
        state = system._checked_state(local_state).copy()
    bus_array = np.asarray(v_bus, dtype=float)
    if bus_array.ndim != 0:
        raise ValueError("v_bus must be a scalar")
    bus_voltage = float(bus_array)

    # Validate rank-wide invariants before entering the time-stepping collectives.
    configurations = _allgather(
        system,
        (
            float(t_end),
            float(dt),
            float(event_tolerance),
            int(iterations),
            type(root_finder).__name__,
            int(max_events_per_step),
            None if record_dt is None else float(record_dt),
        ),
    )
    if any(config != configurations[0] for config in configurations[1:]):
        raise ValueError("all ranks must use the same t_end and dt")
    bus_values = _allgather(system, bus_voltage)
    if not np.allclose(bus_values, bus_values[0], rtol=0.0, atol=1e-14):
        raise ValueError("all ranks must start with the same bus voltage")
    owned_ids = _allgather(
        system, tuple(int(value) for value in system.local_converter_ids)
    )
    all_owned = [converter_id for ids in owned_ids for converter_id in ids]
    if sorted(all_owned) != list(range(system.sys.n_conv)):
        raise ValueError(
            "converter ownership across ranks must be a complete, non-overlapping partition"
        )
    if system.comm is None and system.n_local_converters != system.sys.n_conv:
        raise ValueError("without a communicator, this rank must own every converter")

    bank = _PartitionedControllerBank(system, controllers)
    u = bank.initial_switches(state, bus_voltage)
    time_now = 0.0
    step_count = 0
    event_count = 0
    rhs_start = system.rhs_evaluations
    event_localizations = 0
    time_values = [time_now]
    state_values = [state.copy()]
    bus_values_out = [bus_voltage]
    switch_values = [u.copy()]
    next_record = record_dt or 0.0
    wall_start = time.perf_counter()
    time_tolerance = 1e-12

    while time_now < t_end - time_tolerance:
        immediate_events = 0
        while True:
            count = bank.jump_state_events(
                time_now, state, u, bus_voltage
            )
            if not count:
                break
            immediate_events += count
            event_count += count
            if immediate_events > max_events_per_step:
                raise RuntimeError(
                    f"Zeno-like local chattering at t={time_now}"
                )

        scheduled_local = bank.next_time_event(time_now, u)
        scheduled_global = _global_min(system, scheduled_local)
        t_limit = min(time_now + dt, t_end, scheduled_global)
        if t_limit <= time_now:
            count = bank.jump_time_events(
                time_now, state, u, bus_voltage, event_tolerance
            )
            event_count += count
            if not count:
                raise RuntimeError(
                    f"scheduled event at t={t_limit} did not change a switch"
                )
            continue

        h = t_limit - time_now
        start_guards, guard_ids = bank.guards(
            time_now, state, u, bus_voltage
        )
        trial_state, trial_bus = partitioned_rk4_step(
            system, state, u, bus_voltage, h
        )
        end_guards, end_ids = bank.guards(
            t_limit, trial_state, u, trial_bus
        )
        if not np.array_equal(guard_ids, end_ids):
            raise ValueError("controller guard layout changed during a step")
        candidates = np.flatnonzero((start_guards < 0) & (end_guards >= 0))
        candidate_counts = _allgather(system, int(candidates.size))
        max_candidates = max(candidate_counts)

        if max_candidates == 0:
            state, bus_voltage = trial_state, trial_bus
            time_now = t_limit
            event_count += bank.jump_time_events(
                time_now, state, u, bus_voltage, event_tolerance
            )
        else:
            local_events = []
            for candidate_slot in range(max_candidates):
                if candidate_slot >= candidates.size:
                    for _ in range(iterations):
                        partitioned_rk4_step(
                            system, state, u, bus_voltage, 0.0
                        )
                    continue
                guard_index = int(candidates[candidate_slot])
                lo, hi = 0.0, 1.0
                flo, fhi = (
                    start_guards[guard_index],
                    end_guards[guard_index],
                )

                def guard_at(theta):
                    nonlocal event_localizations
                    event_localizations += 1
                    probe_state, probe_bus = partitioned_rk4_step(
                        system, state, u, bus_voltage, h * theta
                    )
                    probe, _ = bank.guards(
                        time_now + theta * h, probe_state, u, probe_bus
                    )
                    return probe[guard_index]

                theta = root_finder.locate(
                    guard_at, lo, hi, flo, fhi, 0.0
                )
                local_events.append((
                    time_now + theta * h,
                    int(guard_ids[guard_index]),
                ))

            event_records = _allgather(
                system, tuple(local_events)
            )
            event_time = min(
                event[0]
                for rank_events in event_records
                for event in rank_events
            )
            selected_events = set()
            for rank_events in event_records:
                for candidate_time, converter_id in rank_events:
                    if candidate_time <= event_time + event_tolerance:
                        selected_events.add(converter_id)

            event_step = event_time - time_now
            if event_step < -time_tolerance or event_step > h + time_tolerance:
                raise RuntimeError("global event time fell outside the current step")
            if abs(event_time - t_limit) <= time_tolerance:
                state, bus_voltage = trial_state, trial_bus
            elif event_step > 0:
                state, bus_voltage = partitioned_rk4_step(
                    system, state, u, bus_voltage, event_step
                )
            time_now = event_time

            event_jumps = 0
            while True:
                count = bank.jump_state_events(
                    time_now, state, u, bus_voltage, selected_events
                )
                selected_events.clear()
                if not count:
                    break
                event_jumps += count
                event_count += count
                if event_jumps > max_events_per_step:
                    raise RuntimeError(
                        f"Zeno-like chattering at t={time_now}"
                    )
            event_count += bank.jump_time_events(
                time_now, state, u, bus_voltage, event_tolerance
            )

        step_count += 1
        if record_dt is None or time_now >= next_record - time_tolerance:
            time_values.append(time_now)
            state_values.append(state.copy())
            bus_values_out.append(bus_voltage)
            switch_values.append(u.copy())
            if record_dt is not None:
                while next_record <= time_now + time_tolerance:
                    next_record += record_dt

    return PartitionedResult(
        t=np.asarray(time_values),
        local_state=np.asarray(state_values),
        v_bus=np.asarray(bus_values_out),
        q=np.asarray(switch_values),
        converter_ids=system.local_converter_ids.copy(),
        n_steps=step_count,
        n_events=event_count,
        events_per_converter=bank.events.copy(),
        wall=time.perf_counter() - wall_start,
        n_rhs_evaluations=system.rhs_evaluations - rhs_start,
        n_guard_evaluations=bank.guard_evaluations,
        n_event_localizations=event_localizations,
    )
