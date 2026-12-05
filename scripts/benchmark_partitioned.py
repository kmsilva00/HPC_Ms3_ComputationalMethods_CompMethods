"""Benchmark serial, partitioned and exact-group parallel-buck simulations.

Single-process:
    python scripts/benchmark_partitioned.py

MPI (requires optional mpi4py):
    mpiexec -n 2 python scripts/benchmark_partitioned.py --converters 4,8,16

Run once for each MPI process count to compare scaling. The benchmark uses
homogeneous line parameters so one exact equivalent group is valid. The
equivalent-group case replays the serial switch sequence: aggregate electrical
states do not replace individual state-dependent controller guards.
"""

from __future__ import annotations

import argparse
import csv
import importlib
import os
from pathlib import Path
import pickle
import platform
import statistics
import time

import matplotlib.pyplot as plt
import numpy as np

import sys as python_sys
python_sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from dcmg import (  # noqa: E402
    EquivalentCircuitSystem,
    PartitionedSystem,
    SlidingModeDroop,
    equivalent_rk4_step,
    simulate,
    simulate_partitioned,
)
from dcmg.simulate import EventDrivenMode, LinearInterpolationRootFinder  # noqa: E402
from dcmg.topologies import parallel_bucks  # noqa: E402


class _SerialComm:
    rank = 0
    size = 1

    def allreduce(self, value, op=None):
        _ = op
        return value

    def allgather(self, value):
        return [value]

    def bcast(self, value, root=0):
        if root != 0:
            raise ValueError("single-process communicator only supports root=0")
        return value

    def barrier(self):
        return None


class _MeasuredComm:
    def __init__(self, comm):
        self.comm = comm
        self.allreduce_calls = 0
        self.allgather_calls = 0
        self.input_payload_bytes = 0
        self.collective_seconds = 0.0

    @staticmethod
    def _payload_size(value):
        if isinstance(value, np.ndarray):
            return int(value.nbytes)
        if np.isscalar(value):
            return int(np.asarray(value).nbytes)
        return len(pickle.dumps(value, protocol=5))

    def allreduce(self, value):
        self.allreduce_calls += 1
        self.input_payload_bytes += self._payload_size(value)
        start = time.perf_counter()
        result = self.comm.allreduce(value)
        self.collective_seconds += time.perf_counter() - start
        return result

    def allgather(self, value):
        self.allgather_calls += 1
        self.input_payload_bytes += self._payload_size(value)
        start = time.perf_counter()
        result = self.comm.allgather(value)
        self.collective_seconds += time.perf_counter() - start
        return result


class _CountedSystem:
    def __init__(self, system):
        self._system = system
        self.rhs_evaluations = 0

    def __getattr__(self, name):
        return getattr(self._system, name)

    def rhs(self, x, u):
        self.rhs_evaluations += 1
        return self._system.rhs(x, u)


class _CountedController:
    def __init__(self, controller):
        self._controller = controller
        self.guard_evaluations = 0

    def __getattr__(self, name):
        return getattr(self._controller, name)

    def guard(self, t, x, q, sys):
        self.guard_evaluations += self._controller.idx.size
        return self._controller.guard(t, x, q, sys)


class _CountedRootFinder(LinearInterpolationRootFinder):
    def __init__(self):
        super().__init__()
        self.localization_calls = 0
        self.guard_evaluations = 0

    def locate(self, guard, lo, hi, flo, fhi, tolerance):
        self.localization_calls += 1

        def counted_guard(theta):
            self.guard_evaluations += 1
            return guard(theta)

        return super().locate(
            counted_guard, lo, hi, flo, fhi, tolerance
        )


def _serial_run(system, metadata, x0, t_end, dt):
    counted_system = _CountedSystem(system)
    controller = _CountedController(
        SlidingModeDroop(
            np.arange(system.n_conv), V_ref=24.0, lam=1.0,
            R_d=0.25, h=0.5,
        )
    )
    root_finder = _CountedRootFinder()
    start = time.perf_counter()
    result = simulate(
        counted_system,
        [controller],
        t_end,
        x0=x0,
        mode=EventDrivenMode(root_finder=root_finder),
        dt=dt,
        record_idx=[metadata["bus"]],
    )
    return result, {
        "wall": time.perf_counter() - start,
        "rhs": counted_system.rhs_evaluations,
        "guards": controller.guard_evaluations,
        "localizations": root_finder.localization_calls,
        "localization_guard_evaluations": root_finder.guard_evaluations,
    }


def _equivalent_replay_run(
    equivalent, x0, t_end, dt, reference_t, reference_q
):
    """Replay the serial switch trace through exact aggregate dynamics."""
    start = time.perf_counter()
    event_rows = np.flatnonzero(
        np.any(np.diff(reference_q, axis=0) != 0, axis=1)
    ) + 1
    event_times = reference_t[event_rows]
    event_switches = reference_q[event_rows]
    aggregate = equivalent.aggregate_from_global(x0)
    bus_voltage = float(x0[equivalent.bus_voltage_dof])
    switches = reference_q[0].copy()
    event_index = 0
    t = 0.0
    steps = 0
    rhs_evaluations = 0
    t_values = [t]
    bus_values = [bus_voltage]
    while t < t_end - 1e-12:
        if event_index < event_times.size and event_times[event_index] <= t + 1e-12:
            switches = event_switches[event_index].copy()
            event_index += 1
            continue
        next_event = event_times[event_index] if event_index < event_times.size else np.inf
        t_limit = min(t + dt, t_end, next_event)
        if t_limit <= t:
            raise RuntimeError(f"switch replay made no progress at t={t}")
        aggregate, bus_voltage = equivalent_rk4_step(
            equivalent,
            aggregate, switches, bus_voltage, t_limit - t
        )
        t = t_limit
        steps += 1
        rhs_evaluations += 4
        t_values.append(t)
        bus_values.append(bus_voltage)
    return {
        "t": np.asarray(t_values),
        "bus": np.asarray(bus_values),
        "steps": steps,
        "events": int(np.count_nonzero(np.diff(reference_q, axis=0))),
        "rhs": rhs_evaluations,
        "wall": time.perf_counter() - start,
    }


def _mpi_context():
    try:
        MPI = importlib.import_module("mpi4py.MPI")
    except ImportError:
        launcher_vars = (
            "OMPI_COMM_WORLD_SIZE",
            "PMI_SIZE",
            "PMIX_SIZE",
            "MV2_COMM_WORLD_SIZE",
        )
        if any(os.environ.get(name, "1") != "1" for name in launcher_vars):
            raise RuntimeError(
                "MPI launcher detected but mpi4py is unavailable; install the "
                "optional mpi4py package to run with multiple processes"
            ) from None
        return _SerialComm(), None
    return MPI.COMM_WORLD, MPI


def _reduce_sum(comm, value):
    return comm.allreduce(value)


def _reduce_max(comm, value, mpi):
    if mpi is None:
        return value
    return comm.allreduce(value, op=mpi.MAX)


def _mpi_version(mpi):
    if mpi is None:
        return "none"
    return mpi.Get_library_version().replace("\x00", "").strip()


def _make_row(
    n_converters,
    n_processes,
    serial,
    partitioned,
    equivalent,
    comm_metrics,
    equivalent_comm_metrics,
    serial_error,
    equivalent_error,
):
    return {
        "converters": n_converters,
        "processes": n_processes,
        "serial_seconds": serial["wall"],
        "partitioned_seconds": partitioned["wall"],
        "equivalent_replay_seconds": equivalent["wall"],
        "serial_rhs_evaluations": serial["rhs"],
        "partitioned_rhs_evaluations_total": partitioned["rhs_total"],
        "partitioned_rhs_evaluations_max_rank": partitioned["rhs_max_rank"],
        "equivalent_rhs_evaluations_total": equivalent["rhs_total"],
        "equivalent_rhs_evaluations_max_rank": equivalent["rhs_max_rank"],
        "serial_guard_evaluations": serial["guards"],
        "serial_event_localizations": serial["localizations"],
        "serial_localization_guard_evaluations":
            serial["localization_guard_evaluations"],
        "partitioned_guard_evaluations_total": partitioned["guards_total"],
        "partitioned_event_localizations_total": partitioned["localizations_total"],
        "equivalent_guard_evaluations": 0,
        "equivalent_event_localizations": 0,
        "serial_events": serial["events"],
        "partitioned_events": partitioned["events_total"],
        "equivalent_events": equivalent["events"],
        "serial_continuous_states": 3 * n_converters + 1,
        "partitioned_continuous_states_per_rank_max":
            3 * ((n_converters + n_processes - 1) // n_processes) + 1,
        "equivalent_continuous_states": 4,
        "equivalent_continuous_states_per_rank_max":
            3 * ((1 + n_processes - 1) // n_processes) + 1,
        "partitioned_collective_calls_total": comm_metrics["calls_total"],
        "partitioned_collective_input_bytes_total": comm_metrics["bytes_total"],
        "partitioned_collective_seconds_max_rank": comm_metrics["seconds_max_rank"],
        "equivalent_collective_calls_total": equivalent_comm_metrics["calls_total"],
        "equivalent_collective_input_bytes_total":
            equivalent_comm_metrics["bytes_total"],
        "equivalent_collective_seconds_max_rank":
            equivalent_comm_metrics["seconds_max_rank"],
        "partitioned_vs_serial_max_bus_error_V": serial_error,
        "equivalent_vs_serial_max_bus_error_V": equivalent_error,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--converters", default="3,6,12")
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--t-end", type=float, default=1e-3)
    parser.add_argument("--dt", type=float, default=2e-6)
    parser.add_argument("--output-dir", default="figures")
    args = parser.parse_args()
    converter_counts = [
        int(value.strip()) for value in args.converters.split(",")
    ]
    if not converter_counts or any(count < 1 for count in converter_counts):
        parser.error("--converters must contain positive integers")
    if args.repeats < 1 or args.t_end <= 0 or args.dt <= 0:
        parser.error("--repeats, --t-end and --dt must be positive")

    comm, mpi = _mpi_context()
    rank = comm.rank
    n_processes = comm.size
    if rank == 0:
        print(
            f"Benchmark host={platform.node()}, processes={n_processes}, "
            f"CPU count={os.cpu_count()}, converters={converter_counts}, "
            f"t_end={args.t_end:g}s, dt={args.dt:g}s, repeats={args.repeats}"
        )
        if mpi is None:
            print("MPI unavailable: running one process; communication is local only")
        else:
            print(f"MPI library: {_mpi_version(mpi)}")

    rows = []
    for n_converters in converter_counts:
        net, metadata = parallel_bucks(
            n_conv=n_converters,
            P_cpl=150.0,
            R_line=(0.07,) * n_converters,
        )
        system = net.assemble()
        x0 = system.initial_state(0.0)

        serial_packet = None
        if rank == 0:
            serial_runs = [
                _serial_run(system, metadata, x0, args.t_end, args.dt)
                for _ in range(args.repeats)
            ]
            serial_result = serial_runs[-1][0]
            serial_metrics = serial_runs[-1][1]
            serial_wall = statistics.median(
                metrics["wall"] for _, metrics in serial_runs
            )
            serial_packet = (
                serial_result.t,
                serial_result.x[:, 0],
                serial_result.q,
                {
                    "wall": serial_wall,
                    "rhs": serial_metrics["rhs"],
                    "guards": serial_metrics["guards"],
                    "localizations": serial_metrics["localizations"],
                    "localization_guard_evaluations":
                        serial_metrics["localization_guard_evaluations"],
                    "events": serial_result.n_events,
                },
            )
        serial_t, serial_bus, serial_q, serial = comm.bcast(
            serial_packet, root=0
        )

        local_ids = np.array_split(
            np.arange(n_converters), n_processes
        )[rank]
        partition_runs = []
        communication_runs = []
        last_partition = None
        for _ in range(args.repeats):
            measured_comm = _MeasuredComm(comm)
            partitioned_system = PartitionedSystem(
                system, local_ids, comm=measured_comm
            )
            controllers = (
                [SlidingModeDroop(
                    local_ids, V_ref=24.0, lam=1.0, R_d=0.25, h=0.5
                )]
                if local_ids.size else []
            )
            start = time.perf_counter()
            last_partition = simulate_partitioned(
                partitioned_system,
                controllers,
                args.t_end,
                local_state=partitioned_system.state_from_global(x0),
                v_bus=x0[partitioned_system.mapping.bus_voltage_dof],
                dt=args.dt,
            )
            partition_runs.append(time.perf_counter() - start)
            communication_runs.append((
                measured_comm.allreduce_calls + measured_comm.allgather_calls,
                measured_comm.input_payload_bytes,
                measured_comm.collective_seconds,
            ))

        local_rhs = last_partition.n_rhs_evaluations
        local_guards = last_partition.n_guard_evaluations
        local_localizations = last_partition.n_event_localizations
        local_events = last_partition.n_events
        partitioned_metrics = {
            "wall": statistics.median(
                _reduce_max(comm, elapsed, mpi) for elapsed in partition_runs
            ),
            "rhs_total": _reduce_sum(comm, local_rhs),
            "rhs_max_rank": _reduce_max(comm, local_rhs, mpi),
            "guards_total": _reduce_sum(comm, local_guards),
            "localizations_total": _reduce_sum(comm, local_localizations),
            "events_total": _reduce_sum(comm, local_events),
        }
        comm_metrics = {
            "calls_total": _reduce_sum(
                comm,
                sum(metrics[0] for metrics in communication_runs[-1:]),
            ),
            "bytes_total": _reduce_sum(
                comm,
                sum(metrics[1] for metrics in communication_runs[-1:]),
            ),
            "seconds_max_rank": _reduce_max(
                comm, communication_runs[-1][2], mpi
            ),
        }

        equivalent_runs = []
        equivalent_communication_runs = []
        last_equivalent = None
        local_equivalent_group_ids = np.array_split(
            np.arange(1), n_processes
        )[rank]
        for _ in range(args.repeats):
            measured_equivalent_comm = _MeasuredComm(comm)
            equivalent_system = EquivalentCircuitSystem(
                system,
                [np.arange(n_converters)],
                local_group_ids=local_equivalent_group_ids,
                comm=measured_equivalent_comm,
            )
            last_equivalent = _equivalent_replay_run(
                equivalent_system,
                x0,
                args.t_end,
                args.dt,
                serial_t,
                serial_q,
            )
            equivalent_runs.append(last_equivalent)
            equivalent_communication_runs.append((
                measured_equivalent_comm.allreduce_calls
                + measured_equivalent_comm.allgather_calls,
                measured_equivalent_comm.input_payload_bytes,
                measured_equivalent_comm.collective_seconds,
            ))
        equivalent = {
            "wall": statistics.median(
                _reduce_max(comm, result["wall"], mpi)
                for result in equivalent_runs
            ),
            "rhs_total": _reduce_sum(comm, last_equivalent["rhs"]),
            "rhs_max_rank": _reduce_max(
                comm, last_equivalent["rhs"], mpi
            ),
            "events": last_equivalent["events"],
            "guards": 0,
            "localizations": 0,
        }
        equivalent_comm_metrics = {
            "calls_total": _reduce_sum(
                comm,
                sum(metrics[0] for metrics in equivalent_communication_runs[-1:]),
            ),
            "bytes_total": _reduce_sum(
                comm,
                sum(metrics[1] for metrics in equivalent_communication_runs[-1:]),
            ),
            "seconds_max_rank": _reduce_max(
                comm, equivalent_communication_runs[-1][2], mpi
            ),
        }

        serial_error = float(np.max(np.abs(
            np.interp(serial_t, last_partition.t, last_partition.v_bus)
            - serial_bus
        )))
        equivalent_error = float(np.max(np.abs(
            np.interp(serial_t, last_equivalent["t"], last_equivalent["bus"])
            - serial_bus
        )))
        if rank == 0:
            row = _make_row(
                n_converters,
                n_processes,
                serial,
                partitioned_metrics,
                equivalent,
                comm_metrics,
                equivalent_comm_metrics,
                serial_error,
                equivalent_error,
            )
            row.update({
                "t_end_s": args.t_end,
                "dt_s": args.dt,
                "line_resistance_ohm": 0.07,
                "line_inductance_H": 10e-6,
                "resistive_load_ohm": 20.0,
                "constant_power_load_W": 150.0,
                "source_voltage_V": 48.0,
                "buck_inductance_H": 470e-6,
                "buck_resistance_ohm": 0.05,
                "converter_capacitance_F": 470e-6,
                "bus_capacitance_F": 1000e-6,
                "controller_V_ref_V": 24.0,
                "controller_R_d_ohm": 0.25,
                "controller_h": 0.5,
                "host": platform.node(),
                "cpu_count": os.cpu_count(),
                "machine": platform.machine(),
                "processor": platform.processor(),
                "mpi_library": _mpi_version(mpi),
            })
            rows.append(row)
            print(
                f"N={n_converters:>3}, serial={row['serial_seconds']:.4f}s, "
                f"partitioned={row['partitioned_seconds']:.4f}s, "
                f"equivalent-replay={row['equivalent_replay_seconds']:.4f}s, "
                f"states={row['serial_continuous_states']}/"
                f"{row['partitioned_continuous_states_per_rank_max']}/"
                f"{row['equivalent_continuous_states']}, "
                f"collective-input="
                f"{row['partitioned_collective_input_bytes_total']}/"
                f"{row['equivalent_collective_input_bytes_total']} B, "
                f"errors={serial_error:.2e}/{equivalent_error:.2e} V"
            )

    if rank != 0:
        return

    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    csv_path = output_dir / f"partitioned_benchmark_p{n_processes}.csv"
    with csv_path.open("w", newline="") as output_file:
        writer = csv.DictWriter(output_file, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

    counts = np.asarray([row["converters"] for row in rows])
    figure, axes = plt.subplots(2, 2, figsize=(12, 8), constrained_layout=True)
    axes[0, 0].plot(
        counts, [row["serial_seconds"] for row in rows],
        marker="o", label="serial full-state",
    )
    axes[0, 0].plot(
        counts, [row["partitioned_seconds"] for row in rows],
        marker="s", label=f"partitioned full-state ({n_processes} rank)",
    )
    axes[0, 0].plot(
        counts, [row["equivalent_replay_seconds"] for row in rows],
        marker="^", label=f"partitioned equivalent replay ({n_processes} rank)",
    )
    axes[0, 0].set_title("Runtime")
    axes[0, 0].set_xlabel("Converters")
    axes[0, 0].set_ylabel("Median runtime [s]")
    axes[0, 0].legend()
    axes[0, 0].grid(True, alpha=0.3)

    axes[0, 1].plot(
        counts, [row["serial_continuous_states"] for row in rows],
        marker="o", label="serial total",
    )
    axes[0, 1].plot(
        counts,
        [row["partitioned_continuous_states_per_rank_max"] for row in rows],
        marker="s", label="partitioned max per rank",
    )
    axes[0, 1].plot(
        counts, [row["equivalent_continuous_states"] for row in rows],
        marker="^", label="equivalent total",
    )
    axes[0, 1].plot(
        counts, [row["equivalent_continuous_states_per_rank_max"] for row in rows],
        marker="v", label="equivalent max per rank",
    )
    axes[0, 1].set_title("Continuous electrical states")
    axes[0, 1].set_xlabel("Converters")
    axes[0, 1].set_ylabel("States")
    axes[0, 1].legend()
    axes[0, 1].grid(True, alpha=0.3)

    axes[1, 0].plot(
        counts,
        [row["partitioned_collective_input_bytes_total"] for row in rows],
        marker="D", label="partitioned full-state",
    )
    axes[1, 0].plot(
        counts,
        [row["equivalent_collective_input_bytes_total"] for row in rows],
        marker="^", label="partitioned equivalent",
    )
    axes[1, 0].set_title("Collective input payload")
    axes[1, 0].set_xlabel("Converters")
    axes[1, 0].set_ylabel("Bytes submitted across ranks")
    axes[1, 0].legend()
    axes[1, 0].grid(True, alpha=0.3)

    axes[1, 1].plot(
        counts, [row["partitioned_vs_serial_max_bus_error_V"] for row in rows],
        marker="s", label="partitioned vs serial",
    )
    axes[1, 1].plot(
        counts, [row["equivalent_vs_serial_max_bus_error_V"] for row in rows],
        marker="^", label="equivalent replay vs serial",
    )
    axes[1, 1].set_title("Maximum bus-voltage difference")
    axes[1, 1].set_xlabel("Converters")
    axes[1, 1].set_ylabel("Maximum absolute error [V]")
    axes[1, 1].set_yscale("log")
    axes[1, 1].legend()
    axes[1, 1].grid(True, which="both", alpha=0.3)

    figure.suptitle(
        f"Parallel-buck benchmark: {n_processes} process(es), "
        "homogeneous branches; equivalent timing excludes guard/event search"
    )
    plot_path = output_dir / f"partitioned_benchmark_p{n_processes}.png"
    figure.savefig(plot_path, dpi=160)
    plt.close(figure)
    print(f"saved {csv_path} and {plot_path}")
    if n_processes == 1:
        print(
            "One process measures partitioning overhead and logical collective "
            "payload only; it is not a parallel speedup result."
        )


if __name__ == "__main__":
    main()
