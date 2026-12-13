#!/usr/bin/env python3
"""Benchmark one shared-bus scenario against the serial and ROSS solvers."""

import argparse
import csv
import os
import random
import re
import subprocess
import tempfile
import time
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]


def command(args, *, cwd, stdout=subprocess.PIPE):
    start = time.perf_counter()
    result = subprocess.run(
        args, cwd=cwd, stdout=stdout, stderr=subprocess.PIPE, text=True, check=True
    )
    return time.perf_counter() - start, result.stdout


def statistic(output, label):
    match = re.search(
        r"^\s*" + re.escape(label) + r"\s+([0-9.]+)(?: seconds)?\s*$", output, re.M
    )
    if not match:
        raise ValueError(f"ROSS statistic not found: {label}")
    return float(match.group(1))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build-dir", type=Path, default=ROOT / "build-engine")
    parser.add_argument("--ranks", type=int, nargs="+", default=[1, 2, 3, 6])
    parser.add_argument("--strong-converters", type=int, default=16)
    parser.add_argument("--converters-per-rank", type=int, default=2)
    parser.add_argument("--repeats", type=int, default=5)
    parser.add_argument("--warmups", type=int, default=1)
    parser.add_argument("--raw", type=Path, default=ROOT / "scaling_measurements.csv")
    args = parser.parse_args()
    ranks = sorted(set(args.ranks))
    if (not ranks or ranks[0] != 1 or args.strong_converters < ranks[-1] or
            args.converters_per_rank < 1 or args.repeats < 1 or args.warmups < 0):
        parser.error("Ranks must include 1 and not exceed strong converters; "
                     "converters per rank and repeats must be positive")
    if args.raw.exists():
        parser.error("Output already exists; choose a new output path")

    build = args.build_dir.resolve()
    serial = build / "simulate_serial"
    parallel = build / "simulate_ross_equivalent"
    compare = build / "test_ross_output"
    for path in (serial, parallel, compare):
        if not path.is_file():
            parser.error(f"Required executable not found: {path}")

    mpi = ["mpirun", "--bind-to", "core", "--map-by", "core"]
    binding = subprocess.run(
        mpi + ["--report-bindings", "-np", str(ranks[-1]), "/bin/true"],
        text=True,
        capture_output=True,
        check=True,
    )
    bindings = re.findall(r"rank (\d+) bound to socket (\d+)\[core (\d+)", binding.stderr)
    if len(bindings) != ranks[-1] or len({(socket, core) for _, socket, core in bindings}) != ranks[-1]:
        raise RuntimeError("Could not verify one distinct physical core per MPI rank")
    rank_zero = next((socket, core) for rank, socket, core in bindings if rank == "0")
    topology = subprocess.run(["lscpu", "-p=CPU,CORE,SOCKET"], text=True,
                              capture_output=True, check=True).stdout
    allowed = os.sched_getaffinity(0)
    serial_cpus = []
    for line in topology.splitlines():
        if line.startswith("#"):
            continue
        cpu_id, core, socket = line.split(",")
        if (socket, core) == rank_zero and int(cpu_id) in allowed:
            serial_cpus.append(cpu_id)
    if not serial_cpus:
        raise RuntimeError("Could not identify the serial baseline's physical core")
    serial_prefix = ["taskset", "-c", ",".join(serial_cpus)]

    strong_n, per_rank = args.strong_converters, args.converters_per_rank
    serial_sizes = sorted({strong_n, *(per_rank * rank for rank in ranks)})
    configs = [("strong", rank, strong_n) for rank in ranks]
    configs += [("weak", rank, per_rank * rank) for rank in ranks]
    records = []
    rng = random.Random(127)

    with tempfile.TemporaryDirectory(prefix="dc-scaling-") as directory:
        work = Path(directory)

        def run_serial(n, repeat):
            output_path = work / f"serial-{n}.csv"
            with output_path.open("w") as output:
                wall, _ = command(
                    serial_prefix + [str(serial), f"--converters={n}",
                                     "--heterogeneous", "--load-step"],
                    cwd=work,
                    stdout=output,
                )
            if repeat >= 0:
                records.append({"case": "serial", "ranks": 1, "converters": n,
                                "repeat": repeat, "wall_s": wall})

        def run_ross(case, rank, n, repeat):
            wall, output = command(
                mpi + ["-np", str(rank), str(parallel),
                       f"--synch={1 if rank == 1 else 2}",
                       f"--converters={n}", "--heterogeneous=1", "--load-step=1"],
                cwd=work,
            )
            if output is None:
                raise RuntimeError("ROSS did not provide its statistics")
            subprocess.run(
                [str(compare), str(work / f"serial-{n}.csv"),
                 str(work / "buck_boost_ross_equivalent.csv"), "8001", str(n)],
                cwd=work, stdout=subprocess.DEVNULL, check=True,
            )
            if repeat >= 0:
                payload = re.search(r"Model event payload size: (\d+) bytes", output)
                if not payload:
                    raise ValueError("ROSS model payload size not found")
                records.append({
                    "case": case, "ranks": rank, "converters": n,
                    "repeat": repeat, "wall_s": wall,
                    "ross_s": statistic(output, ": Running Time ="),
                    "events": int(statistic(output, "Total Events Processed")),
                    "remote_events": int(statistic(output, "Total Remote (network) Events Processed")),
                    "gvt_allreduces": int(statistic(output, "Total All Reduce Calls")),
                    "payload_bytes": int(payload.group(1)),
                })

        for _ in range(args.warmups):
            for n in serial_sizes:
                run_serial(n, -1)
            for case, rank, n in configs:
                run_ross(case, rank, n, -1)

        for repeat in range(args.repeats):
            order = serial_sizes.copy()
            rng.shuffle(order)
            for n in order:
                run_serial(n, repeat)
        for repeat in range(args.repeats):
            order = configs.copy()
            rng.shuffle(order)
            for case, rank, n in order:
                run_ross(case, rank, n, repeat)
                print(f"{case}: ranks={rank}, converters={n}, run={repeat + 1}", flush=True)

    fields = ["case", "ranks", "converters", "repeat", "wall_s", "ross_s",
              "events", "remote_events", "gvt_allreduces", "payload_bytes"]
    with args.raw.open("x", newline="") as output:
        writer = csv.DictWriter(output, fieldnames=fields)
        writer.writeheader()
        writer.writerows(records)
    print(f"Measurements: {args.raw}")


if __name__ == "__main__":
    main()
