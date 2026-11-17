"""Compare switching strategies on a common output grid.

Run from the repository root:
    python scripts/compare_switching_modes.py
"""

from pathlib import Path
import sys
import time

import matplotlib.pyplot as plt
import numpy as np

# Allow direct execution with `python scripts/compare_switching_modes.py`.
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from dcmg import (
    AveragedMode,
    EventDrivenMode,
    IllinoisRootFinder,
    LinearizedProjectionMode,
    NonExactZeroCrossingMode,
    ReducedOrderMode,
    SampledMode,
    SlidingModeDroop,
    simulate,
)
from dcmg.topologies import parallel_bucks


def main():
    net, meta = parallel_bucks(n_conv=3, P_cpl=150.0)
    sys = net.assemble()
    t_end = 1e-3
    dt = 2e-6
    record_dt = 2e-6
    x0 = sys.initial_state(0.0)

    mode_factories = {
        "illinois": lambda: EventDrivenMode(root_finder=IllinoisRootFinder()),
        "sampled": SampledMode,
        "averaged": AveragedMode,
        "non-exact": NonExactZeroCrossingMode,
        "reduced-order": ReducedOrderMode,
        "linearized": LinearizedProjectionMode,
    }
    styles = {
        "illinois": ("C0", "o"),
        "sampled": ("C1", "s"),
        "averaged": ("C2", "^"),
        "non-exact": ("C3", "v"),
        "reduced-order": ("C4", "P"),
        "linearized": ("C5", "D"),
    }

    def run(name, step):
        controller = SlidingModeDroop(
            [0, 1, 2], V_ref=24.0, lam=1.0, R_d=0.25, h=0.5
        )
        start = time.perf_counter()
        result = simulate(
            sys,
            [controller],
            t_end,
            x0=x0,
            mode=mode_factories[name](),
            dt=step,
            record_dt=max(record_dt, step),
            record_idx=[meta["bus"]],
        )
        return result, time.perf_counter() - start

    results = {name: run(name, dt) for name in mode_factories}
    reference = results["illinois"][0]
    time_grid = reference.t
    reference_bus = reference.x[:, 0]

    step_sizes = np.array([0.5, 1.0, 2.0, 4.0]) * 1e-6
    sweeps = {name: [run(name, step) for step in step_sizes]
              for name in mode_factories}
    errors = {}
    walls = {}
    for name, runs in sweeps.items():
        errors[name] = []
        walls[name] = []
        for result, wall in runs:
            bus = np.interp(time_grid, result.t, result.x[:, 0])
            errors[name].append(max(np.max(np.abs(bus - reference_bus)), 1e-12))
            walls[name].append(wall)

    figure, axes = plt.subplots(1, 3, figsize=(16, 5), constrained_layout=True)
    for name, (result, _) in results.items():
        bus = np.interp(time_grid, result.t, result.x[:, 0])
        color, marker = styles[name]
        axes[0].plot(
            time_grid * 1e3,
            bus,
            color=color,
            marker=marker,
            markevery=max(1, len(bus) // 12),
            label=name,
            zorder=3,
        )

    axes[0].set_title("Bus voltage trajectories")
    axes[0].set_xlabel("Time [ms]")
    axes[0].set_ylabel("Bus voltage [V]")
    axes[0].legend()
    axes[0].grid(True, alpha=0.3)

    for name in mode_factories:
        color, marker = styles[name]
        axes[1].plot(
            step_sizes * 1e6,
            walls[name],
            color=color,
            marker=marker,
            label=name,
        )
    axes[1].set_title("Runtime vs. step size")
    axes[1].set_xlabel("Step size [us]")
    axes[1].set_ylabel("Runtime [s]")
    axes[1].set_xscale("log")
    axes[1].set_yscale("log")
    axes[1].grid(True, which="both", alpha=0.3)

    for name in mode_factories:
        color, marker = styles[name]
        axes[2].plot(
            step_sizes * 1e6,
            errors[name],
            color=color,
            marker=marker,
            label=name,
        )
    axes[2].set_title("Error vs. Illinois reference")
    axes[2].set_xlabel("Step size [us]")
    axes[2].set_ylabel("Maximum bus-voltage error [V]")
    axes[2].set_xscale("log")
    axes[2].set_yscale("log")
    axes[2].grid(True, which="both", alpha=0.3)

    output = Path("figures/switching_modes_comparison.png")
    output.parent.mkdir(exist_ok=True)
    figure.savefig(output, dpi=160)
    plt.close(figure)

    print(f"saved {output}")
    for name, (result, wall) in results.items():
        print(
            f"{name:>14}: {wall:.3f} s, "
            f"steps={result.n_steps}, events={result.n_events}"
        )


if __name__ == "__main__":
    main()
