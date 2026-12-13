import argparse
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def load(path):
    with open(path) as f:
        lines = f.read().splitlines()
    header = [line[2:].strip() for line in lines if line.startswith("#")]
    body = [line for line in lines if line and not line.startswith("#")]
    names = body[0].split(",")
    values = np.array([[float(v) for v in row.split(",")] for row in body[1:]])
    return header, {name: values[:, k] for k, name in enumerate(names)}


def main():
    ap = argparse.ArgumentParser(description="phase portrait and time series of engine CSV runs")
    ap.add_argument("csv", nargs="+")
    ap.add_argument("--labels", nargs="*")
    ap.add_argument("--out", default="runs.png")
    ap.add_argument("--title", default="")
    ap.add_argument("--vref", type=float, default=None)
    ap.add_argument("--iref", type=float, default=None)
    args = ap.parse_args()

    labels = args.labels if args.labels else args.csv
    fig, (ax_p, ax_t) = plt.subplots(1, 2, figsize=(12, 4.8))
    for path, label in zip(args.csv, labels):
        _, d = load(path)
        ax_p.plot(d["v"], d["i"], lw=0.8, label=label)
        ax_p.plot(d["v"][0], d["i"][0], "o", ms=4, color=ax_p.lines[-1].get_color())
        ax_t.plot(d["t"] * 1e3, d["v"], lw=0.8, label=label)
    if args.vref is not None and args.iref is not None:
        ax_p.plot(args.vref, args.iref, "k+", ms=12, mew=2, label="equilibrium")
    ax_p.set_xlabel("capacitor voltage v (V)")
    ax_p.set_ylabel("coil current i (A)")
    ax_p.set_title("phase portrait (dot = start)")
    ax_t.set_xlabel("time (ms)")
    ax_t.set_ylabel("capacitor voltage v (V)")
    ax_t.set_title("voltage over time")
    for ax in (ax_p, ax_t):
        ax.grid(alpha=0.3)
        ax.legend(fontsize=8)
    if args.title:
        fig.suptitle(args.title)
    fig.tight_layout()
    fig.savefig(args.out, dpi=130)
    print("wrote", args.out)


if __name__ == "__main__":
    main()
