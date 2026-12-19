"""Plot the phase space of completed tracking runs from their saved plane crossings.

No new simulation: each run's crossings.csv holds x, y, the velocities and the RF
phase of every particle at each diagnostic plane. Particles are grouped by their
fate at the last plane: captured (energy within the capture tolerance), outside
the tolerance, or lost before the exit.

    python scripts/phase_space.py outputs/MIRFQ1/runs/run_001 outputs/MIRFQ1/runs/run_002 \
        --labels id355 baseline --compare outputs/MIRFQ1/optimization/run_002/phase_space_exit.png

Writes figures/phase_space.png in every run, and with --compare one figure that
puts every run's exit plane side by side.
"""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import yaml

LIGHT_SPEED_MPS = 299792458.0
PROTON_REST_MEV = 938.27208816
TEXT, MUTED = "#191919", "#666666"
GROUPS = [("captured", "Capturadas", "#257de0"),
          ("outside", "Fuera de tolerancia", "#f47230"),
          ("lost", "Perdidas antes de la salida", "#00b894")]


def load(run):
    case = yaml.safe_load((run/"config.yaml").read_text())
    cfg = json.loads((run/"particles_final.json").read_text())
    data = pd.read_csv(run/"crossings.csv", float_precision="round_trip")
    data = data[data.dir == 1].sort_values("t_cross").drop_duplicates(["z", "pid"])
    speed2 = data.vx**2 + data.vy**2 + data.vz**2
    gamma = (1-speed2/LIGHT_SPEED_MPS**2)**-.5
    data["energy"] = PROTON_REST_MEV*(gamma-1)
    data["bg"] = gamma*data.vz/LIGHT_SPEED_MPS
    data["xp"] = 1e3*data.vx/data.vz
    data["yp"] = 1e3*data.vy/data.vz
    data["x"] *= 1e3
    data["y"] *= 1e3
    planes = list(cfg["planes_m"])
    target = case["beam"]["energy_target_mev"]
    tolerance = case["diagnostics"]["capture_tolerance"]
    exit_ = data[data.z == planes[-1]].set_index("pid").energy
    fate = pd.Series("lost", index=data.pid.unique())
    fate[exit_.index] = np.where(abs(exit_/target-1) < tolerance, "captured", "outside")
    data["fate"] = data.pid.map(fate)
    return data, planes, target, tolerance, cfg["particles"]


def emittance(g, u, up):
    """Normalized RMS emittance in mm mrad."""
    if len(g) < 3:
        return np.nan
    a, b = g[u]-g[u].mean(), g[up]-g[up].mean()
    return g.bg.mean()*np.sqrt((a*a).mean()*(b*b).mean()-(a*b).mean()**2)


def relative_phase(events):
    """Phase relative to the circular mean of the captured particles, in [-180, 180)."""
    ref = events[events.fate == "captured"]
    ref = ref if len(ref) else events
    mean = np.angle(np.exp(1j*np.deg2rad(ref.phase_deg)).mean(), deg=True)
    return (events.phase_deg-mean+180) % 360-180


def view(values):
    """Central 99 % of the values, padded by 30 %."""
    values = values[np.isfinite(values)]
    if not len(values):
        return None
    lo, hi = np.percentile(values, [.5, 99.5])
    pad = .3*(hi-lo) or 1e-3*max(abs(lo), 1)
    return lo-pad, hi+pad


def scatter(ax, events, x, y):
    """Plot every group; frame the view on the captured particles and count the rest."""
    for key, label, color in GROUPS:
        mask = (events.fate == key).to_numpy()
        ax.scatter(x[mask], y[mask], s=1.5, lw=0, color=color, alpha=.5, label=label, rasterized=True)
    ax._phase_data = (x, y, (events.fate == "captured").to_numpy())
    frame(ax)


def frame(ax, xlim=None, ylim=None):
    x, y, cap = ax._phase_data
    ref = cap if cap.any() else np.ones_like(cap)
    xlim = xlim or view(x[ref])
    ylim = ylim or view(y[ref])
    if xlim:
        ax.set_xlim(xlim)
    if ylim:
        ax.set_ylim(ylim)
    lo_x, hi_x = ax.get_xlim()
    lo_y, hi_y = ax.get_ylim()
    out = int(((x < lo_x) | (x > hi_x) | (y < lo_y) | (y > hi_y)).sum())
    if getattr(ax, "_out_label", None):
        ax._out_label.remove()
        ax._out_label = None
    if out:
        ax._out_label = ax.text(.98, .03, f"{out} fuera de vista", transform=ax.transAxes,
                                ha="right", va="bottom", fontsize=7, color=MUTED)


def style(ax, xlabel, ylabel, title=None):
    ax.set_xlabel(xlabel, color=MUTED)
    ax.set_ylabel(ylabel, color=MUTED)
    if title:
        ax.set_title(title, fontsize=9, color=TEXT)
    ax.tick_params(colors=MUTED, labelsize=8)
    ax.grid(color="#e6e6e6", lw=.6)
    ax.set_axisbelow(True)
    for s in ax.spines.values():
        s.set_color("#cccccc")


def panels(axes, events, target, tolerance):
    cap = events[events.fate == "captured"]
    ex, ey = emittance(cap, "x", "xp"), emittance(cap, "y", "yp")
    col = lambda c: events[c].to_numpy()
    scatter(axes[0], events, col("x"), col("xp"))
    style(axes[0], "x [mm]", "x′ [mrad]", f"εn,rms capturadas = {ex:.3f} mm·mrad")
    scatter(axes[1], events, col("y"), col("yp"))
    style(axes[1], "y [mm]", "y′ [mrad]", f"εn,rms capturadas = {ey:.3f} mm·mrad")
    scatter(axes[2], events, col("x"), col("y"))
    style(axes[2], "x [mm]", "y [mm]")
    energy, ref = col("energy"), np.median(col("energy"))
    if np.ptp(energy) < .01*ref:  # entrance: show the small spread around the mean
        scatter(axes[3], events, relative_phase(events).to_numpy(), 1e3*(energy-ref))
        style(axes[3], "Fase relativa [°]", f"W − {ref:.4f} MeV [keV]")
    else:
        scatter(axes[3], events, relative_phase(events).to_numpy(), energy)
        style(axes[3], "Fase relativa [°]", "Energía [MeV]")
        for edge in (1-tolerance, 1+tolerance):  # capture tolerance
            axes[3].axhline(target*edge, color=MUTED, lw=.8, ls="--")
    frame(axes[3], xlim=(-180, 180), ylim=axes[3].get_ylim())


def run_figure(run, label):
    data, planes, target, tolerance, n = load(run)
    fig, axes = plt.subplots(len(planes), 4, figsize=(16, 3.4*len(planes)), layout="constrained")
    axes = np.atleast_2d(axes)
    for row, z in zip(axes, planes):
        events = data[data.z == z]
        panels(row, events, target, tolerance)
        row[0].annotate(f"z = {z:g} m\n{len(events)}/{n} partículas", (-.32, .5),
                        xycoords="axes fraction", ha="right", va="center", fontsize=10, color=TEXT)
    counts = data[data.z == planes[0]].fate.value_counts()
    handles = [plt.Line2D([], [], ls="", marker="o", ms=6, color=c,
                          label=f"{t} ({counts.get(k, 0)})") for k, t, c in GROUPS]
    fig.legend(handles=handles, loc="outside lower center", ncol=3, frameon=False, labelcolor=TEXT)
    fig.suptitle(f"{label} · espacio de fase en cada plano", color=TEXT)
    out = run/"figures"/"phase_space.png"
    out.parent.mkdir(exist_ok=True)
    fig.savefig(out, dpi=130)
    plt.close(fig)
    return out


def compare_figure(runs, labels, out):
    loaded = [load(r) for r in runs]
    fig, axes = plt.subplots(len(runs), 4, figsize=(16, 3.4*len(runs)), layout="constrained")
    axes = np.atleast_2d(axes)
    for row, (data, planes, target, tolerance, n), label in zip(axes, loaded, labels):
        events = data[data.z == planes[-1]]
        panels(row, events, target, tolerance)
        cap = (events.fate == "captured").sum()
        row[0].annotate(f"{label}\nsalida z = {planes[-1]:g} m\ncapturadas {100*cap/n:.1f} %",
                        (-.32, .5), xycoords="axes fraction", ha="right", va="center",
                        fontsize=10, color=TEXT)
    for column in axes.T:  # one view per column, wide enough for every run's captured beam
        xs = [a.get_xlim() for a in column]
        ys = [a.get_ylim() for a in column]
        for a in column:
            frame(a, (min(l for l, _ in xs), max(h for _, h in xs)),
                  (min(l for l, _ in ys), max(h for _, h in ys)))
    handles = [plt.Line2D([], [], ls="", marker="o", ms=6, color=c, label=t) for _, t, c in GROUPS]
    fig.legend(handles=handles, loc="outside lower center", ncol=3, frameon=False, labelcolor=TEXT)
    fig.suptitle("Espacio de fase a la salida del RFQ", color=TEXT)
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=130)
    plt.close(fig)
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("runs", nargs="+", type=Path, help="Completed run folders")
    parser.add_argument("--labels", nargs="+", help="One name per run; default the folder name")
    parser.add_argument("--compare", type=Path, help="Also write the exit planes side by side here")
    args = parser.parse_args()
    labels = args.labels or [r.name for r in args.runs]
    if len(labels) != len(args.runs):
        parser.error("Give one label per run")
    for run, label in zip(args.runs, labels):
        print(run_figure(run, label))
    if args.compare:
        print(compare_figure(args.runs, labels, args.compare))


if __name__ == "__main__":
    main()
