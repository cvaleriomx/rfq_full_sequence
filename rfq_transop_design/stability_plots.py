"""Plots for the fixed-geometry study. No extra tracking monitors."""
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
import numpy as np
import pandas as pd


def plot_study(out, tunes, sizes, contours, results, current):
    colors = dict(x="#18779e", y="#bd4e14", l="#07805a")
    z = (tunes.z_start_cm+tunes.z_end_cm)/200
    fig, axes = plt.subplots(2, 2, figsize=(12, 8), layout="constrained")
    for col, (key, title) in enumerate((("zero", "Zero current"), ("beam", f"{current:g} mA"))):
        ax = axes[0, col]
        for a, color in colors.items():
            mu = tunes[f"{key}_{a}_deg"]
            ax.plot(z, mu, ".-", color=color, label=a.upper(), lw=1)
            bad = tunes[f"{key}_{a}_status"] != "elliptic"
            ax.scatter(z[bad], np.full(bad.sum(), -3-4*"xyl".index(a)), marker="x", s=13, color=color)
        ax.set(xlabel="Position [m]", ylabel="Local advance [deg / two cells]", title=title)
        ax.set_ylim(bottom=-15)
        ax.axhline(0, color="#999999", lw=.6)
        ax.legend(ncol=3, fontsize=8)
    for a, color in colors.items():
        ax = axes[1, 0]
        ax.plot(z, tunes[f"eta_{a}"].where(tunes[f"resolved_{a}"]), ".-", lw=1,
                color=color, label=a.upper())
    ax.set(xlabel="Position [m]", ylabel="Tune depression σ / σ₀", title="Resolved periods by axis")
    ax.legend(ncol=3)
    ax = axes[1, 1]
    for ratio in (.5, 1, 2):
        ax.axvline(ratio, ls=":", color="#999999")
    valid = tunes[tunes.resolved]
    for a in "xy":
        for inside, group in valid.groupby("within_envelope_limits"):
            label = a.upper() if inside else f"{a.upper()} after limit"
            ax.scatter(group[f"ratio_l_{a}"], group[f"eta_{a}"], label=label,
                       marker="o" if inside else "x", color=colors[a], s=18, alpha=.75)
    ax.set(xlabel="Longitudinal / transverse advance", ylabel="Transverse tune depression",
           title="Hofmann coordinates · guides at 1:2, 1:1, 2:1", xlim=(0, None))
    if len(valid):
        ax.legend(fontsize=8)
    fig.suptitle("Local two-cell maps  ·  × below zero indicates unavailable phase")
    fig.savefig(out/"stability.png", dpi=160)
    plt.close(fig)

    fig, axes = plt.subplots(1, 2, figsize=(12, 4.5), layout="constrained")
    for name, group in contours.groupby("section", sort=False):
        last = group[group.cell == group.cell.max()]
        x, y = last.phase_deg, last.delta_mev*1000
        line, = axes[0].plot(x, y, label=f"{name} · cell {last.cell.iloc[0]}")
        axes[0].plot(x, -y, color=line.get_color())
    axes[0].set(xlabel="Absolute synchronous-frame phase [deg]", ylabel="ΔW [keV]",
                title="Local separatrices at section exits")
    axes[0].legend(fontsize=8)
    axes[1].plot(sizes.z_cm/100, sizes.area_kev_deg, color=colors["l"])
    axes[1].set(xlabel="Position [m]", ylabel="Area [keV deg]", title="Frozen bucket area")
    fig.suptitle("Averaged two-term model · zero current")
    fig.savefig(out/"buckets.png", dpi=160)
    plt.close(fig)

    fig, axes = plt.subplots(len(results), 1, figsize=(10, 2.2*len(results)+1),
                             sharex=True, squeeze=False, layout="constrained")
    for ax, row in zip(axes[:, 0], results.itertuples()):
        df = pd.read_csv(out/f"acceptance_{row.model}.csv")
        grid = df.pivot(index="injection_kev", columns="delta_phase_deg", values="in_window")
        ax.pcolormesh(grid.columns, grid.index, grid.to_numpy(dtype=int), shading="nearest",
                      cmap=ListedColormap(["#e6ecf1", "#057966"]), vmin=0, vmax=1)
        ax.axhline(grid.index[len(grid)//2], color="#213247", lw=.8, ls=":")
        label = row.model.replace("_", " ").replace("x", " × ")
        ax.set(ylabel="Input [keV]", title=f"{label}  ·  {row.nominal_phase_pct:.1f}% at nominal energy")
    axes[-1, 0].set_xlabel("Injection phase offset from reference [deg]")
    fig.suptitle("On-axis scan · green reaches the exit energy window · zero current")
    fig.savefig(out/"acceptance.png", dpi=160)
    plt.close(fig)
