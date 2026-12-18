"""Compare MIRFQ1 on-axis field maps. Supply the design and four field directories."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import h5py
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np
import pandas as pd
from scipy.interpolate import CubicSpline


def read_fields(design, folders):
    profile = design / "vane_geometry.csv"
    digest = sha256(profile.read_bytes()).hexdigest()
    fields = {}
    axes = None
    reference = None
    for folder in folders:
        inputs = json.loads((folder / "inputs.json").read_text())
        report = json.loads((folder / "warp_preparation.json").read_text())
        method = inputs.pop("geometry_method")
        radius = 1000 * inputs.pop("tip_radius_m")
        name = f"{method}_{radius:.1f}"
        inputs.pop("geometry_dir")
        inputs.pop("profiles")
        if reference is None:
            reference = inputs
        if inputs != reference or not report["solver_converged"] or name in fields:
            raise ValueError(f"Check common settings, uniqueness and convergence in {folder}")
        with h5py.File(folder / "fieldmap.h5") as h:
            if (h.attrs["profile_sha256"] != digest or h.attrs["geometry_method"] != method
                    or h.attrs["normalization"] != "per V_intervane" or h.attrs["axis_order"] != "xyz"):
                raise ValueError(f"Incompatible map in {folder}")
            grid = [h[f"axes/{a}_m"][:] for a in "xyz"]
            if axes is not None and not all(np.array_equal(a, b) for a, b in zip(grid, axes)):
                raise ValueError("Field grids differ")
            axes = grid
            i, j = [len(a)//2 for a in grid[:2]]
            if not np.allclose([grid[0][i], grid[1][j]], 0):
                raise ValueError("No on-axis node")
            fields[name] = h["fields/ez_vpm_per_v"][i, j, :]
    expected = {f"{m}_{r}" for m in ("triangles", "native") for r in ("2.0", "2.5")}
    if fields.keys() != expected:
        raise ValueError("Expected native and triangles at both 2.0 and 2.5 mm")
    v = pd.read_csv(profile)
    z = axes[-1]
    # Use the same grid and centered derivative as the Warp preparation stage.
    phi = np.interp(z, v.z_cm*.01, .5*v.A10*np.cos(v.spatial_phase_rad), left=0, right=0)
    derivative = -np.gradient(phi, z, edge_order=2)
    # TRANSOPTR uses the local harmonic amplitude in its energy equation.
    # fort.75 tabulates k in rad/cm. Convert the resulting field to V/m per V.
    zt, _, a10, k = np.loadtxt(design / "verification/points_64/fort.75").T
    wave = CubicSpline(zt, k, bc_type="clamped")
    psi = wave.antiderivative()
    u = np.clip(z*100, zt[0], zt[-1])
    ideal = 50*CubicSpline(zt, a10, bc_type="clamped")(u)*wave(u)*np.sin(psi(u)-psi(zt[0]))
    scale = reference["intervane_voltage_v"]/1e6
    data = pd.DataFrame({"ideal":ideal, **fields, "potential_derivative":derivative}, index=z*100)*scale
    if not np.isfinite(data.values).all():
        raise ValueError("Nonfinite axial field")
    data.index.name = "z_cm"
    return data.loc[0:v.z_cm.max()], pd.read_csv(design / "history.csv")


def summarize(data, history):
    rows = []
    lo = 0.
    for c in history.itertuples():
        sample = data[(data.index >= lo) & (data.index < c.Z_cm)]
        row = dict(cell=c.cell, section=c.section, start_cm=lo, z_cm=(lo+c.Z_cm)/2)
        for name, values in sample.items():
            row[name] = np.sqrt(np.mean(values**2))
        rows.append(row)
        lo = c.Z_cm
    cells = pd.DataFrame(rows)
    stats = []
    for section in ["All", *cells.section.unique()]:
        group = history[history.section == section]
        if section == "All":
            table = data
        else:
            lower = group.Z_cm.iloc[0]-group.L_cm.iloc[0]
            table = data[(data.index >= lower) & (data.index < group.Z_cm.iloc[-1])]
        for name, values in table.items():
            stats.append(dict(section=section, model=name, rms_mv_m=np.sqrt(np.mean(values**2)),
                              peak_mv_m=values.abs().max(),
                              rms_difference_mv_m=np.sqrt(np.mean((values-table.ideal)**2)),
                              correlation=values.corr(table.ideal) if table.ideal.std() > 0 and values.std() > 0 else np.nan))
    return cells, pd.DataFrame(stats)


def style(ax):
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", color="#dae1e7", lw=.7)
    ax.set_axisbelow(True)


def comparison(data, cells, radius):
    fig = plt.figure(figsize=(11, 6.6), layout="constrained")
    gs = fig.add_gridspec(2, 3, height_ratios=[1.15, 1])
    main = fig.add_subplot(gs[0, :])
    zoom = [fig.add_subplot(gs[1, i]) for i in range(3)]
    for name, label, color, line in [
        ("ideal", "TRANSOPTR · dos términos", "#263448", "-"),
        ("triangles_"+radius, "Warp · triangles", "#0074AE", "-"),
        ("native_"+radius, "Warp · native", "#E06015", "--"),
    ]:
        main.plot(cells.z_cm, cells[name], line, lw=2, color=color, label=label)
        for ax in zoom:
            ax.plot(data.index, data[name], line, lw=1.8, color=color)
    main.set(xlim=(0,240), ylim=(0,1.49), ylabel="RMS por celda [MV/m]", xlabel="z [cm]")
    main.legend(ncol=3, loc="upper center", frameon=False)
    style(main)
    for ax, (title, left, right) in zip(zoom, [
            ("Agrupamiento · MB", 30, 36), ("Transición · MBA", 88, 101),
            ("Aceleración · MA", 172, 194)]):
        region = data.loc[left:right]
        extent = abs(region.drop(columns="potential_derivative")).max().max()*1.1
        ax.set(title=title, xlim=(left,right), ylim=(-extent,extent), xlabel="z [cm]")
        style(ax)
    zoom[0].set_ylabel("$E_z$ [MV/m]")
    fig.suptitle(f"MIRFQ1   |   Campo longitudinal sobre el eje   ·   radio {radius} mm", fontsize=16)
    return fig


def changes(cells):
    fig, (ax, lower) = plt.subplots(2, 1, figsize=(11, 6.4), layout="constrained", sharex=True)
    for method, color, line in [("triangles","#0074AE","-"), ("native","#E06015","--")]:
        delta = cells[method+"_2.5"]-cells[method+"_2.0"]
        ax.plot(cells.z_cm, delta*1000, line, color=color, lw=2, label=method)
        for radius, width in [("2.0",1.2), ("2.5",2.4)]:
            mask = cells.ideal > .05
            lower.plot(cells.z_cm, 100*cells[method+"_"+radius]/cells.ideal.where(mask),
                       line, lw=width, color=color, alpha=.55 if width<2 else 1,
                       label=f"{method} · {radius} mm")
    for panel in (ax,lower):
        style(panel)
        panel.legend(ncol=2, frameon=False, fontsize=9, loc="lower center" if panel is ax else "upper left")
        panel.set_xlim(0,240)
        for section in ["MS","MB","MBA","MA","TC"]:
            start = cells.loc[cells.section==section, "start_cm"].iloc[0]
            panel.axvline(start, color="#bdc8ce", lw=.75)
            if panel is ax:
                panel.text(start+1, .94, section, transform=panel.get_xaxis_transform(),
                           color="#485967", fontsize=9)
        panel.margins(y=.28)
    lower.text(.01, .035, "Solo celdas con RMS de TRANSOPTR > 0.05 MV/m",
               transform=lower.transAxes, fontsize=9, color="#49596d")
    ax.axhline(0,color="#56616c",lw=.85)
    ax.set_ylabel("Cambio del RMS por celda [kV/m]")
    lower.set(ylabel="RMS respecto a TRANSOPTR [%]", xlabel="z [cm]")
    fig.suptitle("MIRFQ1   |   Cambio de radio 2.0 → 2.5 mm y ancho 4 → 5 mm", fontsize=16)
    return fig


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("design", type=Path)
    parser.add_argument("fields", nargs=4, type=Path)
    parser.add_argument("--out", type=Path, default=Path("outputs/MIRFQ1/ez_comparison"))
    args = parser.parse_args()
    data, history = read_fields(args.design, args.fields)
    cells, stats = summarize(data, history)
    args.out.mkdir(exist_ok=True, parents=True)
    data.to_csv(args.out/"axis_mv_m.csv")
    cells.to_csv(args.out/"cell_rms_mv_m.csv", index=False)
    stats.to_csv(args.out/"section_stats.csv", index=False)
    print(stats[stats.section=="All"].to_string(index=False))
    with PdfPages(args.out/"MIRFQ1_Ez.pdf") as pdf:
        for name, fig in [("ez_20", comparison(data, cells, "2.0")),
                          ("ez_25", comparison(data, cells, "2.5")),
                          ("ez_change", changes(cells))]:
            fig.savefig(args.out/(name+".png"), dpi=145)
            pdf.savefig(fig)
            plt.close(fig)


if __name__ == "__main__":
    main()
