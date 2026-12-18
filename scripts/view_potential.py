"""Explore the external Warp potential saved by a tracking run."""
import argparse
import json
from pathlib import Path
import sys

import h5py
import matplotlib
import numpy as np
from matplotlib.widgets import Slider, CheckButtons


def field_info(run):
    info = json.loads((run / "inputs.json").read_text())
    path = Path(info["field_path"])
    local = run.parent.parent / "fields" / path.parent.parent.name / path.parent.name / path.name
    if local.is_file():
        path = local
    return path, info["intervane_voltage_v"]


def load_map(run):
    path, volts = field_info(run)
    with h5py.File(path, "r") as h:
        if h.attrs["axis_order"] != "xyz" or h.attrs["normalization"] != "per V_intervane":
            raise ValueError("Expected an xyz Warp map normalized by intervane voltage")
        axes = tuple(h[f"axes/{a}_m"][:]*1e3 for a in "xyz")
        # Keep only potential in memory. No disk reads while dragging the slider.
        phi = h["fields/phi_per_v"].astype("float32")[:]
        method = h.attrs["geometry_method"]
    voltage = volts/1000
    phi *= voltage
    return axes, phi, voltage, method


def viewer(run, z_mm, span):
    import matplotlib.pyplot as plt
    (x, y, z), phi, voltage, method = load_map(run)
    if not z[0] <= z_mm <= z[-1] or not span > 0:
        raise ValueError(f"Select z in [{z[0]:.2f}, {z[-1]:.2f}] mm and a positive span")
    ix, iy = np.argmin(abs(x)), np.argmin(abs(y))
    fig = plt.figure(figsize=(12, 6.6))
    grid = fig.add_gridspec(2, 2, left=.07, right=.89, bottom=.22, top=.86,
                            wspace=.23, hspace=.48, width_ratios=[1, 1.33])
    xy = fig.add_subplot(grid[:, 0])
    xz = fig.add_subplot(grid[0, 1])
    yz = fig.add_subplot(grid[1, 1], sharex=xz)
    fig.suptitle(f"{run.name}   ·   Warp {method}   ·   Potencial externo   ·   ΔV = {voltage:g} kV",
                 fontsize=15, y=.97)

    def heat(ax, u, v, values, aspect):
        du, dv = (u[1]-u[0])/2, (v[1]-v[0])/2
        return ax.imshow(values, origin="lower", aspect=aspect, interpolation="nearest",
                         extent=(u[0]-du, u[-1]+du, v[0]-dv, v[-1]+dv),
                         cmap="RdBu_r", vmin=-voltage/2, vmax=voltage/2)

    image = heat(xy, x, y, phi[:, :, 0].T, "equal")
    xy.set(xlabel="x [mm]", ylabel="y [mm]")
    fig.colorbar(image, cax=fig.add_axes([.91,.22,.015,.64]), label="Potencial [kV]")
    markers = []
    for ax, v, values, label, title in [
            (xz, x, phi[:, iy, :], "x", f"XZ   ·   y = {y[iy]:g} mm"),
            (yz, y, phi[ix, :, :], "y", f"YZ   ·   x = {x[ix]:g} mm")]:
        heat(ax, z, v, values, "auto")
        ax.set(xlabel="z [mm]", ylabel=label+" [mm]", title=title)
        markers.append(ax.axvline(z_mm, color="#202830", lw=1.2, ls="--"))
    slider = Slider(fig.add_axes([.12,.085,.60,.035]), "z [mm]", z[0], z[-1],
                    valinit=z_mm, valstep=z, valfmt="%.3f")
    check = CheckButtons(fig.add_axes([.82,.065,.16,.075]), ["Equipotenciales"], [True])
    fig.text(.07,.02,"← / →  un nodo     ·     Clic en XZ o YZ para elegir z     ·     Mueve el cursor para leer el potencial", fontsize=9)
    contours = None

    def update(value):
        nonlocal contours
        i = int(np.argmin(abs(z-value)))
        plane = phi[:, :, i].T
        image.set_data(plane)
        xy.set_title(f"XY   ·   z = {z[i]:.3f} mm")
        if contours is not None:
            contours.remove()
            contours = None
        if check.get_status()[0] and plane.min() < plane.max():
            contours = xy.contour(x, y, plane, levels=np.linspace(-.45,.45,19)*voltage,
                                  colors="#17263a", linewidths=.5, alpha=.68, linestyles="solid")
        width = min(span, z[-1]-z[0])
        start = np.clip(z[i]-width/2, z[0], z[-1]-width)
        xz.set_xlim(start, start+width)
        for mark in markers:
            mark.set_xdata([z[i], z[i]])
        fig.canvas.draw_idle()

    def key(event):
        if event.key in ("left", "right"):
            i = np.argmin(abs(z-slider.val)) + (1 if event.key == "right" else -1)
            slider.set_val(z[np.clip(i, 0, len(z)-1)])

    def click(event):
        if event.inaxes in (xz, yz) and event.button == 1 and not event.inaxes.get_navigate_mode():
            slider.set_val(z[np.argmin(abs(z-event.xdata))])

    def format_coord(u, v, ax):
        i = np.argmin(abs(z-slider.val))
        if ax is xy:
            val = phi[np.argmin(abs(x-u)), np.argmin(abs(y-v)), i]
            labels = "xy"
        else:
            k = np.argmin(abs(z-u))
            val = phi[np.argmin(abs(x-v)), iy, k] if ax is xz else phi[ix, np.argmin(abs(y-v)), k]
            labels = "zx" if ax is xz else "zy"
        return f"{labels[0]}={u:.2f} mm   {labels[1]}={v:.2f} mm   Φ≈{val:.3f} kV"

    for ax in (xy, xz, yz):
        ax.format_coord = lambda u, v, ax=ax: format_coord(u, v, ax)
    slider.on_changed(update)
    check.on_clicked(lambda _: update(slider.val))
    fig.canvas.mpl_connect("button_press_event", click)
    # Matplotlib normally assigns left/right to navigation history.
    for action, arrow in [("back","left"), ("forward","right")]:
        keys = matplotlib.rcParams["keymap."+action]
        if arrow in keys:
            keys.remove(arrow)
    fig.canvas.mpl_connect("key_press_event", key)
    update(slider.val)
    return fig, slider, check


def longitudinal_field(run):
    """Plot the saved signed axial field, independent of the potential slider."""
    import matplotlib.pyplot as plt
    path, volts = field_info(run)
    with h5py.File(path, "r") as h:
        ix, iy = (np.argmin(abs(h[f"axes/{a}_m"][:])) for a in "xy")
        z = h["axes/z_m"][:]*1000
        ez = h["fields/ez_vpm_per_v"][ix, iy, :]*volts/1e6
        method = h.attrs["geometry_method"]
    fig, ax = plt.subplots(figsize=(12, 4.5), layout="constrained")
    fig.canvas.manager.set_window_title(f"{run.name} · Campo longitudinal")
    ax.axhline(0, color="#788693", lw=.7)
    ax.plot(z, ez, color="#006b96", lw=1.1)
    ax.set(xlim=(z[0], z[-1]), xlabel="z [mm]", ylabel=r"$E_z$ [MV/m]",
           title=f"{run.name}   ·   Warp {method}   ·   Campo longitudinal en x = y = 0   ·   ΔV = {volts/1000:g} kV")
    ax.grid(alpha=.2)
    ax.spines[["top", "right"]].set_visible(False)
    return fig


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=int, help="Tracking run number, e.g. 20")
    parser.add_argument("--project", type=Path, default=Path("outputs/MIRFQ1"))
    parser.add_argument("--z", type=float, default=1000., help="Initial z in mm")
    parser.add_argument("--span", type=float, default=120., help="Longitudinal window in mm")
    parser.add_argument("--save", type=Path, help="Save a static image instead of opening a window")
    args = parser.parse_args()
    if args.save:
        matplotlib.use("Agg")
    elif matplotlib.get_backend().lower() == "agg":
        matplotlib.use("MacOSX" if sys.platform == "darwin" else "TkAgg")
    import matplotlib.pyplot as plt
    run = args.project / "runs" / f"run_{args.run:03d}"
    fig, slider, check = viewer(run, args.z, args.span)
    if args.save:
        fig.savefig(args.save, dpi=150)
    else:
        longitudinal_field(run)
        plt.show()


if __name__ == "__main__":
    main()
