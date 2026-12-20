"""Grounded electrodes for the self-field solve."""
import json
from pathlib import Path

import numpy as np

from ..geometry.native_vanes import native_conductors, profile


def grounded_solver(wp, tracking):
    solver = wp.MultiGrid3D(mgtol=float(tracking.get("sc_tolerance_v", 1e-4)),
                            mgmaxiters=int(tracking.get("sc_max_iters", 200)))
    wp.registersolver(solver)
    manifest = Path(tracking["geometry_manifest"])
    extended = json.loads(manifest.read_text()).get("extend_to_boundary", False)
    padding = max(solver.dx, solver.dy) if extended else 0.
    for group in native_conductors(wp, manifest, grounded=True, padding=padding):
        solver.installconductor(group)
    return solver


def mean_vane_profile(manifest_path):
    """Tip distance from the axis averaged over the four vanes at each z node."""
    path = Path(manifest_path)
    manifest = json.loads(path.read_text())
    nodes, tips = None, []
    for item in manifest["conductors"]:
        with np.load(path.parent / item["mesh"]) as data:
            _, _, z, tip = profile(data["vertices_m"], item)
        if nodes is not None and not np.array_equal(nodes, z):
            raise ValueError("The mean vane profile requires identical z nodes")
        nodes = z
        tips.append(tip)
    if len(tips) != 4:
        raise ValueError("The mean vane profile requires four vanes")
    radius = np.mean(tips, axis=0)
    if not (np.isfinite(radius).all() and radius.min() > 0 and np.all(np.diff(nodes) > 0)):
        raise ValueError("Invalid vane tip profile")
    return nodes, radius


def rz_solver(wp, tracking, x_axis, y_axis, z_axis):
    """Axisymmetric self-field solve; particles, RF map and scraper stay 3D.

    The radial mesh keeps the transverse 3D spacing. The outer wall is the
    largest circle inside the square field domain. With ``mean_profile`` a
    grounded surface of revolution follows the mean of the four vane tips.
    """
    outer = min(-x_axis[0], x_axis[-1], -y_axis[0], y_axis[-1])
    nx = int(tracking.get("solver_nx", 32))
    nr = max(4, int(round(nx * outer / (x_axis[-1] - x_axis[0]))))
    solver = wp.MultiGridRZ(mgtol=float(tracking.get("sc_tolerance_v", 1e-4)),
                            mgmaxiters=int(tracking.get("sc_max_iters", 200)),
                            nx=nr, ny=0, nz=int(tracking.get("solver_nz", 64)),
                            xmmin=0., xmmax=float(outer), ymmin=0., ymmax=0.,
                            zmmin=float(z_axis[0]), zmmax=float(z_axis[-1]))
    wp.registersolver(solver)
    if tracking.get("space_charge_vanes") == "mean_profile":
        z, radius = mean_vane_profile(tracking["geometry_manifest"])
        if radius.max() >= outer:
            raise ValueError("The mean vane profile reaches the outer self-field wall")
        solver.installconductor(wp.ZSrfrvOut(rofzdata=list(radius), zdata=list(z),
                                             zmin=float(z[0]), zmax=float(z[-1]),
                                             rmax=float(outer), voltage=0.))
    return solver
