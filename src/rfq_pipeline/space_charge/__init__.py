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


def revolution_surface(wp, z, radius, rmax, points=32):
    """Grounded surface of revolution r(z), assembled from pieces of a few nodes.

    Generating one ZSrfrvOut over the whole profile allocates temporaries that
    grow with grid points times profile nodes (about 9 GB for 16 x 4200 cells
    and 1985 nodes). Consecutive pieces share their end node, so their union
    is the same surface; each piece is evaluated only over its own z range.
    """
    surface = None
    for start in range(0, len(z) - 1, points):
        end = min(start + points, len(z) - 1)
        piece = wp.ZSrfrvOut(rofzdata=list(radius[start:end + 1]), zdata=list(z[start:end + 1]),
                             zmin=float(z[start]), zmax=float(z[end]), rmax=float(rmax), voltage=0.)
        surface = piece if surface is None else surface + piece
    return surface


def rz_solver(wp, tracking, x_axis, y_axis, z_axis):
    """Axisymmetric self-field solve; particles, RF map and scraper stay 3D.

    The radial mesh keeps the transverse 3D spacing. The outer wall is the
    largest circle inside the square field domain; particles beyond it are lost. With ``mean_profile`` a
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
    # The square transport grid reaches past the RZ circle along the diagonals
    # between the vanes. A particle deposited there, far enough beyond the
    # radial grid, corrupts the multigrid solve (the potential diverges in one
    # step and the kick throws out the whole beam), so it is removed at r = outer.
    wp.top.prwall = float(outer)
    if tracking.get("space_charge_vanes") == "mean_profile":
        z, radius = mean_vane_profile(tracking["geometry_manifest"])
        if radius.max() >= outer:
            raise ValueError("The mean vane profile reaches the outer self-field wall")
        solver.installconductor(revolution_surface(wp, z, radius, outer))
    return solver


def mean_profile_scraper(wp, manifest_path):
    """Axisymmetric scraper: a particle is lost once its radius exceeds the mean
    vane tip distance at its z, the same surface the rz self-field grounds."""
    z, radius = mean_vane_profile(manifest_path)
    body = float(json.loads(Path(manifest_path).read_text())["body_radius_m"])

    class MeanProfileScraper(wp.Assembly):
        def __init__(self):
            wp.Assembly.__init__(self, v=0., condid=1, generatord=self.signed_distance)

        def signed_distance(self, xcent, ycent, zcent, n, x, y, zz, distance):
            # Positive outside the conductor, as in the swept vane scrapers.
            distance[:] = np.maximum.reduce([np.interp(zz, z, radius) - np.hypot(x, y),
                                             z[0] - zz, zz - z[-1]])

        def getextent(self):
            return wp.ConductorExtent([-body, -body, float(z[0])], [body, body, float(z[-1])], [0., 0., 0.])

    return MeanProfileScraper()
