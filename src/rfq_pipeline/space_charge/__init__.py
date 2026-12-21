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
    largest circle inside the square field domain; particles beyond it are lost.
    With ``mean_profile`` a grounded surface of revolution follows the mean of
    the four vane tips. With ``rz_refinement`` a child mesh refines the region
    near the axis, out to the first parent node at or beyond ``radius_m``.
    """
    outer = min(-x_axis[0], x_axis[-1], -y_axis[0], y_axis[-1])
    nx = int(tracking.get("solver_nx", 32))
    nr = max(4, int(round(nx * outer / (x_axis[-1] - x_axis[0]))))
    zmin, zmax = float(z_axis[0]), float(z_axis[-1])
    grid = dict(mgtol=float(tracking.get("sc_tolerance_v", 1e-4)),
                mgmaxiters=int(tracking.get("sc_max_iters", 200)),
                nx=nr, ny=0, nz=int(tracking.get("solver_nz", 64)),
                xmmin=0., xmmax=float(outer), ymmin=0., ymmax=0., zmmin=zmin, zmmax=zmax)
    refine = tracking.get("rz_refinement")
    if refine:
        import warp.field_solvers.MeshRefinement as mesh_refinement
        # WARP's mesh refinement still calls numpy aliases removed in numpy 2.
        for name, function in (("alltrue", np.all), ("sometrue", np.any), ("product", np.prod)):
            if not hasattr(mesh_refinement, name):
                setattr(mesh_refinement, name, function)
        solver = wp.MRBlockRZ(solvergeom=wp.w3d.RZgeom, **grid)
        cells = int(np.ceil(refine["radius_m"]*nr/outer - 1e-9))
        if cells >= nr:
            raise ValueError("The refined RZ region must end inside the outer self-field wall")
        solver.addchild(mins=[0., 0., zmin], maxs=[cells*outer/nr, 0., zmax],
                        refinement=[int(refine["factor_r"]), 1, int(refine["factor_z"])])
    else:
        solver = wp.MultiGridRZ(**grid)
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


def mean_profile_wall(wp, manifest_path):
    """Axisymmetric scraper: particles are lost once their radius reaches the
    mean vane tip distance at their z, the surface the rz self-field grounds.

    Fills WARP's z-dependent absorbing radius top.prwallz, which the Fortran
    particle boundary routine (stckxy3d) applies to every particle each step,
    instead of the much slower ParticleScraper. The radius is constant over
    each cell of WARP's Z_arrays mesh (by default the nz cells of the 3D grid)
    and takes the profile value at the cell center. Call after generate(),
    which sizes that mesh and fills prwallz with top.prwall.
    """
    z, radius = mean_vane_profile(manifest_path)
    top = wp.top
    centers = top.zzmin + (np.arange(top.nzzarr + 1) + 0.5)*top.dzz
    wall = np.array(top.prwallz, dtype=float)
    inside = (centers >= z[0]) & (centers <= z[-1])
    wall[inside] = np.minimum(wall[inside], np.interp(centers[inside], z, radius))
    top.prwallz[:] = wall
    return wall
