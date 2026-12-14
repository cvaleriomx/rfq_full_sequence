"""Grounded electrodes for the self-field solve."""
from ..geometry.native_vanes import native_conductors


def grounded_solver(wp, tracking):
    solver = wp.MultiGrid3D(mgtol=float(tracking.get("sc_tolerance_v", 1e-4)),
                            mgmaxiters=int(tracking.get("sc_max_iters", 200)))
    wp.registersolver(solver)
    for group in native_conductors(wp, tracking["geometry_manifest"], grounded=True):
        solver.installconductor(group)
    return solver
