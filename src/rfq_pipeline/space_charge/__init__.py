"""Grounded electrodes for the self-field solve."""
import json
from pathlib import Path

from ..geometry.native_vanes import native_conductors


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
