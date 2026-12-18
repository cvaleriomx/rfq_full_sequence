"""Run isolated, reflection-symmetric Warp field solves for MIRFQ1 run 020."""
import argparse
import json
from pathlib import Path
import shutil
import time

import numpy as np

from rfq_pipeline.geometry.warp_vanes import load_warp, load_conductors

ROOT = Path("outputs/MIRFQ1")
OUT = ROOT / "boundary_study"
BASE = ROOT / "fields/native/f98658c79bd0712d"
GEOM = ROOT / "geometry/a0525a9f49047cf3"
DESIGN = ROOT / "design/d18c2dcc94a319db"
RADII = (22, 33, 44, 66)


def read(path):
    return json.loads(path.read_text())


def solve(mode, radius):
    start = time.monotonic()
    base = read(BASE / "inputs.json")
    ref = read(BASE / "warp_preparation.json")
    manifest = read(GEOM / "vanes_manifest.json")
    folder = OUT / f"{mode}{radius}"
    folder.mkdir(parents=True, exist_ok=True)
    wall = radius / 1000
    n = round(wall / ref["spacing_m"][0])
    nz = base["nz"]
    assert np.isclose(wall/n, ref["spacing_m"][0], rtol=1e-12, atol=0)
    extended = mode in ("N", "S")
    for a, b in ((0, 1), (2, 3)):
        with np.load(GEOM / manifest["conductors"][a]["mesh"]) as u, np.load(
                GEOM / manifest["conductors"][b]["mesh"]) as v:
            signs = [-1,1,1] if a == 0 else [1,-1,1]
            np.testing.assert_allclose(u["vertices_m"] * signs, v["vertices_m"], atol=1e-14)
    # The native builder takes only the z nodes and tip minima from these rings.
    # Extend the box back one mesh step through the wall to avoid coincident faces.
    manifest["conductors"] = manifest["conductors"][::2]
    if extended:
        manifest["body_radius_m"] = wall + wall/n
    for item in manifest["conductors"]:
        shutil.copyfile(GEOM / item["mesh"], folder / item["mesh"])
    path = folder / "quarter.json"
    path.write_text(json.dumps(manifest, indent=2))
    wp = load_warp()
    wp.top.lprntpara = wp.top.lpsplots = False
    w = wp.w3d
    w.l4symtry = True
    w.nx = w.ny = n
    w.nz = nz
    w.xmmin = w.ymmin = 0.
    w.xmmax = w.ymmax = wall
    w.zmmin, w.zmmax = ref["bounds_m"][2]
    w.boundxy = wp.dirichlet if mode == "D" else wp.neumann
    w.bound0 = w.boundnz = wp.neumann if mode == "N" else wp.dirichlet
    solver = wp.MultiGrid3D(mgtol=base["solver_tolerance_v"], mgmaxiters=base["solver_max_iters"])
    wp.registersolver(solver)
    print("bounds", solver.bounds, "spacing", solver.dx, solver.dy, solver.dz, flush=True)
    np.testing.assert_allclose([solver.dx,solver.dy,solver.dz],ref["spacing_m"],rtol=1e-12,atol=0)
    assert list(solver.bounds) == [wp.neumann,w.boundxy,wp.neumann,w.boundxy,w.bound0,w.boundnz]
    for conductor in load_conductors(wp, path):
        solver.installconductor(conductor)
    wp.package("w3d")
    wp.generate()
    wp.fieldsolve()
    residual = float(solver.mgerror)
    if not 0 <= residual <= base["solver_tolerance_v"]:
        raise RuntimeError(f"Solver residual {residual} V")
    phi = np.asarray(wp.getphi())
    assert phi.shape == (n+1,n+1,nz+1)
    z = np.linspace(w.zmmin, w.zmmax, nz+1)
    x = np.linspace(0,wall,n+1)
    assert all(np.isfinite(row).all() for row in phi)
    mid = nz//2
    half = base["intervane_voltage_v"]/2
    print("wall",phi[-1,0,mid],phi[0,-1,mid],"on axis",phi[0,0,mid],flush=True)
    if mode == "D" or extended:
        np.testing.assert_allclose([phi[-1,0,mid],phi[0,-1,mid]],
                                   [half,-half] if extended else [0,0], atol=.1)
    # Axial lines, full quadrant potential and selected transverse views.
    np.save(folder / "potential_V.npy", phi.astype("float32"))
    np.savez(folder / "axis.npz", z=z, x=x, px=phi[:,0,:], py=phi[0,:,:],
             residual=residual, seconds=time.monotonic()-start)
    print("complete",mode,radius,residual,time.monotonic()-start)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=["D","N","S","F"],
                        help="D finite grounded, N extended Neumann, S extended side Neumann, F finite side Neumann")
    parser.add_argument("radius", type=int, choices=RADII)
    args = parser.parse_args()
    solve(args.mode, args.radius)
