"""Axisymmetric self-field option: configuration, mean vane profile and a short run."""
import importlib.util
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import h5py
import numpy as np
import pandas as pd

from rfq_pipeline.case import load_case, parameters
from rfq_pipeline.tracking import tracking_plan

ROOT = Path(__file__).resolve().parents[1]


class RZConfigTests(unittest.TestCase):
    def setUp(self):
        self.case = load_case(ROOT/"configs/mirfq1.yaml")
        self.case["space_charge"]["enabled"] = True

    def test_default_keeps_tracking_inputs(self):
        tracking = parameters(self.case, ROOT)[3]
        self.assertNotIn("space_charge_solver", tracking)
        self.case["space_charge"]["solver"] = "3d"
        self.assertEqual(tracking, parameters(self.case, ROOT)[3])

    def test_rz_choices(self):
        sc = self.case["space_charge"]
        sc["solver"] = "rz"
        for vanes in ("none", "mean_profile"):
            sc["vanes"] = vanes
            tracking = parameters(self.case, ROOT)[3]
            self.assertEqual((tracking["space_charge_solver"], tracking["space_charge_vanes"]),
                             ("rz", vanes))
        sc["vanes"] = "native"
        with self.assertRaisesRegex(ValueError, "mean_profile"):
            parameters(self.case, ROOT)
        sc["solver"], sc["vanes"] = "3d", "mean_profile"
        with self.assertRaisesRegex(ValueError, "native"):
            parameters(self.case, ROOT)
        sc["solver"] = "xy"
        with self.assertRaisesRegex(ValueError, "3d or rz"):
            parameters(self.case, ROOT)

    def test_scraper_choice(self):
        self.assertNotIn("scraper", parameters(self.case, ROOT)[3])
        self.case["tracking"]["scraper"] = "mean_profile"
        self.assertEqual(parameters(self.case, ROOT)[3]["scraper"], "mean_profile")
        self.case["tracking"]["scraper"] = "cylinder"
        with self.assertRaisesRegex(ValueError, "vanes or mean_profile"):
            parameters(self.case, ROOT)

    def test_refinement(self):
        sc = self.case["space_charge"]
        sc["solver"], sc["vanes"] = "rz", "mean_profile"
        plain = parameters(self.case, ROOT)[3]
        self.assertNotIn("rz_refinement", plain)
        sc["refinement"] = dict(radius_mm=5, factor=[2, 1])
        refined = parameters(self.case, ROOT)[3]
        self.assertEqual(refined.pop("rz_refinement"), dict(radius_m=5e-3, factor_r=2, factor_z=1))
        self.assertEqual(refined, plain)              # nothing else changes
        for bad in (dict(radius_mm=0), dict(radius_mm=5, factor=[1, 1]), dict(radius_mm=5, factor=[2.])):
            sc["refinement"] = bad
            with self.assertRaisesRegex(ValueError, "radius_mm"):
                parameters(self.case, ROOT)
        sc["refinement"] = dict(radius_mm=5)
        sc["solver"], sc["vanes"] = "3d", "native"
        with self.assertRaisesRegex(ValueError, "only with solver rz"):
            parameters(self.case, ROOT)

    def test_scraper_mesh(self):
        sc = self.case["space_charge"]
        sc["solver"], sc["vanes"] = "rz", "mean_profile"
        self.assertNotIn("scraper_mesh", parameters(self.case, ROOT)[3])
        sc["scraper_mesh"] = [48, 48]
        self.assertEqual(parameters(self.case, ROOT)[3]["scraper_mesh"], [48, 48])
        for bad in ([48], [48, 2], [48, 48.]):
            sc["scraper_mesh"] = bad
            with self.assertRaisesRegex(ValueError, "two integers"):
                parameters(self.case, ROOT)
        sc["solver"], sc["vanes"], sc["scraper_mesh"] = "3d", "native", [48, 48]
        with self.assertRaisesRegex(ValueError, "only with solver rz"):
            parameters(self.case, ROOT)

    def test_plan_checks(self):
        with tempfile.TemporaryDirectory() as tmp:
            field = Path(tmp)/"empty.h5"
            with h5py.File(field, "w"):
                pass
            with self.assertRaisesRegex(ValueError, "rz solver"):
                tracking_plan(field, dict(space_charge=True, space_charge_solver="rz",
                                          space_charge_vanes="native"))
            with self.assertRaisesRegex(ValueError, "geometry_manifest"):
                tracking_plan(field, dict(space_charge=True, space_charge_solver="rz",
                                          space_charge_vanes="mean_profile"))


@unittest.skipUnless(importlib.util.find_spec("warpoptions"), "Accelerator Warp required")
class RZTrackingTests(unittest.TestCase):
    def test_mean_profile_tracking(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            pd.DataFrame(dict(z_cm=[0., .5, 1.], x_plus_cm=[.3, .35, .3],
                              x_minus_cm=[-.3, -.35, -.3], y_plus_cm=[.35, .3, .35],
                              y_minus_cm=[-.35, -.3, -.35], metal_profile=True,
                              A10=[.1, .1, .1], spatial_phase_rad=[0., 3.14, 6.28])
                         ).to_csv(root/"profile.csv", index=False)
            dc = dict(profiles="profile.csv", tip_radius_m=.0015, body_radius_m=.008,
                      domain_radius_m=.01, nx=24, ny=24, nz=32, intervane_voltage_v=200.,
                      geometry_method="native", z_min_m=-.002, z_max_m=.012)
            track = dict(geometry_manifest="vanes_manifest.json", space_charge=True,
                         space_charge_solver="rz", space_charge_vanes="mean_profile",
                         mode="continuous", injection_periods=1,
                         steps_per_period=20, particles_per_step=8, rf_frequency_hz=162e6,
                         planes_m=[.002, .008], injection_z_m=0., beam_radius_m=.0002,
                         beam_current_a=.001, transverse_velocity_sigma_mps=0.,
                         kinetic_energy_ev=30000., intervane_voltage_v=200.,
                         solver_nx=48, solver_ny=48, solver_nz=32)

            def run(code):
                subprocess.run([sys.executable, "-c", code], cwd=root, check=True,
                               timeout=90, stdout=subprocess.DEVNULL)
            run("from pathlib import Path\n"
                "from rfq_pipeline.config import PipelineConfig\n"
                "from rfq_pipeline.warp_vanes import prepare_warp\n"
                f"prepare_warp(PipelineConfig(Path('.'),Path.cwd(),dict(project=dict(output_dir='.'),warp_vanes={dc!r})))")
            from rfq_pipeline.space_charge import mean_vane_profile
            z, radius = mean_vane_profile(root/"vanes_manifest.json")
            # x and y tips alternate between 3.0 and 3.5 mm: the mean stays at 3.25 mm.
            np.testing.assert_allclose(radius, 3.25e-3, rtol=1e-9)
            # The mean profile scraper removes particles beyond 3.25 mm, in any direction.
            run("import numpy as np, warp as wp\n"
                "from rfq_pipeline.space_charge import mean_profile_wall\n"
                "wp.top.lprntpara=False; wp.top.lpsplots=False\n"
                "beam=wp.Species(type=wp.Proton,name='p'); beam.ekin=30000.; wp.derivqty()\n"
                "wp.top.dt=1e-11; wp.top.fstype=-1\n"
                "wp.w3d.nx=wp.w3d.ny=24; wp.w3d.nz=32\n"
                "wp.w3d.xmmin,wp.w3d.xmmax,wp.w3d.ymmin,wp.w3d.ymmax=-.01,.01,-.01,.01\n"
                "wp.w3d.zmmin,wp.w3d.zmmax=-.002,.012\n"
                "wp.package('w3d'); wp.generate()\n"
                "wall=mean_profile_wall(wp,'vanes_manifest.json')\n"
                # Vanes span z = 0..10 mm: the wall covers the cells inside, LARGEPOS outside.
                "c=wp.top.zzmin+(np.arange(wp.top.nzzarr+1)+.5)*wp.top.dzz\n"
                "assert np.allclose(wall[(c>0)&(c<.01)],3.25e-3) and (wall[(c<0)|(c>.01)]>1).all()\n"
                "r=np.array([3.0e-3,3.0e-3,3.5e-3,3.5e-3]); a=np.array([0.,np.pi/4,0.,np.pi/4])\n"
                "beam.addparticles(x=r*np.cos(a),y=r*np.sin(a),z=.005,vx=0.,vy=0.,vz=1e3,lallindomain=True)\n"
                "wp.step(1)\n"
                "np.save('kept.npy',np.hypot(beam.getx(),beam.gety()))")
            np.testing.assert_allclose(np.load(root/"kept.npy"), [3e-3, 3e-3])
            run("from rfq_pipeline.tracking import run_warp_tracking\n"
                f"s=run_warp_tracking('fieldmap.h5','final.npz',{track!r})\n"
                "import numpy as np, warp as wp\n"
                "phi=wp.getregisteredsolver().getphi()\n"
                "assert s['space_charge_solver']=='rz' and s['vane_scraper_installed'] and s['scraper']=='vanes'\n"
                "assert s['empty_sc_peak_v']==0 and s['last_sc_residual_v']<=1e-4\n"
                # The scraper grid keeps its default; only the RZ grid follows solver_nx.
                "assert s['transport_mesh']==[32,32,32] and (wp.w3d.nx,wp.w3d.ny)==(32,32)\n"
                "assert phi.shape[0]==25\n"
                "np.save('self.npy',phi)")
            # The same run with the axisymmetric wall instead of the vane scraper.
            run("from rfq_pipeline.tracking import run_warp_tracking\n"
                f"s=run_warp_tracking('fieldmap.h5','final_wall.npz',{dict(track, scraper='mean_profile')!r})\n"
                "import numpy as np, warp as wp\n"
                "assert s['scraper']=='mean_profile' and s['vane_scraper_installed']\n"
                "assert np.isclose(wp.top.prwallz.min(),3.25e-3)\n")
            phi = np.load(root/"self.npy")
            self.assertEqual(phi.ndim, 2)                 # (r, z)
            self.assertGreater(phi[0].max(), 0.)          # positive beam on the axis
            # Grounded mean surface at 3.25 mm: zero potential at and beyond it.
            dr = .01/(phi.shape[0]-1)
            outside = int(np.ceil(3.25e-3/dr)) + 1
            self.assertLess(abs(phi[outside:, 5:-5]).max(), 1e-9)

    def test_piecewise_surface_matches_single(self):
        # The same charge between a rippled grounded surface, built as one piece
        # or as single-segment pieces, must give the same potential.
        code = """
import os, numpy as np, warp as wp
from rfq_pipeline.space_charge import revolution_surface
wp.top.lprntpara = False; wp.top.lpsplots = False
beam = wp.Species(type=wp.Proton, name='p'); beam.ekin = 30000.; wp.derivqty()
wp.top.npmax = 20000; wp.top.dt = 1e-10; wp.top.fstype = 7
wp.w3d.nx = wp.w3d.ny = 8; wp.w3d.nz = 80
wp.w3d.xmmin, wp.w3d.xmmax, wp.w3d.ymmin, wp.w3d.ymmax = -.01, .01, -.01, .01
wp.w3d.zmmin, wp.w3d.zmmax = -.002, .022
z = np.linspace(0., .02, 41); r = 3e-3 + 1e-3*np.sin(z*600.)
s = wp.MultiGridRZ(nx=20, ny=0, nz=80, xmmin=0., xmmax=.01, ymmin=0., ymmax=0.,
                   zmmin=-.002, zmmax=.022, mgtol=1e-10, mgmaxiters=500)
wp.registersolver(s)
s.installconductor(revolution_surface(wp, z, r, .01, points=int(os.environ['POINTS'])))
wp.package('w3d'); wp.generate()
rng = np.random.default_rng(1); n = 20000
rr = 1.5e-3*np.sqrt(rng.random(n)); th = 2*np.pi*rng.random(n)
beam.addparticles(x=rr*np.cos(th), y=rr*np.sin(th), z=rng.uniform(.002, .018, n),
                  vx=0., vy=0., vz=2.4e6, lallindomain=True)
wp.top.pgroup.sw[0] = 1e4; wp.loadrho(); wp.fieldsolve()
np.save('phi.npy', np.array(s.getphi()))
"""
        phis = []
        with tempfile.TemporaryDirectory() as tmp:
            for points in (1000, 1):
                # Warp parses sys.argv on import, so the piece size goes in the environment.
                subprocess.run([sys.executable, "-c", code], cwd=tmp, check=True, timeout=90,
                               stdout=subprocess.DEVNULL, env={**os.environ, "POINTS": str(points)})
                phis.append(np.load(Path(tmp)/"phi.npy"))
        self.assertGreater(abs(phis[0]).max(), 1.)
        np.testing.assert_allclose(phis[1], phis[0], rtol=0, atol=1e-10*abs(phis[0]).max())

    def test_particles_outside_rz_circle_are_removed(self):
        # Particles in the corners of the square grid, outside the RZ circle,
        # must be lost instead of corrupting the solve.
        code = """
import numpy as np, warp as wp
from rfq_pipeline.space_charge import rz_solver
wp.top.lprntpara = False; wp.top.lpsplots = False
beam = wp.Species(type=wp.Proton, name='p'); beam.ekin = 30000.; wp.derivqty()
wp.top.npmax = 20000; wp.top.dt = 1e-10; wp.top.fstype = 7
wp.w3d.nx = wp.w3d.ny = 8; wp.w3d.nz = 80
wp.w3d.xmmin, wp.w3d.xmmax, wp.w3d.ymmin, wp.w3d.ymmax = -.01, .01, -.01, .01
wp.w3d.zmmin, wp.w3d.zmmax = -.002, .022
axis = np.linspace(-.01, .01, 9)
s = rz_solver(wp, dict(solver_nx=40, solver_nz=80), axis, axis, np.linspace(-.002, .022, 81))
wp.package('w3d'); wp.generate()
rng = np.random.default_rng(1); n = 20000
rr = 1.5e-3*np.sqrt(rng.random(n)); th = 2*np.pi*rng.random(n)
x, y = rr*np.cos(th), rr*np.sin(th)
x[:5] = y[:5] = .0099                  # r = 14 mm, inside the square grid
beam.addparticles(x=x, y=y, z=rng.uniform(.002, .018, n), vx=0., vy=0., vz=2.4e6, lallindomain=True)
wp.top.pgroup.sw[0] = 1e4; wp.step(1)
np.save('out.npy', [beam.getn(), abs(np.array(s.getphi())).max()])
"""
        with tempfile.TemporaryDirectory() as tmp:
            subprocess.run([sys.executable, "-c", code], cwd=tmp, check=True, timeout=90,
                           stdout=subprocess.DEVNULL)
            count, peak = np.load(Path(tmp)/"out.npy")
        self.assertEqual(count, 19995)
        self.assertTrue(1. < peak < 1e3)

    def test_refined_child_matches_fine_grid(self):
        # A child mesh refined 2x in r near the axis gives the radial field of a
        # uniform grid with twice the radial cells; the coarse grid alone does not.
        code = """
import json, os, numpy as np, warp as wp
from rfq_pipeline.space_charge import rz_solver, revolution_surface
wp.top.lprntpara = False; wp.top.lpsplots = False
beam = wp.Species(type=wp.Proton, name='p'); beam.ekin = 30000.; wp.derivqty()
wp.top.npmax = 50000; wp.top.dt = 1e-10; wp.top.fstype = 7
wp.w3d.nx = wp.w3d.ny = 8; wp.w3d.nz = 80
wp.w3d.xmmin, wp.w3d.xmmax, wp.w3d.ymmin, wp.w3d.ymmax = -.01, .01, -.01, .01
wp.w3d.zmmin, wp.w3d.zmmax = -.002, .022
axis = np.linspace(-.01, .01, 9)
s = rz_solver(wp, dict(json.loads(os.environ['TRACK']), sc_tolerance_v=1e-10, sc_max_iters=500),
              axis, axis, np.linspace(-.002, .022, 81))
z = np.linspace(0., .02, 41)
s.installconductor(revolution_surface(wp, z, 3e-3 + 1e-3*np.sin(z*600.), .01))
wp.package('w3d'); wp.generate()
rng = np.random.default_rng(1); n = 50000
rr = 1e-3*np.sqrt(rng.random(n)); th = 2*np.pi*rng.random(n)
beam.addparticles(x=rr*np.cos(th), y=rr*np.sin(th), z=rng.uniform(.002, .018, n),
                  vx=0., vy=0., vz=2.4e6, lallindomain=True)
wp.top.pgroup.sw[0] = 1e4; wp.step(1)
x, y = beam.getx(), beam.gety(); r = np.hypot(x, y)
er = (beam.getex()*x + beam.getey()*y)/np.maximum(r, 1e-12)
mid = abs(beam.getz() - .01) < .004
k = np.digitize(r[mid], np.linspace(0, 1e-3, 11)) - 1
np.save('er.npy', [er[mid][k == i].mean() for i in range(10)])
"""
        cases = dict(coarse=dict(solver_nx=40, solver_nz=80), fine=dict(solver_nx=80, solver_nz=80),
                     child=dict(solver_nx=40, solver_nz=80,
                                rz_refinement=dict(radius_m=.005, factor_r=2, factor_z=1)))
        er = {}
        with tempfile.TemporaryDirectory() as tmp:
            for name, track in cases.items():
                subprocess.run([sys.executable, "-c", code], cwd=tmp, check=True, timeout=90,
                               stdout=subprocess.DEVNULL, env={**os.environ, "TRACK": json.dumps(track)})
                er[name] = np.load(Path(tmp)/"er.npy")
        np.testing.assert_allclose(er["child"], er["fine"], rtol=5e-3)
        self.assertGreater(abs(er["coarse"][-1]/er["fine"][-1] - 1), .05)

if __name__ == "__main__":
    unittest.main()
