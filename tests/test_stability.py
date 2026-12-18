import json
import unittest
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import h5py
import numpy as np
import pandas as pd
import yaml
from scipy.linalg import block_diag

from rfq_pipeline.case import load_case, parameters
from rfq_pipeline.workflow import stability_maps, workflow
from rfq_transop_design.longitudinal import map_axis, scan, separatrix, track_axis
from rfq_transop_design.periodic import advances, periods, refinement
from rfq_transop_design.stability import read_pair, template_emittance


def rotate(deg):
    c, s = np.cos(np.deg2rad(deg)), np.sin(np.deg2rad(deg))
    return np.array([[c, s], [-s, c]])


def envelope(angles):
    rows = []
    for j in range(8):
        m = block_diag(*(rotate(j*a) for a in angles))
        row = {f"m{r+1}{k+1}":m[r, k] for r in range(6) for k in range(6)}
        row.update({a+"-emittance": .001 for a in "xyz"})
        rows.append(dict(s=float(j), **row))
    return pd.DataFrame(rows)


class StabilityTests(unittest.TestCase):
    def test_angles_and_invalid_maps(self):
        for matrix, expected in ((np.eye(2), "marginal"), (np.diag([2., .5]), "hyperbolic"),
                                 (1.05*rotate(30), "determinant_error")):
            mu, status, *_ = advances(np.stack([np.eye(2), np.eye(2), matrix]))
            self.assertEqual(status[0], expected)
            self.assertTrue(np.isnan(mu[0]))
        with self.assertRaises(ValueError):
            advances(np.zeros((3, 2, 2)))
        for angle in [20, 95, 215]:
            mu = advances(np.stack([rotate(0), rotate(angle/2), rotate(angle)]))[0]
            self.assertAlmostEqual(mu[0], angle)

    def test_depression_and_emittance(self):
        cells = pd.DataFrame(dict(cell=range(1, 8), Z_cm=range(1, 8),
                                  section=["RM","MS","MS","MS","MB","MB","TC"]))
        zero = envelope([30, 30, 20])
        beam = envelope([25, 24, 15])
        df = periods(cells, zero, beam)
        self.assertEqual(df.first_cell.tolist(), [2, 3, 5])
        np.testing.assert_allclose(df.eta_l, .75)
        np.testing.assert_allclose(df.eta_y, .8)
        np.testing.assert_allclose(df.ratio_l_x, .6)
        np.testing.assert_allclose(df.equipartition_x, .6)
        coarse = df.copy()
        coarse.loc[0, "beam_x_deg"] += 1.5
        coarse.loc[2, "beam_l_deg"] = np.nan
        self.assertEqual(refinement(df, coarse, 1).resolved.tolist(), [False, True, False])
        beam.loc[2, "m13"] = .02
        with self.assertRaisesRegex(ValueError, "coupling"):
            periods(cells, zero, beam)

    def test_separatrix_hamiltonian(self):
        for phi in (-np.pi/2, -np.pi/4, -np.pi/6):
            x, y, peak = separatrix(phi, 2., 3.)
            h = 1.5*y*y + 2*(np.sin(x)-x*np.cos(phi))
            np.testing.assert_allclose(h, h[-1], atol=1e-10)
            self.assertLess(x[0], phi)
            self.assertEqual(y[0], 0.)
            self.assertEqual(y[-1], 0.)
            self.assertAlmostEqual(peak, y.max(), delta=.0001)
        self.assertAlmostEqual(np.rad2deg(x[-1]-x[0]), 90.8727, places=4)
        with self.assertRaises(ValueError):
            separatrix(.1, 1, 3)

    def test_drift_grid_and_stopping(self):
        f = np.zeros((3, 4))
        f[:, 0] = [0, .1, .2]
        cfg = dict(beam=dict(energy_initial_mev=.03, energy_target_mev=.03, mass_mev=938.,
                             charge_state=1), rf=dict(frequency_hz=162e6, tracking_phase_deg=-90,
                                                      vane_voltage_kv=50))
        grid = scan(f, cfg, .01, 1000, 12, 3)
        self.assertEqual(grid.in_window.sum(), 12)
        self.assertEqual(grid.delta_phase_deg.nunique(), 12)
        self.assertTrue(np.isnan(track_axis(f, .03, -np.pi/2, 938, 1., 162e6, np.ones(3))))
        with self.assertRaises(ValueError):
            scan(f, cfg, .01, 1000, 12, 2)

    def test_map_units_and_profile(self):
        with TemporaryDirectory() as directory:
            profile = Path(directory)/"vanes.csv"
            profile.write_bytes(b"test")
            path = Path(directory)/"field.h5"
            with h5py.File(path, "w") as h:
                h.attrs.update(profile_sha256=sha256(b"test").hexdigest(),
                               normalization="per V_intervane", axis_order="xyz")
                for a in "xyz":
                    h[f"axes/{a}_m"] = [-1., 1.]
                h["fields/ez_vpm_per_v"] = np.arange(8).reshape(2,2,2)*100.
            np.testing.assert_allclose(map_axis(path, profile, np.array([0., 100.])), [3.5, 4])
            profile.write_bytes(b"wrong")
            with self.assertRaisesRegex(ValueError, "profile"):
                map_axis(path, profile, np.array([0.]))

    def test_study_does_not_run_warp_or_change_design(self):
        with TemporaryDirectory() as directory, patch("rfq_transop_design.stability.study") as study:
            root = Path(directory)
            case = load_case("configs/mirfq1.yaml")
            case["transoptr"]["template_data"] = str(Path("configs/mirfq1_transoptr.dat").resolve())
            before = parameters(case, root)
            case["stability"]["current_ma"] = 2.
            self.assertEqual(before, parameters(case, root))
            path = root/"config.yaml"
            path.write_text(yaml.safe_dump(case))
            study.return_value = dict(resolved_all_axes=1, resolved_before_limits=1, periods=1, warnings=[])
            with patch("rfq_pipeline.workflow.launch") as launch:
                def fake(root, stage, folder, inputs, case):
                    folder.mkdir(parents=True)
                    (folder/"vane_geometry.csv").touch()
                launch.side_effect = fake
                run = workflow(root, path, "stability")
                launch.assert_called_once()
                self.assertEqual(launch.call_args.args[1], "design")
                self.assertEqual(study.call_args.args[-1], {})
                self.assertEqual(run.parent.parent.name, "stability")
                self.assertFalse((run.parents[2]/"runs").exists())

    def test_filter_meshes(self):
        with TemporaryDirectory() as directory:
            root = Path(directory)
            for name, n, geo in (("a", 4, "one"), ("b", 8, "one"), ("c", 12, "other")):
                p = root/name
                p.mkdir()
                (p/"metadata.json").write_text(json.dumps(dict(status="complete")))
                (p/"inputs.json").write_text(json.dumps(dict(nx=n, ny=4, nz=4, geometry_dir=geo)))
                (p/"fieldmap.h5").touch()
            self.assertEqual(len(stability_maps(root/"a", True)), 2)
            self.assertEqual(len(stability_maps(root/"a", False)), 1)

    def test_pair_rejects_different_field_or_deck(self):
        with TemporaryDirectory() as directory:
            root = Path(directory)
            for name, q in (("zero_current", 0.), ("with_current", 1e-12)):
                p = root/name/"verification/points_16"
                p.mkdir(parents=True)
                (p/"fort.75").write_text(name)
                (p/"sy.f").write_text("same")
                (p/"data.dat").write_text(f"0 0 0 0 1 {q} {name}")
            with self.assertRaisesRegex(ValueError, "fort.75"):
                read_pair(root, 16)
            (p/"fort.75").write_text("zero_current")
            with self.assertRaisesRegex(ValueError, "decks"):
                read_pair(root, 16)

    def test_template_conversion(self):
        with TemporaryDirectory() as directory:
            folder = Path(directory)
            planes = {a:dict(emittance_cm_rad=.003) for a in "xy"}
            (folder/"beam_input.json").write_text(json.dumps(dict(planes=planes)))
            emit = template_emittance(folder, dict(energy_initial_mev=.03, mass_mev=938.272089))
            self.assertAlmostEqual(emit, .04798063, places=7)
