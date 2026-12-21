import math
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np
import yaml

from rfq_pipeline.case import load_case
from rfq_pipeline.optimization import nsga2
from rfq_pipeline.optimization.genetic import (
    FAILED, Genes, Search, choose, clear_off_front, fit_planes, kilpatrick_mv_per_m, load_settings,
    merge, objectives, violation)
from rfq_pipeline.workflow import plan
from rfq_transop_design.design_rfq import default_config
from rfq_transop_design.sections import stage_schedule

ROOT = Path(__file__).resolve().parents[1]


class NSGA2Tests(unittest.TestCase):
    def test_constrained_domination(self):
        a, b = np.array([1., 1.]), np.array([2., 2.])
        self.assertTrue(nsga2.dominates(a, 0, b, 0))
        self.assertFalse(nsga2.dominates(b, 0, a, 0))
        self.assertTrue(nsga2.dominates(b, 0, a, .1))  # feasible beats infeasible
        self.assertTrue(nsga2.dominates(b, .1, a, .5))  # smaller violation wins
        self.assertFalse(nsga2.dominates(a, 0, np.array([0., 3.]), 0))

    def test_fronts_crowding_and_selection(self):
        F = np.array([[1, 4], [2, 2], [4, 1], [3, 3], [5, 5], [0, 0]], float)
        G = np.array([0, 0, 0, 0, 0, 1.])
        fronts = nsga2.nondominated_sort(F, G)
        self.assertEqual(sorted(fronts[0]), [0, 1, 2])
        self.assertEqual(fronts[1], [3])
        self.assertEqual(fronts[-1], [5])  # the infeasible point ranks last
        d = nsga2.crowding(F[[0, 1, 2]])
        self.assertTrue(np.isinf(d[[0, 2]]).all() and np.isfinite(d[1]))
        self.assertEqual(sorted(nsga2.select(F, G, 4)), [0, 1, 2, 3])

    def test_operators_stay_in_bounds(self):
        rng = np.random.default_rng(1)
        for _ in range(200):
            p1, p2 = rng.random(6), rng.random(6)
            c1, c2 = nsga2.sbx(p1, p2, rng, probability=1.)
            for c in (c1, c2, nsga2.mutate(c1, rng, probability=1.)):
                self.assertTrue(np.all((0 <= c) & (c <= 1)))
        u = nsga2.latin_hypercube(10, 3, rng)
        for column in u.T:
            self.assertEqual(sorted(np.floor(column*10).astype(int)), list(range(10)))

    def test_converges_on_schaffer_problem(self):
        # f1 = x^2, f2 = (x-2)^2 on x in [-5, 5]; the Pareto set is 0 <= x <= 2.
        rng = np.random.default_rng(3)
        U = nsga2.latin_hypercube(20, 1, rng)
        def f(U):
            x = -5 + 10*U[:, 0]
            return np.c_[x**2, (x-2)**2], np.zeros(len(U))
        F, G = f(U)
        for _ in range(30):
            rank, crowd = nsga2.rank_and_crowding(F, G)
            kids = []
            while len(kids) < len(U):
                a, b = nsga2.tournament(rank, crowd, rng), nsga2.tournament(rank, crowd, rng)
                kids += [nsga2.mutate(c, rng) for c in nsga2.sbx(U[a], U[b], rng)]
            kids = np.array(kids[:len(U)])
            Fk, Gk = f(kids)
            U, F, G = np.vstack([U, kids]), np.vstack([F, Fk]), np.r_[G, Gk]
            keep = nsga2.select(F, G, 20)
            U, F, G = U[keep], F[keep], G[keep]
        x = -5 + 10*U[:, 0]
        self.assertTrue(np.all((x > -.05) & (x < 2.05)))
        self.assertGreater(np.ptp(x), 1.5)  # spread along the front


class GeneTests(unittest.TestCase):
    def setUp(self):
        self.settings = load_settings(ROOT/"configs/mirfq1_ga.yaml")
        self.base = merge(yaml.safe_load((ROOT/"configs/mirfq1.yaml").read_text()),
                          self.settings["candidate_overrides"])
        self.genes = Genes(self.settings["genes"], self.base)

    def test_baseline_reuses_the_case_design(self):
        values = self.genes.decode(self.genes.encode(self.genes.baseline_values))
        self.assertEqual(values, tuple(self.genes.baseline_values))
        case = self.genes.apply(values)
        self.assertNotIn("m_mb", case["sections"])  # default values are not written
        reference = plan(ROOT, load_case(ROOT/"configs/mirfq1.yaml"))[0][0][1]
        self.assertEqual(plan(ROOT, case)[0][0][1], reference)

    def test_decode_types_bounds_and_changes(self):
        values = self.genes.decode(np.ones(len(self.genes.paths)))
        named = dict(zip(self.genes.paths, values))
        self.assertEqual(named["sections.mb_cells"], 90)
        self.assertIsInstance(named["sections.mb_cells"], int)
        self.assertEqual(named["rf.vane_voltage_kv"], round(1.5*55.2, 4))  # +50 % cap
        case = self.genes.apply(values)
        self.assertEqual(case["sections"]["m_mb"], 1.6)
        self.assertEqual(stage_schedule(case)[1][2][1], 1.6)
        self.assertNotEqual(plan(ROOT, case)[0][0][1], plan(ROOT, self.base)[0][0][1])

    def test_rejects_invalid_genes(self):
        with self.assertRaisesRegex(ValueError, "design stage"):
            Genes({"tracking.steps_per_period": [100, 300]}, self.base)
        with self.assertRaisesRegex(ValueError, "outside"):
            Genes({"rf.vane_voltage_kv": [60., 70.]}, self.base)
        with self.assertRaisesRegex(ValueError, "not in the base case"):
            Genes({"sections.unknown": [0., 1.]}, self.base)
        with self.assertRaisesRegex(ValueError, "outside"):
            Genes({"rf.vane_voltage_kv": {"scale": [1.1, 1.5]}}, self.base)
        with self.assertRaisesRegex(ValueError, "scale"):
            Genes({"rf.vane_voltage_kv": {"scale": 1.5}}, self.base)

    def test_scaled_bounds_follow_the_case_value(self):
        spec = {"rf.vane_voltage_kv": {"scale": [0.8, 1.5]}}
        for voltage in (55.2, 40.):
            case = merge(self.base, {"rf": {"vane_voltage_kv": voltage}})
            genes = Genes(spec, case)
            self.assertAlmostEqual(genes.lo[0], .8*voltage)
            self.assertAlmostEqual(genes.hi[0], 1.5*voltage)
            self.assertFalse(genes.integer[0])
            self.assertEqual(genes.decode(genes.encode([voltage])), (voltage,))


class PlaneTests(unittest.TestCase):
    def test_exit_plane_follows_the_design_length(self):
        case = load_case(ROOT/"configs/mirfq1.yaml")
        base = case["diagnostics"]["planes_m"]
        self.assertEqual(fit_planes(case, 2.400565)["diagnostics"]["planes_m"], base)
        self.assertEqual(fit_planes(case, 2.24029)["diagnostics"]["planes_m"][-2:], [2.0, 2.241])
        self.assertEqual(fit_planes(case, 1.9395)["diagnostics"]["planes_m"], [0.001, 0.3, 1.0, 1.94])
        self.assertEqual(fit_planes(case, 2.4)["diagnostics"]["planes_m"][-1], 2.401)
        self.assertEqual(case["diagnostics"]["planes_m"], base)  # the input is not modified


class ScheduleTests(unittest.TestCase):
    def test_new_keys_default_to_previous_values(self):
        c = default_config()
        c["sections"] = {"scheme": "nfsp"}
        self.assertEqual([s[2] for s in stage_schedule(c)][:2],
                         [(12., 1.08, -88.), (12., 1.25, -45.)])
        c["sections"].update(phi_ms_deg=-85., m_mb=1.4, phi_mb_deg=-50.)
        self.assertEqual([s[2] for s in stage_schedule(c)][:2],
                         [(12., 1.08, -85.), (12., 1.4, -50.)])


class FitnessTests(unittest.TestCase):
    limits = dict(max_occupancy=1., max_kilpatrick=1.8, max_length_m=None)
    good = dict(status="ok", target_reached=True, phase_passed=True, energy_mev=1.,
                energy_target_mev=1., max_occupancy=.8, kilpatrick=1.5, length_m=2.4)

    def test_kilpatrick(self):
        e = kilpatrick_mv_per_m(162.)
        self.assertAlmostEqual(1.643*e*e*math.exp(-8.5/e), 162., places=8)
        self.assertAlmostEqual(e, 13.58, places=2)

    def test_violation(self):
        self.assertEqual(violation(self.good, self.limits), 0)
        self.assertEqual(violation(dict(status="failed"), self.limits), FAILED)
        self.assertAlmostEqual(violation(dict(self.good, max_occupancy=1.2), self.limits), .2)
        self.assertGreater(violation(dict(self.good, target_reached=False, energy_mev=.9),
                                     self.limits), 1)
        self.assertAlmostEqual(violation(self.good, dict(self.limits, max_length_m=2.)), .2)
        hot = dict(self.good, kilpatrick=2.7)
        self.assertAlmostEqual(violation(hot, self.limits), .5)
        self.assertEqual(violation(hot, dict(self.limits, max_kilpatrick=None)), 0)


class SearchTests(unittest.TestCase):
    def test_search_keeps_baseline_and_returns_feasible_front(self):
        settings = load_settings(ROOT/"configs/mirfq1_ga.yaml")
        settings.update(population=8, generations=3, workers=2)
        base = yaml.safe_load((ROOT/"configs/mirfq1.yaml").read_text())
        genes = Genes(settings["genes"], base)
        calls = []

        def fake(root, case, field_case, settings, tolerance, gate, track_case, track_gate, out):
            v, s = case["rf"]["vane_voltage_kv"], case["sections"]
            calls.append(repr((case["rf"], sorted(s.items()))))
            self.assertEqual(field_case["external_field"]["mesh"], [48, 48, 4640])
            self.assertEqual(case["external_field"]["mesh"], base["external_field"]["mesh"])
            self.assertIsNone(track_case)  # search_tracking is off in mirfq1_ga.yaml
            record = dict(design=str(len(calls)), status="ok", error="",
                          capture_two_term_pct=90-s.get("m_acc", 1.8)*10, length_m=v/20,
                          energy_mev=1., energy_target_mev=1., target_reached=True,
                          phase_passed=True, max_occupancy=.5, kilpatrick=v/40)
            if v/40 <= 1.8:  # like evaluate(): only feasible designs get a Warp capture
                record["capture_warp_axis_pct"] = 50+s.get("m_acc", 1.8)*10
                record["capture_objective_pct"] = record["capture_warp_axis_pct"]
            return record

        with TemporaryDirectory() as tmp, patch(
                "rfq_pipeline.optimization.genetic.evaluate", fake):
            search = Search(ROOT, base, genes, settings, Path(tmp))
            front = search.run()
            self.assertEqual(len(search.records), 24)
            self.assertEqual(search.records[0]["rf.vane_voltage_kv"], 55.2)
            self.assertTrue((Path(tmp)/"evaluations.csv").exists())
            self.assertEqual(len(set(calls)), len(calls))  # each design runs once
            infeasible = [r for r in search.records if r["violation"] > 0]
            self.assertTrue(infeasible)  # the scaled voltage range reaches 82.8 kV
            self.assertTrue(all("capture_warp_axis_pct" not in r for r in infeasible))
        self.assertGreater(len(front), 0)
        self.assertTrue((front.violation == 0).all())
        self.assertTrue((front.kilpatrick <= 1.8).all())
        rows = choose(front, search.records[0], dict(count=2, include_baseline=True))
        self.assertEqual(rows[-1]["label"], "baseline")
        captures = [r["capture_warp_axis_pct"] for r in rows[:-1]]
        self.assertEqual(captures, sorted(captures, reverse=True))
        self.assertEqual(captures[0], front.capture_warp_axis_pct.max())
        self.assertEqual(choose(front, search.records[0], dict(count=0, include_baseline=True)), [])
        top = front.sort_values("capture_warp_axis_pct").iloc[-1].to_dict()
        again = choose(front, top, dict(count=1, include_baseline=True))
        self.assertEqual(len(again), 1)  # a baseline already ranked first is tracked once


class SearchTrackingTests(unittest.TestCase):
    def setUp(self):
        self.settings = load_settings(ROOT/"configs/mirfq1_ga.yaml")
        self.metrics = dict(status="ok", error="", capture_two_term_pct=80., length_m=2.4,
                            cells=130, energy_mev=1., energy_target_mev=1., target_reached=True,
                            phase_passed=True, max_occupancy=.5, a_min_mm=3., surface_field_mv_m=20.,
                            kilpatrick=1.5)

    def run_evaluate(self, track_case, tracked=None, error=None):
        from threading import BoundedSemaphore
        from rfq_pipeline.optimization import genetic
        stages = [("design", Path("/x/abc"), {}, Path("/x/abc/design.yaml"))]
        seen = {}

        def fake_track(root, case, length_m, out, name):
            seen.update(case=case, length_m=length_m, name=name)
            if error:
                raise RuntimeError(error)
            return tracked

        with patch.object(genetic, "plan", return_value=(stages, None)), \
                patch.object(genetic, "completed", return_value=True), \
                patch.object(genetic, "design_metrics", return_value=dict(self.metrics)), \
                patch.object(genetic, "warp_capture", return_value=dict(field="f", capture_warp_axis_pct=95.)), \
                patch.object(genetic, "search_track", fake_track), \
                patch.object(Path, "exists", return_value=True):
            record = genetic.evaluate(ROOT, {}, {}, self.settings, .05, BoundedSemaphore(1),
                                      track_case, BoundedSemaphore(1), Path("/out"))
        return record, seen

    def test_axis_capture_is_the_objective_without_tracking(self):
        record, seen = self.run_evaluate(None)
        self.assertEqual(record["capture_objective_pct"], 95.)
        self.assertEqual(seen, {})

    def test_tracked_capture_is_the_objective(self):
        record, seen = self.run_evaluate({"tracking": {}}, dict(search_capture_pct=60., search_run="/r"))
        self.assertEqual(record["capture_objective_pct"], 60.)
        self.assertEqual(record["capture_warp_axis_pct"], 95.)
        self.assertEqual((seen["length_m"], seen["name"]), (2.4, "abc"))
        self.assertEqual(objectives(record).tolist(), [-60., 2.4])

    def test_failed_tracking_makes_the_design_infeasible(self):
        record, _ = self.run_evaluate({"tracking": {}}, error="boom")
        self.assertEqual(record["status"], "failed")
        self.assertIn("tracking: boom", record["error"])
        self.assertTrue(np.isinf(objectives(record)).all())
        self.assertGreater(violation(record, self.settings["constraints"]), 0)

    def test_search_merges_the_tracking_overrides(self):
        settings = merge(self.settings, dict(search_tracking=dict(
            enabled=True, overrides=dict(space_charge=dict(enabled=True, solver="rz")))))
        base = yaml.safe_load((ROOT/"configs/mirfq1.yaml").read_text())
        with TemporaryDirectory() as tmp:
            search = Search(ROOT, base, Genes(settings["genes"], base), settings, Path(tmp))
        self.assertEqual(search.tracking["external_field"]["mesh"], [48, 48, 4640])
        self.assertEqual(search.tracking["space_charge"], dict(enabled=True, solver="rz"))

    def test_clears_crossings_of_search_runs_off_front(self):
        from rfq_pipeline.optimization.genetic import clear_search_runs
        with TemporaryDirectory() as tmp:
            runs = []
            for name in ("a", "b"):
                run = Path(tmp)/name
                run.mkdir()
                for f in ("crossings.csv", "entrance_groups.csv", "summary.json"):
                    (run/f).write_text("x"*10)
                runs.append(dict(search_run=str(run)))
            result = clear_search_runs(runs+[dict(search_run=None)], [runs[0]])
            self.assertEqual(result["search_runs"], 1)
            self.assertTrue((Path(tmp)/"a/crossings.csv").exists())
            self.assertFalse((Path(tmp)/"b/crossings.csv").exists())
            self.assertFalse((Path(tmp)/"b/entrance_groups.csv").exists())
            self.assertTrue((Path(tmp)/"b/summary.json").exists())


class CleanupTests(unittest.TestCase):
    def test_deletes_only_off_front_maps_and_vanes(self):
        import json
        with TemporaryDirectory() as tmp:
            base = Path(tmp)

            def make(field, geometry):
                g = base/"geometry"/geometry
                g.mkdir(parents=True, exist_ok=True)
                (g/"x_plus.stl").write_bytes(b"0"*100)
                f = base/"fields"/"triangles"/field
                f.mkdir(parents=True)
                (f/"inputs.json").write_text(json.dumps({"geometry_dir": str(g)}))
                (f/"fieldmap.h5").write_bytes(b"0"*1000)
                (f/"warp_dc_axis.csv").write_text("z,ez\n")

            make("front", "g_front")
            make("base", "g_base")
            make("off", "g_off")
            make("off_shared", "g_front")  # vanes shared with a kept design stay
            records = [dict(field="base"), dict(field="front"), dict(field="off"),
                       dict(field="off_shared"), dict(status="failed"), dict(field=float("nan"))]
            result = clear_off_front(base, records, [dict(field="front"), records[0]])
            fields = base/"fields"/"triangles"
            self.assertEqual(result["fieldmaps"], 2)
            self.assertEqual(result["geometries"], 1)
            self.assertTrue((fields/"front"/"fieldmap.h5").exists())
            self.assertTrue((fields/"base"/"fieldmap.h5").exists())
            self.assertFalse((fields/"off"/"fieldmap.h5").exists())
            self.assertFalse((fields/"off_shared"/"fieldmap.h5").exists())
            self.assertTrue((fields/"off"/"warp_dc_axis.csv").exists())
            self.assertFalse((base/"geometry"/"g_off").exists())
            self.assertTrue((base/"geometry"/"g_front").exists())
            self.assertTrue((base/"geometry"/"g_base").exists())


if __name__ == "__main__":
    unittest.main()
