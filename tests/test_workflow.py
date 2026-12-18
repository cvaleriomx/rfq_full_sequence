from pathlib import Path
from tempfile import TemporaryDirectory
import json
import unittest
from unittest.mock import patch

import yaml

from rfq_pipeline.case import load_case, parameters
from rfq_pipeline.config import load_config
from rfq_pipeline.workflow import workflow


class WorkflowTests(unittest.TestCase):
    def setUp(self):
        self.root = Path(__file__).resolve().parents[1]
        self.case = load_case(self.root/"configs/mirfq1.yaml")

    def test_reference_inputs(self):
        design, geometry, field, tracking = parameters(self.case, self.root)
        reference = load_config(self.root/"configs/mirfq1_cw.toml").section("tracking")
        for k, value in reference.items():
            if k not in ("geometry_manifest", "field_path"):
                self.assertEqual(value, tracking[k], k)
        self.assertEqual(geometry["intervane_voltage_v"], tracking["intervane_voltage_v"])
        self.assertEqual(design["rf"]["frequency_hz"], tracking["rf_frequency_hz"])
        self.assertEqual(field["nz"], 1160)

    def test_external_field_fill_depth_default_and_override(self):
        settings = self.case["external_field"]
        settings.pop("dfill", None)
        implicit = parameters(self.case, self.root)
        self.assertEqual(implicit[2]["dfill"], 4)
        settings["dfill"] = 4
        self.assertEqual(parameters(self.case, self.root), implicit)
        for depth in (2, 5):
            settings["dfill"] = depth
            design, geometry, field, tracking = parameters(self.case, self.root)
            self.assertEqual(field, dict(implicit[2], dfill=depth))
            self.assertEqual((design, geometry, tracking), (implicit[0], implicit[1], implicit[3]))

    def test_optional_boundaries(self):
        d, g, f, t = parameters(self.case, self.root)
        self.assertEqual(g["body_radius_m"], f["domain_radius_m"])
        self.assertEqual(f["boundaries"]["transverse"], "neumann")
        self.assertNotIn("boundaries", t)
        self.case["space_charge"]["boundaries"]["longitudinal_max"] = "dirichlet"
        d2, g2, f2, t2 = parameters(self.case, self.root)
        self.assertEqual((d,g,f), (d2,g2,f2))
        self.assertNotEqual(t, t2)
        self.case["external_field"].pop("boundaries")
        with self.assertRaisesRegex(ValueError, "transverse"):
            parameters(self.case, self.root)
        self.case["geometry"].pop("extend_to_boundary")
        legacy = parameters(self.case, self.root)
        self.assertNotIn("boundaries", legacy[2])
        self.assertNotIn("extend_to_boundary", legacy[1])
        self.case["external_field"]["boundaries"] = dict(transverse="dirichlet")
        self.assertEqual(legacy, parameters(self.case, self.root))
        for invalid in ("neumann", {"x": "neumann"}, {"transverse": "open"}):
            self.case["external_field"]["boundaries"] = invalid
            with self.assertRaisesRegex(ValueError, "boundaries"):
                parameters(self.case, self.root)

    def test_reuse_and_numbering(self):
        calls = []
        products = dict(design="vane_geometry.csv", geometry="vanes_manifest.json",
                        field="fieldmap.h5", tracking="particles_final.json")

        def fake(root, stage, folder, inputs, case):
            calls.append(stage)
            folder.mkdir(exist_ok=True, parents=True)
            (folder/products[stage]).touch()
            (folder/"metadata.json").write_text(json.dumps(dict(status="complete")))

        with TemporaryDirectory() as tmp, patch("rfq_pipeline.workflow.launch", fake):
            root = Path(tmp)
            path = root/"case.yaml"
            self.case["transoptr"]["template_data"] = str(self.root/"configs/mirfq1_transoptr.dat")
            path.write_text(yaml.safe_dump(self.case))
            with self.assertRaisesRegex(ValueError, "design"):
                workflow(root, path, "tracking")
            for stage in ("design", "geometry", "field", "tracking"):
                run = workflow(root, path, stage)
            self.assertEqual(run.name, "run_001")
            self.case["beam"]["current_ma"] = 5.
            path.write_text(yaml.safe_dump(self.case))
            self.assertEqual(workflow(root, path, "tracking").name, "run_002")
            self.assertEqual(calls, ["design","geometry","field","tracking","tracking"])
            self.case["external_field"]["mesh"][2] *= 2
            path.write_text(yaml.safe_dump(self.case))
            with self.assertRaisesRegex(ValueError, "field"):
                workflow(root, path, "tracking")
            with patch("rfq_pipeline.diagnostics.analysis.analyze") as analyze:
                workflow(root, path, "analysis", 1)
                analyze.assert_called_once_with(run)
