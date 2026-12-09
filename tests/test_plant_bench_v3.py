import json
from pathlib import Path
from unittest import TestCase

from backend.downstream import _read_mapping

ROOT = Path(__file__).resolve().parents[1]


class PlantBenchV3Tests(TestCase):
    def test_manifest_resources_and_umi_denominator(self):
        protocol = json.loads((ROOT/"benchmarks/plant-bench-v3.json").read_text(encoding="utf-8"))
        self.assertEqual(protocol["defaults"]["planned_tasks"], 7)
        for case_name in ("rice_case", "maize_case"):
            case = protocol[case_name]
            for name in ("matrix", "author_key", "annotation_resource", "umi_evidence"):
                if name in case:
                    self.assertTrue((ROOT/case[name]).is_file(), (case_name, name))
        rice = protocol["rice_case"]
        self.assertEqual((rice["reference_level"], rice["test_level"]), ("WT", "LTP"))
        self.assertEqual(len(_read_mapping(ROOT/rice["annotation_resource"], "truth")), 8)
        maize = protocol["maize_case"]
        self.assertNotIn("reference_level", maize)
        evidence = json.loads((ROOT/maize["umi_evidence"]).read_text(encoding="utf-8"))
        self.assertEqual(evidence["overall"]["lower"]+evidence["overall"]["higher"], maize["umi_mismatch_cells"])
        self.assertEqual(evidence["overall"]["n"], maize["expected_cells"])
