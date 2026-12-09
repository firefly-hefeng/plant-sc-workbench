import json
from pathlib import Path
from unittest import TestCase

from backend.downstream import _read_mapping, read_gmt

ROOT = Path(__file__).resolve().parents[1]


class PlantBenchV2Tests(TestCase):
    def test_frozen_manifest_and_resources(self):
        protocol = json.loads((ROOT/"benchmarks/plant-bench-v2.json").read_text(encoding="utf-8"))
        self.assertEqual(protocol["defaults"]["planned_tasks"], 7)
        for case_name in ("modality_case", "condition_case"):
            case = protocol[case_name]
            for name in ("matrix", "author_key", "marker_panel", "annotation_resource", "gene_sets"):
                if name in case:
                    self.assertTrue((ROOT/case[name]).is_file(), (case_name, name))
        mapping = _read_mapping(ROOT/protocol["condition_case"]["annotation_resource"], "truth")
        self.assertEqual(len(mapping), 10)
        self.assertNotIn("unknown", set(mapping.source_group))
        terms = {term for term, _, _ in read_gmt(ROOT/protocol["condition_case"]["gene_sets"])}
        panel = json.loads((ROOT/protocol["condition_case"]["marker_panel"]).read_text(encoding="utf-8"))
        self.assertEqual(terms, set(panel["types"]))

    def test_quantification_evidence_is_terminal_and_hashed(self):
        protocol = json.loads((ROOT/"benchmarks/plant-bench-v2.json").read_text(encoding="utf-8"))
        technical = protocol["technical_quantification"]
        score = json.loads((ROOT/technical["evidence"]).read_text(encoding="utf-8"))
        self.assertTrue(score["all_passed"])
        self.assertEqual(score["sra_spots"], technical["sra_spots"])
        self.assertEqual(score["metrics"]["jaccard"], technical["barcode_jaccard"])
        files = json.loads((ROOT/technical["historical_mex_check"]).read_text(encoding="utf-8"))["files"]
        self.assertEqual(len(files), 6)
        self.assertTrue(all(row["match"] and row["historical_sha256"] == row["fresh_sha256"] for row in files))
