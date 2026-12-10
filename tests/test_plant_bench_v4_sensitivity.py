import json
from pathlib import Path
from unittest import TestCase

from benchmarks.run_plant_bench_v4_sensitivity import panel_evidence

ROOT = Path(__file__).resolve().parents[1]


class PlantBenchSensitivityTests(TestCase):
    def test_frozen_design_and_panel_evidence(self):
        protocol = json.loads((ROOT/"benchmarks/plant-bench-v4-sensitivity.json").read_text(encoding="utf-8"))
        self.assertEqual(protocol["planned_tasks"], 8)
        self.assertEqual(protocol["seeds"], [42, 43, 44])
        self.assertEqual(protocol["candidate"], {"min_counts":500, "min_genes":200})
        self.assertTrue((Path(protocol["soy_case"]["matrix"]).is_dir()))
        self.assertTrue((ROOT/protocol["soy_case"]["marker_panel_refseq"]).is_file())
        rows = [{"gene":"G1", "present":True, "rank":100, "logfoldchanges":1.0, "in_top_n":False},
                {"gene":"G1", "present":True, "rank":50, "logfoldchanges":2.0, "in_top_n":True},
                {"gene":"G2", "present":False, "rank":None, "in_top_n":False}]
        result = panel_evidence(rows)
        self.assertEqual(result["best_rank_median"], 50)
        self.assertEqual(result["best_logfc_mean"], 2.0)
        self.assertEqual(result["top50_rows"], 1)


if __name__ == "__main__":
    unittest.main()
