import json
from pathlib import Path
from unittest import TestCase

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]


class PlantBenchV4Tests(TestCase):
    def test_manifest_resources_and_denyer_input(self):
        protocol = json.loads((ROOT/"benchmarks/plant-bench-v4.json").read_text(encoding="utf-8"))
        self.assertEqual(protocol["defaults"]["planned_tasks"], 6)
        self.assertEqual(protocol["defaults"]["expected_successes"], 5)
        self.assertEqual(protocol["defaults"]["expected_diagnostic_failures"], 1)
        soy = protocol["soy_case"]
        self.assertTrue((Path(soy["matrix"])/"GSM7065811_Nodule_sample2_matrix.mtx.gz").is_file())
        panel = json.loads((ROOT/soy["marker_panel"]).read_text(encoding="utf-8"))
        self.assertIn("Glyma.17G195900", panel["types"]["infected"]["positive"])
        refseq = json.loads((ROOT/soy["marker_panel_refseq"]).read_text(encoding="utf-8"))
        self.assertEqual(refseq["types"]["infected"]["positive"][0], "GLYMA_17G195900")
        self.assertEqual(sum(len(item["positive"]) for item in refseq["types"].values()), 10)
        denyer = protocol["denyer_case"]
        frame = pd.read_csv(ROOT/denyer["matrix"], index_col=0)
        self.assertEqual(frame.shape, (denyer["expected_genes"], denyer["expected_cells"]))
        self.assertEqual(int(frame.to_numpy().sum()), denyer["expected_umi"])
        self.assertEqual({name.rsplit("-", 1)[-1] for name in frame.columns}, {"1", "2"})
