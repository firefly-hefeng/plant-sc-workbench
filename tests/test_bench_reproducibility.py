import gzip
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import anndata as ad
import numpy as np
import pandas as pd

from benchmarks.mex_evidence import audit_soybean_mex, mex_provenance, stage_soybean_mex
from benchmarks import run_plant_bench_v2 as v2
from benchmarks import run_plant_bench_v4 as v4


class BenchReproducibilityTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)

    def write_mex(self):
        source = self.root/"source"
        source.mkdir()
        prefix = "GSM7065811_Nodule_sample2_"
        with gzip.open(source/(prefix+"matrix.mtx.gz"), "wt", encoding="utf-8") as stream:
            stream.write("%%MatrixMarket matrix coordinate integer general\n%\n2 2 2\n1 1 3\n2 2 4\n")
        for name, rows in (("features.tsv.gz", "G1\nG2\n"), ("barcodes.tsv.gz", "C1\nC2\n")):
            with gzip.open(source/(prefix+name), "wt", encoding="utf-8") as stream:
                stream.write(rows)
        self.case = {"matrix":str(source), "expected_genes":2, "expected_droplets":2,
                     "expected_nonzero":2, "expected_umi":7}
        return source

    def test_mex_staging_audit_and_stale_cache_rejection(self):
        source = self.write_mex()
        destination = self.root/"staged"
        stage_soybean_mex(source, destination)
        self.assertEqual(audit_soybean_mex(destination, self.case)["umi"], 7)
        records = mex_provenance(source, destination)
        self.assertEqual(len(records), 3)
        self.assertTrue(all(row["source_sha256"] == row["staged_sha256"] for row in records))
        with gzip.open(destination/"features.tsv.gz", "wt", encoding="utf-8") as stream:
            stream.write("WRONG\n")
        with self.assertRaisesRegex(ValueError, "陈旧缓存"):
            stage_soybean_mex(source, destination)
        with gzip.open(destination/"matrix.mtx.gz", "wt", encoding="utf-8") as stream:
            stream.write("%%MatrixMarket matrix coordinate integer general\n%\n2 2 1\n1 1 3\n")
        with self.assertRaisesRegex(ValueError, "总量"):
            audit_soybean_mex(destination, self.case)

    def test_denyer_sample_is_condition_not_capture(self):
        matrix = self.root/"denyer.csv"
        pd.DataFrame({"c1-1":[1, 2], "c2-2":[3, 4]}, index=["G1", "G2"]).to_csv(matrix)
        case = {"matrix":str(matrix), "expected_genes":2, "expected_cells":2,
                "batch_levels":["dc1", "dc2"], "condition":"WT", "modality":"scRNA",
                "species":"Arabidopsis thaliana", "organ":"root"}
        with patch.object(v4, "WORK", self.root):
            libraries = v4.prepare_denyer(case)
        self.assertEqual([row["sample"] for row in libraries], ["WT", "WT"])
        self.assertEqual([row["batch"] for row in libraries], ["dc1", "dc2"])
        first = ad.read_h5ad(libraries[0]["path"])
        self.assertEqual(set(first.obs["sample"]), {"WT"})
        self.assertEqual(set(first.obs["capture"]), {"dc1"})

    def test_structure_and_v4_submit_frozen_seed_and_resolution(self):
        key = self.root/"key.tsv"
        pd.DataFrame({"cell":["c1", "c2"], "cluster":["0", "1"], "cell_type_simple":["A", "B"], "truth":["0", "1"]}).to_csv(key, sep="\t", index=False)
        case = {"id":"case", "reference":"ref", "author_key":str(key), "author_cluster":"cluster",
                "author_cell_type":"cell_type_simple", "truth":"truth", "expected_cells":2, "expected_genes":2,
                "historical":{"cluster_ari":0.0, "cell_type_ari":0.0, "clusters":2}}
        obj = ad.AnnData(np.array([[1, 0], [0, 2]], dtype=float),
                         obs=pd.DataFrame({"leiden":["0", "1"]}, index=["c1", "c2"]))
        obj.layers["counts"] = obj.X.copy()
        defaults = {"min_counts":1, "min_genes":1, "doublet_mode":"report", "ambient_mode":"off",
                    "integration":"none", "threads":4, "seed":42, "resolution":0.5}
        with patch.object(v2.common, "prepare", return_value=(self.root/"matrix.h5ad", [])), \
             patch.object(v2.common, "api", return_value={"id":"project"}), \
             patch.object(v2.common, "submit", return_value={"id":"analysis"}) as submit, \
             patch.object(v2.ad, "read_h5ad", return_value=obj):
            v2.run_structure("case", case, defaults)
        params = submit.call_args.args[2]
        self.assertEqual((params["seed"], params["selected_resolution"]), (42, 0.5))

        with patch.object(v4.base.common, "api", return_value={"id":"project"}), \
             patch.object(v4.base.common, "submit", return_value={"id":"analysis"}) as submit, \
             patch.object(v4.base, "read_summary", return_value={}):
            v4.run_analysis({"id":"denyer-wt", "reference":"ref"}, [], "none", "test", defaults=defaults)
        params = submit.call_args.args[2]
        self.assertEqual((params["seed"], params["selected_resolution"]), (42, 0.5))

    def test_v2_main_entrypoint_runs_without_work_scope_error(self):
        result = {"engineering":{}, "jobs":{"modality":{"historical_comparison":{}},
                                            "condition":{"historical_comparison":{}}}}
        with patch.object(v2, "WORK", self.root), \
             patch.object(v2, "run_structure", side_effect=[{"historical_comparison":{}}, {"historical_comparison":{}}]), \
             patch.object(v2, "run_downstream", return_value=None), \
             patch.object(v2, "finalize_result", return_value=result):
            v2.main()
        self.assertTrue((self.root/"protocol.json").is_file())

    def test_existing_success_receipt_is_not_overwritten(self):
        from benchmarks.attempt import prepare_attempt
        work = self.root/"attempt"
        work.mkdir()
        sentinel = work/"results.json"
        sentinel.write_text('{"previous":true}', encoding="utf-8")
        with self.assertRaisesRegex(RuntimeError, "独立 attempt"):
            prepare_attempt(work)
        self.assertEqual(sentinel.read_text(encoding="utf-8"), '{"previous":true}')
        with patch.dict("os.environ", {"PLANT_BENCH_ALLOW_EXISTING_RESULTS":"1"}):
            self.assertEqual(prepare_attempt(work), work)
        fresh = self.root/"fresh"
        self.assertEqual(prepare_attempt(fresh), fresh)


if __name__ == "__main__":
    unittest.main()
