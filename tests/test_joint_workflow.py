"""Regression checks for the optional combined workflow."""
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import anndata as ad
import pandas as pd
from scipy import sparse

from backend.analysis import _quality_data
from backend.blocks import recipe
from backend.starsolo import builtin_index_issue
from backend.workspace import normalize_spec


class JointWorkflowTests(unittest.TestCase):
    def test_quality_retains_per_barcode_scientific_design(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            path = out/"capture.h5ad"
            design = pd.DataFrame({"sample":["d1","d2"], "condition":["WT","mutant"],
                                   "organ":["root","root"], "species":["Arabidopsis"]*2}, index=["001","002"])
            ad.AnnData(sparse.csr_matrix([[1,2,3],[2,3,4]]), obs=design).write_h5ad(path)
            spec = normalize_spec({"action":"quality","libraries":[{"id":"L","path":str(path)}],
                                   "params":{"doublet_mode":"off","mad_multiplier":0}})
            result, qc, records, _, _ = _quality_data(spec,spec["params"],spec["reference"],out,lambda *_:None)
            self.assertEqual(result.obs["sample"].tolist(), ["d1","d2"])
            self.assertEqual(result.obs_names.tolist(), ["L:001","L:002"])
            self.assertEqual(result.obs["organ"].tolist(), ["root","root"])
            self.assertEqual(qc["condition"].tolist(), ["WT","mutant"])
            self.assertEqual(records[0]["samples"], ["d1","d2"])

    def test_fastq_index_and_qc_reference_are_independent(self):
        with tempfile.TemporaryDirectory() as tmp:
            req = {"action":"quality", "libraries":[{"id":"L","path":tmp,"kind":"fastq","prefix":"L"}],
                   "reference":"none", "quantification_reference":"gma-v21-ensembl52","params":{}}
            with patch("backend.starsolo.installed_index", return_value=None) as lookup:
                request = normalize_spec(req)
                lookup.assert_called_once_with("gma-v21-ensembl52")
            self.assertEqual(request["reference"]["id"], "none")
            self.assertEqual(request["quantification_reference"]["id"], "gma-v21-ensembl52")
            runtime = {"starsolo":{"available":True,"tair10_index":True}}
            self.assertFalse(recipe(request,runtime)["ready"])
            with patch("backend.starsolo.installed_index", return_value=None):
                unspecified = normalize_spec({**req,"reference":"ath-tair10-62","quantification_reference":"none"})
            quant = next(b for b in recipe(unspecified,runtime)["blocks"] if b["id"]=="quantify")
            self.assertEqual(quant["state"],"blocked")
            with patch("backend.starsolo.installed_index") as lookup:
                explicit = normalize_spec({**req,"params":{"star_index":tmp}})
                lookup.assert_not_called()
            with patch("backend.starsolo.index_identity",return_value={"genome_source":True,"reference_id":"ath-tair10-62"}):
                self.assertIn("gma-v21-ensembl52", builtin_index_issue(explicit))
