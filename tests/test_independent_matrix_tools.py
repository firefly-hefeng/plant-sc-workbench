import tempfile
import unittest
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

from backend.catalog import DEFAULTS
from backend.component_jobs import discard_dependents, validate_slots
from backend.matrix_tools import run_matrix_tool


class IndependentMatrixToolsTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.folder = Path(self.tmp.name)
        counts = sparse.csr_matrix([[1, 3, 0, 2], [0, 2, 2, 1], [2, 0, 4, 3]])
        self.obj = ad.AnnData(counts, obs=pd.DataFrame({"capture":["one","one","two"]},index=list("abc")))

    def execute(self, module, **changes):
        path = self.folder / "input.h5ad"
        self.obj.write_h5ad(path)
        cfg = DEFAULTS | changes
        slots = validate_slots(path,module,cfg,external=True)
        discard_dependents(self.obj,module)
        return run_matrix_tool(module,self.obj,cfg,slots,self.folder,[])

    def test_count_based_selection_survives_explicit_normalization(self):
        counts = self.obj.X.copy()
        self.execute("hvg",hvg_method="seurat_v3",hvg=4)
        self.assertEqual((self.obj.X!=counts).nnz,0)
        self.assertNotIn("log1p",self.obj.uns)
        mask=self.obj.var.highly_variable.copy()
        self.execute("normalize",target_sum=100)
        np.testing.assert_allclose(np.expm1(self.obj.X.toarray()).sum(axis=1),100,rtol=1e-5)
        np.testing.assert_array_equal(self.obj.var.highly_variable,mask)
        self.assertEqual((self.obj.layers["counts"]!=counts).nnz,0)
        self.assertNotIn("X_pca",self.obj.obsm)

    def test_seurat_dispersion_requires_declared_log_expression(self):
        with self.assertRaisesRegex(ValueError,"log1p"):
            self.execute("hvg",hvg_method="seurat")
        self.execute("normalize")
        expression=self.obj.X.copy()
        self.execute("hvg",hvg_method="seurat",hvg=4)
        self.assertEqual((self.obj.X!=expression).nnz,0)
        self.assertTrue(self.obj.var.highly_variable.all())

    def test_small_captures_keep_unknown_doublet_decisions(self):
        methods,_=self.execute("doublets")
        self.assertEqual([record["status"] for record in methods["captures"]],["not_assessed"]*2)
        self.assertTrue(self.obj.obs.predicted_doublet.isna().all())
        self.assertEqual(self.obj.n_obs,3)
        self.assertTrue((self.folder/"doublets.tsv").is_file())

    def test_wrong_design_rejects_harmony_without_recomputing_pca(self):
        self.obj.obsm["X_pca"]=np.ones((3,2))
        self.obj.obs["batch"]=["a","a","b"]
        self.obj.obs["condition"]=["light","light","dark"]
        with self.assertRaisesRegex(ValueError,"Harmony"):
            self.execute("integrate")
        self.assertNotIn("X_pca_harmony",self.obj.obsm)
