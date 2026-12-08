import tempfile
import unittest
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse

from backend.advanced import build_graph
from backend.component_jobs import discard_dependents, validate_slots
from backend.workspace import normalize_spec


class GraphDimensionTests(unittest.TestCase):
    def test_standalone_graph_uses_only_explicit_dimension_requests(self):
        spec = {"action":"graph", "external_h5ad":"input.h5ad"}
        def params(**overrides):
            return normalize_spec(spec | {"params":overrides})["params"]
        self.assertIsNone(params()["graph_n_pcs"])
        self.assertEqual(params(n_pcs=3)["graph_n_pcs"], 3)
        self.assertEqual(params(n_pcs=8, graph_n_pcs=4)["graph_n_pcs"], 4)
        self.assertIsNone(params(n_pcs=8, graph_n_pcs=None)["graph_n_pcs"])

    def test_prefix_of_labeled_coordinates_is_native_and_preserves_the_input(self):
        rng = np.random.default_rng(1234)
        coords = rng.normal(size=(50,6)).astype(np.float32)
        source = ad.AnnData(sparse.csr_matrix((50,1)))
        df = pd.DataFrame(coords, index=source.obs_names, columns=list("abcdef"))
        source.obsm["X_pca"] = df.copy()
        source.obsm["X_workbench_graph_basis"] = coords.copy()
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/"input.h5ad"
            source.write_h5ad(path)
            with self.assertRaisesRegex(ValueError,"只有 6 维"):
                validate_slots(path, "graph", {"graph_n_pcs":7}, external=True)
            with self.assertRaisesRegex(ValueError,"正整数"):
                validate_slots(path, "graph", {"graph_n_pcs":True}, external=True)
        build_graph(source, {"seed":42,"n_neighbors":5,"graph_n_pcs":3}, "X_pca")
        pd.testing.assert_frame_equal(source.obsm["X_pca"],df)
        basis = source.uns["neighbors"]["params"]["use_rep"]
        self.assertNotEqual(basis,"X_workbench_graph_basis")
        control = ad.AnnData(sparse.csr_matrix((50,1)))
        control.obsm["X_pca"] = coords[:,:3].copy()
        sc.pp.neighbors(control,n_neighbors=5,use_rep="X_pca",random_state=42)
        for key in ("connectivities","distances"):
            self.assertEqual((control.obsp[key]!=source.obsp[key]).nnz,0)
        discard_dependents(source, "graph")
        self.assertNotIn(basis, source.obsm)
        np.testing.assert_array_equal(source.obsm["X_workbench_graph_basis"],coords)
