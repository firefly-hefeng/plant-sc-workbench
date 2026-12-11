import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import anndata as ad
import numpy as np
import pandas as pd

from backend.analysis import _capture
from backend.qc import parameters


class DoubletSemanticsTests(unittest.TestCase):
    def test_remove_excludes_unassessed_barcodes_with_explicit_reason(self):
        obj = ad.AnnData(np.array([[1, 0, 2], [2, 0, 1], [1, 1, 0]], dtype=float))
        obj.obs_names = ["a", "b", "c"]
        obj.var_names = ["G1", "G2", "G3"]
        def fake_doublets(data, metrics, eligible, cfg):
            metrics["doublet_score"] = 0.1
            metrics["predicted_doublet"] = pd.Series([False, False, pd.NA], index=metrics.index, dtype="boolean")
            metrics["doublet_call"] = ["predicted_singlet", "predicted_singlet", "unassessed"]
            return {"status":"scored", "eligible":3, "predicted":0}
        with tempfile.TemporaryDirectory() as directory, patch("backend.analysis.doublets", fake_doublets):
            source = Path(directory)/"input.h5ad"
            obj.write_h5ad(source)
            metrics, matches, notes = _capture({"id":"capture", "path":str(source)}, {}, parameters({"doublet_mode":"remove", "min_counts":1, "min_genes":1}), predict=True)
            self.assertEqual(metrics.obs.retained.tolist(), [True, True, False])
            self.assertEqual(metrics.obs.filter_reason.tolist(), ["", "", "doublet_unassessed"])
            self.assertEqual(metrics.obs.doublet_call.tolist(), ["predicted_singlet", "predicted_singlet", "unassessed"])


if __name__ == "__main__":
    unittest.main()
