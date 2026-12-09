import tempfile
import unittest
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

from backend.ambient import provisional_groups


class AmbientTests(unittest.TestCase):
    def test_provisional_groups_supports_csr_array(self):
        counts = np.zeros((60, 2400), dtype=np.int32)
        rng = np.random.default_rng(42)
        counts[:30, :1100] = rng.poisson(5, size=(30, 1100))
        counts[30:, 1100:2200] = rng.poisson(5, size=(30, 1100))
        obj = ad.AnnData(sparse.csr_array(counts))
        obj.obs_names = [f"cell-{index}" for index in range(60)]
        obj.var_names = [f"gene-{index}" for index in range(2400)]
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            source = root/"filtered.h5ad"
            obj.write_h5ad(source)
            output = provisional_groups(source, root/"groups", 42)
            groups = pd.read_csv(output, sep="\t")
        self.assertEqual(len(groups), 60)
        self.assertGreaterEqual(groups.cluster.nunique(), 2)


if __name__ == "__main__":
    unittest.main()
