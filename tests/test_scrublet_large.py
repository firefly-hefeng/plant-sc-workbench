import unittest

import numpy as np

from backend.qc import _sample_comb_int64


class LargeScrubletSamplingTests(unittest.TestCase):
    def test_unique_int64_grid_sampling_is_bounded_and_reproducible(self):
        dims = (64534, 64534)
        first = _sample_comb_int64(dims, 10000, random_state=42)
        second = _sample_comb_int64(dims, 10000, random_state=42)
        self.assertEqual(first.shape, (10000, 2))
        self.assertEqual(first.dtype, np.int64)
        np.testing.assert_array_equal(first, second)
        flat = np.ravel_multi_index(first.T, dims)
        self.assertEqual(len(np.unique(flat)), 10000)
        self.assertTrue(((first >= 0) & (first < dims[0])).all())


if __name__ == "__main__":
    unittest.main()
