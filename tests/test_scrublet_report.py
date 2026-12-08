"""Scrublet report denominators and missing hard calls must remain distinguishable."""
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np
import pandas as pd

from backend.analysis import _report


class ScrubletReportTests(unittest.TestCase):
    def render(self, doublets, qc=None):
        row = dict(id="001", input_cells=4, retained_cells=3, median_counts=10, median_genes=5)
        if doublets is not None:
            row["doublets"] = doublets
        summary = dict(input_cells=4, retained_cells=3, genes=5, clusters=2,
                       libraries=[row], warnings=[])
        with TemporaryDirectory() as directory:
            path = Path(directory)
            _report(path, summary, qc)
            return (path / "report.html").read_text(encoding="utf8")

    def test_only_finite_scores_count_even_if_csv_inferred_numeric_capture(self):
        qc = pd.DataFrame({"capture": [1] * 4, "doublet_score": [.8, .2, np.nan, np.inf]},
                          index=pd.Index(["001:a", "001:b", "001:c", "001:d"], name="cell_id"))
        html = self.render(dict(status="scored", predicted=0, eligible=4, threshold=.9, mode="report"), qc)
        self.assertIn("0 / 2（仅报告）", html)
        self.assertIn("<td>0.9</td>", html)
        self.assertIn("预期双细胞率是模型输入", html)

    def test_legacy_eligibility_cannot_establish_observed_coverage(self):
        html = self.render(dict(status="scored", predicted=1, eligible=4))
        self.assertIn("1 / 未记录", html)
        self.assertNotIn("1 / 4", html)
        self.assertIn("<td>未记录</td>", html)
        self.assertNotIn("Scrublet 自动标记数", self.render(None))

    def test_scores_only_and_reason_are_not_rendered_as_a_negative_call(self):
        qc = pd.DataFrame({"capture": ["001"] * 2, "doublet_score": [.1, np.nan]})
        html = self.render(dict(status="scores_only", reason="<i>未知</i>"), qc)
        self.assertIn("仅分数（1 个条码）", html)
        self.assertIn("&lt;i&gt;未知&lt;/i&gt;", html)
        self.assertNotIn("0 /", html)


if __name__ == "__main__":
    unittest.main()
