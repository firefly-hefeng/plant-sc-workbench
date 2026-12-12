from pathlib import Path
import tempfile
import unittest

import anndata as ad
import numpy as np
import pandas as pd

from backend.cell_table import has_umap_coordinates, write_cell_table
from backend.doublet_table import apply_scores


class HandoffTests(unittest.TestCase):
    def test_cell_table_handles_external_names_and_multidimensional_embedding(self):
        cells = pd.DataFrame({"cell_id": ["other_a", "other_b"], "leiden": ["1", "0"],
                              "UMAP1": [-7, -9]}, index=["001", "002"])
        data = ad.AnnData(obs=cells)
        with tempfile.TemporaryDirectory() as location:
            dest = Path(location) / "cells.tsv"
            write_cell_table(data, dest)
            self.assertFalse(has_umap_coordinates(dest))
            table = pd.read_csv(dest, sep="\t", dtype=str)
            self.assertEqual(table.cell_id.tolist(), ["001", "002"])
            self.assertEqual(table.source_cell_id.tolist(), ["other_a", "other_b"])
            self.assertEqual(table.source_UMAP1.tolist(), ["-7", "-9"])
            data.obsm["X_umap"] = np.arange(6).reshape(2, 3)
            write_cell_table(data, dest)
            self.assertTrue(has_umap_coordinates(dest))
            converted = pd.read_csv(dest, sep="\t")
            np.testing.assert_array_equal(converted[["UMAP1", "UMAP2", "UMAP3"]], data.obsm["X_umap"])

    def test_score_join_reports_unknowns_and_remove_excludes_them(self):
        obs = pd.DataFrame({"barcode":["001","002","003","004","005"],
                            "retained":[True,True,True,True,False],"filter_reason":["","","","","low_counts"]},
                           index=["A:001","A:002","A:003","A:004","A:005"])
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp)/"doublets.tsv"
            scores = pd.DataFrame({"capture":["B","A","A","A","A"], "barcode":["001","004","002","001","003"],
                                   "doublet_score":["0.8","","0.2","0.7","0.3"],
                                   "doublet_call":["predicted_doublet","unassessed","predicted_singlet",
                                                   "predicted_doublet","score_only"]})
            scores.to_csv(path,sep="\t",index=False)
            lib={"id":"A", "doublets_tsv":path}
            report = apply_scores(obs.copy(), lib)
            self.assertEqual(report["removed_by_review"], 0)
            reviewed = obs.copy()
            review = apply_scores(reviewed, lib | {"doublet_policy":"remove"})
            self.assertEqual(review["removed_by_review"], 3)
            self.assertEqual(reviewed.retained.tolist(), [False, True, False, False, False])
            self.assertEqual(reviewed.filter_reason.tolist(),
                             ["external_doublet", "", "doublet_unassessed", "doublet_unassessed", "low_counts"])
            self.assertTrue(pd.isna(reviewed.loc["A:005","external_doublet_call"]))
            renamed = scores.rename(columns={"barcode":"cell"})
            renamed["cell"] = renamed["capture"] + ":" + renamed["cell"]
            renamed.to_csv(path,sep="\t",index=False)
            self.assertEqual(apply_scores(obs.copy(), lib)["calls"], report["calls"])
            for broken in [pd.concat([scores,scores.iloc[[1]]]), scores.iloc[:-1], scores.assign(capture="B"),
                           scores.assign(doublet_score="1.5"), scores.assign(doublet_call="singlet")]:
                broken.to_csv(path,sep="\t",index=False)
                with self.assertRaises(ValueError):
                    apply_scores(obs.copy(), lib)
