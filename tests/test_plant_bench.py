import json
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

from benchmarks.plant_bench import object_audit, structure_score, marker_score, trajectory_score, repeated_sample_score, communication_score


class PlantBenchTests(TestCase):
    def test_structure_marker_and_audit(self):
        obj = ad.AnnData(sparse.csr_matrix(np.array([[1, 0], [0, 2], [1, 1], [0, 1]])),
                       obs=pd.DataFrame({"leiden": ["0", "0", "1", "1"]}, index=["a", "b", "c", "d"]),
                       var=pd.DataFrame(index=["G1", "G2"]))
        obj.layers["counts"] = obj.X.copy()
        key = pd.DataFrame({"cluster": ["0", "0", "1", "1"], "cell_type_simple": ["A", "A", "B", "B"],
                            "truth": ["A", "A", "B", "B"], "original": ["a", "b", "c", "d"]}, index=obj.obs_names)
        scores = structure_score(obj, key, "cluster", "cell_type_simple", "truth")
        self.assertEqual(scores["cluster"]["ari"], 1.0)
        self.assertEqual(scores["cluster"]["common"], 4)
        annotated = obj.copy()
        annotated.obs["truth"] = "stale"
        annotated.obs["original"] = "stale"
        self.assertEqual(structure_score(annotated, key, "cluster", "cell_type_simple", "truth")["truth"]["ari"], 1.0)
        namespaced = annotated.copy()
        namespaced.obs["barcode"] = key.index
        namespaced.obs.index = "c01:" + namespaced.obs.index
        self.assertEqual(structure_score(namespaced, key, "cluster", "cell_type_simple", "truth")["cluster"]["ari"], 1.0)
        from benchmarks.plant_bench import structure_errors
        errors = structure_errors(namespaced, key, "cluster", "cell_type_simple", "truth")
        self.assertEqual(errors["truth"]["evaluated"], 4)
        self.assertEqual(len(errors["truth"]["pairs"]), 2)
        namespaced.obs.iloc[0, namespaced.obs.columns.get_loc("leiden")] = "1"
        group = next(row for row in structure_errors(namespaced, key, "cluster", "cell_type_simple", "truth")["truth"]["author_groups"] if row["reference"] == "A")
        self.assertEqual(group["dominant_fraction"], .5)
        audit = object_audit(obj, 4, 2)
        self.assertEqual(audit["issues"], [])
        obj2 = obj.copy()
        obj2.layers["counts"] = obj2.layers["counts"].astype(float)
        obj2.layers["counts"][0, 0] = .5
        self.assertIn("非整数", object_audit(obj2, 4, 2)["issues"][0])

    def test_marker_and_downstream_metrics(self):
        with TemporaryDirectory() as folder:
            root = Path(folder)
            result = root/"markers.tsv"
            pd.DataFrame({"group": [1]*2, "names": ["G1", "G2"], "logfoldchanges": [2., 1.],
                          "pct_nz_group": [0., .5], "pct_nz_reference": [0., .25]}).to_csv(result, sep="\t", index=False)
            key = pd.DataFrame({"truth": [1], "original": ["cell"]})
            panel = root/"panel.json"
            panel.write_text(json.dumps({"types": {"A": {"positive": ["G1", "G2", "G3"]}}}))
            score = marker_score(result, key, panel, "truth")
            self.assertEqual(score[0]["recovered"], 2)
            self.assertAlmostEqual(score[0]["recall"], 2/3)
            from benchmarks.plant_bench import marker_diagnostics
            diagnostics = marker_diagnostics(result, panel)
            self.assertEqual([row["rank"] for row in diagnostics], [1, 2, None])
            self.assertEqual([row["in_top_n"] for row in diagnostics], [True, True, False])
            self.assertAlmostEqual(diagnostics[0]["pct_nz_group"], 0.0)
            json.dumps(score)
            json.dumps(diagnostics)
        summary = {"methods": {"root_cell": "root", "root_method": "condition_earliest",
                              "group_pseudotime": [{"group": "Xylem Pole Pericycle", "median": .1},
                                                   {"group": "Lateral Root Primordia", "median": .2}]}}
        self.assertTrue(trajectory_score(summary, "Xylem Pole Pericycle", "Lateral Root Primordia")["direction_supported"])
        pb = {"methods": {"groups": [{"group": "A", "profiles": 4, "reference_replicates": 2, "test_replicates": 2,
                                      "tested_genes": 100, "padj_0_05": 3}]}}
        self.assertEqual(repeated_sample_score(pb)[0]["profiles"], 4)
        comm = {"methods": {"pairs_in_resource": 2, "matched_pairs": 1, "tested_interactions": 4,
                           "permutations": 1000, "padj_0_05": 1}}
        self.assertEqual(communication_score(comm)["matched_pairs"], 1)
        from benchmarks.plant_bench import annotation_score, abundance_score, enrichment_score
        annotation = annotation_score({"methods": {"cell_types": {"A":3, "B":2, "Unassigned":1}, "unassigned_cells":1}})
        self.assertEqual((annotation["assigned_cells"], annotation["input_cells"]), (5, 6))
        self.assertEqual((annotation["groups"], annotation["mapped_groups"]), (3, 2))
        abundance = abundance_score({"methods": {"groups":2, "samples":6, "engine":"OLS",
                                                "reference_level":"00 hours", "test_level":"20 hours"}})
        self.assertEqual(abundance["samples"], 6)
        ora = enrichment_score({"methods": {"source":"pseudobulk", "group":"A", "query_genes":84,
                                            "background_genes":1000, "tested_sets":1,
                                            "excluded_query_genes":0, "padj_0_05":0}})
        self.assertEqual((ora["query_genes"], ora["padj_0_05"]), (84, 0))
        from benchmarks.plant_bench import integration_score
        integration = integration_score({"methods": {"integration": {"status":"computed", "selected":"X_pca_harmony",
                                                                       "before":{"batch_mixing":.5, "condition_agreement":1.},
                                                                       "after":{"batch_mixing":.1, "condition_agreement":1.},
                                                                       "neighbor_retention":.8}}})
        self.assertEqual(integration["after"]["batch_mixing"], .1)
        self.assertEqual(integration["neighbor_retention"], .8)

    def test_partition_stability_uses_common_barcodes(self):
        from benchmarks.plant_bench import partition_stability
        obj = ad.AnnData(sparse.csr_matrix(np.eye(3)),
                       obs=pd.DataFrame({"leiden":["0", "0", "1"], "barcode":["a", "b", "c"]}, index=["a", "b", "c"]))
        result = partition_stability({42:obj, 43:obj.copy()})
        self.assertEqual(result["evaluated_cells"], 3)
        self.assertEqual(result["median_ari"], 1.0)
        self.assertEqual(result["pairs"][0]["left_seed"], 42)
        changed = obj.copy()
        changed.obs.iloc[0, changed.obs.columns.get_loc("leiden")] = "1"
        result = partition_stability({42:obj, 43:changed})
        self.assertLess(result["median_ari"], 1.0)
