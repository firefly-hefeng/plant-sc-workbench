import json
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

from backend.downstream import _bh, run_downstream


class DownstreamTests(TestCase):
    def setUp(self):
        self.tmp = TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        rng = np.random.default_rng(7)
        samples = np.repeat(["s1", "s2", "s3", "s4"], 6)
        groups = np.tile(["A", "A", "B", "B", "C", "C"], 4)
        condition = np.where(np.isin(samples, ["s1", "s2"]), "control", "treated")
        counts = rng.poisson(.4, size=(24, 12)).astype(float)
        counts[groups == "A", 0] += 5
        counts[groups == "B", 1] += 5
        counts[groups == "C", 2] += 5
        counts[(groups == "A") & (condition == "treated"), 3] += 8
        counts += 1
        obs = pd.DataFrame({"leiden": groups, "cell_type": groups, "sample": samples,
                            "condition": condition, "batch": samples}, index=[f"cell{i:02d}" for i in range(24)])
        self.obj = ad.AnnData(sparse.csr_matrix(counts), obs=obs)
        self.obj.var_names = [f"G{i}" for i in range(12)]
        self.obj.layers["counts"] = sparse.csr_matrix(counts)
        self.obj.X = sparse.csr_matrix(np.log1p(counts/counts.sum(axis=1, keepdims=True)*1e4))
        self.obj.uns["log1p"] = {"base": None}
        self.obj.obsm["X_pca"] = np.column_stack([np.where(groups == "A", -2., np.where(groups == "B", 0., 2.)), rng.normal(size=24)])
        self.obj.obsm["X_umap"] = self.obj.obsm["X_pca"].copy()
        import scanpy as sc
        sc.pp.neighbors(self.obj, n_neighbors=7, use_rep="X_pca", random_state=42)
        self.cfg = {"groupby": "cell_type", "sample_key": "sample", "condition_key": "condition",
                    "reference_level": "control", "test_level": "treated", "min_cells": 2, "seed": 42}
        self.gmt = self.root/"sets.gmt"
        self.gmt.write_text("identity\tA markers\tG0\tG1\tG2\nresponse\tA response\tG3\tG4\tG5\n", encoding="utf-8")
        self.lr = self.root/"lr.tsv"
        self.lr.write_text("ligand\treceptor\nG0\tG1\nG2\tG3\n", encoding="utf-8")

    def run_module(self, action, **params):
        out = self.root/params.pop("out_name", action)
        out.mkdir()
        cfg = {**self.cfg, **params}
        parent = params.get("parent", action)
        spec = {"source_h5ad": str(self.root/parent/"component.h5ad")}
        methods, outputs, warnings = run_downstream(action, self.obj, cfg, {"counts": "layers/counts"}, out, spec)
        return out, methods, outputs, warnings

    def test_markers_annotation_and_scores(self):
        out, methods, outputs, warnings = self.run_module("markers", marker_top_n=3)
        table = pd.read_csv(out/"markers.tsv", sep="\t")
        self.assertTrue((out/"markers.png").is_file())
        self.assertEqual(set(table.group), {"A", "B", "C"})
        self.assertIn("G0", set(table.loc[table.group == "A", "names"]))
        mapping = self.root/"mapping.tsv"
        mapping.write_text("group\tcell_type\tevidence\nA\tProgenitor\tG0\nB\tPhloem\tG1\nC\tXylem\tG2\n", encoding="utf-8")
        out, methods, outputs, warnings = self.run_module("annotate", annotation_map=str(mapping))
        self.assertEqual(self.obj.obs.cell_type.nunique(), 3)
        self.assertTrue((out/"annotation_review.tsv").is_file())
        duplicate = self.root/"duplicate.tsv"
        duplicate.write_text("cell_type\tcell_type\tevidence\nA\tProgenitor\tG0\n", encoding="utf-8")
        from backend.downstream import _read_mapping
        with self.assertRaisesRegex(ValueError, "重复列名"):
            _read_mapping(duplicate, "cell_type")
        out, methods, outputs, warnings = self.run_module("score_genes", gene_sets=str(self.gmt), min_set_size=2)
        self.assertIn("score_identity", self.obj.obs)
        self.assertTrue((out/"gene_score_report.tsv").is_file())

    def test_sample_level_models_and_enrichment(self):
        out, methods, outputs, warnings = self.run_module("pseudobulk")
        result = pd.read_csv(out/"differential_expression.tsv", sep="\t")
        self.assertEqual(set(result.group), {"A", "B", "C"})
        self.assertTrue((out/"pseudobulk_counts.tsv").is_file())
        self.assertIn("G3", set(result.loc[result.group == "A", "gene_id"]))
        self.obj.write_h5ad(self.root/"pseudobulk.h5ad")
        restored = ad.read_h5ad(self.root/"pseudobulk.h5ad")
        self.assertEqual(set(restored.uns["pseudobulk"]["groups"]), {"A", "B", "C"})
        out, methods, outputs, warnings = self.run_module("abundance")
        self.assertTrue((out/"differential_abundance.tsv").is_file())
        out, methods, outputs, warnings = self.run_module("enrichment", parent="pseudobulk", enrichment_source="pseudobulk", group="A",
                                                   gene_sets=str(self.gmt), de_fdr=1.0, de_logfc=0.0,
                                                   de_direction="up", min_set_size=2)
        enrichment = pd.read_csv(out/"enrichment.tsv", sep="\t")
        self.assertEqual(enrichment.iloc[0].background_size, 12)
        self.assertIn("response", set(enrichment.gene_set))

    def test_marker_enrichment_uses_detected_background(self):
        matrix = self.obj.X.tolil(copy=True)
        matrix[:, 11] = 0
        self.obj.X = matrix.tocsr()
        out, methods, outputs, warnings = self.run_module("markers")
        frame = pd.read_csv(out/"markers.tsv", sep="\t")
        silent = frame.index[(frame.group == "A") & (frame.names == "G11")][0]
        frame.loc[silent, ["logfoldchanges", "pct_nz_group", "pct_nz_reference"]] = [5.0, 1.0, 0.0]
        frame.to_csv(out/"markers.tsv", sep="\t", index=False)
        with self.gmt.open("a", encoding="utf-8") as stream:
            stream.write("silent\tnever detected\tG11\n")
        out, methods, outputs, warnings = self.run_module("enrichment", parent="markers", group="A",
                                                   gene_sets=str(self.gmt), min_set_size=1)
        enrichment = pd.read_csv(out/"enrichment.tsv", sep="\t")
        self.assertTrue((enrichment.background_size == 11).all())
        self.assertNotIn("silent", set(enrichment.gene_set))
        audit = pd.read_csv(out/"enrichment_audit.tsv", sep="\t")
        self.assertEqual(audit.iloc[0].excluded_query_genes, 1)
        self.assertEqual(audit.iloc[0].excluded_examples, "G11")

    def test_trajectory_and_communication(self):
        out, methods, outputs, warnings = self.run_module("trajectory", root_group="A", n_dcs=5)
        trajectory = pd.read_csv(out/"trajectory.tsv", sep="\t")
        self.assertTrue(np.isfinite(trajectory.dpt_pseudotime).all())
        self.assertTrue((out/"paga.tsv").is_file())
        out, methods, outputs, warnings = self.run_module("communication", lr_pairs=str(self.lr), n_perms=20, min_pct=.05)
        communication = pd.read_csv(out/"communication.tsv", sep="\t")
        self.assertTrue(len(communication) > 0)
        self.assertTrue(communication.pvalue.between(0, 1).all())
        self.assertEqual(methods["permutations"], 20)

    def test_root_cell_can_be_used_without_root_group(self):
        out, methods, outputs, warnings = self.run_module("trajectory", root_cell="cell00", n_dcs=5)
        self.assertEqual(methods["root_cell"], "cell00")
        self.assertEqual(methods["root_method"], "root_cell")
        self.assertEqual(methods["root_group"], "")
        trajectory = pd.read_csv(out/"trajectory.tsv", sep="\t")
        self.assertTrue(np.isfinite(trajectory.dpt_pseudotime).all())

    def test_missing_replicates_and_mismatched_resources_fail(self):
        obj = self.obj[self.obj.obs["sample"] == "s1"].copy()
        with self.assertRaisesRegex(ValueError, "不同分组|重复"):
            run_downstream("pseudobulk", obj, self.cfg, {"counts": "layers/counts"}, self.root/"bad", {"source_h5ad": "x"})
        with self.assertRaisesRegex(ValueError, "完全不匹配"):
            self.lr.write_text("ligand\treceptor\nNOT_A_GENE\tALSO_MISSING\n", encoding="utf-8")
            self.run_module("communication", lr_pairs=str(self.lr), n_perms=2)

    def test_third_condition_is_excluded_from_two_group_contrast(self):
        self.obj.obs.loc[self.obj.obs["sample"] == "s3", "condition"] = "other"
        out, methods, outputs, warnings = self.run_module("pseudobulk", min_replicates=1)
        self.assertTrue(all(group["profiles"] == 3 for group in methods["groups"]))
        sample_table = pd.read_csv(out/"pseudobulk_samples.tsv", sep="\t")
        self.assertEqual(set(sample_table.condition), {"control", "treated"})
        self.assertEqual(set(sample_table["sample"]), {"s1", "s2", "s4"})
        out, methods, outputs, warnings = self.run_module("abundance", min_replicates=1)
        self.assertEqual(methods["samples"], 3)
        abundance_samples = pd.read_csv(out/"abundance_samples.tsv", sep="\t")
        self.assertEqual(set(abundance_samples.condition), {"control", "treated"})
        self.assertEqual(set(abundance_samples["sample"]), {"s1", "s2", "s4"})
        result = pd.read_csv(out/"differential_abundance.tsv", sep="\t")
        self.assertTrue((result.df == 1).all())

    def test_capture_defaults_and_missing_design_values_are_rejected(self):
        self.obj.obs["sample_from_capture"] = True
        for action in ("pseudobulk", "abundance"):
            with self.subTest(action=action):
                with self.assertRaisesRegex(ValueError, "捕获|生物学重复"):
                    self.run_module(action, out_name=action+"-capture")
        self.obj.obs["sample_from_capture"] = False
        self.obj.obs.loc[self.obj.obs["sample"] == "s1", "condition"] = "unspecified"
        with self.assertRaisesRegex(ValueError, "占位符"):
            self.run_module("abundance", out_name="abundance-missing-condition")
        self.obj.obs.loc[self.obj.obs["sample"] == "s1", "condition"] = "control"
        self.obj.obs.loc[self.obj.obs["sample"] == "s1", "sample"] = "未登记"
        with self.assertRaisesRegex(ValueError, "独立生物样本未登记"):
            self.run_module("pseudobulk", out_name="pseudobulk-missing-sample")

    def test_pseudobulk_sample_table_excludes_unfitted_groups(self):
        keep = ~((self.obj.obs["sample"] == "s1") & (self.obj.obs.cell_type == "B"))
        self.obj = self.obj[keep].copy()
        out, methods, outputs, warnings = self.run_module("pseudobulk")
        result = pd.read_csv(out/"differential_expression.tsv", sep="\t")
        self.assertEqual(set(result.group), {"A", "C"})
        sample_table = pd.read_csv(out/"pseudobulk_samples.tsv", sep="\t")
        self.assertEqual(set(sample_table.group), {"A", "C"})
        self.assertEqual(len(sample_table), 8)

    def test_expression_modules_reject_undeclared_raw_x(self):
        del self.obj.uns["log1p"]
        cases = (("markers", {}), ("score_genes", {"gene_sets": str(self.gmt), "min_set_size": 2}),
                 ("communication", {"lr_pairs": str(self.lr), "n_perms": 2}))
        for action, params in cases:
            with self.subTest(action=action):
                with self.assertRaisesRegex(ValueError, "对数表达"):
                    self.run_module(action, out_name=action+"-raw-x", **params)

    def test_bh_restores_original_order_ties_and_missing_values(self):
        adjusted = _bh([0.04, 0.01, np.nan, 0.02])
        np.testing.assert_allclose(adjusted[:2], [0.04, 0.03])
        self.assertTrue(np.isnan(adjusted[2]))
        self.assertEqual(adjusted[3], 0.03)
        np.testing.assert_allclose(_bh([0.01, 0.01, 0.02]), [0.015, 0.015, 0.02])
        np.testing.assert_allclose(_bh([0.001, 0.01, 0.02, 0.03, 0.04]),
                                   [0.005, 0.025, 1/30, 0.0375, 0.04])
