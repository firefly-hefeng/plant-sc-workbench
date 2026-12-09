import json
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

from backend.downstream import run_downstream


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
        out = self.root/action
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
