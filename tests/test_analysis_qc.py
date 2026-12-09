"""Regression checks for the stable feature axis, native QC and scoped filtering."""
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.io import mmwrite

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from backend.analysis import _capture, _merge, preview_qc
from backend.advanced import normalize_expression, select_features
from backend.capture_tools import merge_counts, quality_tables
from backend.qc import capture_metrics, doublets, parameters, read_counts


class QualityControlTests(unittest.TestCase):
    def setUp(self):
        self.scratch=tempfile.TemporaryDirectory()
        self.root=Path(self.scratch.name)

    def tearDown(self):
        self.scratch.cleanup()

    def matrix(self, name, values, genes=None):
        genes=genes or ["cp","mt","gene"]
        obs=pd.DataFrame(index=["b"+str(i) for i in range(len(values))])
        var=pd.DataFrame(index=genes)
        path=self.root/(name+".h5ad")
        ad.AnnData(sparse.csr_matrix(np.asarray(values)),obs=obs,var=var).write_h5ad(path)
        return path

    def test_noncounts(self):
        path=self.matrix("fractional",[[1.,.4,1.]])
        with self.assertRaisesRegex(ValueError,"整数"):
            read_counts(path)

    def test_reference_unavailable_is_missing(self):
        path=self.matrix("counts",[[1,2,3],[2,3,4]])
        spec={"libraries":[{"id":"A","path":str(path)}],"params":{"max_mito_pct":20},"reference":{"sets":{}}}
        with self.assertRaisesRegex(ValueError,"参考基因"):
            preview_qc(spec)

    def test_qc_rule_overlap_and_scope(self):
        path=self.matrix("counts",[[2,2,0],[0,0,0],[0,0,10]])
        lib={"id":"L","path":str(path)}
        obj,rec,_=_capture(lib,{"sets":{"mitochondria":["mt"],"plastid":["cp"]}},
                          parameters({"max_mito_pct":40,"max_plastid_pct":40}),predict=False)
        self.assertEqual(rec["retained_cells"],1)
        self.assertEqual(rec["multiple_rules"],2)
        self.assertEqual(obj.obs.at["L:b0","mito_pct"],50)
        self.assertIn("high_plastid",obj.obs.at["L:b0","filter_reason"])
        self.assertTrue(np.isnan(obj.obs.at["L:b1","plastid_pct"]))

    def test_custom_observation_fields_survive_qc(self):
        path=self.matrix("counts",[[2,2,0],[0,0,10]])
        source=ad.read_h5ad(path)
        source.obs["cell_type"]=["Xylem Pole Pericycle","Lateral Root Primordia"]
        source.obs["curator_note"]=["keep-a","keep-b"]
        source.write_h5ad(path)
        obj,_,_=_capture({"id":"L","path":str(path),"sample":"unspecified","condition":"unspecified","batch":"unspecified"},
                         {"sets":{}},parameters(),predict=False,keep_design=True)
        self.assertEqual(obj.obs.cell_type.tolist(),["Xylem Pole Pericycle","Lateral Root Primordia"])
        self.assertEqual(obj.obs.curator_note.tolist(),["keep-a","keep-b"])

    def test_mismatched_axes_and_native_qc(self):
        x=self.matrix("x",[[20,1,1,10],[0,0,0,3]],["g1","g2","g3","extra"])
        y=self.matrix("y",[[4,2,1]],["g3","g1","g2"])
        cfg=parameters({"feature_join":"intersection"})
        records=[_capture({"id":name,"path":str(path)},{},cfg,predict=False) for name,path in (("a",x),("b",y))]
        objs=[o for o,r,n in records];meta=[r for o,r,n in records]
        with self.assertRaisesRegex(ValueError,"基因集合不同"):
            _merge(objs,meta,parameters({}))
        merged,qc=_merge(objs,meta,cfg)
        self.assertEqual(merged.shape,(2,3))
        self.assertEqual(qc.loc["a:b1","filter_reason"],"no_counts_on_shared_features")
        self.assertEqual(qc.loc["a:b0","total_counts"],32)
        self.assertEqual(qc.loc["a:b0","feature_join_removed_counts"],10)

    def test_mex_excludes_antibodies(self):
        folder=self.root/"matrix"
        folder.mkdir()
        (folder/"features.tsv").write_text("g\tGene\tGene Expression\nab\tAB1\tAntibody Capture\n",encoding="utf-8")
        (folder/"barcodes.tsv").write_text("cell\n",encoding="utf-8")
        mmwrite(folder/"matrix.mtx",sparse.coo_matrix([[2],[5]]))
        obj=read_counts(folder)
        self.assertEqual(obj.shape,(1,1))
        self.assertEqual(obj.X.sum(),2)

    def test_raw_liquids_do_not_reach_qc(self):
        with self.assertRaisesRegex(ValueError,"有效条码"):
            preview_qc({"libraries":[{"id":"x","kind":"raw","path":"unused"}]})

    def test_independent_qc_on_two_assemblies(self):
        libs = [{"id": name, "path": str(self.matrix(name, [[2, 3, 1]])), "reference_id": name}
                for name in ("assembly-a", "assembly-b")]
        spec = {"libraries": libs, "params": {}, "reference": {"id": "none"}}
        self.assertEqual(preview_qc(spec)["input_cells"], 2)
        with self.assertRaisesRegex(ValueError, "reference_id"):
            merge_counts(spec, self.root)
        spec["reference"] = {"sets": {"plastid": ["cpA"]}}
        with self.assertRaisesRegex(ValueError, "细胞器"):
            preview_qc(spec)

    def test_doublet_calls_require_finite_score_and_prediction(self):
        obj = read_counts(self.matrix("large", [[1,2,3]] * 101))
        eligible = np.arange(obj.n_obs) > 0
        metrics = pd.DataFrame(index=obj.obs_names)

        def scored(sub, **kwargs):
            sub.obs["doublet_score"] = [.8, .3, np.nan, .2] + [.1] * 96
            sub.obs["predicted_doublet"] = pd.array([True, False, False, pd.NA] + [False] * 96,
                                                    dtype="boolean")
            sub.uns["scrublet"] = {"threshold": .5}

        with patch("scanpy.pp.scrublet", scored):
            result = doublets(obj, metrics, eligible, parameters())
        self.assertEqual(result["predicted"], 1)
        self.assertEqual(metrics.doublet_call.iloc[:5].tolist(),
                         ["unassessed", "predicted_doublet", "predicted_singlet", "unassessed", "score_only"])
        self.assertEqual(metrics.predicted_doublet.iloc[:5].tolist(), [pd.NA, True, False, pd.NA, pd.NA])

    def test_capture_metrics_supports_csr_array(self):
        obj = ad.AnnData(sparse.csr_array([[1, 0, 2], [0, 3, 0]]))
        metrics, _ = capture_metrics(obj, {})
        self.assertEqual(metrics.n_genes.tolist(), [2, 1])

    def test_optional_qc_columns_survive_mixed_merge(self):
        a = {"id":"a", "path":self.matrix("a", [[4,3,1],[0,1,2]])}
        b = {"id":"b", "path":self.matrix("b", [[1,4,2]])}
        quality_tables({"libraries":[a], "params":{}, "reference":{}}, self.root)
        table = self.root / "captures/001/qc.tsv"
        frame = pd.read_csv(table, sep="\t")
        self.assertTrue(frame.predicted_doublet.isna().all())
        self.assertEqual(frame.doublet_call.tolist(), ["unassessed"] * 2)
        a["qc_tsv"] = str(table)
        merge_counts({"libraries":[a,b], "params":{}}, self.root)
        obj = ad.read_h5ad(self.root / "component.h5ad")
        self.assertEqual(obj.obs_names.tolist(), ["a:b0", "a:b1", "b:b0"])
        self.assertEqual(obj.obs.loc["a:b1","n_genes"], 2)
        self.assertTrue(pd.isna(obj.obs.loc["b:b0","n_genes"]))
        self.assertTrue(pd.isna(obj.obs.loc["b:b0","doublet_call"]))
        self.assertTrue(obj.obs.predicted_doublet.isna().all())
        np.testing.assert_array_equal(obj.X.toarray(), [[4,3,1],[0,1,2],[1,4,2]])

        # A sealed table from an older run can have False in an unassessed row.
        frame = frame.drop(columns="doublet_call")
        frame["predicted_doublet"] = False
        frame.loc[1, "doublet_score"] = .1
        frame.to_csv(table, sep="\t", index=False)
        merge_counts({"libraries":[a,b], "params":{}}, self.root)
        calls = ad.read_h5ad(self.root / "component.h5ad").obs.predicted_doublet
        self.assertEqual(calls.tolist(), [pd.NA, False, pd.NA])

    def test_preview_uses_the_same_barcode_design_as_qc(self):
        path = self.matrix("multiplex", [[3,1,5],[1,1,3]])
        obj = ad.read_h5ad(path)
        obj.obs["sample"] = ["s1", "s2"]
        obj.write_h5ad(path)
        lib = {"id":"cap", "path":str(path)}
        spec = {"libraries":[lib], "reference":{}, "params":{}}
        self.assertEqual(preview_qc(spec)["libraries"][0]["samples"], ["s1", "s2"])
        lib["sample"] = "s1"
        with self.assertRaisesRegex(ValueError, "sample.*冲突"):
            preview_qc(spec)

    def test_reimport_keeps_original_barcodes_counts_and_sample_design(self):
        source = self.matrix("external", [[4, 3, 1], [0, 1, 2]])
        obj = ad.read_h5ad(source)
        obj.obs_names = ["author-first", "author-second"]
        obj.obs["barcode"] = ["001", "author:raw"]
        obj.obs["capture"] = "007"
        obj.obs["sample"] = ["sample-a", "sample-b"]
        obj.write_h5ad(source)
        lib = {"id": "007", "path": str(source)}
        spec = {"params": {"doublet_mode": "off"}, "libraries": [lib], "reference": {}}
        quality_tables(spec, self.root)
        lib["qc_tsv"] = str(self.root / "captures/001/qc.tsv")
        merge_counts(spec, self.root)
        lib["path"] = str(self.root / "component.h5ad")
        out = self.root / "reimport"
        out.mkdir()
        merge_counts(spec, out)
        result = ad.read_h5ad(out / "component.h5ad")
        self.assertEqual(result.obs_names.tolist(), ["007:001", "007:author:raw"])
        self.assertEqual(result.obs.barcode.tolist(), obj.obs.barcode.tolist())
        self.assertEqual(result.obs["sample"].tolist(), obj.obs["sample"].tolist())
        self.assertEqual(result.obs.capture.tolist(), ["007", "007"])
        np.testing.assert_array_equal(result.X.toarray(), obj.X.toarray())

    def test_h5ad_capture_registration_and_barcode_validation(self):
        source = self.matrix("capture", [[2, 3, 1], [1, 2, 3]])
        lib = {"id": "007", "path": str(source)}
        obj = ad.read_h5ad(source)
        obj.obs_names = ["raw:1", "002"]
        obj.obs["capture"] = ["unknown", "未登记"]
        obj.write_h5ad(source)
        bare, _, _ = _capture(lib, {}, parameters(), predict=False)
        self.assertEqual(bare.obs_names.tolist(), ["007:raw:1", "007:002"])
        for capture, barcode, reason in [
            (["008", "008"], ["A", "B"], "与登记的捕获"),
            (["007", ""], ["A", "B"], "部分已登记"),
            (["007", "008"], ["A", "A"], "多个物理捕获"),
            (["007", "007"], ["A", "A"], "原始条码"),
            (["007", "007"], ["A", " "], "原始条码"),
            (["007", "007"], ["A", None], "原始条码"),
        ]:
            with self.subTest(capture=capture, barcode=barcode):
                obj.obs["capture"] = capture
                obj.obs["barcode"] = barcode
                obj.write_h5ad(source)
                with self.assertRaisesRegex(ValueError, reason):
                    preview_qc({"libraries": [lib]})

    def test_h5ad_keeps_declared_symbols_when_selecting_stable_ids(self):
        source = self.matrix("features", [[1, 2, 3]], ["named-index", "index-2", "id3"])
        obj = ad.read_h5ad(source)
        obj.var["gene_ids"] = ["id1", "id2", "id3"]
        obj.write_h5ad(source)
        legacy = read_counts(source)
        self.assertEqual(legacy.var_names.tolist(), obj.var.gene_ids.tolist())
        self.assertEqual(legacy.var.gene_symbol.tolist(), obj.var_names.tolist())

        obj.var["gene_symbol"] = ["explicit", "", None]
        obj.write_h5ad(source)
        lib = {"id": "A", "path": str(source)}
        merge_counts({"libraries": [lib], "params": {}}, self.root)
        read = ad.read_h5ad(self.root / "component.h5ad")
        self.assertEqual(read.var_names.tolist(), obj.var.gene_ids.tolist())
        self.assertEqual(read.var.gene_symbol.iloc[:2].tolist(), ["explicit", "index-2"])
        self.assertTrue(pd.isna(read.var.gene_symbol.iloc[2]))
        np.testing.assert_array_equal(read.X.toarray(), obj.X.toarray())

    def test_explicit_batch_hvg_requires_complete_multiple_batches(self):
        obj = ad.AnnData(sparse.csr_matrix(np.random.default_rng(42).poisson(1.5, size=(48,25))))
        obj.layers["counts"] = obj.X.copy()
        cfg = parameters({"hvg":5, "batch_hvg":True})
        normalize_expression(obj, cfg)
        with self.assertRaisesRegex(ValueError,"obs/batch"):
            select_features(obj,cfg,"X")
        obj.obs["batch"] = "batch1"
        with self.assertRaisesRegex(ValueError,"至少两个"):
            select_features(obj,cfg,"X")
        for placeholder in (" ", "未登记", "UNSPECIFIED", None):
            with self.subTest(placeholder=placeholder):
                obj.obs["batch"] = ["batch1", placeholder] * 24
                with self.assertRaisesRegex(ValueError,"每个条码"):
                    select_features(obj,cfg,"X")
        select_features(obj, cfg | {"batch_hvg":False}, "X")
        self.assertNotIn("highly_variable_nbatches",obj.var)
        obj.obs["batch"] = ["batch1","batch2"] * 24
        select_features(obj,cfg,"X")
        self.assertIn("highly_variable_nbatches",obj.var)


if __name__=="__main__":
    unittest.main()
