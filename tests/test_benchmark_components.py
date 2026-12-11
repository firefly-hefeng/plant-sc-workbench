import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch
import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse
from backend.analysis import _quality_data, preview_qc
from backend.annotation import annotate_clusters, matching_panel, marker_detection, panel_support, registered_panel, run_annotation
from backend.component_jobs import input_slots
from backend.capture_inputs import split_file
from backend.qc import parameters, read_counts
from backend.workspace import normalize_spec

class CaptureAndAnnotationTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name)

    def tearDown(self):
        self.temp.cleanup()

    def test_installing_an_alternative_does_not_replace_an_automatic_panel(self):
        from backend.annotation import PANELS
        source = (PANELS / "arabidopsis-root.json").read_bytes()
        (self.root / "aaa-alternative.json").write_bytes(source)
        scope = ("Arabidopsis thaliana", "root", "scRNA", "TAIR10")
        with patch("benchmarks.legacy_cell_types.annotation.PANELS", self.root):
            self.assertIsNone(matching_panel(*scope))
            self.assertEqual(registered_panel(*scope, "aaa-alternative")[0], "aaa-alternative")
            (self.root / "arabidopsis-root.json").write_bytes(source)
            self.assertEqual(registered_panel(*scope)[0], "arabidopsis-root")

    def test_refseq_gene_names_require_explicit_assembly_selection(self):
        from backend.inspection import recommendation
        from backend.resources import resolve_reference
        library = [{"id":"capture", "kind":"matrix", "path":str(self.root)}]
        features = self.root / "features.tsv"
        for rid, expected in [("tae-iwgsc-cs-v21-rs202504", None), ("ath-tair10-62", "ath-tair10-62")]:
            genes = resolve_reference(rid)["mitochondrial"]
            features.write_text("\n".join(genes), encoding="utf-8")
            result = recommendation(library)
            self.assertEqual(result["id"] if result else None, expected)

    def write(self,name,values,genes,**obs):
        obj=ad.AnnData(sparse.csr_matrix(values),var=pd.DataFrame(index=genes),
                       obs=pd.DataFrame(obs,index=[f"b{i}" for i in range(len(values))]))
        path=self.root/(name+".h5ad")
        obj.write_h5ad(path)
        return path

    def test_explicit_missing_x_names_the_available_counts_layer(self):
        obj = ad.AnnData(shape=(2, 1), obs=pd.DataFrame(
            {"capture": ["A", "B"], "leiden": ["0", "1"]}, index=["c1", "c2"]))
        obj.layers["counts"] = sparse.csr_matrix([[3], [5]])
        source = self.root / "counts-only.h5ad"
        obj.write_h5ad(source)
        out = self.root / "unpublished"
        with self.assertRaisesRegex(ValueError, "X.*counts"):
            split_file(source, out, counts_layer="X")
        self.assertFalse(out.exists())
        with self.assertRaisesRegex(ValueError, "X.*counts"):
            run_annotation(source, out, "Arabidopsis thaliana", "root", "scRNA", "TAIR10", counts_layer="X")
        self.assertFalse(out.exists())

    def test_annotation_rejects_log_marked_x_and_accepts_original_layer(self):
        source = self.write("logged", [[0], [1]], ["gene"], leiden=["0", "1"])
        obj = ad.read_h5ad(source)
        obj.uns["log1p"] = {"base": None}
        obj.layers["counts"] = sparse.csr_matrix([[0], [3]])
        obj.write_h5ad(source)
        out = self.root / "annotation"
        args = source, out, "Arabidopsis thaliana", "root", "scRNA", "TAIR10"
        with self.assertRaisesRegex(ValueError, "X.*log1p.*counts"):
            run_annotation(*args, counts_layer="X")
        self.assertFalse(out.exists())
        self.assertEqual(run_annotation(*args)["n_cells"], 2)

    def test_annotation_counts_cells_with_missing_capture(self):
        cases = (
            ("known", ["A", "A", "B", "B"], {"A": 2, "B": 2}, 0),
            ("partial", ["A", None, " ", "B"], {"A": 1, "B": 1, "": 2}, 2),
            ("absent", None, {"unspecified": 4}, 4),
        )
        for name, captures, expected, n_missing in cases:
            with self.subTest(name=name):
                metadata = {} if captures is None else {"capture": pd.Categorical(captures)}
                source = self.write(name, [[1], [2], [1], [2]], ["gene"], leiden=["0", "0", "1", "1"], **metadata)
                out = self.root / (name + "-annotation")
                receipt = run_annotation(source, out, "Arabidopsis thaliana", "root", "scRNA", "TAIR10", counts_layer="X")
                coverage = pd.read_csv(out / "coverage.tsv", sep="\t", keep_default_na=False)
                annotations = pd.read_csv(out / "annotations.tsv", sep="\t", keep_default_na=False)
                self.assertEqual(coverage.cells_after_qc.sum(), len(annotations))
                self.assertEqual(coverage.set_index("capture").cells_after_qc.to_dict(), expected)
                self.assertEqual(receipt["n_cells_without_capture"], n_missing)
                self.assertEqual(annotations.cell_type.tolist(), ["unknown"] * 4)

    def test_repeated_matrix_and_distinct_fastq_prefix(self):
        path=self.write("a",[[1,1,1]],list("abc"))
        libs=[{"id":name,"path":str(path)} for name in ("one","two")]
        with self.assertRaisesRegex(ValueError,"重复"):
            preview_qc({"libraries":libs})
        with self.assertRaisesRegex(ValueError,"重复"):
            normalize_spec({"libraries":libs})
        fastq=[dict(lib,path=str(self.root),kind="fastq",prefix=lib["id"]) for lib in libs]
        self.assertEqual(len(normalize_spec({"libraries":fastq})["libraries"]),2)

    def test_declared_multicapture_is_not_pooled(self):
        path=self.write("combined",[[1],[2]],["g"],capture=["A","B"])
        with self.assertRaisesRegex(ValueError,"多个物理捕获"):
            read_counts(path)
        libs=split_file(path,self.root/"split")
        self.assertEqual([r["id"] for r in libs],["A","B"])
        self.assertEqual([r["batch"] for r in libs],["unspecified","unspecified"])
        self.assertEqual([read_counts(r["path"]).X.sum() for r in libs],[1,2])

    def test_split_does_not_flatten_multiplexed_condition(self):
        path=self.write("mux",[[1],[2]],["g"],capture=["A","A"],condition=["treated","control"])
        lib,=split_file(path,self.root/"split")
        self.assertEqual(lib["condition"],"unspecified")
        self.assertTrue(lib["sample_is_capture_default"])
        self.assertEqual(ad.read_h5ad(lib["path"]).obs.condition.tolist(),["treated","control"])
        with self.assertRaisesRegex(ValueError,"冲突"):
            split_file(path,self.root/"invalid","condition")
        self.assertFalse((self.root/"invalid").exists())

    def test_split_distinguishes_confirmed_sample_from_same_named_capture(self):
        src=self.write("provenance",[[1],[2]],["g"],capture=["A","A"],sample=["A","A"],
                       sample_from_capture=[False,True])
        lib,=split_file(src,self.root/"split")
        self.assertEqual(lib["sample"],"unspecified")
        back=ad.read_h5ad(lib["path"])
        self.assertEqual(back.obs.sample_from_capture.tolist(),[False,True])
        self.assertEqual(back.obs["sample"].tolist(),["A","A"])

    def test_final_local_qc_matches_shared_gene_filter(self):
        a=self.write("a",[[0,0,0,4],[1,2,1,0]],list("abcx"))
        b=self.write("b",[[1,1,1]],list("abc"))
        libs=[{"id":name,"path":str(path)} for name,path in [("A",a),("B",b)]]
        cfg=parameters({"feature_join":"intersection","doublet_mode":"off","mad_multiplier":0})
        _,global_qc,*_=_quality_data({"libraries":libs},cfg,{},self.root,lambda *args:None)
        local=pd.read_csv(self.root/"captures"/"001"/"qc.tsv",sep="\t",index_col=0)
        self.assertFalse(local.at["A:b0","retained"])
        self.assertEqual(local.at["A:b0","filter_reason"],global_qc.at["A:b0","filter_reason"])

    def test_representation_can_select_native_pca_with_harmony_present(self):
        keys={"obsm/X_pca","obsm/X_pca_harmony"}
        self.assertEqual(input_slots("graph",keys,{"graph_representation":"X_pca"})["representation"],"obsm/X_pca")
        self.assertEqual(input_slots("graph",keys,{})["representation"],"obsm/X_pca_harmony")

    def test_missing_condition_keeps_native_representation(self):
        from backend.advanced import build_representation
        obj=ad.AnnData(np.random.default_rng(3).normal(size=(120,8)).astype(np.float32))
        obj.uns["log1p"]={"base":None}
        obj.obs["batch"]=["a"]*60+["b"]*60
        obj.obs["condition"]="unspecified"
        obj.var["highly_variable"]=True
        rep,_,diagnosis=build_representation(obj,parameters({"integration":"harmony"}),self.root,
                                            obj.var.highly_variable.to_numpy(),[])
        self.assertEqual((rep,diagnosis["status"]),("X_pca","ineligible"))

    def test_pca_rejects_undeclared_raw_x(self):
        from backend.advanced import build_representation
        obj=ad.AnnData(np.random.default_rng(3).normal(size=(120,8)).astype(np.float32))
        obj.var["highly_variable"]=True
        with self.assertRaisesRegex(ValueError,"对数表达"):
            build_representation(obj,parameters({}),self.root,obj.var.highly_variable.to_numpy(),[])

    def test_scoped_annotation_and_absent_support(self):
        panel=matching_panel("Arabidopsis thaliana","root","scRNA","TAIR10")
        self.assertIsNone(matching_panel("Arabidopsis thaliana","root","snRNA","TAIR10"))
        genes=panel["types"]["trichoblast"]["positive"]
        obj=ad.AnnData(sparse.csr_matrix(np.vstack([np.ones((12,len(genes))),np.zeros((12,len(genes)))])),
                       var=pd.DataFrame(index=genes))
        obj.layers["counts"]=obj.X.copy()
        obj.obs["leiden"]=["a"]*12+["b"]*12
        labels,ev=annotate_clusters(obj,panel)
        self.assertEqual(labels.iloc[0],"trichoblast")
        self.assertEqual(labels.iloc[-1],"unknown")
        self.assertTrue(ev["source"].notna().all())
        self.assertTrue(annotate_clusters(obj,None)[0].eq("unknown").all())
        obj.obs["leiden"]="one"
        labels,ev=annotate_clusters(obj,panel)
        self.assertTrue(labels.eq("unknown").all())
        self.assertEqual(set(ev.rejection),{"no_comparison_cells"})

    def test_panel_support_distinguishes_missing_silent_and_expressed_genes(self):
        panel = {"types": {"target": {"positive": ["g1", "g2", "absent"]}}}
        obj = ad.AnnData(sparse.csr_matrix([[0,0], [1,0]]), var=pd.DataFrame(index=["g1","g2"]))
        obj.layers["counts"] = obj.X.copy()
        obj.obs["leiden"] = ["first", "last"]
        detection = marker_detection(obj, panel)
        info = panel_support(detection, panel, "specificity").iloc[0]
        self.assertEqual((info.positive_measured, info.positive_detected, info.missing_ids, info.silent_ids),
                         (2, 1, "absent", "g2"))
        self.assertTrue(info.axis_sufficient)
        self.assertFalse(info.detection_sufficient)
        self.assertTrue(panel_support(detection, panel, "prevalence").iloc[0].detection_sufficient)
        negative_only = {"types": {"target": {"negative": ["g1"]}}}
        empty = panel_support(detection, negative_only, "specificity").iloc[0]
        self.assertEqual(empty.positive_markers, 0)
        self.assertFalse(empty.axis_sufficient)
        self.assertTrue(panel_support(detection, None, "specificity").empty)

if __name__=="__main__":
    unittest.main()

