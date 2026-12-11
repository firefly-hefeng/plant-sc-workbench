import gzip
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

from backend.advanced import build_graph
from backend.capture_tools import _read_decisions
from backend.component_jobs import run_component
from backend.feature_axis import stable_var
from backend.star_projection import publish
from backend.starsolo import index_assets
from backend.upstream import call_droplets, correct_ambient, plan_fastq, reference_exon_structure


class UpstreamIntegrityTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)

    def write_fastq_pair(self):
        records1 = [("@p/1", "A"*28), ("@x/1", "G"*28)]
        records2 = [("@p/2", "T"*28), ("@y/2", "C"*28)]
        paths = []
        for name, records, mate in (("sample_R1.fastq.gz", records1, "1"), ("sample_R2.fastq.gz", records2, "2")):
            path = self.root/name
            with gzip.open(path, "wt", encoding="utf-8") as stream:
                for header, seq in records:
                    stream.write(f"{header}\n{seq}\n+\n{'I'*len(seq)}\n")
            paths.append(path)
        return paths

    def test_fastq_rejects_later_pair_name_mismatch(self):
        first, second = self.write_fastq_pair()
        with self.assertRaisesRegex(ValueError, "配对名称"):
            plan_fastq(self.root, "sample", None, chemistry="SC3Pv3")

    def test_fastq_full_pair_validation_accepts_valid_and_rejects_truncation(self):
        first, second = self.write_fastq_pair()
        with gzip.open(second, "rt", encoding="utf-8") as stream:
            lines = stream.readlines()
        lines[0] = "@p\n"
        lines[4] = "@x\n"
        with gzip.open(second, "wt", encoding="utf-8") as stream:
            stream.writelines(lines)
        self.assertEqual(plan_fastq(self.root, "sample", None, chemistry="SC3Pv3")["pairs"], 1)
        with gzip.open(second, "wt", encoding="utf-8") as stream:
            stream.writelines(lines[:-4])
        with self.assertRaisesRegex(ValueError, "记录数不一致"):
            plan_fastq(self.root, "sample", None, chemistry="SC3Pv3")
        with gzip.open(second, "wt", encoding="utf-8") as stream:
            stream.writelines(lines[:-1])
        with self.assertRaisesRegex(ValueError, "记录数不一致|结构"):
            plan_fastq(self.root, "sample", None, chemistry="SC3Pv3")

    def test_stable_axis_rejects_missing_or_blank_gene_ids(self):
        for values in ([pd.NA, "G2"], [None, "G2"], [np.nan, "G2"], ["", "G2"], ["  ", "G2"]):
            with self.subTest(values=values):
                obj = ad.AnnData(np.ones((1, 2)), var=pd.DataFrame({"gene_ids":values}, index=["S1", "S2"]))
                with self.assertRaisesRegex(ValueError, "稳定基因 ID|gene_ids"):
                    stable_var(obj)

    def test_external_leiden_rejects_nonsymmetric_graph(self):
        obj = ad.AnnData(np.eye(3), obs=pd.DataFrame(index=["a", "b", "c"]))
        obj.uns["log1p"] = {"base":None}
        obj.obsp["connectivities"] = sparse.csr_matrix([[0, 1, 0], [0, 0, 1], [0, 0, 0]])
        source = self.root/"graph.h5ad"
        obj.write_h5ad(source)
        spec = {"external_h5ad":str(source), "source_h5ad":str(source), "action":"leiden",
                "params":{"resolutions":[0.5], "selected_resolution":0.5, "seed":42},
                "source_sha256":"test", "source_slots":{}, "parent_job":""}
        with self.assertRaisesRegex(ValueError, "对称"):
            run_component(spec, self.root)

    def test_external_features_rejects_invalid_soupx_layer(self):
        obj = ad.AnnData(sparse.csr_matrix(np.array([[1, 0, 2], [0, 3, 0], [1, 1, 1], [0, 0, 2]], dtype=float)),
                         obs=pd.DataFrame(index=["c1", "c2", "c3", "c4"]))
        obj.layers["counts"] = obj.X.copy()
        obj.layers["soupx"] = sparse.csr_matrix(np.array([[1, 0, np.nan], [0, 3, 0], [1, 1, 1], [0, 0, 2]]))
        source = self.root/"soupx.h5ad"
        obj.write_h5ad(source)
        spec = {"external_h5ad":str(source), "source_h5ad":str(source), "action":"features",
                "params":{"analysis_layer":"soupx", "hvg_method":"seurat", "hvg":3, "n_pcs":2},
                "source_sha256":"test", "source_slots":{"merged":"layers/counts"}, "parent_job":""}
        with self.assertRaisesRegex(ValueError, "SoupX|soupx"):
            run_component(spec, self.root)
    def test_emptydrops_records_retain_and_forced_calls(self):
        raw_dir = self.root/"droplets"
        raw_dir.mkdir()
        (raw_dir/"features.tsv").write_text("G1\tG1\tGene Expression\nG2\tG2\tGene Expression\n", encoding="utf-8")
        (raw_dir/"barcodes.tsv").write_text("c1\nc2\n", encoding="utf-8")
        (raw_dir/"matrix.mtx").write_text("%%MatrixMarket matrix coordinate integer general\n%\n2 2 2\n1 1 1000\n2 2 50\n", encoding="utf-8")
        def fake_r(package, script, args, folder):
            args[5].write_text("total\tpvalue\tfdr\tlimited\tkept\tforced\n1000\t0.5\t0.5\tTRUE\tTRUE\tTRUE\n50\t0.01\t0.01\tFALSE\tFALSE\tFALSE\n", encoding="utf-8")
            alpha = "Inf" if args[7] == "Inf" else "0.1"
            reported = "100" if args[7] == "auto" else args[7]
            args[8].write_text(f"retain={reported}\nalpha={alpha}\n", encoding="utf-8")
            return ["Rscript"]
        with patch("backend.upstream._r", fake_r):
            receipt = call_droplets(raw_dir, self.root/"called", retain=100)
            automatic = call_droplets(raw_dir, self.root/"called-inf", retain="Inf")
            knee = call_droplets(raw_dir, self.root/"called-auto", retain="auto")
        self.assertEqual(receipt["kept"], 1)
        self.assertEqual(receipt["params"]["retain"], "100.0")
        self.assertEqual(receipt["estimates"], {"retain":100.0, "alpha":0.1})
        self.assertEqual(automatic["estimates"], {"retain":"Inf", "alpha":"Inf"})
        self.assertEqual(knee["params"]["retain"], "auto")
        self.assertEqual(knee["estimates"]["retain"], 100.0)
        import json
        json.loads((self.root/"called-inf"/"receipt.json").read_text(encoding="utf-8"), parse_constant=self.fail)
        calls = (self.root/"called"/"droplet_calls.tsv").read_text(encoding="utf-8")
        self.assertIn("forced", calls.splitlines()[0])
        self.assertIn("1\tTRUE", calls.splitlines()[1])

    def test_soupx_validates_background_range_and_seed(self):
        raw_dir = self.root/"raw"
        raw_dir.mkdir()
        (raw_dir/"features.tsv").write_text("G1\tG1\tGene Expression\nG2\tG2\tGene Expression\n", encoding="utf-8")
        (raw_dir/"barcodes.tsv").write_text("".join(f"c{i}\n" for i in range(1, 13)), encoding="utf-8")
        entries = "".join(f"1 {i} 1000\n" for i in range(1, 13))
        (raw_dir/"matrix.mtx").write_text("%%MatrixMarket matrix coordinate integer general\n%\n2 12 12\n"+entries, encoding="utf-8")
        filtered_dir = self.root/"filtered"
        filtered_dir.mkdir()
        (filtered_dir/"features.tsv").write_text("G1\tG1\tGene Expression\nG2\tG2\tGene Expression\n", encoding="utf-8")
        (filtered_dir/"barcodes.tsv").write_text("c1\n", encoding="utf-8")
        (filtered_dir/"matrix.mtx").write_text("%%MatrixMarket matrix coordinate integer general\n%\n2 1 1\n1 1 1000\n", encoding="utf-8")
        clusters = self.root/"clusters.tsv"
        clusters.write_text("barcode\tcluster\nc1\tA\n", encoding="utf-8")
        with patch("backend.upstream._r") as external:
            with self.assertRaisesRegex(ValueError, "背景液滴"):
                correct_ambient(raw_dir, filtered_dir, clusters, self.root/"invalid", rho=0.2)
            external.assert_not_called()
        from scipy.io import mmwrite
        def fake_r(package, script, args, folder):
            mmwrite(args[0]/"corrected.mtx", sparse.csr_matrix([[1000], [0]]))
            args[2].write_text("0.2", encoding="utf-8")
            return ["Rscript"]
        with patch("backend.upstream._r", fake_r):
            receipt = correct_ambient(raw_dir, filtered_dir, clusters, self.root/"corrected", rho=0.2,
                                      soup_range=(0, 2000), seed=7)
        self.assertEqual(receipt["background_droplets"], 11)
        self.assertEqual(receipt["soup_range"], [0.0, 2000.0])
        self.assertEqual(receipt["seed"], 7)

    def test_projection_rejects_zero_barcode_filtered_matrix(self):
        native = self.root/"native"
        for label, header, barcodes in (("raw", "1 1 1", "c1\n"), ("filtered", "1 0 0", "")):
            directory = native/label
            directory.mkdir(parents=True)
            (directory/"features.tsv").write_text("g\tg\tGene Expression\n", encoding="utf-8")
            (directory/"barcodes.tsv").write_text(barcodes, encoding="utf-8")
            (directory/"matrix.mtx").write_text("%%MatrixMarket matrix coordinate integer general\n%\n"+header+"\n", encoding="utf-8")
        mapping = SimpleNamespace(raw=b"{}", sha256="map", index_digests={}, path=self.root/"map.json",
                                  features=[(b"g", b"g", b"G1", b"G1")])
        receipt = publish(native, self.root/"published", mapping)
        self.assertIsNone(receipt["levels"]["filtered"])
        self.assertTrue((self.root/"published"/"raw"/"features.tsv.gz").is_file())

    def test_qc_table_must_match_actual_gene_distribution(self):
        table_path = self.root/"qc.tsv"
        pd.DataFrame({"barcode":["c1", "c2"], "retained":[True, False], "total_counts":[3, 3],
                      "n_genes":[1, 1], "top1_gene_pct":[100.0, 100.0], "mito_pct":[100.0, 100.0]}).to_csv(
                          table_path, sep="\t", index=False)
        lib = {"id":"cap", "qc_tsv":str(table_path), "sample":"s", "condition":"c", "batch":"b"}
        reference = {"sets":{"mitochondrial":["G1"]}}
        valid = ad.AnnData(sparse.csr_matrix([[3, 0], [3, 0]]), var=pd.DataFrame(index=["G1", "G2"]))
        valid.obs_names = ["c1", "c2"]
        result = _read_decisions(lib, valid, reference)
        self.assertEqual(result.retained.tolist(), [True, False])
        mismatched = ad.AnnData(sparse.csr_matrix([[1, 2], [1, 2]]), var=pd.DataFrame(index=["G1", "G2"]))
        mismatched.obs_names = ["c1", "c2"]
        with self.assertRaisesRegex(ValueError, "n_genes"):
            _read_decisions(lib, mismatched, reference)

    def test_graph_has_clear_minimum_cell_count(self):
        for count in (1, 2):
            obj = ad.AnnData(np.ones((count, 2)))
            obj.obsm["X_pca"] = np.ones((count, 2))
            with self.assertRaisesRegex(ValueError, "至少需要 3 个细胞"):
                build_graph(obj, {"n_neighbors":2, "seed":42}, "X_pca")
        obj = ad.AnnData(np.ones((3, 2)))
        obj.obsm["X_pca"] = np.array([[0., 0.], [1., 0.], [0., 1.]])
        self.assertEqual(build_graph(obj, {"n_neighbors":2, "seed":42}, "X_pca"), 2)
        self.assertIn("connectivities", obj.obsp)

    def test_reference_exon_coordinates_and_transcript_parents(self):
        fasta = self.root/"genome.fa"
        fasta.write_text(">Chr1\n"+"A"*100+"\n", encoding="utf-8")
        gtf = self.root/"genes.gtf"
        def write(rows):
            gtf.write_text("".join(f"Chr1\ts\texon\t{start}\t{end}\t.\t+\t.\tgene_id \"{gene}\"; transcript_id \"{tx}\";\n"
                                   for start, end, gene, tx in rows), encoding="utf-8")
        valid = [(10, 20, "G", "T"), (30, 40, "G", "T")]
        write(valid)
        self.assertEqual(reference_exon_structure(fasta, gtf), {"chromosomes":1, "transcripts":1})
        cases = ([(10, 20, "G", "T"), (500, 600, "G", "T")],
                 [(10, 20, "G", "T"), (50, 40, "G", "T")],
                 [(0, 20, "G", "T")], [(10, 20, "G", "T"), (30, 40, "H", "T")])
        for rows in cases:
            with self.subTest(rows=rows):
                write(rows)
                with self.assertRaisesRegex(ValueError, "越界|多个基因"):
                    reference_exon_structure(fasta, gtf)
        write([(10, 20, "G", "")])
        with self.assertRaisesRegex(ValueError, "transcript_id"):
            reference_exon_structure(fasta, gtf)
        gtf.write_text("Chr2\ts\texon\t10\t20\t.\t+\t.\tgene_id \"G\"; transcript_id \"T\";\n", encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "不在 FASTA"):
            reference_exon_structure(fasta, gtf)

    def test_default_index_rejects_invalid_exons_before_star(self):
        fasta = self.root/"genome.fa"
        fasta.write_text(">Chr1\n"+"A"*100+"\n", encoding="utf-8")
        gtf = self.root/"genes.gtf"
        gtf.write_text("Chr1\ts\texon\t10\t20\t.\t+\t.\tgene_id \"G\"; transcript_id \"T\";\n"
                       "Chr1\ts\texon\t500\t600\t.\t+\t.\tgene_id \"G\"; transcript_id \"T\";\n", encoding="utf-8")
        with patch("backend.starsolo.call") as external:
            with self.assertRaisesRegex(ValueError, "越界"):
                index_assets(fasta, gtf, self.root/"index")
            external.assert_not_called()


if __name__ == "__main__":
    unittest.main()
