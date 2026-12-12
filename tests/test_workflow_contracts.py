"""Interface invariants shared by the no-code frontend and MCP client."""
import gzip
import hashlib
import json
from pathlib import Path
import sys,tempfile,unittest
from unittest.mock import patch
import anndata as ad
import h5py
import pandas as pd
from scipy import sparse
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
from backend import upstream
from backend.blocks import recipe
from backend.catalog import discover
from backend.inspection import feature_ids
from backend.workspace import normalize_spec,child

class WorkflowContractTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory()
        self.root=Path(self.tmp.name)
    def tearDown(self):self.tmp.cleanup()
    def test_starsolo_raw_filtered_pairs(self):
        for kind in ("raw","filtered"):
            path=self.root/"capture"/"Solo.out"/"GeneFull"/kind
            path.mkdir(parents=True);(path/"matrix.mtx").touch()
        lib,=discover(self.root/"capture")
        self.assertEqual(lib["kind"],"raw")
        self.assertEqual(Path(lib["filtered_path"]).name,"filtered")
        self.assertEqual(lib["id"],"capture")
    def test_counts_id_axis_and_gex(self):
        f=self.root/"data.h5ad"
        var=pd.DataFrame({"gene_ids":pd.Categorical(["ATMG00010","ATCG00010"])},index=["mtA","cpA"])
        ad.AnnData(sparse.csr_matrix([[1,2]]),var=var).write_h5ad(f)
        self.assertEqual(feature_ids(f),set(var.gene_ids))
        (self.root/"features.tsv").write_text("ATMG00010\tmtA\tGene Expression\nnoise\tab\tAntibody Capture\n")
        self.assertEqual(feature_ids(self.root),{"ATMG00010"})

    def test_indexers_use_plain_bytes_and_report_original_hashes(self):
        from backend import starsolo
        data = {"fasta": b">Chr1\r\nACGT\r\n",
                "gtf": b'Chr1\tplant\texon\t1\t4\t.\t+\t.\tgene_id "G"; transcript_id "T";\n'}
        fasta, gtf = self.root/"genome.FA.GZ", self.root/"genes.gtf"
        fasta.write_bytes(gzip.compress(data["fasta"][:8]) + gzip.compress(data["fasta"][8:]))
        gtf.write_bytes(data["gtf"])
        def check_receipt(receipt):
            for role, source in (("fasta", fasta), ("gtf", gtf)):
                row = receipt["sources"][role]
                self.assertEqual(Path(row["path"]), source)
                self.assertEqual(row["source_sha256"], hashlib.sha256(source.read_bytes()).hexdigest())
                self.assertEqual(row["uncompressed_sha256"], hashlib.sha256(data[role]).hexdigest())
            self.assertFalse(Path(receipt["sources"]["fasta"]["engine_path"]).exists())
            self.assertEqual(Path(receipt["sources"]["gtf"]["engine_path"]), gtf)
        def run_star(job, out):
            self.assertEqual(Path(job["fasta"]).read_bytes(), data["fasta"])
            self.assertEqual(Path(job["gtf"]).read_bytes(), data["gtf"])
            for name in ("Genome", "SAindex"):
                (out / name).write_bytes(b"fixture")
            (out / "geneInfo.tab").write_bytes(b"1\nG\tG\tgene\n")
        star_dir = self.root/"index"
        with patch.object(starsolo, "call", side_effect=run_star), patch.object(starsolo, "linux_path", side_effect=str):
            receipt = starsolo.index_assets(fasta, gtf, star_dir)
        check_receipt(receipt)
        self.assertEqual(receipt["fasta_sha256"], receipt["sources"]["fasta"]["uncompressed_sha256"])
        self.assertEqual(receipt, json.loads((star_dir/"index-source.json").read_bytes()))
        def run_cellranger(cmd, out, tag):
            for flag, role in (("--fasta=", "fasta"), ("--genes=", "gtf")):
                path = Path(next(arg[len(flag):] for arg in cmd if arg.startswith(flag)))
                self.assertEqual(path.read_bytes(), data[role])
            result = out / "plant_ref"
            for path in ("star/Genome","star/SA","star/SAindex","star/genomeParameters.txt","genes/genes.gtf","fasta/genome.fa"):
                product = result / path
                product.parent.mkdir(parents=True,exist_ok=True)
                product.write_bytes(b"fixture")
            (result/"reference.json").write_text('{"genomes":["plant_ref"]}')
        cr_dir = self.root/"mkref"
        with patch.object(upstream, "_cellranger", return_value=("cellranger", "10.0.0")), patch.object(upstream, "_run", side_effect=run_cellranger):
            receipt = upstream.build_reference(fasta, gtf, cr_dir)
        check_receipt(receipt)
        self.assertEqual(receipt["source_sha256"][str(fasta)], hashlib.sha256(fasta.read_bytes()).hexdigest())

    def test_reference_plan_error_and_decompression_cleanup(self):
        fasta, gtf = self.root/"genome.fa.gz", self.root/"genes.gtf.gz"
        fasta.write_bytes(gzip.compress(b">chr1\nACG\n"))
        gtf.write_bytes(gzip.compress(b"wrong input\n"))
        spec = normalize_spec({"action":"build_reference","params":{"fasta":str(fasta),"gtf":str(gtf)}})
        plan = recipe(spec, {"starsolo":{"available":True}})
        self.assertFalse(plan["ready"])
        self.assertIn("GTF", plan["blocks"][0]["issues"][0])
        with self.assertRaisesRegex(ValueError, "GTF"):
            with upstream.reference_build_inputs(fasta, gtf, self.root):
                self.fail("Invalid GTF reached the indexer")
        gtf.write_bytes(gzip.compress(b'chr1\ttest\texon\t1\t3\t.\t+\t.\tgene_id "G";\n'))
        with self.assertRaisesRegex(RuntimeError, "indexer failure"):
            with upstream.reference_build_inputs(fasta, gtf, self.root) as (paths, _):
                self.assertTrue(all(path.exists() for path in paths.values()))
                raise RuntimeError("indexer failure")
        # The supervisor can also recover the two temporary files after a force-cancel.
        interrupted = self.root/"results"/"reference"/".workbench-fasta-gtf-interrupted"
        interrupted.mkdir(parents=True)
        (interrupted/"genome.fa").write_bytes(b"partial")
        download = self.root/"genome-download-interrupted"/"pair"
        download.mkdir(parents=True)
        (download/"genome.fna.gz").write_bytes(b"partial")
        upstream.cleanup_reference_scratch(self.root)
        self.assertFalse(interrupted.exists() or download.parent.exists())
        self.assertEqual(set(self.root.iterdir()), {fasta, gtf, self.root/"results"})

    def test_multimodal_h5ad_reference_discovery_reads_only_rna_axis(self):
        for categorical in (False, True):
            with self.subTest(categorical=categorical):
                path = self.root / f"multimodal-{categorical}.h5ad"
                genes = ["protein", "rna1", "untyped", "rna2"]
                types = ["Antibody Capture", "Gene Expression", "Peaks", "Gene Expression"]
                if categorical:
                    genes = pd.Categorical(genes, categories=list(reversed(genes)) + ["unused"])
                    types[2] = None
                    types = pd.Categorical(types)
                var = pd.DataFrame({"gene_ids": genes, "feature_types": types}, index=["p", "a", "m", "b"])
                ad.AnnData(shape=(1, 4), var=var).write_h5ad(path, convert_strings_to_categoricals=False)
                with h5py.File(path, "a") as f:
                    f["X"] = h5py.ExternalLink("unavailable-counts.h5", "/X")
                self.assertEqual(feature_ids(path), {"rna1", "rna2"})
    def test_mixed_capture_soupx_requires_each_background(self):
        for name in ("a-raw","a-filtered","b-filtered"):
            (self.root/name).mkdir()
        libs=[dict(id="a",path=str(self.root/"a-raw"),kind="raw",filtered_path=str(self.root/"a-filtered")),
              dict(id="b",path=str(self.root/"b-filtered"),kind="matrix")]
        spec=normalize_spec(dict(libraries=libs,params=dict(ambient_mode="soupx")))
        plan=recipe(spec,{"soupx":{"available":True}})
        row=next(r for r in plan["blocks"] if r["id"]=="ambient")
        self.assertEqual(row["state"],"blocked");self.assertIn("b","".join(row["issues"]))
    def test_raw_only_schedules_calls(self):
        spec=normalize_spec({"libraries":[dict(id="a",path=str(self.root),kind="raw")]})
        plan=recipe(spec,{"emptydrops":{"available":True}})
        self.assertTrue(plan["ready"])
        self.assertLess([r["id"] for r in plan["blocks"]].index("call"),[r["id"] for r in plan["blocks"]].index("qc"))
    def test_upstream_controls_are_visible_in_recipe(self):
        (self.root/"filtered").mkdir()
        libraries=[dict(id="a",path=str(self.root),kind="raw",filtered_path=str(self.root/"filtered"))]
        params=dict(cell_calling="emptydrops",ambient_mode="soupx",niters=1000,retain="Inf",rho=0.2,soup_range="0,80",seed=7)
        plan=recipe(normalize_spec({"libraries":libraries,"params":params}),
                    {"emptydrops":{"available":True},"soupx":{"available":True}})
        call=next(row for row in plan["blocks"] if row["id"]=="call")
        ambient=next(row for row in plan["blocks"] if row["id"]=="ambient")
        self.assertEqual(call["parameters"]["niters"],1000)
        self.assertEqual(call["parameters"]["retain"],"Inf")
        self.assertEqual(ambient["parameters"]["rho"],0.2)
        self.assertEqual(ambient["parameters"]["soup_range"],"0,80")
        self.assertEqual(ambient["parameters"]["seed"],7)
    def test_truncated_v3_requires_explicit_layout(self):
        for i,n in enumerate((26,98),1):
            p=self.root/f"Sample_S1_L001_R{i}_001.fastq.gz"
            with gzip.open(p,"wt") as f:f.write(f"@pair/{i}\n"+("A"*n)+"\n+\n"+("I"*n)+"\n")
        with self.assertRaises(ValueError):upstream.plan_fastq(self.root,"Sample",None)
        self.assertEqual(upstream.plan_fastq(self.root,"Sample",None,chemistry="SC3Pv3_10")["pairs"],1)
        self.assertEqual(upstream.plan_fastq(self.root,"Sample",None,chemistry="SC3Pv2")["pairs"],1)
        from backend.starsolo import quantification_assets
        for chemistry in ("auto", "SC3Pv3", "SC3Pv3_10"):
            self.assertEqual(quantification_assets({"chemistry": chemistry})[1].name, "3M-february-2018.txt")
        self.assertEqual(quantification_assets({"chemistry": "SC3Pv2"})[1].name, "737K-august-2016.txt")
        custom = self.root / "custom.txt"
        self.assertEqual(quantification_assets({"chemistry": "SC3Pv2", "whitelist": str(custom)})[1], custom)
    def test_file_browser_scope(self):
        self.assertEqual(child(self.root,"data"),self.root/"data")
        with self.assertRaises(ValueError):child(self.root,"../outside")

    def test_explicit_harmony_graph_preflight(self):
        libraries = [
            {"id": "a", "path": str(self.root / "a"), "batch": "b1", "condition": "t1"},
            {"id": "b", "path": str(self.root / "b"), "batch": "b2", "condition": "t2"},
        ]
        for library in libraries:
            Path(library["path"]).mkdir()
        params = {"integration": "harmony", "graph_representation": "X_pca_harmony"}
        plan = recipe(normalize_spec({"libraries": libraries, "params": params}), {})
        self.assertFalse(plan["ready"])
        graph = next(row for row in plan["blocks"] if row["id"] == "graph")
        self.assertIn("没有覆盖", graph["issues"][0])

        libraries[1]["condition"] = "t1"
        self.assertTrue(recipe(normalize_spec({"libraries": libraries, "params": params}), {})["ready"])

        params["integration"] = "none"
        self.assertFalse(recipe(normalize_spec({"libraries": libraries, "params": params}), {})["ready"])

    def test_harmony_preflight_leaves_post_qc_cases_to_the_worker(self):
        libraries = []
        for name, batch, condition in (("a", "b1", "t1"), ("b", "b2", "t1"), ("c", "b3", "unspecified")):
            path = self.root / name
            path.mkdir()
            libraries.append(dict(id=name, path=str(path), batch=batch, condition=condition))
        spec = normalize_spec({"libraries": libraries,
                               "params": {"integration": "harmony", "graph_representation": "X_pca_harmony"}})
        self.assertTrue(recipe(spec, {})["ready"])

    def test_graph_only_task_can_reuse_existing_harmony_representation(self):
        spec = normalize_spec({"action": "graph", "external_h5ad": str(self.root / "example.h5ad"),
                               "params": {"graph_representation": "X_pca_harmony"}})
        self.assertTrue(recipe(spec, {})["ready"])

    def test_builtin_starsolo_index_cannot_target_other_species(self):
        index = self.root / "TAIR10-62-index"
        index.mkdir()
        (self.root / "3M-february-2018.txt").write_text("A"*16+"\n")
        for mate in (1, 2):
            with gzip.open(self.root/f"fixture_R{mate}.fastq.gz", "wt") as out:
                out.write(f"@pair/{mate}\n"+"A"*28+"\n+\n"+"I"*28+"\n")
        libraries = [{"id": "fixture", "kind": "fastq", "path": str(self.root), "prefix": "fixture"}]
        payload = {"action": "quantify", "libraries": libraries, "reference": "zma-b73v4-48",
                   "params": {"star_index": str(index), "run_read_qc": False}}
        tools = {"starsolo": {"available": True, "tair10_index": True}}
        with patch("backend.starsolo.ASSETS", self.root), patch("backend.starsolo.validate_index", return_value={}):
            blocked = recipe(normalize_spec(payload), tools)
            self.assertFalse(blocked["ready"])
            block = next(row for row in blocked["blocks"] if row["id"] == "quantify")
            self.assertIn("Zea mays", block["issues"][0])
            payload["reference"] = "ath-tair10-62"
            self.assertTrue(recipe(normalize_spec(payload), tools)["ready"])
            payload["reference"] = "zma-b73v4-48"
            payload["params"]["star_index"] = str(self.root / "another-index")
            self.assertTrue(recipe(normalize_spec(payload), tools)["ready"])

    def test_starsolo_same_layout_constraints_for_preview_submit_and_read_qc(self):
        from backend.catalog import V2_WHITELIST, V3_WHITELIST
        from backend.workspace import Workspace

        for mate, length in ((1, 26), (2, 98)):
            with gzip.open(self.root/f"Flower_R{mate}.fastq.gz", "wt") as out:
                out.write(f"@pair/{mate}\n"+"A"*length+"\n+\n"+"I"*length+"\n")
        for name in (V2_WHITELIST, V3_WHITELIST):
            (self.root/name).write_text("A"*16+"\n")
        store = Workspace(self.root/"workspace")
        project = store.create_project("layout")
        req = dict(project=project["id"], reference="ath-tair10-62",
                   libraries=[dict(id="Flower", kind="fastq", path=str(self.root), prefix="Flower")])
        cfg = dict(star_index=str(self.root/"index"), run_read_qc=False, chemistry="SC3Pv3_10")
        tools = {"starsolo":{"available":True}, "fastqc":{"available":True}, "multiqc":{"available":True}}
        with patch("backend.starsolo.ASSETS", self.root), patch("backend.starsolo.validate_index", return_value={}):
            for action in ("quantify", "quality", "analysis"):
                def request(**change):
                    return {**req, "action":action, "params":{**cfg, **change}}
                plan = recipe(normalize_spec(request()), tools)
                block = next(row for row in plan["blocks"] if row["id"]=="quantify")
                layout, = block["read_layouts"]
                self.assertEqual((layout["cb_start"], layout["cb_length"], layout["umi_start"], layout["umi_length"]), (1,16,17,10))
                pair, = layout["read_pairs"]
                self.assertEqual((pair["first_r1_length"], pair["first_r2_length"]), (26,98))
                self.assertEqual((layout["barcode_read"], layout["cdna_read"], layout["whitelist"]), ("R1","R2",str(self.root/V3_WHITELIST)))
                for changes, error in (({"chemistry":"SC3Pv3"}, "28 nt"), ({"whitelist":str(self.root/V2_WHITELIST)}, V2_WHITELIST)):
                    wrong = request(**changes)
                    self.assertFalse(recipe(normalize_spec(wrong), tools)["ready"])
                    with self.assertRaisesRegex(ValueError, error):
                        store.submit(wrong)
            self.assertEqual(store.jobs(project["id"]), [])
            qc = normalize_spec({**req, "action":"read_qc", "params":{**cfg, "chemistry":"SC3Pv3", "whitelist":str(self.root/V2_WHITELIST)}})
            self.assertTrue(recipe(qc, tools)["ready"])
if __name__=="__main__":unittest.main()

