"""Stage input acceptance and all-or-nothing publication."""
import io
import gzip
import json
import tempfile
import unittest
import shutil
from concurrent.futures import ThreadPoolExecutor
from copy import deepcopy
from pathlib import Path
from threading import Barrier
import h5py
from backend.catalog import discover
from backend.stage_inputs import SettingsConflict, describe, receive, save_settings
from backend.workspace import Workspace

def packet(files):
    manifest=json.dumps({"files":[{"name":name,"size":len(data)} for name,data in files]}).encode()
    return len(manifest).to_bytes(4,"big")+manifest+b"".join(data for _,data in files)

class StageInputTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root=Path(self.tmp.name)
        self.store=Workspace(self.root)
        self.project=self.store.create_project("test")
        self.uploads=Path(self.project["path"])/"imports"

    def upload(self,data,role="counts",**kwargs):
        return receive(self.store,{"project":self.project["id"],"role":role,**kwargs},io.BytesIO(data),len(data))

    def test_named_umi_layer_can_be_bound_before_selection(self):
        import anndata as ad
        import numpy as np
        obj=ad.AnnData(np.array([[0.7,1.1]]))
        obj.uns["log1p"]={"base":None}
        source=self.root/"capture.h5ad"
        obj.write_h5ad(source)
        with self.assertRaisesRegex(ValueError,"原始计数层"):
            describe(source,"counts")
        for name in ("umi_native","counts"):
            obj.layers[name]=np.array([[1,2]])
            obj.write_h5ad(source)
            info=self.upload(packet([(source.name,source.read_bytes())]))
            sources=info["h5ad_sources"][0]
            self.assertTrue(sources["logged_x"])
            self.assertIn(name,sources["layers"])
            self.assertEqual(sources["automatic"],"counts" if name=="counts" else None)
            self.assertFalse(info["libraries"][0].get("counts_layer"))

    def test_matrix_uploads_keep_named_captures_and_match_only_their_own_raw(self):
        buffer=io.BytesIO()
        with h5py.File(buffer,"w"):
            pass
        h5=buffer.getvalue()
        files=[(f"{gsm}_{kind}_feature_bc_matrix.h5",h5) for gsm in ("GSM8261204_wood","GSM8261208_wood")
               for kind in ("raw","filtered")]
        rows=self.upload(packet(files))["libraries"]
        self.assertEqual({row["id"] for row in rows},{"GSM8261204","GSM8261208"})
        for row in rows:
            self.assertTrue(Path(row["path"]).name.startswith(row["id"]+"_wood_raw"))
            self.assertTrue(Path(row["filtered_path"]).name.startswith(row["id"]+"_wood_filtered"))
            self.assertTrue(row["sample_is_capture_default"])
        rows=self.upload(packet([(f"GSM8261204_{prefix}_filtered_feature_bc_matrix.h5",h5)
                                  for prefix in ("captureA","captureB")]))["libraries"]
        self.assertEqual([r["id"] for r in rows],["GSM8261204_captureA","GSM8261204_captureB"])

    def test_generic_h5_files_require_identity_without_an_original_folder(self):
        from backend.workspace import normalize_spec
        buffer=io.BytesIO()
        with h5py.File(buffer,"w"):
            pass
        h5=buffer.getvalue()
        generic="filtered_feature_bc_matrix.h5"
        for files, expected in [([(generic,h5)],1), ([(generic,h5),(generic,h5)],2),
                                ([("raw_feature_bc_matrix.h5",h5),(generic,h5)],2)]:
            rows=self.upload(packet(files))["libraries"]
            self.assertEqual(len({r["id"] for r in rows}),expected)
            self.assertEqual(len({r["path"] for r in rows}),expected)
            for row in rows:
                self.assertTrue(row["capture_id_needs_confirmation"])
                self.assertNotIn("filtered_path",row)
                self.assertTrue(Path(row["path"]).is_file())
                reopened=describe(row["path"],"counts")["libraries"][0]
                self.assertTrue(reopened["capture_id_needs_confirmation"])
            with self.assertRaisesRegex(ValueError,"物理捕获"):
                normalize_spec({"action":"qc","libraries":rows,"reference":"none"})
        paired=self.upload(packet([("known-A/outs/"+generic,h5),
                                   ("known-A/outs/raw_feature_bc_matrix.h5",h5)]))["libraries"]
        self.assertEqual(len(paired),1)
        self.assertEqual(paired[0]["id"],"known-A")
        self.assertIn("filtered_path",paired[0])
        self.assertNotIn("capture_id_needs_confirmation",paired[0])

    def test_workbench_mex_roundtrip_preserves_capture_and_pairs_only_within_job(self):
        mex = [("barcodes.tsv", b"bc\n"), ("features.tsv", b"AT1\tAT1\tGene Expression\n"),
               ("matrix.mtx", b"%%MatrixMarket matrix coordinate integer general\n1 1 1\n1 1 2\n")]
        job, other = "a1b2c3d4e5f67890", "b2c3d4e5f678901a"
        capture = "GSM8261204_capture.A"
        def entries(stem):
            return [(f"download/{stem}/{name}", content) for name, content in mex]
        raw = f"{capture}-{job}-raw"
        filtered = f"{capture}-{job}-filtered"
        alt = f"{capture}-{other}-filtered"
        second = f"GSM8261204_capture.B-{job}-filtered"
        paired = self.upload(packet(entries(raw) + entries(filtered)))["libraries"]
        self.assertEqual(len(paired), 1)
        self.assertEqual((paired[0]["id"], paired[0]["kind"]), (capture, "raw"))
        self.assertEqual(Path(paired[0]["filtered_path"]).name, filtered)
        for stem, kind in ((raw, "raw"), (filtered, "matrix")):
            row, = self.upload(packet(entries(stem)))["libraries"]
            self.assertEqual((row["id"], row["kind"]), (capture, kind))
            self.assertNotIn("filtered_path", row)
        rows = self.upload(packet(entries(raw) + entries(alt) + entries(second)))["libraries"]
        self.assertEqual(len(rows), 3)
        self.assertTrue(all("filtered_path" not in row for row in rows))
        self.assertTrue(all(row.get("capture_id_needs_confirmation") for row in rows if Path(row["path"]).name in (raw, alt)))
        leaf, = [row for row in rows if Path(row["path"]).name == second]
        self.assertEqual(leaf["id"], "GSM8261204_capture.B")

    def test_flat_mex_is_one_matrix_and_a_sibling_h5_is_its_own_capture(self):
        mex=[("barcodes.tsv",b"bc\n"),("features.tsv",b"AT1\tAT1\tGene Expression\n"),
             ("matrix.mtx",b"%%MatrixMarket matrix coordinate integer general\n1 1 1\n1 1 2\n")]
        rows=self.upload(packet(mex))["libraries"]
        self.assertEqual(len(rows),1)
        self.assertTrue(rows[0]["capture_id_needs_confirmation"])
        self.assertCountEqual(rows[0]["input_files"],[name for name,_ in mex])
        buffer=io.BytesIO()
        with h5py.File(buffer,"w"):
            pass
        rows=self.upload(packet(mex+[("leaf_filtered_feature_bc_matrix.h5",buffer.getvalue())]))["libraries"]
        self.assertEqual({r["id"] for r in rows},{"capture","leaf"})

    def test_concurrent_clients_keep_each_tools_input_after_reopen(self):
        project = self.project["id"]
        initial = {"libraries": [], "bindings": {}}
        self.assertEqual(save_settings(self.store, {"project": project, "settings": initial}), {"saved": True})
        barrier = Barrier(2)

        def bind(tool):
            choice = {"file": tool + ".h5ad", "mode": "file", "parent": ""}
            desired = {"libraries": [], "bindings": {"4": {"objects": {tool: choice}}}}
            barrier.wait(timeout=10)
            return save_settings(self.store, {"project": project, "baseline": initial, "settings": desired})

        with ThreadPoolExecutor(max_workers=2) as workers:
            receipts = list(workers.map(bind, ["leiden", "umap"]))
        self.assertTrue(all(r["merge_supported"] for r in receipts))
        settings = self.store.project(project)["stage_inputs"]
        for tool in ("leiden", "umap"):
            self.assertEqual(settings["bindings"]["4"]["objects"][tool]["file"], tool + ".h5ad")

    def test_conflicting_source_rejects_whole_save_and_replays_are_idempotent(self):
        project = self.project["id"]
        base = {"libraries": [], "bindings": {"4": {"objects": {"umap": {"mode": "file", "file": "A.h5ad"}}}}}
        save_settings(self.store, {"project": project, "baseline": {}, "settings": base})
        changed = deepcopy(base)
        changed["bindings"]["4"]["objects"]["umap"] = {"mode": "parent", "parent": "job-1"}
        req = {"project": project, "baseline": base, "settings": changed}
        self.assertEqual(save_settings(self.store, req), save_settings(self.store, req))
        stale = deepcopy(base)
        stale["bindings"]["4"]["objects"]["umap"]["file"] = "B.h5ad"
        stale["libraries"] = [{"id": "other"}]
        with self.assertRaises(SettingsConflict):
            save_settings(self.store, {"project": project, "baseline": base, "settings": stale})
        self.assertEqual(self.store.project(project)["stage_inputs"], changed)
        unbind = deepcopy(changed)
        del unbind["bindings"]["4"]["objects"]["umap"]
        save_settings(self.store, {"project": project, "baseline": changed, "settings": unbind})
        self.assertEqual(self.store.project(project)["stage_inputs"], unbind)

    def test_concurrent_builtin_and_uploaded_panels_cannot_merge_into_two_sources(self):
        project = self.project["id"]
        base = {"libraries": [], "bindings": {"4": {"annotation_panel": {"panel_id": "", "panel_path": ""}}}}
        save_settings(self.store, {"project": project, "settings": base})
        external = deepcopy(base)
        external["bindings"]["4"]["annotation_panel"]["panel_path"] = "imported.json"
        builtin = deepcopy(base)
        builtin["bindings"]["4"]["annotation_panel"]["panel_id"] = "registry-candidate"
        save_settings(self.store, {"project": project, "baseline": base, "settings": external})
        with self.assertRaisesRegex(SettingsConflict, "注释参考面板"):
            save_settings(self.store, {"project": project, "baseline": base, "settings": builtin})
        self.assertEqual(self.store.project(project)["stage_inputs"], external)

    def test_mex_sample_sheet_paths_survive_publication(self):
        data=packet([("trial/samples.csv",b"id,path,sample,qc_tsv\nroot,F1,plant-A,keep.tsv\n"),
                     ("trial/keep.tsv",b"barcode\tretained\nC1\tTrue\n"),
                     ("trial/F1/barcodes.tsv",b"C1\n"),("trial/F1/features.tsv",b"AT1\n"),
                     ("trial/F1/matrix.mtx",b"%%MatrixMarket matrix coordinate integer general\n1 1 1\n1 1 2\n")])
        res=self.upload(data)
        lib=res["libraries"][0]
        self.assertEqual((lib["id"],lib["sample"]),("root","plant-A"))
        self.assertTrue((Path(lib["path"])/"matrix.mtx").is_file())
        self.assertEqual(Path(lib["qc_tsv"]).read_bytes(),b"barcode\tretained\nC1\tTrue\n")

    def test_incomplete_batch_removed(self):
        data=packet([("features.tsv",b"AT1\n")])
        with self.assertRaisesRegex(ValueError,"上传中断"):
            receive(self.store,{"project":self.project["id"],"role":"counts"},io.BytesIO(data[:-2]),len(data))
        self.assertEqual(list(self.uploads.iterdir()),[])
        with self.assertRaisesRegex(ValueError,"缺少"):
            self.upload(packet([("matrix.mtx",b"test")]))
        self.assertEqual(list(self.uploads.iterdir()),[])

    def test_duplicate_or_invalid_file_name(self):
        for files in ([("gene.tsv",b"1"),("Gene.tsv",b"2")],[("../gene.tsv",b"1")]):
            with self.assertRaises(ValueError):self.upload(packet(files))
        self.assertFalse(self.uploads.exists())

    def test_retired_identity_panel_is_rejected_before_upload(self):
        with self.assertRaisesRegex(ValueError, "未知的数据入口"):
            self.upload(packet([("study.json", b"{}")]), "panel_path")
        self.assertFalse(self.uploads.exists())

    def test_reference_upload_validates_file_count_and_structure_before_publication(self):
        from backend.resources import resolve_reference
        for name, data in [("markers.tsv", b"gene_id\tcompartment\nG1\tplastid\n"),
                           ("markers.json", b'{"sets":{"plastid":["G1"]}}')]:
            upload = self.upload(packet([(name, data)]), "custom_reference")
            self.assertEqual(resolve_reference("custom", upload["path"])["plastid"], ["G1"])
        kept = set(self.uploads.iterdir())
        for data in [b'{"sets":[]}', b"[]"]:
            with self.assertRaisesRegex(ValueError, "JSON"):
                self.upload(packet([("bad.json", data)]), "custom_reference")
        for role in ["custom_reference", "gene_id_map"]:
            with self.assertRaisesRegex(ValueError, "一份参考文件"):
                self.upload(packet([("a.json", b"{}"), ("b.json", b"{}")]), role)
        self.assertEqual(set(self.uploads.iterdir()), kept)

    def test_reads_need_both_mates_per_lane(self):
        q=packet([("R_S1_L001_R1_001.fastq.gz",b"1")])
        with self.assertRaisesRegex(ValueError,"R1/R2"):self.upload(q,"reads")
        self.assertEqual(list(self.uploads.iterdir()),[])

    def test_plain_and_gzip_genome_uploads_preview_the_original(self):
        from backend.file_preview import preview_file
        fasta = b">chr01\nACGTNN\n"
        gtf = b'# fixture\nchr01\ttest\texon\t1\t6\t.\t+\t.\tgene_id "G"; transcript_id "T";\n'
        for name, role, data in [("plant.fas", "fasta", fasta), ("plant.gtf", "gtf", gtf)]:
            for suffix in ("", ".gz"):
                with self.subTest(role=role, suffix=suffix):
                    original = gzip.compress(data) if suffix else data
                    result = self.upload(packet([(name + suffix, original)]), role)
                    path = Path(result["path"])
                    self.assertEqual(path.read_bytes(), original)
                    self.assertEqual(preview_file(path)["text"], data.decode())
        kept = set(self.uploads.iterdir())
        bad_crc = bytearray(gzip.compress(fasta + b"A" * 200000))
        bad_crc[-8] ^= 1
        for name, role, data in [
            ("bad.fa.gz", "fasta", gzip.compress(fasta)[:-4]), ("crc.fa.gz", "fasta", bytes(bad_crc)),
            ("text.fa.gz", "fasta", fasta), ("empty.fa.gz", "fasta", gzip.compress(b">chr\n")),
            ("wrong.gtf", "gtf", fasta), ("wrong.fa", "fasta", gtf),
            ("wrong.gtf.gz", "gtf", gzip.compress(b"##gff-version 3\n")),
        ]:
            with self.subTest(name=name), self.assertRaises(ValueError):
                self.upload(packet([(name, data)]), role)
        self.assertEqual(set(self.uploads.iterdir()), kept)

    def test_index_directory_needs_one_valid_root_and_publishes_its_exact_path(self):
        from backend.starsolo import validate_index
        from backend.upstream import validate_cellranger_reference
        star_files = {"Genome":b"ACGT", "SA":b"123456", "SAindex":b"1", "chrName.txt":b"Chr1\n",
                      "chrLength.txt":b"4\n", "chrStart.txt":b"0\n4\n",
                      "genomeParameters.txt":b"genomeFileSizes 4 6\n",
                      **{name:b"1\n" for name in ("geneInfo.tab","exonInfo.tab","transcriptInfo.tab","exonGeTrInfo.tab")}}
        cr_files = {"reference.json":b'{"genomes":["plant"]}', "fasta/genome.fa":b">Chr1\nACGT\n",
                    "genes/genes.gtf.gz":gzip.compress(b'Chr1\ttest\texon\t1\t4\t.\t+\t.\tgene_id "g";\n'),
                    **{"star/"+name:data for name,data in star_files.items()}}
        def upload_tree(files, role, root="本地参考"):
            return self.upload(packet([(root+"/"+name,data) for name,data in files.items()]),role)

        for role, files, validate in [("star_index", star_files, validate_index),
                                      ("reference_dir", cr_files, validate_cellranger_reference)]:
            with self.subTest(role=role):
                saved = upload_tree(files, role)
                target = Path(saved["path"])
                self.assertEqual(target.name, "本地参考")
                self.assertEqual(target, Path(self.project["path"])/saved["directory"])
                self.assertEqual(describe(target,role)["path"], str(target))
                self.assertEqual(saved["files"], len(files))
                self.assertEqual({p.relative_to(target).as_posix():p.read_bytes()
                                  for p in target.rglob("*") if p.is_file()}, files)
                validate(target)
                replacement=upload_tree(files,role)
                self.assertNotEqual(replacement["path"],str(target))
                kept=set(self.uploads.iterdir())
                with self.assertRaisesRegex(ValueError,"根目录"):
                    self.upload(packet(list(files.items())),role)
                with self.assertRaisesRegex(ValueError,"根目录"):
                    self.upload(packet([("root1/"+f,d) for f,d in files.items()]+[("root2/extra",b"x")]),role)
                broken={**files}
                name="Genome" if role=="star_index" else "star/SA"
                broken[name]=b""
                with self.assertRaisesRegex(ValueError,name):
                    upload_tree(broken,role)
                partial=packet([("root/"+f,d) for f,d in files.items()])
                with self.assertRaisesRegex(ValueError,"上传中断"):
                    receive(self.store,{"project":self.project["id"],"role":role},io.BytesIO(partial[:-1]),len(partial))
                self.assertEqual(set(self.uploads.iterdir()),kept)
                validate(target)
        with self.assertRaisesRegex(ValueError,"大小"):
            upload_tree({**star_files,"SA":b"x"},"star_index")
        for name in ("chrLength.txt", "chrStart.txt"):
            with self.assertRaisesRegex(ValueError, name):
                upload_tree({key:value for key,value in star_files.items() if key!=name},"star_index")
        with self.assertRaisesRegex(ValueError,"sjdbInfo.txt"):
            upload_tree({**star_files, "chrStart.txt":b"0\n2\n"},"star_index")
        with self.assertRaisesRegex(ValueError,"JSON 对象"):
            upload_tree({**cr_files,"reference.json":b"[]"},"reference_dir")
        with self.assertRaisesRegex(ValueError,"genes.gtf"):
            upload_tree({name:data for name,data in cr_files.items() if not name.startswith("genes/")},"reference_dir")

    def test_module_specific_fields(self):
        path=self.root/"plain.h5ad"
        with h5py.File(path,"w") as h:
            for name in ("obs","var","obsp/connectivities"):h.create_group(name)
        graph=describe(path,"object","leiden")
        self.assertEqual(graph["slots"]["graph"],"obsp/connectivities")
        for module in ("features","pca","graph","umap"):
            with self.assertRaisesRegex(ValueError,"缺少"):describe(path,"object",module)

    def test_split_manifest_preserves_capture_identity_after_moving_or_uploading(self):
        import anndata
        import pandas as pd
        from scipy import sparse
        from backend.capture_inputs import split_captures
        obj=anndata.AnnData(sparse.csr_matrix([[1],[2],[3]]),obs=pd.DataFrame(
            {"capture":["pool","pool","single"],"sample":["plant-A","plant-B","plant-C"]},index=["a","b","c"]))
        source=self.root/"original"
        split_captures(obj,source)
        moved=self.root/"moved"
        shutil.copytree(source,moved)
        for entry in (moved,moved/"libraries.json"):
            rows=describe(entry,"counts")["libraries"]
            self.assertEqual(discover(entry), rows)
            self.assertEqual([(v["id"],v["sample"]) for v in rows],[("pool","unspecified"),("single","plant-C")])
            self.assertEqual(Path(rows[0]["path"]),moved/"001.h5ad")
        self.assertEqual([r["id"] for r in describe(moved/"002.h5ad","counts")["libraries"]],["single"])
        files=[("bundle/"+p.name,p.read_bytes()) for p in moved.iterdir()]
        row=self.upload(packet(files))["libraries"][0]
        self.assertTrue(Path(row["path"]).is_relative_to(self.uploads))
        self.assertTrue(Path(row["source_manifest"]).is_file())
        (moved/"001.h5ad").unlink()
        with self.assertRaisesRegex(ValueError,"同一目录"):describe(moved/"libraries.json","counts")
        shutil.copyfile(moved/"002.h5ad",moved/"001.h5ad")
        with self.assertRaisesRegex(ValueError,"捕获编号与拆分清单"):describe(moved,"counts")
        sheet=moved/"sample.csv"
        sheet.write_text("id,path\nsingle,002.h5ad\n",encoding="utf8")
        selected=discover(moved)
        self.assertEqual([(r["id"],r["sample"]) for r in selected],[("single","plant-C")])
        sheet.write_text("id,path\npool,001.h5ad\n",encoding="utf8")
        for entry in (moved,moved/"libraries.json",moved/"001.h5ad",sheet):
            with self.assertRaisesRegex(ValueError,"捕获编号与拆分清单"):
                discover(entry)

