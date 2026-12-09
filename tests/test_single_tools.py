import tempfile
import unittest
import gzip
from pathlib import Path

import anndata
import pandas as pd
from scipy import sparse

from backend.capture_tools import _read_decisions, merge_counts, quality_tables
from backend.ports import SINGLE_TOOLS
from backend.blocks import single_tools
from harness.server import schemas


class SingleToolsTests(unittest.TestCase):
    def test_single_qc_and_merge_bind_only_the_paired_candidate_counts(self):
        from backend.workspace import normalize_spec
        with tempfile.TemporaryDirectory() as work:
            raw = Path(work)/"raw"
            raw.mkdir()
            filtered = Path(work)/"filtered"
            filtered.mkdir()
            decisions = Path(work)/"qc.tsv"
            decisions.touch()
            lib = dict(id="L", sample="sample1", kind="raw", path=str(raw), filtered_path=str(filtered),
                       counts_layer="raw_umis", qc_tsv=str(decisions))
            for action in ("qc", "merge"):
                payload = dict(action=action, single_tool=True, libraries=[lib])
                bound, = normalize_spec(payload)["libraries"]
                self.assertEqual((bound["path"],bound["raw_path"],bound["kind"]), (str(filtered), str(raw), "matrix"))
                self.assertNotIn("counts_layer",bound)
                self.assertNotIn("filtered_path",bound)
                self.assertEqual("qc_tsv" in bound, action=="merge")
                self.assertEqual(bound["sample"],"sample1")
                with self.assertRaisesRegex(ValueError,"同一路径"):
                    normalize_spec({**payload,"libraries":[{**lib,"filtered_path":str(raw)}]})
                candidate_h5ad = Path(work)/"filtered.h5ad"
                candidate_h5ad.touch()
                with self.assertRaisesRegex(ValueError,"候选 H5AD 的计数层"):
                    normalize_spec({**payload,"libraries":[{**lib,"filtered_path":str(candidate_h5ad)}]})
                other = {**lib,"id":"M","path":str(filtered),"kind":"matrix"}
                with self.assertRaisesRegex(ValueError,"重复登记"):
                    normalize_spec({**payload,"libraries":[lib,other]})

    def test_only_upstream_utilities_are_published(self):
        from backend.utilities import catalog
        self.assertEqual([tool["action"] for tool in catalog()], ["split_captures"])
        self.assertNotIn("annotate_clusters", {tool["name"] for tool in schemas(legacy_recipes=True)})
        utility = catalog()[0]
        schema = next(tool["inputSchema"] for tool in schemas() if tool["name"] == "split_captures")
        self.assertEqual(set(schema["properties"]), {row["id"] for row in utility["inputs"]})
        self.assertEqual(set(schema["required"]), {row["id"] for row in utility["inputs"] if row["required"]})
        from backend.utilities import execute
        with self.assertRaises(KeyError):
            execute("annotate_clusters", {})

    def test_public_actions_match_tool_contracts(self):
        catalog = single_tools()
        from backend.gene_axes import TOOL as gene_axis
        from backend.ports import WORKFLOWS
        from backend.utilities import catalog as utilities
        actions = [action for flow in WORKFLOWS for action in flow["actions"]]
        self.assertEqual([flow["id"] for flow in WORKFLOWS], ["reads", "qc", "matrix", "structure", "identity", "comparison", "dynamics"])
        self.assertEqual([flow["title"] for flow in WORKFLOWS], ["原始读段与定量", "质量控制与清洗", "矩阵对齐与合并", "降维与聚类", "细胞身份与标记", "样本比较与功能富集", "轨迹与细胞通讯"])
        self.assertEqual(WORKFLOWS[1]["actions"][:3], ["qc", "compare_gene_ids", "split_captures"])
        self.assertEqual(WORKFLOWS[2]["actions"], ["merge"])
        self.assertCountEqual(actions, [row["action"] for row in [*catalog, gene_axis, *utilities()]])
        signature = next(tool["inputSchema"] for tool in schemas() if tool["name"] == "run_tool")
        self.assertEqual({tool["action"] for tool in catalog}, set(signature["properties"]["action"]["enum"]))
        self.assertEqual(set(SINGLE_TOOLS), {tool["action"] for tool in catalog})
        self.assertIn("action", signature["required"])
        for tool in catalog:
            self.assertTrue(tool["ports"]["inputs"])
            self.assertTrue(tool["ports"]["outputs"])

    def test_plan_matches_public_single_tool_settings_and_version(self):
        from backend.blocks import recipe
        from backend.catalog import DEFAULTS
        spec = {"libraries":[{"kind":"raw","id":"one"}], "action":"call", "single_tool":True,
                "reference":{"id":"none"}, "params":DEFAULTS}
        call = recipe(spec,{"emptydrops":{"available":True}})["blocks"][0]
        self.assertEqual(call["parameters"]["niters"],10000)
        spec.update(action="merge",libraries=[{"kind":"matrix","id":"one"}])
        align = recipe(spec,{})["blocks"][0]
        self.assertEqual(align["version"],3)
        self.assertEqual(align["version"],align["ports"]["version"])
        self.assertFalse(next(item for item in align["ports"]["inputs"] if item["id"]=="metrics")["required"])

    def test_merge_uses_barcode_and_rejects_wrong_capture_or_totals(self):
        obj = anndata.AnnData(sparse.csr_matrix([[1, 1], [0, 1]]),
                              obs=pd.DataFrame(index=["001", "002"]))
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "quality.tsv"
            lib = {"id": "01", "qc_tsv": str(path)}
            all_cells = _read_decisions({"id":"01"},obj)
            self.assertEqual(all_cells.retained.tolist(), [True, True])
            self.assertEqual(all_cells.total_counts.tolist(), [2, 1])
            self.assertEqual(all_cells.sample_from_capture.tolist(), [True, True])
            all_cells.to_csv(path,sep="\t")
            replay = _read_decisions({"id":"01","qc_tsv":str(path)},obj)
            self.assertEqual(replay.sample_from_capture.tolist(),[True,True])
            header = "barcode\tcapture\tretained\ttotal_counts\n"
            body = "002\t01\tFalse\t1\n001\t01\tTrue\t2\n"
            path.write_text(header + body, encoding="utf8")
            decisions = _read_decisions(lib, obj)
            self.assertEqual(list(decisions.index), ["01:001", "01:002"])
            self.assertEqual(decisions.retained.tolist(), [True, False])
            for bad in (body.replace("002", "003"), body.replace("\t01\t", "\t11\t"),
                        body.replace("False", "NA"), body.replace("True\t2", "True\t1")):
                path.write_text(header + bad, encoding="utf8")
                with self.assertRaises(ValueError):
                    _read_decisions(lib, obj)

    def test_read_quality_accepts_short_mates_independent_of_quantifier(self):
        from backend.upstream import plan_fastq
        with tempfile.TemporaryDirectory() as tmp:
            for mate in (1,2):
                with gzip.open(Path(tmp)/f"S_S1_L001_R{mate}_001.fastq.gz","wt") as out:
                    out.write(f"@test/{mate}\nACGT\n+\nIIII\n")
            self.assertEqual(plan_fastq(tmp,"S",None,validate_layout=False)["pairs"],1)
            with self.assertRaisesRegex(ValueError,"R1"):
                plan_fastq(tmp,"S",None)

    def test_public_archive_and_simple_lane_names_select_only_the_requested_capture(self):
        from backend.stage_inputs import describe
        from backend.upstream import plan_fastq
        from backend.catalog import discover
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            for mate in (1, 2):
                for lane in ("001", "002"):
                    with gzip.open(folder/f"root_L{lane}_R{mate}.fq.gz", "wt") as handle:
                        handle.write(f"@read-{lane}/{mate}\n{'A'*30}\n+\n{'I'*30}\n")
                with gzip.open(folder/f"SRR777_{mate}.fastq.gz", "wt") as handle:
                    handle.write(f"@SRR777.12.{mate}\n{'G'*28}\n+\n{'I'*28}\n")
            self.assertCountEqual([lib["prefix"] for lib in discover(tmp)], ["root", "SRR777"])
            archive = describe(folder/"SRR777_2.fastq.gz", "reads")["libraries"]
            self.assertEqual([lib["prefix"] for lib in archive], ["SRR777"])
            self.assertEqual(plan_fastq(tmp, "SRR777", None)["pairs"], 1)
            reads = plan_fastq(tmp, "root", None)["files"]
            self.assertEqual([Path(read).name for read in reads],
                             [f"root_L{lane}_R{mate}.fq.gz" for lane in ("001", "002") for mate in (1, 2)])
            (folder/"SRR777_3.fastq.gz").touch()
            with self.assertRaisesRegex(ValueError, "额外编号"):
                describe(folder/"SRR777_2.fastq.gz", "reads")
            (folder/"root_L001_R1.fastq.gz").touch()
            with self.assertRaisesRegex(ValueError, "重复 R1"):
                plan_fastq(tmp, "root", None)
            (folder/"root_L001_R1.fastq.gz").unlink()
            (folder/"root_L002_R2.fq.gz").unlink()
            with self.assertRaisesRegex(ValueError, "R1/R2"):
                describe(folder/"root_L002_R1.fq.gz", "reads")

    def test_marker_panel_accepts_scoped_reference_id(self):
        from backend.annotation import matching_panel
        valid = matching_panel("Arabidopsis thaliana","root","scRNA","ath-tair10-62")
        self.assertIsNotNone(valid)
        self.assertEqual(valid["reference"],"TAIR10")
        self.assertIsNone(matching_panel("Zea mays","root","scRNA","ath-tair10-62"))

    def test_rice_panel_accepts_only_registered_assembly_names_for_its_species(self):
        import json
        from backend.annotation import assembly_for_scope, external_panel

        species = "Oryza sativa"
        panel = {"species":species, "organ":"root", "modalities":["snRNA"], "reference":"IRGSP1",
                 "types":{"test":{"positive":["marker"], "source":"engineering control"}}}
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/"panel.json"
            path.write_text(json.dumps(panel),encoding="utf8")
            for name in ("IRGSP1", "IRGSP-1.0", "Os-Nipponbare-Reference-IRGSP-1.0", "osa-irgsp1-62"):
                with self.subTest(name=name):
                    self.assertEqual(assembly_for_scope(species,name), "IRGSP-1.0")
                    parsed, raw = external_panel(path,species,"root","snRNA",name)
                    self.assertEqual(parsed["reference"],"IRGSP1")
                    self.assertEqual(raw,path.read_bytes())
            for name in ("IRGSP-2.0","KitaakeX","IRGSP"):
                with self.assertRaises(ValueError):
                    external_panel(path,species,"root","snRNA",name)
            self.assertEqual(assembly_for_scope("Zea mays","IRGSP1"),"IRGSP1")

    def test_index_size_must_match_star_generation_record(self):
        from backend.starsolo import validate_index
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for name, blob in (("Genome", b"abc"), ("SA", b"1234"), ("SAindex", b"x"), ("chrName.txt", b"1\n"),
                               ("chrLength.txt", b"3\n"), ("chrStart.txt", b"0\n3\n")):
                (root / name).write_bytes(blob)
            for name in ("geneInfo.tab", "exonInfo.tab", "transcriptInfo.tab", "exonGeTrInfo.tab"):
                (root / name).write_bytes(b"1\n")
            (root / "genomeParameters.txt").write_text("genomeFileSizes 3 4\n")
            validate_index(root)
            (root / "SA").write_bytes(b"1")
            with self.assertRaisesRegex(ValueError, "大小"):
                validate_index(root)
            (root / "SAindex").write_bytes(b"")
            with self.assertRaisesRegex(ValueError, "SAindex"):
                validate_index(root)

    def test_relocated_index_is_identified_by_source_hashes(self):
        import json
        from backend.starsolo import SOURCE_HASHES, builtin_index_issue, index_identity
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/"index-source.json"
            fasta,gtf=SOURCE_HASHES["ath-tair10-62"]
            info={"fasta_sha256":fasta,"gtf_sha256":gtf}
            path.write_text(json.dumps(info))
            self.assertEqual(index_identity(tmp)["release"],"Ensembl Plants 62")
            spec={"action":"quantify","libraries":[{"kind":"fastq"}],
                  "params":{"quantifier":"starsolo","star_index":tmp},
                  "reference":{"id":"osa-irgsp1-62","species":"Oryza sativa"}}
            self.assertIn("ath-tair10-62",builtin_index_issue(spec))
            path.write_text(json.dumps(info|{"reference_id":"osa-irgsp1-62"}))
            with self.assertRaisesRegex(ValueError,"指纹"):
                index_identity(tmp)

    def test_alignment_on_one_shared_gene_preserves_supplied_rows(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            libs=[]
            for name, second in (("L1","b"),("L2","c")):
                obj=anndata.AnnData(sparse.csr_matrix([[2,1],[0,3]]),
                    obs=pd.DataFrame(index=["X","Y"]),var=pd.DataFrame(index=["a",second]))
                source=root/(name+".h5ad")
                obj.write_h5ad(source)
                libs.append({"path":str(source),"id":name})
            merge_counts({"libraries":libs,"params":{"feature_join":"intersection"}},root)
            out=anndata.read_h5ad(root/"component.h5ad")
            self.assertEqual(list(out.obs_names),["L1:X","L1:Y","L2:X","L2:Y"])
            self.assertEqual(list(out.var_names),["a"])
            self.assertEqual(out.X.toarray().tolist(),[[2],[0],[2],[0]])
            self.assertEqual(out.obs.zero_counts_on_shared_features.tolist(),[False,True,False,True])

    def test_single_capture_preserves_barcode_level_study_design(self):
        from backend.catalog import discover
        from backend.workspace import normalize_spec
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            path = root / "capture.h5ad"
            source = anndata.AnnData(sparse.csr_matrix([[2,1],[3,1]]),
                obs=pd.DataFrame({"sample":["donor01","donor02"],"batch":["B1","B1"],
                                  "condition":["light","dark"]},index=["001","002"]))
            source.write_h5ad(path)
            lib = discover(path)[0]
            spec = normalize_spec({"action":"qc","libraries":[lib],"params":{"doublet_mode":"off"}})
            qc = root / "qc"
            qc.mkdir()
            quality_tables(spec,qc)
            table = pd.read_csv(qc/"captures/001/qc.tsv",sep="\t",dtype={"barcode":str})
            self.assertEqual(list(zip(table.barcode,table["sample"],table.condition)),
                             [("001","donor01","light"),("002","donor02","dark")])
            lib.update(qc_tsv=str(qc/"captures/001/qc.tsv"))
            merge_counts({"libraries":[lib],"params":{}},root)
            merged = anndata.read_h5ad(root/"component.h5ad")
            self.assertEqual(merged.obs["sample"].tolist(),["donor01","donor02"])
            self.assertEqual(merged.obs.batch.tolist(),["B1","B1"])
            self.assertEqual(merged.obs.sample_from_capture.tolist(),[False,False])
            with self.assertRaisesRegex(ValueError,"condition"):
                merge_counts({"libraries":[dict(lib,condition="other")],"params":{}},root)
