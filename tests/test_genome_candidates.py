import gzip
import hashlib
import json
import tempfile
import unittest
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from unittest.mock import patch

from backend.genome_sources import bind_candidate, check_space, prepare_pair, record_candidate_index
from backend.starsolo import builtin_index_issue, index_identity
from backend.upstream import reference_build_inputs
from backend.workspace import normalize_spec


class ReferenceRoleTests(unittest.TestCase):
    def test_assembly_with_no_qc_panel_can_be_selected_for_quantification(self):
        with tempfile.TemporaryDirectory() as folder:
            request = {"reference": "gma-v21-ensembl52",
                       "libraries": [{"id": "root", "path": folder, "kind": "fastq"}]}
            plan = normalize_spec({**request, "action": "quantify"})
            self.assertEqual(plan["reference"]["assembly"], "Glycine_max_v2.1")
            self.assertFalse(any(plan["reference"]["sets"].values()))
            with self.assertRaisesRegex(ValueError, "无法识别的参考版本"):
                normalize_spec({**request, "action": "qc"})

    def test_raw_coverage_counts_only_gene_expression_and_distinguishes_absence(self):
        from backend.inspection import inspect_reference_coverage
        from backend.resources import resolve_reference
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            (root/"matrix.mtx").write_text("%%MatrixMarket matrix coordinate integer general\n3 1 1\n1 1 9\n")
            (root/"barcodes.tsv").write_text("b1\n")
            (root/"features.tsv").write_text("x\tx\tGene Expression\n"
                                             "y\ty\tGene Expression\np1\tp1\tAntibody Capture\n")
            custom = root / "panel.tsv"
            custom.write_text("gene_id\tcompartment\nx\tmitochondrial\np1\tplastid\n",encoding="utf8")
            reference = resolve_reference("custom", str(custom))
            lib = {"id": "raw", "path": folder, "kind": "raw"}
            coverage = inspect_reference_coverage([lib], reference)["libraries"][0]
            self.assertEqual(coverage["expression_gene_ids"], 2)
            self.assertEqual(coverage["compartments"], {
                "mitochondrial": {"matched": 1, "catalog": 1, "measurable": True},
                "plastid": {"matched": 0, "catalog": 1, "measurable": False}})
            with self.assertRaisesRegex(ValueError, "先选择"):
                inspect_reference_coverage([lib], resolve_reference("none"))


class GenomeSourceTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        self.row = dict(id="test-release", species="Test plant", assembly="v1", release="r1", accession="test")
        for role, plain in (("fasta", b">one\nACGT\n"), ("gtf", b'one\tt\texon\t1\t4\t.\t+\t.\tgene_id "g"; transcript_id "t";\n')):
            path = self.root / (role + ".gz")
            encoded = gzip.compress(plain)
            path.write_bytes(encoded)
            self.row[role + "_url"] = path.as_uri()
            self.row[role + "_md5"] = hashlib.md5(encoded).hexdigest()
        registry = patch("backend.genome_sources.candidates", return_value=[self.row])
        registry.start()
        self.addCleanup(registry.stop)
        self.spec = {"params": {"genome_candidate": self.row["id"]}, "action": "build_reference"}

    def test_conflicting_and_unknown_sources_are_rejected_before_download(self):
        self.spec["params"]["fasta"] = str(self.root / "fasta.gz")
        with self.assertRaisesRegex(ValueError, "自己的"):
            bind_candidate(self.spec, self.root)
        self.spec["params"] = {"genome_candidate": "missing"}
        with self.assertRaisesRegex(ValueError, "未登记"):
            bind_candidate(self.spec, self.root)
        self.assertFalse((self.root / "references").exists())

    def test_two_jobs_publish_one_checked_pair_and_use_it_offline(self):
        bind_candidate(self.spec, self.root)
        cached = Path(self.spec["params"]["fasta"]).parent
        self.assertFalse(cached.exists())
        jobs = [self.root / name for name in ("a", "b")]
        for job in jobs:
            job.mkdir()
        def prepare(job):
            prepare_pair(self.spec, job, lambda *_: None)
        with ThreadPoolExecutor(2) as workers:
            list(workers.map(prepare, jobs))
        with patch("backend.genome_sources.urlopen", side_effect=AssertionError("cache attempted a download")):
            prepare(jobs[0])
            Path(self.spec["params"]["gtf"]).write_bytes(b"incomplete")
            with self.assertRaisesRegex(ValueError, "GTF.*MD5"):
                prepare(jobs[0])

    def test_failed_second_file_never_publishes_half_a_pair(self):
        bind_candidate(self.spec, self.root)
        (self.root / "gtf.gz").write_bytes(b"bad input")
        with self.assertRaisesRegex(ValueError, "GTF.*MD5"):
            prepare_pair(self.spec, self.root, lambda *_: None)
        self.assertFalse(Path(self.spec["params"]["fasta"]).parent.exists())
        self.assertFalse(list(self.root.glob("genome-download-*")))

    def test_shared_cache_concurrent_jobs_fetch_one_pair_and_reject_damage(self):
        from urllib.request import urlopen
        shared = self.root / "public"
        projects = [self.root / "one", self.root / "two"]
        requests = []
        for project in projects:
            project.mkdir()
            spec = {"action":"build_reference", "params":{"genome_candidate":self.row["id"]}}
            bind_candidate(spec, project, shared)
            requests.append(spec)
        self.assertEqual(requests[0]["params"], requests[1]["params"])
        with patch("backend.genome_sources.urlopen", wraps=urlopen) as transfers:
            with ThreadPoolExecutor(2) as pool:
                list(pool.map(lambda args: prepare_pair(*args, lambda *_: None), zip(requests, projects)))
            self.assertCountEqual([call.args[0] for call in transfers.call_args_list],
                                  [self.row["fasta_url"], self.row["gtf_url"]])
            path = Path(requests[0]["params"]["gtf"])
            self.assertTrue(path.is_relative_to(shared))
            path.write_bytes(b"corrupt")
            with self.assertRaisesRegex(ValueError, "GTF.*MD5"):
                prepare_pair(requests[1], projects[1], lambda *_: None)
            self.assertEqual(transfers.call_count, 2)

    def test_shared_cache_retry_preserves_verified_first_archive(self):
        from urllib.request import urlopen
        bind_candidate(self.spec, self.root, self.root/"public")
        source = self.root/"gtf.gz"
        data = source.read_bytes()
        source.write_bytes(b"incomplete")
        with self.assertRaisesRegex(ValueError,"GTF.*MD5"):
            prepare_pair(self.spec, self.root, lambda *_: None)
        self.assertFalse(Path(self.spec["params"]["fasta"]).exists())
        source.write_bytes(data)
        with patch("backend.genome_sources.urlopen", wraps=urlopen) as transfers:
            prepare_pair(self.spec, self.root, lambda *_: None)
            transfers.assert_called_once_with(self.row["gtf_url"],timeout=120)

    def test_earlier_project_cache_takes_precedence(self):
        bind_candidate(self.spec, self.root)
        prepare_pair(self.spec, self.root, lambda *_: None)
        request = {"action":"build_reference","params":{"genome_candidate":self.row["id"]}}
        bind_candidate(request,self.root,self.root/"public")
        self.assertEqual(self.spec["params"], request["params"])
        self.assertFalse((self.root/"public").exists())

    def test_installed_sources_are_read_only_and_optional(self):
        assets = self.root / ".runtime" / "starsolo"
        assets.mkdir(parents=True)
        for role in ("fasta", "gtf"):
            filename = role + ".gz"
            content = (self.root / filename).read_bytes()
            (assets / filename).write_bytes(content)
            self.row.update({f"installed_{role}": filename, f"{role}_bytes": len(content)})
        with patch("backend.genome_sources.ROOT", self.root):
            bind_candidate(self.spec, self.root)
            self.assertEqual(self.spec["genome_source_location"], "installation")
            with patch("backend.genome_sources.urlopen", side_effect=AssertionError("unexpected download")):
                prepare_pair(self.spec, self.root, lambda *_: None)
                fasta = assets / "fasta.gz"
                fasta.write_bytes(b"0" * fasta.stat().st_size)
                with self.assertRaisesRegex(ValueError, "FASTA.*MD5"):
                    prepare_pair(self.spec, self.root, lambda *_: None)
            self.assertFalse((self.root / "references").exists())
            fasta.unlink()
            fresh = {"action": "build_reference", "params": {"genome_candidate": self.row["id"]}}
            bind_candidate(fresh, self.root)
            prepare_pair(fresh, self.root, lambda *_: None)
            self.assertTrue(Path(fresh["params"]["fasta"]).is_relative_to(self.root / "references"))
            self.assertFalse(fasta.exists())

    def test_sha256_pins_download_cache_and_exported_source(self):
        for role in ("fasta", "gtf"):
            data = (self.root / (role + ".gz")).read_bytes()
            self.row[role + "_sha256"] = hashlib.sha256(data).hexdigest()
            del self.row[role + "_md5"]
        bind_candidate(self.spec, self.root)
        prepare_pair(self.spec, self.root, lambda *_: None)
        fasta = Path(self.spec["params"]["fasta"])
        gtf = Path(self.spec["params"]["gtf"])
        with reference_build_inputs(fasta, gtf, self.root) as (_, sources):
            receipt = {"reference_dir": str(self.root), "sources": sources}
            record_candidate_index(self.row, receipt)
        self.assertEqual(index_identity(self.root)["reference_id"], self.row["id"])
        path = self.root / "index-source.json"
        saved = json.loads(path.read_bytes())
        saved["sources"]["gtf"]["source_sha256"] = "0" * 64
        path.write_text(json.dumps(saved), encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "GTF"):
            index_identity(self.root)
        gtf.write_bytes(b"changed")
        with self.assertRaisesRegex(ValueError, "SHA256"):
            prepare_pair(self.spec, self.root, lambda *_: None)

    def test_space_check_counts_download_only_for_an_uncached_pair(self):
        row = dict(fasta_bytes=40, gtf_bytes=10, assembly_bases=120, gtf_plain_bytes=30)
        cache = self.root / "cache"
        with patch("backend.genome_sources.disk_usage") as usage:
            usage.return_value.free = 160
            with self.assertRaisesRegex(ValueError, "可用"):
                check_space(row, cache, self.root)
            cache.mkdir()
            check_space(row, cache, self.root)
            with self.assertRaisesRegex(ValueError, "索引"):
                check_space(row, cache, self.root,preserve_gene_ids=True)
            usage.return_value.free = 149
            with self.assertRaisesRegex(ValueError, "索引"):
                check_space(row, cache, self.root)

    def test_detached_index_checks_measured_sources_and_selected_assembly(self):
        with reference_build_inputs(self.root / "fasta.gz", self.root / "gtf.gz", self.root) as (_, sources):
            receipt = {"reference_dir": str(self.root), "sources": sources}
            record_candidate_index(self.row, receipt)
        self.assertEqual(index_identity(self.root)["reference_id"], self.row["id"])
        spec = {"action": "quantify", "libraries": [{"kind": "fastq"}], "reference": {"species": "Test plant", "id": "other"},
                "params": {"quantifier": "starsolo", "star_index": str(self.root)}}
        self.assertIn("来源指纹", builtin_index_issue(spec))
        spec["reference"]["id"] = self.row["id"]
        self.assertIsNone(builtin_index_issue(spec))
        manifest = self.root / "index-source.json"
        contents = json.loads(manifest.read_bytes())
        contents["sources"]["gtf"]["source_md5"] = "0" * 32
        manifest.write_text(json.dumps(contents), encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "GTF"):
            index_identity(self.root)
