"""Complete project downloads preserve files and explain their provenance."""
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from unittest import TestCase
from zipfile import ZipFile

from backend.project_export import EXPORT_MANIFEST, EXPORT_METHODS, prepare_export, write_export


class ProjectExportTests(TestCase):
    def setUp(self):
        self.tmp = TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        run = self.root/"runs"/"job1"
        (run/"results"/"code").mkdir(parents=True)
        (run/"request.json").write_text(json.dumps({"params":{"min_counts":20},"libraries":[{"id":"capture-A","kind":"matrix","sample":"sample-1","modality":"snRNA","path":"outside.h5ad"}]}),encoding="utf-8")
        (run/"results"/"receipt.json").write_text('{"status":"completed"}',encoding="utf-8")
        (run/"results"/"code"/"worker.py").write_text("print('archived')\n",encoding="utf-8")
        (self.root/"notes.tsv").write_text("capture\tretained\ncapture-A\ttrue\n",encoding="utf-8")
        (self.root/".private").write_text("not exported",encoding="utf-8")
        self.job = {"id":"job1","project":"p1","action":"analysis","state":"succeeded","created":"2026-01-01T00:00:00+00:00","ended":"2026-01-01T00:01:00+00:00","message":"运行完成"}
        self.store = SimpleNamespace(
            project=lambda pid:{"id":pid,"name":"植物研究","path":str(self.root),"last_spec":{"private":"draft"},"stage_inputs":{}},
            jobs=lambda pid:[self.job])

    def test_archive_contains_project_files_methods_and_verifiable_manifest(self):
        prepared = prepare_export(self.store,"p1")
        self.assertEqual(prepared["filename"],"p1-complete-project.zip")
        output = BytesIO()
        write_export(output,prepared)
        with ZipFile(output) as archive:
            names = set(archive.namelist())
            self.assertIn("runs/job1/results/code/worker.py",names)
            self.assertIn("notes.tsv",names)
            self.assertNotIn(".private",names)
            methods = archive.read(EXPORT_METHODS).decode("utf-8")
            self.assertIn('"min_counts": 20',methods)
            self.assertIn("capture-A",methods)
            project = json.loads(archive.read("WORKBENCH-EXPORT-PROJECT.json"))
            self.assertNotIn("last_spec",project)
            manifest = json.loads(archive.read(EXPORT_MANIFEST))
            self.assertEqual(manifest["schema"],"plant-project-export/1")
            self.assertEqual(len(manifest["files"]),len(names)-1)
            for record in manifest["files"]:
                content = archive.read(record["path"])
                self.assertEqual(record["bytes"],len(content))
                self.assertEqual(record["sha256"],sha256(content).hexdigest())

    def test_active_project_is_not_exported_as_a_consistent_archive(self):
        self.job["state"] = "running"
        with self.assertRaisesRegex(ValueError,"等待项目任务结束"):
            prepare_export(self.store,"p1")

    def test_export_verifies_signed_outputs_and_preserves_failed_job_files(self):
        from backend.run_evidence import file_id

        path = self.root/"runs"/"job1"/"results"/"code"/"worker.py"
        receipt_path = self.root/"runs"/"job1"/"results"/"receipt.json"
        receipt = json.loads(receipt_path.read_text(encoding="utf-8"))
        receipt["outputs"] = [file_id(path)]
        receipt_path.write_text(json.dumps(receipt),encoding="utf-8")
        original = path.read_bytes()

        output = BytesIO()
        write_export(output,prepare_export(self.store,"p1"))
        with ZipFile(output) as archive:
            self.assertEqual(archive.read("runs/job1/results/code/worker.py"),original)

        drifted = original+b"# drift\n"
        path.write_bytes(drifted)
        with self.assertRaisesRegex(ValueError,"字节数或 SHA-256 不符"):
            prepare_export(self.store,"p1")

        path.unlink()
        with self.assertRaisesRegex(ValueError,"签收输出不存在"):
            prepare_export(self.store,"p1")

        path.write_bytes(drifted)
        self.job["state"] = "failed"
        output = BytesIO()
        write_export(output,prepare_export(self.store,"p1"))
        with ZipFile(output) as archive:
            self.assertEqual(archive.read("runs/job1/results/code/worker.py"),drifted)
