import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from unittest import TestCase
from zipfile import ZipFile

from backend.project_export import prepare_export, write_export
from backend.project_report import write_report
from backend.run_evidence import file_id
from backend.storage import write_json


class ProjectReportTests(TestCase):
    def setUp(self):
        self.tmp = TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.job = {"id":"job1", "project":"p1", "action":"analysis", "state":"succeeded",
                    "created":"2026-01-01T00:00:00+00:00", "ended":"2026-01-01T00:01:00+00:00",
                    "output":"runs/job1/results"}
        self.store = SimpleNamespace(
            project=lambda pid:{"id":pid, "name":"植物 <研究>", "path":str(self.root), "last_spec":None, "stage_inputs":{}},
            job=lambda jid:dict(self.job), jobs=lambda pid:[dict(self.job)])
        results = self.root/"runs"/"job1"/"results"
        results.mkdir(parents=True)
        (self.root/"runs"/"job1"/"request.json").write_text("{}", encoding="utf-8")
        write_json(results/"summary.json", {"cells":10, "genes":20, "clusters":2, "warnings":["示例警告"]})
        write_json(results/"parameters.json", {"params":{"seed":42}})
        write_json(results/"execution-environment.json", {"python":"3.11"})
        write_json(results/"task-io.json", {"modules":[]})
        # Minimal PNG signature is sufficient for the packaging test.
        (results/"qc.png").write_bytes(b"\x89PNG\r\n\x1a\nexample")
        (results/"qc.svg").write_text("<svg xmlns='http://www.w3.org/2000/svg'></svg>", encoding="utf-8")
        rows = ["group\tnames\tpadj"] + [f"A\tG{i}\t{i/100}" for i in range(10)]
        (results/"marker_shortlist.tsv").write_text("\n".join(rows)+"\n", encoding="utf-8")
        (results/"annotation_review.tsv").write_text("group\tcell_type\nA\t<Type>\n", encoding="utf-8")
        outputs = [file_id(path) for path in results.iterdir() if path.is_file() and path.name != "receipt.json"]
        write_json(results/"receipt.json", {"status":"completed", "outputs":outputs})

    def test_self_contained_report_and_project_archive(self):
        before = {path:hashlib.sha256(path.read_bytes()).hexdigest() for path in (self.root/"runs").rglob("*") if path.is_file()}
        result = write_report(self.store, {"project":"p1", "jobs":["job1"], "title":"<未审核> 报告", "note":"<b>研究者备注</b>"})
        report = self.root/result["path"]
        html = report.read_text(encoding="utf-8")
        self.assertIn("&lt;未审核&gt; 报告", html)
        self.assertIn("&lt;b&gt;研究者备注&lt;/b&gt;", html)
        self.assertIn("data:image/png;base64,", html)
        self.assertIn("共 10 行；仅预览前 8 行", html)
        self.assertIn("示例警告", html)
        self.assertNotIn("<script", html)
        self.assertNotIn("src='http", html)
        self.assertEqual(result["sha256"], hashlib.sha256(report.read_bytes()).hexdigest())
        self.assertEqual(before, {path:hashlib.sha256(path.read_bytes()).hexdigest() for path in (self.root/"runs").rglob("*") if path.is_file()})
        manifest = json.loads((self.root/result["manifest"]).read_text(encoding="utf-8"))
        self.assertEqual(manifest["schema"], "plant-scientific-report/1")
        self.assertEqual(manifest["figure_count"], 1)
        self.assertEqual(manifest["table_count"], 2)
        expected = {f"runs/job1/results/{name}" for name in
                    ("summary.json", "parameters.json", "execution-environment.json", "task-io.json")}
        actual = {row["relative_path"] for row in manifest["jobs"][0]["artifacts"]}
        self.assertTrue(expected.issubset(actual))
        output = __import__("io").BytesIO()
        write_export(output, prepare_export(self.store, "p1"))
        with ZipFile(output) as archive:
            self.assertIn(result["path"], archive.namelist())
            self.assertIn(result["manifest"], archive.namelist())

    def test_report_rejects_invalid_jobs_and_fingerprint_drift(self):
        with self.assertRaisesRegex(ValueError, "至少选择"):
            write_report(self.store, {"project":"p1", "jobs":[]})
        self.job["state"] = "running"
        with self.assertRaisesRegex(ValueError, "尚未成功"):
            write_report(self.store, {"project":"p1", "jobs":["job1"]})
        self.job["state"] = "succeeded"
        self.job["project"] = "other"
        with self.assertRaisesRegex(ValueError, "不属于"):
            write_report(self.store, {"project":"p1", "jobs":["job1"]})
        self.job["project"] = "p1"
        path = self.root/"runs"/"job1"/"results"/"marker_shortlist.tsv"
        path.write_text(path.read_text(encoding="utf-8")+"A\textra\t0.01\n", encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "指纹不同"):
            write_report(self.store, {"project":"p1", "jobs":["job1"]})

    def test_report_rejects_metadata_fingerprint_drift(self):
        results = self.root/"runs"/"job1"/"results"
        for name in ("summary.json", "parameters.json", "execution-environment.json", "task-io.json"):
            with self.subTest(name=name):
                path = results/name
                original = path.read_bytes()
                try:
                    data = json.loads(original)
                    data["drift"] = True
                    path.write_text(json.dumps(data), encoding="utf-8")
                    with self.assertRaisesRegex(ValueError, "指纹不同"):
                        write_report(self.store, {"project":"p1", "jobs":["job1"]})
                finally:
                    path.write_bytes(original)

    def test_report_keeps_legacy_task_io_fallback(self):
        self.job["message"] = ""
        results = self.root/"runs"/"job1"/"results"
        write_json(self.root/"runs"/"job1"/"request.json",
                   {"action":"analysis", "libraries":[], "params":{}, "reference":{"id":"none"}})
        io_path = results/"task-io.json"
        receipt_path = results/"receipt.json"
        receipt = json.loads(receipt_path.read_text(encoding="utf-8"))
        receipt["outputs"] = [row for row in receipt["outputs"] if Path(row["path"]) != io_path]
        write_json(receipt_path, receipt)
        io_path.unlink()

        result = write_report(self.store, {"project":"p1", "jobs":["job1"]})
        manifest = json.loads((self.root/result["manifest"]).read_text(encoding="utf-8"))
        artifacts = {row["relative_path"] for row in manifest["jobs"][0]["artifacts"]}
        self.assertNotIn("runs/job1/results/task-io.json", artifacts)
        self.assertEqual((result["figures"], result["tables"]), (1, 2))
