"""A capture ZIP contains exactly the signed files on the requested quantification port."""
import gzip
import csv
from io import BytesIO
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase
from unittest.mock import Mock
from zipfile import ZIP_STORED, ZipFile

from backend.mex_download import open_bundle, sample_sheet, write_bundle
from backend.run_evidence import file_id


class MexDownloadTests(TestCase):
    def setUp(self):
        self.tmp = TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.base = self.root/"runs"/"job1"
        self.results = self.base/"results"
        self.results.mkdir(parents=True)
        self.store = Mock()
        self.job = {"state":"succeeded", "project":"p1", "output":"runs/job1/results"}
        self.store.job.return_value = self.job
        self.store.project.return_value = {"path":str(self.root)}
        self.files = []
        self.modules = []
        self.upstream = []
        for cap in ("A", "B"):
            outputs = {}
            entry = {"component":"quantify", "capture":cap}
            for port, level, field in (("raw","raw","raw_path"), ("counts","filtered","filtered_path")):
                folder = self.results/cap/level
                folder.mkdir(parents=True)
                outputs[port] = [{"path":str(folder)}]
                entry[field] = str(folder)
                names = ("matrix.mtx.gz","features.tsv.gz","barcodes.tsv.gz") if cap=="A" else ("matrix.mtx","genes.tsv","barcodes.tsv")
                for name in names:
                    path = folder/name
                    data = (cap+level+name).encode()
                    path.write_bytes(gzip.compress(data,mtime=0) if name.endswith(".gz") else data)
                    self.files.append(file_id(path))
            self.modules.append({"module":"quantify", "capture":cap, "outputs":outputs})
            self.upstream.append(entry)

    def sign(self, *, legacy=False, products=None, libraries=()):
        signed = list(self.files)
        if not legacy:
            manifest = self.results/"task-io.json"
            manifest.write_text(json.dumps({"modules":self.modules, "inputs":{"libraries":libraries},
                                            "outputs":{"products":products if products is not None else self.files}}))
            signed.append(file_id(manifest))
        (self.results/"receipt.json").write_text(json.dumps({"status":"completed","upstream":self.upstream,"outputs":signed}))

    def test_sample_sheet_preserves_design_and_matches_extracted_bundle_names(self):
        from backend.catalog import discover
        libraries = [{"capture":"A","sample":"sample-1","organ":"root","modality":"scRNA"},
                     {"capture":"B","sample":"B","sample_is_capture_default":True}]
        self.sign(libraries=libraries)
        sheet = self.root/"project-libraries.tsv"
        sheet.write_bytes(sample_sheet(self.store,"p1","job1"))
        with sheet.open(encoding="utf-8-sig", newline="") as handle:
            rows = list(csv.DictReader(handle,delimiter="\t"))
        self.assertEqual([row["sample"] for row in rows], ["sample-1",""])
        for row in rows:
            self.assertEqual(row["kind"], "raw")
            for port, field in [("raw","path"),("counts","filtered_path")]:
                with open_bundle(self.store,"p1","job1",row["id"],port) as (name, members):
                    self.assertEqual(Path(name).stem,row[field])
                    (self.root/row[field]).mkdir()
        a,b = discover(sheet)
        self.assertEqual((a["id"],a["sample"],a["organ"],a["modality"]), ("A","sample-1","root","scRNA"))
        self.assertEqual(Path(a["filtered_path"]), self.root/"A-job1-filtered")
        self.assertTrue(b["sample_is_capture_default"])
        self.assertEqual(b["reference_id"], "")
        self.sign(legacy=True)
        with self.assertRaises(ValueError):
            sample_sheet(self.store,"p1","job1")

    def test_streams_original_modern_and_legacy_names_per_capture_and_port(self):
        for legacy in (False,True):
            self.sign(legacy=legacy)
            for cap in ("A","B"):
                for port, level in (("raw","raw"), ("counts","filtered")):
                    folder = self.results/cap/level
                    with open_bundle(self.store,"p1","job1",cap,port) as (name,members):
                        self.assertEqual(name,f"{cap}-job1-{level}.zip")
                        output = BytesIO()
                        write_bundle(output,members)
                    with ZipFile(output) as archive:
                        self.assertEqual(set(archive.namelist()), {p.name for p in folder.iterdir()})
                        for item in archive.infolist():
                            self.assertEqual(item.compress_type, ZIP_STORED)
                            self.assertEqual(archive.read(item), (folder/item.filename).read_bytes())

    def test_rejects_incomplete_unsigned_or_mismatched_bindings_before_yield(self):
        def rejected(project="p1",capture="A",port="raw"):
            with self.assertRaises((ValueError, FileNotFoundError)):
                with open_bundle(self.store,project,"job1",capture,port):
                    self.fail("invalid bundle accepted")
        self.sign()
        rejected(project="other")
        rejected(capture="unknown")
        rejected(port="report")
        self.job["state"] = "running"
        rejected()
        self.job["state"] = "succeeded"
        self.sign(products=self.files[1:])
        rejected()
        self.sign()
        manifest = self.results/"task-io.json"
        manifest.write_text(manifest.read_text()+" ")
        rejected()
        self.sign()
        first = Path(self.files[0]["path"])
        first.write_bytes(b"x"*first.stat().st_size)
        rejected()
        first.unlink()
        rejected()
        self.modules[0]["outputs"]["raw"] = [{"path":str(self.root/"runs"/"other"/"raw")}]
        self.sign()
        rejected()

    def test_sample_sheet_restores_actual_quantification_reference(self):
        self.sign(libraries=[{"capture":"A","reference_id":"capture-specific-ref"},{"capture":"B"}])
        (self.base/"request.json").write_text(json.dumps({"quantification_reference":{"id":"ath-tair10-62"}}))
        sheet = self.root/"project-libraries.tsv"
        sheet.write_bytes(sample_sheet(self.store,"p1","job1"))
        with sheet.open(encoding="utf-8-sig",newline="") as handle:
            rows = list(csv.DictReader(handle,delimiter="\t"))
        self.assertEqual([row["reference_id"] for row in rows],["capture-specific-ref","ath-tair10-62"])
