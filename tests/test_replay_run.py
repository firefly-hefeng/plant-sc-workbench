import hashlib
import json
import tempfile
import unittest
from pathlib import Path

from backend import replay_run


class ReplayComparisonTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.original = self.root/"original"
        self.replay = self.root/"replay"

    def write_run(self, base, files):
        outputs = []
        for key, content in files.items():
            path = base/key
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(content)
            if key.startswith("results/") or key.startswith("intermediate/"):
                outputs.append({"path":str(path), "bytes":len(content),
                                "sha256":hashlib.sha256(content).hexdigest()})
        results = base/"results"
        results.mkdir(parents=True, exist_ok=True)
        (results/"receipt.json").write_text(json.dumps({"status":"completed", "outputs":outputs}),
                                             encoding="utf-8")

    def files(self, svg):
        return {
            "results/markers.tsv":b"gene\tscore\nG1\t2.5\n",
            "results/component.h5ad":b"\x89HDF\r\n\x1a\nscientific-object",
            "results/markers.png":b"\x89PNG\r\n\x1a\nfigure-pixels",
            "results/markers.svg":svg,
            "results/summary.json":b'{"clusters": 2}\n',
            "intermediate/capture-001/cells.tsv":b"cell\tcluster\nC1\t0\n",
        }

    def compare(self, replay_files):
        self.write_run(self.original, self.files(b"<svg><dc:date>original</dc:date><g id=\"a\"/></svg>"))
        self.write_run(self.replay, replay_files)
        report = replay_run.compare_replay(self.original/"results", self.replay)
        written = json.loads((self.replay/"replay-comparison.json").read_text(encoding="utf-8"))
        self.assertEqual(report, written)
        return report, {row["artifact"]:row for row in report["artifacts"]}

    def test_normal_replay_separates_core_identity_from_svg_metadata(self):
        report, rows = self.compare(self.files(b"<svg><dc:date>replay</dc:date><g id=\"b\"/></svg>"))

        self.assertTrue(report["core_scientific_outputs_identical"])
        self.assertFalse(report["all_outputs_byte_identical"])
        self.assertEqual(rows["results/markers.tsv"]["conclusion"], "byte_identical")
        self.assertEqual(rows["results/component.h5ad"]["conclusion"], "byte_identical")
        self.assertEqual(rows["results/markers.png"]["conclusion"], "byte_identical")
        self.assertEqual(rows["results/markers.svg"]["conclusion"], "nondeterministic_metadata_or_ids")
        self.assertEqual(rows["results/markers.tsv"]["comparison_method"], "bytes_and_sha256")
        self.assertEqual(rows["results/markers.tsv"]["original_bytes"], len(self.files(b"")["results/markers.tsv"]))
        expected = hashlib.sha256(self.files(b"")["results/markers.tsv"]).hexdigest()
        self.assertEqual(rows["results/markers.tsv"]["original_sha256"], expected)
        self.assertEqual(rows["results/markers.tsv"]["replay_sha256"], expected)
        self.assertEqual(rows["results/markers.tsv"]["original_path"],
                         str(self.original/"results"/"markers.tsv"))
        self.assertEqual(rows["results/markers.tsv"]["replay_path"],
                         str(self.replay/"results"/"markers.tsv"))
        self.assertEqual({row["artifact"] for row in report["uncompared"]},
                         {"results/receipt.json", "replay-comparison.json"})

    def test_table_drift_fails_core_and_all_output_identity(self):
        files = self.files(b"<svg><dc:date>original</dc:date><g id=\"a\"/></svg>")
        files["results/markers.tsv"] = b"gene\tscore\nG1\t9.5\n"
        report, rows = self.compare(files)

        self.assertFalse(report["core_scientific_outputs_identical"])
        self.assertFalse(report["all_outputs_byte_identical"])
        self.assertEqual(rows["results/markers.tsv"]["conclusion"], "byte_different")
        self.assertNotEqual(rows["results/markers.tsv"]["original_sha256"],
                            rows["results/markers.tsv"]["replay_sha256"])

    def test_figure_drift_fails_core_and_all_output_identity(self):
        files = self.files(b"<svg><dc:date>original</dc:date><g id=\"a\"/></svg>")
        files["results/markers.png"] = b"\x89PNG\r\n\x1a\nDIFFERENT-PIXELS"
        report, rows = self.compare(files)

        self.assertFalse(report["core_scientific_outputs_identical"])
        self.assertFalse(report["all_outputs_byte_identical"])
        self.assertEqual(rows["results/markers.png"]["conclusion"], "byte_different")
        self.assertTrue(rows["results/markers.png"]["core_scientific_output"])


if __name__ == "__main__":
    unittest.main()
