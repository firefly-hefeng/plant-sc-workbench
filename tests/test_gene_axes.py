import gzip
import hashlib
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import h5py
from backend import gene_axes


class GeneAxisComparisonTests(unittest.TestCase):
    def test_match_is_exact_preserves_duplicates_and_ignores_other_feature_types(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            gtf = root / "researcher.gtf.gz"
            content = (b'c\ts\texon\t1\t3\t.\t+\t.\tgene_id "X;1"; transcript_id "t";\n'
                       b'c\ts\texon\t5\t8\t.\t+\t.\tgene_id "Y.2"; transcript_id "u";\n'
                       b'c\ts\tgene\t1\t9\t.\t+\t.\tgene_id "absent";\n')
            gtf.write_bytes(gzip.compress(content))
            matrix = root / "capture.h5"
            with h5py.File(matrix, "w") as handle:
                group = handle.create_group("matrix/features")
                group["id"] = [b"Y", b"X;1", b"X;1", b"Y.2"]
                group["feature_type"] = [b"Gene Expression"] * 3 + [b"Antibody Capture"]
            lib = {"id": "capture", "path": matrix}
            result = gene_axes.compare([lib], gtf=gtf)
            row, = result["libraries"]
            self.assertEqual([row[k] for k in ("matrix_genes", "reference_genes", "matched", "duplicate_rows")], [2, 2, 1, 1])
            self.assertEqual(row["matrix_only_examples"], ["Y"])
            self.assertEqual(row["reference_only_examples"], ["Y.2"])
            self.assertEqual(row["ordered_ids_sha256"], hashlib.sha256(b"Y\nX;1\nX;1\n").hexdigest())
            with self.assertRaisesRegex(ValueError, "请选择一个"):
                gene_axes.compare([lib], candidate="selected", gtf=gtf)
            with h5py.File(matrix, "a") as handle:
                del handle["matrix/features/feature_type"]
                handle["matrix/features/feature_type"] = [b"Antibody Capture"] * 4
            with self.assertRaisesRegex(ValueError, "缺少"):
                gene_axes.compare([lib], gtf=gtf)

    def test_all_installed_sets_round_trip_and_wrong_release_is_rejected(self):
        releases = gene_axes.catalog()
        self.assertIn("ptr-v4-ensembl63", {r["id"] for r in releases})
        for r in releases:
            ids, receipt = gene_axes.reference_ids(r["id"], None)
            self.assertEqual(len(ids), receipt["exon_genes"])
        with patch.object(gene_axes, "candidates", return_value=[{**s, "gtf_sha256": "0"*64} for s in gene_axes.candidates()]):
            with self.assertRaisesRegex(ValueError, "版本"):
                gene_axes.catalog()
