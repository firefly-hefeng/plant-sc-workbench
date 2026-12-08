import gzip
import tempfile
import unittest
from pathlib import Path

from backend.mex_delivery import publish


class MEXDelivery(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.native = self.root / "Solo.out" / "Gene"
        self.destination = self.root / "feature-barcode-matrices"
        self.files = {"matrix.mtx": b"%%MatrixMarket matrix coordinate integer general\n%\n1 1 1\n1 1 2\n",
                      "features.tsv": b"AT1G00001\tGENE1\tGene Expression\n",
                      "barcodes.tsv": b"AAAC"}
        self.make("raw", self.files)

    def make(self, name, contents, gz=False):
        target = self.native / name
        target.mkdir(parents=True)
        for filename, data in contents.items():
            path = target / (filename + ".gz" if gz else filename)
            path.write_bytes(gzip.compress(data) if gz else data)

    def test_byte_identical_for_compressed_or_plain_engines(self):
        self.make("filtered", self.files, gz=True)
        levels = publish(self.native, self.destination)
        for level in ("raw","filtered"):
            for name,data in self.files.items():
                self.assertEqual(gzip.decompress((self.destination / level / (name+".gz")).read_bytes()), data)
            self.assertEqual(levels[level]["barcodes"], 1)
            self.assertEqual(Path(levels[level]["native"]), self.native / level)

    def test_absent_filtered(self):
        self.assertIsNone(publish(self.native, self.destination)["filtered"])

    def test_zero_barcode_filtered(self):
        self.make("filtered", {**self.files, "barcodes.tsv": b"", "matrix.mtx":
                  b"%%MatrixMarket matrix coordinate integer general\n1 0 0\n"})
        self.assertEqual(publish(self.native,self.destination)["filtered"]["barcodes"],0)

    def test_partial_or_inconsistent_axes_do_not_publish(self):
        self.make("filtered", {"matrix.mtx": self.files["matrix.mtx"]})
        with self.assertRaises(ValueError):
            publish(self.native,self.destination)
        self.assertFalse(self.destination.exists())
        (self.native / "filtered/barcodes.tsv").write_bytes(b"A\nB\n")
        (self.native / "filtered/features.tsv").write_bytes(self.files["features.tsv"])
        with self.assertRaises(ValueError):
            publish(self.native,self.destination)
        self.assertFalse(self.destination.exists())
