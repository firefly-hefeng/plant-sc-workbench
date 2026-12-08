import gzip
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from backend import star_projection, starsolo


class ProjectionTests(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.index = self.root / "index"
        self.index.mkdir()
        self.ids = ["A", "PSWID_413b31", "PSWID_50535749445f343133623331"]
        self.names = ["A", self.ids[1], "control"]
        self.original = ["A", "A;1", "PSWID_413b31"]
        table = "3\n" + "".join(f"{key}\t{name}\tMissingGeneType\n" for key, name in zip(self.ids, self.names))
        (self.index / "geneInfo.tab").write_text(table, encoding="utf8")
        gene_hash = hashlib.sha256((self.index / "geneInfo.tab").read_bytes()).hexdigest()
        audit = dict(status="passed", gene_info_sha256=gene_hash, gtf_sha256="b" * 64)
        (self.index / "gene-id-audit.json").write_text(json.dumps(audit))
        self.identity = dict(fasta_sha256="a" * 64, gtf_sha256="b" * 64, gene_id_audit=audit)
        self.meta = dict(schema=star_projection.SCHEMA, fasta_sha256="a"*64, prepared_gtf_sha256="b"*64,
                         source_gtf_sha256="c"*64, inverse_gtf_sha256="c"*64,
                         axis={k:dict(original=g, source_name=n) for k,g,n in
                               zip(self.ids, self.original, [None, None, "control"])})
        self.map = self.root / "gene-id-map.json"
        self.map.write_text(json.dumps(self.meta))
        self.native = self.root / "native"
        self.out = self.root / "published"
        self.mex = {"features.tsv":"".join(f"{g}\t{n}\tGene Expression\n" for g,n in zip(self.ids, self.names)).encode(),
                    "barcodes.tsv":b"C1\n", "matrix.mtx":b"%%MatrixMarket matrix coordinate integer general\n%\n3 1 1\n2 1 7\n"}

    def add_level(self, level, files=None, compressed=False):
        folder = self.native / level
        folder.mkdir(parents=True)
        for name, data in (files or self.mex).items():
            path = folder / (name + ".gz" if compressed else name)
            path.write_bytes(gzip.compress(data) if compressed else data)

    def bind(self, expected=None):
        return star_projection.bind(self.map, self.index, self.identity, expected)

    def test_both_levels_match_plain_and_compressed_inputs(self):
        self.add_level("raw")
        self.add_level("filtered", compressed=True)
        rec = star_projection.publish(self.native, self.out, self.bind())
        self.assertEqual(Path(rec["archived_map"]).read_bytes(), self.map.read_bytes())
        for level in ("raw", "filtered"):
            for name in ("matrix.mtx", "barcodes.tsv"):
                self.assertEqual(gzip.decompress((self.out/level/(name+".gz")).read_bytes()), self.mex[name])
            restored = gzip.decompress((self.out/level/"features.tsv.gz").read_bytes()).decode().splitlines()
            self.assertEqual([r.split("\t")[:2] for r in restored], [["A","A"],["A;1","A;1"],["PSWID_413b31","control"]])

    def test_absent_filtered_and_incomplete_filtered(self):
        self.add_level("raw")
        self.add_level("filtered", {"barcodes.tsv":b"C1\n"})
        with self.assertRaisesRegex(ValueError, "缺失"):
            star_projection.publish(self.native, self.out, self.bind())
        self.assertFalse(self.out.exists())
        (self.native/"filtered"/"barcodes.tsv").unlink()
        receipt = star_projection.publish(self.native, self.out, self.bind())
        self.assertIsNone(receipt["levels"]["filtered"])
        self.assertFalse((self.out/"filtered").exists())

    def test_reject_order_unknown_id_and_wrong_dimensions_atomically(self):
        self.add_level("raw")
        self.add_level("filtered")
        rows = self.mex["features.tsv"].splitlines(keepends=True)
        for name, data in (("features.tsv", b"".join(reversed(rows))),
                           ("features.tsv", b"".join(rows).replace(b"PSWID_413b31", b"unknown")),
                           ("matrix.mtx", self.mex["matrix.mtx"].replace(b"3 1 1", b"4 1 1")),
                           ("barcodes.tsv", b"C1\nC2\n")):
            with self.subTest(name=name, prefix=data[:16]):
                (self.native/"filtered"/name).write_bytes(data)
                with self.assertRaises(ValueError):
                    star_projection.publish(self.native, self.out, self.bind())
                self.assertFalse(self.out.exists())
                (self.native/"filtered"/name).write_bytes(self.mex[name])

    def test_reject_hash_changes_invalid_inverse_canonical_aliases_and_duplicate_keys(self):
        accepted = self.bind().sha256
        for key, invalid in (("schema","v2"),("fasta_sha256","d"*64),("prepared_gtf_sha256","e"*64),
                             ("inverse_gtf_sha256","f"*64),("axis",{**self.meta["axis"], "X":{"original":"A","source_name":None}}),
                             ("non_exon_only", {"A":{"original":"A","source_name":None}})):
            with self.subTest(key=key):
                self.map.write_text(json.dumps({**self.meta, key:invalid}))
                with self.assertRaises(ValueError):
                    self.bind()
        self.map.write_text(json.dumps(self.meta, indent=2))
        with self.assertRaisesRegex(ValueError, "提交时"):
            self.bind(accepted)
        self.map.write_text('{"schema":"PSWID-hex-v1-study","axis":{},"axis":{}}')
        with self.assertRaisesRegex(ValueError, "重复"):
            self.bind()
        self.map.write_text(json.dumps(self.meta))
        (self.index/"geneInfo.tab").write_bytes((self.index/"geneInfo.tab").read_bytes()+b" ")
        with self.assertRaisesRegex(ValueError, "geneInfo"):
            self.bind()

    def test_full_index_map_must_reproduce_original_study_bytes(self):
        original = {key: value for key, value in self.meta.items() if key != "fasta_sha256"}
        original["non_exon_only"] = {"NonExon": {"original": "NonExon", "source_name": None}}
        canonical = json.dumps(original, ensure_ascii=False, indent=2) + "\n"
        for eol in ("\n", "\r\n"):
            original_sha = hashlib.sha256(canonical.replace("\n", eol).encode()).hexdigest()
            full = dict(original, fasta_sha256=self.meta["fasta_sha256"], original_map_sha256=original_sha)
            self.map.write_text(json.dumps(full))
            self.assertEqual(len(self.bind().features), 3)
            full["non_exon_only"] = {}
            self.map.write_text(json.dumps(full))
            with self.assertRaisesRegex(ValueError, "原始映射指纹"):
                self.bind()

    def test_registered_projection_uses_source_pair_and_original_gtf(self):
        rid = "gma-v40-rs202501"
        pair = (self.identity["fasta_sha256"], self.identity["gtf_sha256"])
        pinned = (rid, self.meta["source_gtf_sha256"], self.identity["gene_id_audit"]["gene_info_sha256"])
        manifest = self.index / "index-source.json"
        manifest.write_text(json.dumps(self.identity))
        spec = dict(action="quantify", libraries=[dict(kind="fastq")],
                    params=dict(quantifier="starsolo", star_index=str(self.index)))
        with patch.dict(starsolo.PROJECTED_SOURCES, {pair: pinned}):
            identity = starsolo.index_identity(self.index)
            self.assertEqual(identity["reference_id"], rid)
            self.assertEqual(star_projection.bind(self.map, self.index, identity).index_digests["reference_id"], rid)
            for selected in ("ath-tair10-62", "gma-v21-ensembl52"):
                issue = starsolo.builtin_index_issue(dict(spec, reference={"id": selected, "species": "plant"}))
                self.assertIn(selected, issue)
                self.assertIn(rid, issue)
            for selected in ({"id":rid, "species":"Glycine max"}, {"id":"none"}):
                self.assertIsNone(starsolo.builtin_index_issue(dict(spec, reference=selected)))
            for wrong in ({"reference_id":"gma-v21-ensembl52"},
                          {"source_gtf_sha256":"d"*64, "inverse_gtf_sha256":"d"*64}):
                self.map.write_text(json.dumps({**self.meta, **wrong}))
                with self.assertRaisesRegex(ValueError, "参考组装"):
                    star_projection.bind(self.map, self.index, identity)
            manifest.write_text(json.dumps({**self.identity, "reference_id":"gma-v21-ensembl52"}))
            with self.assertRaisesRegex(ValueError, "来源指纹"):
                starsolo.index_identity(self.index)
            # An unknown user-supplied genome must not gain this status from an asserted original GTF.
            manifest.write_text(json.dumps({**self.identity, "fasta_sha256":"f"*64,
                                            "projection_source_gtf_sha256":self.meta["source_gtf_sha256"]}))
            self.assertNotIn("projection_source_gtf_sha256", starsolo.index_identity(self.index))
