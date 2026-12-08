import json
import gzip
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from backend import star_gene_ids
from backend import star_gtf


class StarGeneIDTests(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.gtf = self.root / "genes.gtf"
        self.table = self.root / "geneInfo.tab"

    def test_exact_axis_uses_only_exons_and_preserves_quoted_values(self):
        self.gtf.write_bytes(
            b'chr1\tt\texon\t10\t20\t.\t+\t.\tgene_id "A;1"; transcript_id "t1";\n'
            b'chr1\tt\texon\t30\t40\t.\t+\t.\tnote "ignore; gene_id in note"; gene_id "B  C";\n'
            b'chr1\tt\tgene\t50\t60\t.\t+\t.\tgene_id "other";\n'
        )
        self.table.write_bytes(b"2\nA;1\tA1\tgene\nB  C\tBC\tgene\n")
        report = star_gene_ids.audit_build(self.gtf, self.root, "source-sha")
        identity = {"gtf_sha256": "source-sha", "gene_id_audit": report}
        star_gene_ids.validate_published(self.root, identity)
        self.table.write_bytes(b"2\nA;1\tA1\tgene\nwrong\tBC\tgene\n")
        with self.assertRaisesRegex(ValueError, "指纹"):
            star_gene_ids.validate_published(self.root, identity)
        with self.assertRaisesRegex(ValueError, "缺少 1 个，额外 1 个"):
            star_gene_ids.audit_build(self.gtf, self.root, "source-sha")
        failure = json.loads((self.root / star_gene_ids.AUDIT).read_bytes())
        self.assertEqual((failure["missing"], failure["unexpected"]), (["B  C"], ["wrong"]))
        with self.assertRaisesRegex(ValueError, "未通过"):
            star_gene_ids.validate_published(self.root, {})

    def test_old_candidate_requires_the_exact_pinned_set_after_detaching(self):
        self.table.write_bytes(b"2\nACX1\tACX1\tt\nRNA\tRNA\tt\n")
        with self.assertRaisesRegex(ValueError, "完整基因 ID"):
            star_gene_ids.validate_published(self.root, {"reference_id": "gma-v40-rs202501"})
        self.table.write_bytes(b"2\nA\tA\tt\nA\tA\tt\n")
        with self.assertRaisesRegex(ValueError, "唯一性"):
            star_gene_ids.table_ids(self.table)

    def test_legacy_input_path_must_still_have_its_frozen_bytes(self):
        archived = self.root / "input.gtf.gz"
        archived.write_bytes(gzip.compress(b'chr1\tt\texon\t1\t4\t.\t+\t.\tgene_id "A;1";\n'))
        legacy = {"sources": {"gtf": {"path": str(archived), "source_sha256": star_gene_ids.file_hash(archived)}}}
        self.table.write_bytes(b"1\nA\tA\tgene\n")
        with self.assertRaisesRegex(ValueError, "旧版"):
            star_gene_ids.validate_published(self.root, legacy)
        archived.write_bytes(b"an unrelated file with the same name")
        star_gene_ids.validate_published(self.root, legacy)

    def test_opt_in_preparation_round_trips_reserved_ids_without_changing_other_attributes(self):
        self.gtf.write_bytes(b'# original header\r\n'
            b'c\ts\texon\t1\t10\t.\t+\t.\tnote "A;1"; gene_id "A;1"; transcript_id "t1";\r\n'
            b'c\ts\texon\t11\t20\t.\t+\t.\tgene_id "PSWID_413b31"; transcript_id "t2";\r\n'
            b'c\ts\tgene\t24\t28\t.\t+\t.\tgene_id "gene only";')
        encoded = self.root/"safe.gtf"
        original_sha = star_gene_ids.file_hash(self.gtf)
        mapping,parents = star_gtf.prepare(self.gtf,encoded,original_sha,"a"*64)
        self.assertIn(b'note "A;1"; gene_id "PSWID_413b31";',encoded.read_bytes())
        self.assertEqual(mapping["inverse_gtf_sha256"],original_sha)
        keys=list(mapping["axis"])
        self.assertEqual([mapping["axis"][k]["original"] for k in keys],["A;1","PSWID_413b31"])
        self.assertEqual(len(mapping["non_exon_only"]),1)
        self.table.write_text("2\n"+"".join(f"{k}\t{k}\tgene\n" for k in keys))
        tx=self.root/"transcriptInfo.tab"
        tx.write_bytes(b"2\nt1\t1\nt2\t0\n")
        with self.assertRaisesRegex(ValueError,"归属"):
            star_gtf.verify_transcripts(self.root,mapping,parents)
        tx.write_bytes(b"2\nt1\t0\nt2\t1\n")
        result=star_gtf.verify_transcripts(self.root,mapping,parents)
        self.assertEqual((result["transcripts"],result["encoded_exon_genes"]),(2,2))
        from backend.genome_sources import record_candidate_index
        from backend.starsolo import index_identity
        audit=star_gene_ids.audit_build(encoded,self.root,mapping["prepared_gtf_sha256"])
        source={"fasta":{"source_sha256":"a"*64,"uncompressed_sha256":"a"*64},
                "gtf":{"source_sha256":original_sha,"uncompressed_sha256":original_sha}}
        receipt=dict(reference_dir=str(self.root),sources=source,gtf_sha256=mapping["prepared_gtf_sha256"],
                     fasta_sha256="a"*64,gene_id_audit=audit,gene_id_preparation=result)
        from backend.storage import write_json
        from backend.star_projection import bind
        write_json(self.root/"index-source.json",receipt)
        custom = bind(self.root/star_gtf.MAP_FILE,self.root,index_identity(self.root))
        self.assertEqual(custom.index_digests["source_gtf_sha256"],original_sha)
        self.assertNotIn("reference_id",custom.index_digests)
        row=dict(id="test-plant",species="Plant",assembly="v1",release="r1",accession="test",
                 fasta_sha256="a"*64,gtf_sha256=original_sha)
        with patch("backend.genome_sources.candidates",return_value=[row]):
            record_candidate_index(row,receipt)
            self.assertEqual(index_identity(self.root)["projection_source_gtf_sha256"],original_sha)
            tx.write_bytes(b"2\nt1\t1\nt2\t0\n")
            with self.assertRaisesRegex(ValueError,"转录本"):
                index_identity(self.root)

    def test_opt_in_refuses_transcripts_with_unrepresentable_or_multiple_parents(self):
        for rows in ([('a','ambiguous'),('b','ambiguous')],[('a','unsafe;tx')]):
            with self.subTest(rows=rows):
                self.gtf.write_text("".join(f'c\ts\texon\t1\t3\t.\t+\t.\tgene_id "{g}"; transcript_id "{t}";\n'
                                            for g,t in rows))
                with self.assertRaisesRegex(ValueError,"转录本"):
                    star_gtf.prepare(self.gtf,self.root/(rows[0][1]+".gtf"),star_gene_ids.file_hash(self.gtf),"a"*64)


if __name__ == "__main__":
    unittest.main()
