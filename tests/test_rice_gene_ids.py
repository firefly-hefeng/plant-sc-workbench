import csv
import gzip
from pathlib import Path
import tempfile
import unittest

from resources.lookup_rice_gene_ids import compare, load_lookup, lookup_rows


class RiceGeneIdTests(unittest.TestCase):
    def test_only_reciprocal_gene_pairs_receive_targets(self):
        manifest, rap = load_lookup("rap")
        _, msu = load_lookup("msu")
        self.assertEqual(manifest["source_transcript_rows"], 40103)
        unique = {gene: target for gene, (status, target, _) in rap.items() if status == "reciprocal_unique"}
        self.assertEqual(len(unique), 31003)
        for gene, target in unique.items():
            self.assertEqual(msu[target], ("reciprocal_unique", gene, gene))
        self.assertEqual(rap["Os01g0102850"], ("no_published_partner", "", ""))
        self.assertEqual(rap["Os01g0108400"][:2], ("ambiguous", ""))
        self.assertTrue(all(not target for data in (msu, rap) for status, target, _ in data.values()
                            if status != "reciprocal_unique"))
        results = list(lookup_rows([["LOC_Os01g01010.1"], ["LOC_Os01g01010"]], msu))
        self.assertEqual([r[2] for r in results], ["not_in_resource", "reciprocal_unique"])

    def test_mex_types_order_duplicates_and_existing_results(self):
        with tempfile.TemporaryDirectory() as directory:
            source = Path(directory) / "features.tsv.gz"
            output = Path(directory) / "result.tsv"
            with gzip.open(source, "wt", encoding="utf-8") as file:
                file.write("Os01g0100100\tA\tGene Expression\nOs01g0100100\tB\tAntibody Capture\n"
                           "Os01g0100100\tC\tGene Expression\nunknown\tD\tGene Expression\n")
            result = compare(source, output, "rap")
            self.assertEqual(result["status_counts"], {"reciprocal_unique":2, "not_gene_expression":1,
                                                       "not_in_resource":1})
            with output.open(encoding="utf-8", newline="") as handle:
                rows = list(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual([row["input_row"] for row in rows], ["1","2","3","4"])
            self.assertEqual([row["target_gene_id"] for row in rows], ["LOC_Os01g01010","","LOC_Os01g01010",""])
            before = output.read_bytes()
            with self.assertRaises(FileExistsError):
                compare(source, output, "msu")
            self.assertEqual(output.read_bytes(), before)
            with self.assertRaises(ValueError):
                list(lookup_rows([["broken"] * 4], {}))
