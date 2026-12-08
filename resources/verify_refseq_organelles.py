"""Reproduce the bundled RefSeq QC tables from pinned NCBI assembly reports and GTFs.

Run this script directly to verify all tables. Use --source-dir for offline verification
with the original files saved under their NCBI download filenames.
"""
import argparse
from collections import defaultdict
import gzip
import hashlib
import json
from pathlib import Path
import re
import shutil
import tempfile
from urllib.request import urlopen

ROOT = Path(__file__).resolve().parent
LOCATION = {"Mitochondrion": "mitochondrial", "Chloroplast": "plastid", "Plastid": "plastid"}
GENE_ID = re.compile(r'(?:^|;\s*)gene_id "([^"]+)"(?:;|$)')


def derive(report, gtf, accession):
    """Map exon gene_id values to compartments and exclude names used elsewhere."""
    contigs = {}
    with report.open(encoding="utf8") as stream:
        for line in stream:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\r\n").split("\t")
            if fields[3] in LOCATION and fields[1] == "assembled-molecule":
                contigs[fields[6]] = LOCATION[fields[3]]
    if not contigs or "na" in contigs:
        raise ValueError(f"Missing organelle sequence accession in {report.name}")
    genes = defaultdict(set)
    declared = set()
    exons = defaultdict(set)
    build = None
    with gzip.open(gtf, "rt", encoding="utf8") as stream:
        for line in stream:
            if line.startswith("#"):
                if line.startswith("#!genome-build-accession "):
                    build = line.strip().split("NCBI_Assembly:")[-1]
                continue
            seq, _, feature, _, _, _, _, _, attrs = line.split("\t", 8)
            if feature not in ("gene", "pseudogene", "exon"):
                continue
            match = GENE_ID.search(attrs)
            if not match:
                raise ValueError(f"Missing gene_id on {feature} in {gtf.name}")
            gene = match.group(1)
            group = contigs.get(seq, "other")
            genes[gene].add(group)
            if feature in ("gene", "pseudogene") and seq in contigs:
                declared.add(gene)
            elif feature == "exon" and seq in contigs:
                exons[gene].add(group)
    if build != accession:
        raise ValueError(f"Unexpected GTF assembly {build}")
    ambiguous = sorted(gene for gene in exons if len(genes[gene]) > 1)
    unassigned = sorted(gene for gene in exons if gene not in declared or gene.startswith("unassigned_gene_"))
    excluded = set(ambiguous).union(unassigned)
    groups = {gene: next(iter(locations)) for gene, locations in exons.items() if gene not in excluded}
    if set(groups.values()) != set(contigs.values()):
        raise ValueError(f"An annotated organelle has no unambiguous exon IDs in {gtf.name}")
    counts = {group: sum(value == group for value in groups.values()) for group in ("mitochondrial", "plastid")}
    table = "gene_id\tcompartment\n" + "".join(f"{gene}\t{groups[gene]}\n" for gene in sorted(groups))
    return table.encode("utf8"), counts, contigs, ambiguous, unassigned


def verify(entry, source_dir, download):
    files = {}
    for src in entry["sources"]:
        path = source_dir / src["file"]
        if download:
            with urlopen(src["url"], timeout=120) as stream, path.open("wb") as dest:
                shutil.copyfileobj(stream, dest)
        with path.open("rb") as stream:
            digest = hashlib.file_digest(stream, "sha256").hexdigest()
        if digest != src["sha256"] or path.stat().st_size != src["bytes"]:
            raise ValueError(f"Source fingerprint mismatch: {path.name}")
        files[src["role"]] = path
    table, counts, contigs, ambiguous, unassigned = derive(files["assembly_report"], files["genomic_gtf"], entry["accession"])
    if (counts != entry["counts"] or contigs != entry["compartment_contigs"]
            or ambiguous != entry["excluded_ambiguous_ids"] or unassigned != entry["excluded_unassigned_ids"]
            or table != (ROOT / entry["file"]).read_bytes()
            or hashlib.sha256(table).hexdigest() != entry["sha256"]):
        raise ValueError(f"Rebuilt table or metadata differs for {entry['id']}")
    return counts


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-dir", type=Path, help="Directory containing the original NCBI assembly reports and GTFs")
    args = parser.parse_args()
    entries = json.loads((ROOT / "refseq-organelles.json").read_text(encoding="utf8"))
    with tempfile.TemporaryDirectory() as temp:
        for entry in entries:
            counts = verify(entry, args.source_dir or Path(temp), args.source_dir is None)
            print(entry["id"], counts)
