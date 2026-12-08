"""Rebuild the compact exon-ID list from a registered release's original GTF."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from backend.gene_axes import canonical
from backend.genome_sources import archive_fingerprint, candidates
from backend.star_gene_ids import exon_ids


def build(row, source, folder):
    algorithm, expected = archive_fingerprint(row, "gtf")
    with source.open("rb") as stream:
        archive_sha = hashlib.file_digest(stream, "sha256").hexdigest()
        stream.seek(0)
        fingerprint = archive_sha if algorithm == "sha256" else hashlib.file_digest(stream, algorithm).hexdigest()
    if fingerprint != expected:
        raise ValueError(f"{row['id']} 的 GTF 原件与登记版本不符。")
    ids = {value.decode("utf8") for value in exon_ids(source)}
    data = canonical(ids)
    folder.mkdir(exist_ok=True, parents=True)
    dest = folder / (row["id"] + ".txt.gz")
    with TemporaryDirectory(dir=folder) as temporary:
        staged = Path(temporary) / dest.name
        with staged.open("wb") as handle, gzip.GzipFile(filename="", fileobj=handle, mode="wb", mtime=0) as archive:
            archive.write(data)
        if gzip.decompress(staged.read_bytes()) != data:
            raise ValueError("保存后的基因清单与原始集合不符。")
        with source.open("rb") as stream:
            if hashlib.file_digest(stream, "sha256").hexdigest() != archive_sha:
                raise ValueError("生成清单期间 GTF 原件发生更改。")
        staged.replace(dest)
    return {"id": row["id"], "exon_genes": len(ids), "axis_sha256": hashlib.sha256(data).hexdigest(),
            "source_sha256": archive_sha, "source_" + algorithm: fingerprint}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("candidate")
    parser.add_argument("gtf", type=Path)
    parser.add_argument("folder", type=Path)
    args = parser.parse_args()
    row = next(row for row in candidates() if row["id"] == args.candidate)
    print(json.dumps(build(row, args.gtf, args.folder), indent=2))
