"""Build and verify assembly-specific Ensembl Plants STAR references."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import gzip
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
from urllib.request import Request, urlopen
from time import sleep

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from backend.starsolo import ASSETS, SOURCE_HASHES, index_assets, linux_path, validate_index

RICE = (
    ("fasta/oryza_sativa/dna/", "Oryza_sativa.IRGSP-1.0.dna.toplevel.fa.gz", "10670", 112043,
     "abe7b2ecd9eb545f106886063c79a7b39a764e4394a36688da4621c3a00158b2"),
    ("gtf/oryza_sativa/", "Oryza_sativa.IRGSP-1.0.62.gtf.gz", "54767", 8404,
     "102f6c15e9652866c93e32c61b0568418449519b7b3b454ababcb1cd46be6bb6"),
)
MAIZE = (
    ("fasta/zea_mays/dna/", "Zea_mays.B73_RefGen_v4.dna.toplevel.fa.gz", "55447", 616573,
     "44efbdce055e03cd55432748efa74cf7606c320cc9a67124e7d3ca39fc517447"),
    ("gtf/zea_mays/", "Zea_mays.B73_RefGen_v4.48.gtf.gz", "58678", 28882,
     "3f3c3b344a3a83bc2d637f647781846c87486daf68b119a3ab313f565cca376a"),
)
REFERENCES = {"osa-irgsp1-62": (62,"Oryza sativa","IRGSP-1.0",RICE),
              "zma-b73v4-48": (48,"Zea mays","B73_RefGen_v4",MAIZE)}


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def download_ranges(url, target, size):
    """Bound each transfer when the release server delays streaming large files."""
    block = 8 * 1024 * 1024
    with tempfile.TemporaryDirectory(dir=target.parent) as tmp:
        folder = Path(tmp)
        def fetch_piece(start):
            end = min(start + block, size) - 1
            piece = folder / str(start)
            for attempt in range(3):
                try:
                    request = Request(f"{url}?part={start}", headers={"Range":f"bytes={start}-{end}"})
                    with urlopen(request, timeout=90) as response:
                        if response.status!=206 or response.headers.get("Content-Range")!=f"bytes {start}-{end}/{size}":
                            raise ValueError("Server did not honor the requested byte range")
                        with piece.open("wb") as output:
                            shutil.copyfileobj(response,output,1024*1024)
                    if piece.stat().st_size != end-start+1:
                        raise OSError("Incomplete release file range")
                    return piece
                except OSError:
                    if attempt==2:
                        raise
                    sleep(2**attempt)
        with ThreadPoolExecutor(6) as pool:
            pieces = list(pool.map(fetch_piece, range(0,size,block)))
        with target.open("xb") as output:
            for piece in pieces:
                with piece.open("rb") as source:
                    shutil.copyfileobj(source,output,1024*1024)


def fetch(parent, staging, base, record, expected_plain_sha):
    directory, name, checksum, blocks, compressed_sha = record
    url = base + directory + name
    target = parent / name
    candidate = target if target.exists() else staging / name
    if not candidate.exists() and name=="Zea_mays.B73_RefGen_v4.dna.toplevel.fa.gz":
        download_ranges(url,candidate,631370070)
    elif not candidate.exists():
        with urlopen(url, timeout=180) as src, candidate.open("xb") as dest:
            shutil.copyfileobj(src, dest, 1024 * 1024)
    cmd = ["sum", "-r", linux_path(candidate)]
    if os.name == "nt":
        cmd = ["wsl.exe", "-e", *cmd]
    observed = subprocess.check_output(cmd, text=True).split()
    actual_sha = digest(candidate)
    if (int(observed[0]), int(observed[1])) != (int(checksum), blocks) or actual_sha!=compressed_sha:
        raise ValueError(f"Ensembl release checksum mismatch: {name}")
    if candidate != target:
        candidate.rename(target)
    plain = target.with_suffix("")
    expanded = plain if plain.is_file() else staging / plain.name
    if not expanded.exists():
        with gzip.open(target, "rb") as src, expanded.open("xb") as dest:
            shutil.copyfileobj(src, dest, 1024 * 1024)
    plain_sha = digest(expanded)
    if plain_sha != expected_plain_sha:
        raise ValueError(f"Uncompressed release differs from the verified source: {plain}")
    if expanded != plain:
        expanded.rename(plain)
    return {"url": url, "release_checksums": base+directory+"CHECKSUMS", "sum_bsd": checksum, "blocks": blocks,
            "compressed_sha256": actual_sha, "uncompressed_sha256": plain_sha, "path": str(plain)}


def prepare(rid, threads, memory):
    release,species,assembly,sources = REFERENCES[rid]
    base = f"https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/release-{release}/"
    parent = ASSETS / rid
    parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=parent) as tmp:
        staging = Path(tmp)
        with ThreadPoolExecutor(2) as pool:
            resources = list(pool.map(lambda source,sha: fetch(parent, staging, base, source, sha),
                                      sources, SOURCE_HASHES[rid]))
        fasta, gtf = [Path(item["path"]) for item in resources]
        with fasta.open(encoding="ascii") as stream:
            names = {line[1:].split()[0] for line in stream if line.startswith(">")}
        with gtf.open(encoding="utf8") as stream:
            annotated = {row.split("\t", 1)[0] for row in stream if not row.startswith("#") and "\texon\t" in row}
        if not ({"Mt", "Pt"} <= annotated <= names):
            raise ValueError("FASTA/GTF organelles or exon contigs disagree")
        target = parent / "index"
        required = ("Genome", "SA", "SAindex", "genomeParameters.txt", "index-source.json", "chrName.txt")
        if target.exists():
            if not all((target / key).is_file() for key in required):
                raise ValueError("Existing index is incomplete")
            info = json.loads((target/"index-source.json").read_bytes())
            if [info.get(k) for k in ("fasta_sha256","gtf_sha256")] != [r["uncompressed_sha256"] for r in resources]:
                raise ValueError("Existing index differs from verified release")
        else:
            built = staging / "index"
            info = index_assets(fasta, gtf, built, threads, memory)
            validate_index(built)
            if not names.issubset(set((built/"chrName.txt").read_text().splitlines())):
                raise ValueError("STAR chromosome axis failed readback")
            info.update(reference_dir=str(target), reference_id=rid, assembly=assembly, release=f"Ensembl Plants {release}",
                        species=species, source_files=resources, fasta_contigs=len(names), exon_contigs=len(annotated))
            (built/"index-source.json").write_text(json.dumps(info,ensure_ascii=False,indent=2),encoding="utf8")
            built.rename(target)
        print(json.dumps(info, ensure_ascii=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference",choices=list(REFERENCES))
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--memory-gb", type=int, help="STAR index build RAM in GB (maize 48, rice 16 by default)")
    options = parser.parse_args()
    memory = options.memory_gb if options.memory_gb is not None else (48 if options.reference=="zma-b73v4-48" else 16)
    if options.threads < 1 or memory < 1:
        parser.error("Threads and memory must be positive")
    prepare(options.reference, options.threads, memory)
