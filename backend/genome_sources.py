"""Prepare a frozen, versioned FASTA/GTF pair for a reference-build job."""
from hashlib import file_digest, new, sha256
from pathlib import Path
from shutil import disk_usage
from tempfile import TemporaryDirectory
from urllib.request import urlopen
import json

from .scheduler import file_owner
from .storage import ROOT, child, write_json


def candidates():
    return json.loads((ROOT / "resources" / "genome-candidates.json").read_text(encoding="utf-8"))


def archive_fingerprint(row, role):
    """Use the signed SHA-256 when available; historical RefSeq rows pin the publisher's MD5."""
    algorithm = "sha256" if f"{role}_sha256" in row else "md5"
    return algorithm, row[f"{role}_{algorithm}"]


def installed_archives(row):
    """Return a complete local release pair. The worker authenticates both files before use."""
    if not all(row.get(f"installed_{role}") for role in ("fasta", "gtf")):
        return {}
    base = ROOT / ".runtime" / "starsolo"
    relative = {role: Path(row[f"installed_{role}"]) for role in ("fasta", "gtf")}
    if any(p.anchor or ".." in p.parts for p in relative.values()):
        return {}
    # Installations can place an assembly on a data volume using a directory junction.
    paths = {role: base / p for role, p in relative.items()}
    try:
        return paths if all(p.is_file() and p.stat().st_size == row[f"{role}_bytes"]
                            for role, p in paths.items()) else {}
    except OSError:
        return {}


def bind_candidate(spec, project_path, shared_cache=None):
    params = spec["params"]
    choice = params.get("genome_candidate")
    if not choice:
        return
    if spec["action"] != "build_reference":
        raise ValueError("基因组来源候选适用于构建参考工具。")
    if params.get("fasta") or params.get("gtf"):
        raise ValueError("请选择一套登记来源，或提供自己的 FASTA 和 GTF 文件。")
    row = next((item for item in candidates() if item["id"] == choice), None)
    if row is None:
        raise ValueError("所选组装和注释版本未登记，请重新选择。")
    fingerprints = "".join(archive_fingerprint(row, role)[1] for role in ("fasta", "gtf"))
    version = sha256(fingerprints.encode("ascii")).hexdigest()[:20]
    cache = child(project_path, Path("references") / row["id"] / version)
    local = installed_archives(row) if not cache.is_dir() else {}
    if local:
        check_space(row, local["fasta"].parent, project_path,params.get("preserve_gene_ids",False))
        params.update({role: str(path) for role, path in local.items()})
        spec["genome_source_location"] = "installation"
    else:
        if shared_cache and not cache.is_dir():
            cache = child(shared_cache, Path(row["id"]) / version)
            spec["genome_source_location"] = "shared_cache"
        check_space(row, cache, project_path,params.get("preserve_gene_ids",False),
                    shared=spec.get("genome_source_location") == "shared_cache")
        params.update(fasta=str(cache / "genome.fna.gz"), gtf=str(cache / "genes.gtf.gz"))
    spec["genome_source"] = row


def verify_pair(row, paths):
    for role, path in paths.items():
        if not path.is_file():
            raise ValueError(f"项目参考缓存缺少 {role.upper()} 文件：{path}")
        with path.open("rb") as stream:
            algorithm, expected = archive_fingerprint(row, role)
            if file_digest(stream, algorithm).hexdigest() != expected:
                raise ValueError(f"项目参考缓存的 {role.upper()} 与登记版本的 {algorithm.upper()} 不符：{path}")


def check_space(row, cache, job_folder, preserve_gene_ids=False, *, shared=False):
    # Older frozen requests predate size metadata. Their byte-level checks still apply.
    if not all(key in row for key in ("fasta_bytes", "gtf_bytes", "assembly_bases", "gtf_plain_bytes")):
        return
    # Index preparation expands on the project volume. Archives may live elsewhere.
    needed = row["assembly_bases"] + row["gtf_plain_bytes"]
    if preserve_gene_ids:
        needed += row["gtf_plain_bytes"]
    if not cache.is_dir():
        compressed = row["fasta_bytes"] + row["gtf_bytes"]
        if shared:
            partial = cache.with_suffix(".partial")
            for name, role in (("genome.fna.gz","fasta"), ("genes.gtf.gz","gtf")):
                try:
                    compressed -= min((partial / name).stat().st_size, row[role+"_bytes"])
                except FileNotFoundError:
                    pass
        volume = next(parent for parent in cache.parents if parent.exists())
        if volume.stat().st_dev == Path(job_folder).stat().st_dev:
            needed += compressed
        elif disk_usage(volume).free < compressed:
            raise ValueError(f"参考原件所在磁盘可用空间不足，压缩文件需要 {compressed / 2**30:.2f} GiB。")
    available = disk_usage(job_folder).free
    if available < needed:
        raise ValueError(f"项目所在磁盘可用 {available / 2**30:.2f} GiB，"
                         f"该版本仅准备输入就至少需要 {needed / 2**30:.2f} GiB，索引还需额外空间。"
                         "请将项目建在容量充足的数据盘。")


def download_pair(row, paths, staged, progress):
    for role, path in paths.items():
        algorithm, expected = archive_fingerprint(row, role)
        destination = staged / path.name
        if destination.is_file():
            with destination.open("rb") as source:
                if file_digest(source, algorithm).hexdigest() == expected:
                    continue
        progress(1, f"正在下载并校验 {row['assembly']} 的 {role.upper()}")
        digest = new(algorithm)
        with urlopen(row[f"{role}_url"], timeout=120) as source, destination.open("wb") as target:
            while block := source.read(1024 * 1024):
                digest.update(block)
                target.write(block)
        if digest.hexdigest() != expected:
            raise ValueError(f"{row['release']} 的 {role.upper()} 下载与登记的 {algorithm.upper()} 不符，请重试。")


def prepare_pair(spec, job_folder, progress):
    row = spec["genome_source"]
    paths = {role: Path(spec["params"][role]) for role in ("fasta", "gtf")}
    folder = paths["fasta"].parent
    check_space(row, folder, job_folder,spec["params"].get("preserve_gene_ids",False),
                shared=spec.get("genome_source_location") == "shared_cache")
    if spec.get("genome_source_location") == "installation":
        progress(1, "核验安装时保存的 FASTA 和 GTF")
        verify_pair(row, paths)
        return
    if folder.exists():
        progress(1, "核验已保存的 FASTA 和 GTF")
        verify_pair(row, paths)
        return
    folder.parent.mkdir(parents=True, exist_ok=True)
    if spec.get("genome_source_location") == "shared_cache":
        progress(1, "核对共享参考目录，等待同一版本的原件")
        with file_owner(folder.with_suffix(".lock"), wait=True):
            if folder.is_dir():
                verify_pair(row, paths)
                return
            # Stable staging on the destination volume retains an authenticated
            # first archive if the second transfer fails or its worker is stopped.
            staged = folder.with_suffix(".partial")
            staged.mkdir(exist_ok=True)
            if any(p.name not in {v.name for v in paths.values()} for p in staged.iterdir()):
                raise ValueError("共享参考暂存目录含有其他文件，请核对配置的目录。")
            download_pair(row, paths, staged, progress)
            staged.rename(folder)
        return
    # Place incomplete files in the job so an interrupted transfer is never reused.
    with TemporaryDirectory(dir=job_folder, prefix="genome-download-") as temp:
        staged = Path(temp) / "pair"
        staged.mkdir()
        download_pair(row, paths, staged, progress)
        try:
            staged.rename(folder)
        except OSError:
            if not folder.is_dir():
                raise
            # Another job may have finished publishing the same complete pair.
            verify_pair(row, paths)


def record_candidate_index(row, receipt):
    """Keep the exact reference identity with the index when it leaves its project."""
    for role, source in receipt["sources"].items():
        algorithm, expected = archive_fingerprint(row, role)
        if source[f"source_{algorithm}"] != expected:
            raise ValueError(f"引擎使用的 {role.upper()} 与登记版本不一致。")
    receipt["genome_source"] = row
    identity = {key: row[key] for key in ("species", "assembly", "release", "accession")}
    identity.update(reference_id=row["id"], genome_source=row, sources=receipt["sources"])
    for role in ("fasta", "gtf"):
        identity[f"{role}_sha256"] = receipt["sources"][role]["uncompressed_sha256"]
    if receipt.get("gene_id_preparation"):
        if receipt["gene_id_preparation"]["source_gtf_sha256"] != identity["gtf_sha256"]:
            raise ValueError("可逆编码前的 GTF 与登记原件不符。")
        identity["gtf_sha256"] = receipt["gtf_sha256"]
    write_json(Path(receipt["reference_dir"]) / "index-source.json", {**receipt, **identity})
