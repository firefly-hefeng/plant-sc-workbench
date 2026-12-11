"""Restore the original feature IDs of a verified PSWID STARsolo index."""
from dataclasses import dataclass
import gzip
import hashlib
import json
from pathlib import Path
import re
from tempfile import TemporaryDirectory

from .storage import write_json


SCHEMA = "PSWID-hex-v1-study"
DIGEST = re.compile(r"[0-9a-f]{64}")
RESERVED = re.compile(rb'[\s;="]')


def unique_keys(pairs):
    obj = {}
    for key, value in pairs:
        if key in obj:
            raise ValueError(f"原始基因 ID 映射含重复 JSON 键：{key}")
        obj[key] = value
    return obj


def read_mapping(path):
    path = Path(path)
    if not path.is_file() or path.suffix.lower() != ".json":
        raise ValueError("请选择已有的原始基因 ID 映射 JSON 文件。")
    raw = path.read_bytes()
    meta = json.loads(raw, object_pairs_hook=unique_keys)
    if not isinstance(meta, dict) or meta.get("schema") != SCHEMA or not isinstance(meta.get("axis"), dict):
        raise ValueError(f"原始基因 ID 映射须使用 {SCHEMA} 并包含完整的 axis 对象。")
    return raw, meta


def checked_entry(key, item):
    if not isinstance(item, dict) or not isinstance(item.get("original"), str) or "source_name" not in item:
        raise ValueError(f"原始基因 ID 映射缺少 original 或 source_name：{key}")
    original, name = item["original"], item["source_name"]
    if not original or any(c in original for c in "\x00\t\r\n") or (name is not None and
            (not isinstance(name, str) or not name or any(c in name for c in "\x00\t\r\n"))):
        raise ValueError(f"原始基因 ID 或符号不能作为 MEX 字段：{key}")
    data = original.encode("utf8")
    encoded = "PSWID_" + data.hex() if RESERVED.search(data) or data.startswith(b"PSWID_") else original
    if encoded != key:
        raise ValueError(f"基因 ID 不是已登记的可逆映射：{key}")
    return original, name


@dataclass
class Projection:
    path: Path
    raw: bytes
    sha256: str
    index_digests: dict
    # STAR physical gene row order. Each tuple contains native ID/name and restored ID/name.
    features: list


def bind(path, index, identity, expected_sha=None):
    path = Path(path).resolve()
    raw, meta = read_mapping(path)
    checksum = hashlib.sha256(raw).hexdigest()
    if expected_sha and expected_sha != checksum:
        raise ValueError("原始基因 ID 映射指纹与提交时不一致。")
    for key in ("fasta_sha256", "prepared_gtf_sha256", "source_gtf_sha256", "inverse_gtf_sha256"):
        if not isinstance(meta.get(key), str) or not DIGEST.fullmatch(meta[key]):
            raise ValueError(f"原始基因 ID 映射缺少有效的 {key}。请使用已绑定 FASTA 的映射。")
    if (meta["fasta_sha256"] != identity.get("fasta_sha256") or meta["prepared_gtf_sha256"] != identity.get("gtf_sha256")
            or meta["source_gtf_sha256"] != meta["inverse_gtf_sha256"]):
        raise ValueError("原始基因 ID 映射与索引的 FASTA、准备后 GTF 或还原 GTF 指纹不符。")
    original_gtf = identity.get("projection_source_gtf_sha256")
    if original_gtf:
        if original_gtf != meta["source_gtf_sha256"]:
            raise ValueError("映射的原始 GTF 指纹与已核验的参考组装不符。")
        for field in ("reference_id", "accession", "release"):
            if field in meta and meta[field] != identity.get(field):
                raise ValueError(f"原始基因 ID 映射的 {field} 与索引记录的参考组装不符。")
    if "original_map_sha256" in meta:
        # The study's index-bound export adds exactly these two fields to its signed UTF-8 JSON.
        original = {k: v for k, v in meta.items() if k not in ("original_map_sha256", "fasta_sha256")}
        rendered = json.dumps(original, ensure_ascii=False, indent=2) + "\n"
        hashes = {hashlib.sha256(rendered.replace("\n", eol).encode()).hexdigest() for eol in ("\n", "\r\n")}
        if meta["original_map_sha256"] not in hashes:
            raise ValueError("已绑定 FASTA 的映射无法还原其登记的原始映射指纹。")
    sources = identity.get("sources", {})
    for field, role, source_field in (("prepared_gzip_sha256", "gtf", "source_sha256"), ("fasta_archive_md5", "fasta", "source_md5")):
        if field in meta and meta[field] != sources.get(role, {}).get(source_field):
            raise ValueError(f"原始基因 ID 映射的 {field} 与索引输入不符。")
    index = Path(index)
    audit = identity.get("gene_id_audit") or {}
    table = (index / "geneInfo.tab").read_bytes()
    table_hash = hashlib.sha256(table).hexdigest()
    if (audit.get("status") != "passed" or audit.get("gtf_sha256") != meta["prepared_gtf_sha256"]
            or audit.get("gene_info_sha256") != table_hash or not (index / "gene-id-audit.json").is_file()
            or json.loads((index / "gene-id-audit.json").read_bytes()) != audit):
        raise ValueError("原始基因 ID 映射需要通过核验且指纹一致的索引 geneInfo.tab。")
    exon, other = meta["axis"], meta.get("non_exon_only", {})
    if not exon or not isinstance(other, dict) or exon.keys() & other.keys():
        raise ValueError("原始基因 ID 映射的外显子与其他基因范围重叠或为空。")
    decoded = {key: checked_entry(key, item) for group in (exon, other) for key, item in group.items()}
    if len({row[0] for row in decoded.values()}) != len(decoded):
        raise ValueError("原始基因 ID 映射存在多对一归属。")
    header, *rows = table.decode("utf8").splitlines()
    if not header.isdecimal() or int(header) != len(rows) or len(rows) != len(exon):
        raise ValueError("geneInfo.tab 行数与完整外显子基因轴不符。")
    features = []
    seen = set()
    for row in rows:
        fields = row.split("\t")
        key = fields[0]
        if len(fields) < 2 or key in seen or key not in exon:
            raise ValueError(f"geneInfo.tab 含未知或重复基因：{key}")
        original, name = decoded[key]
        if fields[1] != (name if name is not None else key):
            raise ValueError(f"映射中的来源基因名与 geneInfo.tab 不符：{key}")
        seen.add(key)
        features.append(tuple(value.encode() for value in (key, fields[1], original, name or original)))
    digests = dict(fasta_sha256=meta["fasta_sha256"], prepared_gtf_sha256=meta["prepared_gtf_sha256"],
                   source_gtf_sha256=meta["source_gtf_sha256"], gene_info_sha256=table_hash)
    if original_gtf:
        digests.update({field: identity[field] for field in ("reference_id", "accession", "release") if field in identity})
    return Projection(path, raw, checksum, digests, features)


def mex_file(folder, name):
    matches = [p for p in (folder / name, folder / (name + ".gz")) if p.is_file()]
    if len(matches) != 1:
        raise ValueError(f"STARsolo MEX 文件缺失或有多个版本：{folder / name}")
    return matches[0]


def plain(path):
    return gzip.open(path, "rb") if path.suffix == ".gz" else path.open("rb")


def dimensions(path):
    with plain(path) as stream:
        if stream.readline().strip().lower() != b"%%matrixmarket matrix coordinate integer general":
            raise ValueError(f"STARsolo MEX 需要整数坐标计数矩阵：{path}")
        row = next((line for line in stream if line.strip() and not line.startswith(b"%")), b"")
        fields = row.split()
        if len(fields) != 3 or not all(value.isdigit() for value in fields):
            raise ValueError(f"STARsolo MEX 缺少基因、条码与非零成员数：{path}")
        return tuple(map(int, fields))


def project_level(src, dest, mapping):
    dest.mkdir()
    checks = {}
    n_genes, n_barcodes, _ = dimensions(mex_file(src, "matrix.mtx"))
    if n_genes != len(mapping.features):
        raise ValueError(f"MEX 矩阵行数与索引基因数不一致：{src}")
    for name in ("features.tsv", "matrix.mtx", "barcodes.tsv"):
        source = mex_file(src, name)
        target = dest / (name + ".gz")
        native_hash, decoded_hash = hashlib.sha256(), hashlib.sha256()
        with plain(source) as inp, target.open("xb") as out, gzip.GzipFile(
                fileobj=out, mode="wb", filename="", mtime=0, compresslevel=1) as encoded:
            if name == "features.tsv":
                for key, display, original, original_display in mapping.features:
                    line = inp.readline()
                    native_hash.update(line)
                    fields = line.rstrip(b"\r\n").split(b"\t")
                    if len(fields) < 3 or fields[2] != b"Gene Expression" or (fields[0], fields[1]) != (key, display):
                        raise ValueError(f"MEX 特征 ID、名称或物理行序与索引不符：{source}")
                    restored = b"\t".join([original, original_display, *fields[2:]]) + b"\n"
                    encoded.write(restored)
                    decoded_hash.update(restored)
                if inp.read(1):
                    raise ValueError(f"MEX 特征轴有额外行：{source}")
            else:
                lines, final_newline = 0, True
                while chunk := inp.read(1024 * 1024):
                    native_hash.update(chunk)
                    encoded.write(chunk)
                    if name == "barcodes.tsv":
                        lines += chunk.count(b"\n")
                        final_newline = chunk.endswith(b"\n")
                if name == "barcodes.tsv" and lines + int(not final_newline) != n_barcodes:
                    raise ValueError(f"MEX 条码数与矩阵列数不符：{src}")
                decoded_hash = native_hash
        with plain(target) as stream:
            if hashlib.file_digest(stream, "sha256").digest() != decoded_hash.digest():
                raise ValueError(f"解码 MEX 的 gzip 展开指纹校验失败：{target}")
        checks[name] = {"native_plain_sha256": native_hash.hexdigest(), "decoded_plain_sha256": decoded_hash.hexdigest()}
    return checks


def publish(native, destination, mapping):
    if destination.exists():
        raise ValueError(f"原始基因 ID 的交付目录已存在：{destination}")
    with TemporaryDirectory(dir=destination.parent) as temp:
        bundle = Path(temp) / "projection"
        bundle.mkdir()
        (bundle / "gene-id-map.json").write_bytes(mapping.raw)
        levels = {}
        for label in ("raw", "filtered"):
            directory = native / label
            missing = label == "filtered" and not any((directory / (key + ext)).is_file()
                    for key in ("features.tsv", "matrix.mtx", "barcodes.tsv") for ext in ("", ".gz"))
            if label == "filtered" and (missing or dimensions(mex_file(directory, "matrix.mtx"))[1] == 0):
                levels[label] = None
                continue
            checks = project_level(directory, bundle / label, mapping)
            levels[label] = dict(native=str(directory), decoded=str(destination / label), files=checks)
        receipt = dict(schema=SCHEMA, map_path=str(mapping.path), map_sha256=mapping.sha256,
                       archived_map=str(destination / "gene-id-map.json"), **mapping.index_digests, levels=levels)
        write_json(bundle / "projection.json", receipt)
        bundle.rename(destination)
    return receipt
