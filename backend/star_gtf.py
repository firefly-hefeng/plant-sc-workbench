"""Prepare a reversible STAR gene axis and check transcript parents against the index."""
import hashlib
from pathlib import Path

from . import star_gene_ids, star_projection
from .storage import write_json


MAP_FILE = "original-gene-ids.json"


def encoded_id(value):
    if star_projection.RESERVED.search(value) or value.startswith(b"PSWID_"):
        return b"PSWID_" + value.hex().encode("ascii")
    return value


def prepare(source, destination, source_hash, fasta_hash):
    """Rewrite only gene_id values. Keep exact source names, whitespace and line endings."""
    original = hashlib.sha256()
    prepared = hashlib.sha256()
    restored = hashlib.sha256()
    genes = {}
    parents = {}
    with Path(source).open("rb") as reader, destination.open("xb") as writer:
        for number, line in enumerate(reader, 1):
            original.update(line)
            encoded_line = inverse_line = line
            if not line.startswith(b"#") and line.strip():
                fields = line.split(b"\t", 8)
                if len(fields) != 9:
                    raise ValueError(f"GTF 第 {number} 行缺少九列。")
                attrs = fields[8]
                pos = 0
                values = {}
                gene_span = None
                while pos < len(attrs) and attrs[pos:].strip():
                    match = star_gene_ids.ATTRIBUTE.match(attrs, pos)
                    if not match:
                        raise ValueError(f"GTF 第 {number} 行存在无法解析的属性。")
                    pos = match.end()
                    field = match[1]
                    if field in (b"gene_id", b"gene_name", b"transcript_id"):
                        if field in values:
                            raise ValueError(f"GTF 第 {number} 行含重复属性 {field.decode()}。")
                        group = 2 if match[2] is not None else 3
                        values[field] = match[group]
                        if field == b"gene_id":
                            gene_span = match.span(group)
                gid = values.get(b"gene_id")
                tx = values.get(b"transcript_id")
                if fields[2] == b"exon":
                    if not gid or not tx or star_projection.RESERVED.search(tx):
                        raise ValueError(f"GTF 第 {number} 行外显子的基因或转录本 ID 缺失，或转录本 ID 含 STAR 保留字符。")
                    if parents.setdefault(tx, gid) != gid:
                        raise ValueError(f"GTF 第 {number} 行的转录本归属多个基因。")
                if gene_span is not None:
                    if not gid:
                        raise ValueError(f"GTF 第 {number} 行的 gene_id 为空。")
                    names = genes.setdefault(gid, set())
                    if values.get(b"gene_name"):
                        names.add(values[b"gene_name"])
                    safe = encoded_id(gid)
                    if safe != gid:
                        start = len(line) - len(attrs) + gene_span[0]
                        encoded_line = line[:start] + safe + line[start+len(gid):]
                        inverse_line = encoded_line[:start] + bytes.fromhex(safe[6:].decode("ascii")) + encoded_line[start+len(safe):]
            writer.write(encoded_line)
            prepared.update(encoded_line)
            restored.update(inverse_line)
    if original.hexdigest() != source_hash or restored.hexdigest() != source_hash or not parents:
        raise ValueError("GTF 的源文件、逆变换指纹或外显子转录本清单核对失败。")
    exonic = set(parents.values())
    axis, extra = {}, {}
    for gid,names in genes.items():
        if len(names) > 1:
            raise ValueError(f"同一 gene_id 对应多个 gene_name：{gid.decode()}")
        row = {"original": gid.decode(), "source_name": next(iter(names)).decode() if names else None}
        key = encoded_id(gid).decode()
        star_projection.checked_entry(key,row)
        (axis if gid in exonic else extra)[key] = row
    mapping = dict(schema=star_projection.SCHEMA, fasta_sha256=fasta_hash, source_gtf_sha256=source_hash,
                   inverse_gtf_sha256=restored.hexdigest(), prepared_gtf_sha256=prepared.hexdigest(),
                   axis=axis, non_exon_only=extra)
    return mapping,parents


def verify_transcripts(index, mapping, parents):
    table = (index/"geneInfo.tab").read_bytes().splitlines()
    ids = [mapping["axis"][line.split(b"\t",1)[0].decode()]["original"].encode() for line in table[1:]]
    path = index/"transcriptInfo.tab"
    seen = set()
    with path.open("rb") as stream:
        count = int(stream.readline())
        for line in stream:
            parts = line.rstrip(b"\r\n").split(b"\t")
            position = int(parts[-1])
            tx = parts[0]
            if not 0 <= position < len(ids) or parents.get(tx) != ids[position] or tx in seen:
                raise ValueError(f"STAR 转录本 {tx.decode()} 的原始基因归属或唯一性核对失败。")
            seen.add(tx)
    if count != len(seen) or seen != parents.keys():
        raise ValueError("STAR 转录本清单与原 GTF 的外显子转录本集合不符。")
    write_json(index/MAP_FILE,mapping)
    return dict(map_sha256=star_gene_ids.file_hash(index/MAP_FILE),
                source_gtf_sha256=mapping["source_gtf_sha256"], transcript_info_sha256=star_gene_ids.file_hash(path),
                transcripts=count, exon_genes=len(ids), encoded_exon_genes=sum(k!=v["original"] for k,v in mapping["axis"].items()))
