"""Compare the exact GTF exon gene IDs with STAR's published feature axis."""
import gzip
import hashlib
from pathlib import Path
import re

from .storage import read_json, write_json


AUDIT = "gene-id-audit.json"
ATTRIBUTE = re.compile(rb'\s*([^;\s]+)\s+(?:"((?:[^"\\]|\\.)*)"|([^;\s]+))\s*(?:;|$)')
# Measured from the signed GCF_000004515.6-RS_2025_01 GTF, including quoted identifiers.
SOY_GTF = "2dfdbabf09aa94a880cc7fe9c244da85deb9768362dc9a514dbd170459c0e447"
SOY_AXIS = "81ea2fd479f4f57fcb64fcbfc1e7f0ab373855d517d1708887c6e9692ff9cdad"
SOY_TRUNCATED_TABLE = "18a84008b0ff0743956a843e9152f72601d3dc90f2c720c63ec704da7f9c57c0"


def exon_ids(path):
    path = Path(path)
    opener = gzip.open if path.suffix.lower() == ".gz" else open
    genes = set()
    with opener(path, "rb") as stream:
        for number, row in enumerate(stream, 1):
            if row.startswith(b"#") or not row.strip():
                continue
            fields = row.rstrip(b"\r\n").split(b"\t", 8)
            if len(fields) != 9:
                raise ValueError(f"GTF 第 {number} 行缺少九列注释。")
            if fields[2] != b"exon":
                continue
            offset = 0
            while match := ATTRIBUTE.match(fields[8], offset):
                offset = match.end()
                if match[1] == b"gene_id":
                    value = match[2] if match[2] is not None else match[3]
                    if not value:
                        raise ValueError(f"GTF 第 {number} 行外显子的 gene_id 为空。")
                    genes.add(value)
                    break
            else:
                raise ValueError(f"GTF 第 {number} 行外显子缺少可解析的 gene_id。")
    if not genes:
        raise ValueError("GTF 中没有带 gene_id 的外显子。")
    return genes


def table_ids(table):
    with table.open("rb") as stream:
        header = stream.readline().strip()
        rows = [line.rstrip(b"\r\n").split(b"\t", 1)[0] for line in stream]
    genes = set(rows)
    if not header.isdigit() or int(header) != len(rows) or len(genes) != len(rows) or b"" in genes:
        raise ValueError("STAR geneInfo.tab 的基因 ID 行数、唯一性或空值与格式要求不符。")
    return genes


def file_hash(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def differences(expected, actual):
    return {"missing": sorted(g.decode("utf8") for g in expected - actual),
            "unexpected": sorted(g.decode("utf8") for g in actual - expected)}


def check_report(report):
    if not isinstance(report, dict) or report.get("status") != "passed":
        detail = (f"缺少 {len(report['missing'])} 个，额外 {len(report['unexpected'])} 个。"
                  if isinstance(report, dict) and "missing" in report and "unexpected" in report else "")
        raise ValueError(f"STAR 索引未通过 GTF 外显子基因 ID 核验。{detail}请检查 {AUDIT}。")


def audit_build(gtf, index, gtf_sha256):
    expected = exon_ids(gtf)
    table = index / "geneInfo.tab"
    actual = table_ids(table)
    changes = differences(expected, actual)
    report = dict(status="passed" if expected == actual else "failed", gtf_sha256=gtf_sha256,
                  gtf_exon_gene_count=len(expected), star_gene_count=len(actual),
                  gene_info_sha256=file_hash(table), **changes)
    write_json(index / AUDIT, report)
    check_report(report)
    return report


def validate_published(index, info):
    """Keep failed builds closed and verify new, archived and locally sourced indices."""
    table = index / "geneInfo.tab"
    audit_file = index / AUDIT
    published = info.get("gene_id_audit")
    if audit_file.exists() or published is not None:
        if not audit_file.is_file():
            raise ValueError(f"STAR 索引缺少基因 ID 核验文件 {AUDIT}。")
        report = read_json(audit_file)
        check_report(report)
        if (report != published or report.get("gtf_sha256") != info.get("gtf_sha256")
                or report.get("gene_info_sha256") != file_hash(table)):
            raise ValueError("STAR 索引的基因 ID 核验与来源清单或 geneInfo.tab 指纹不符。")
        return
    # Detect the observed failed table even in a detached or unlabelled legacy folder.
    if table.is_file() and table.stat().st_size == 2248432 and file_hash(table) == SOY_TRUNCATED_TABLE:
        raise ValueError("STAR 索引含已核实截断合并的大豆基因 ID，不能用于定量。")
    if info.get("gtf_sha256") == SOY_GTF or info.get("reference_id") == "gma-v40-rs202501":
        if not table.is_file():
            raise ValueError("该大豆 RefSeq 索引缺少 geneInfo.tab，无法核验基因 ID。")
        observed = hashlib.sha256(b"\n".join(sorted(table_ids(table))) + b"\n").hexdigest()
        if observed != SOY_AXIS:
            raise ValueError("该大豆 RefSeq 索引与来源 GTF 的完整基因 ID 集合不符。")
    elif table.is_file():
        source = info.get("sources", {}).get("gtf", {})
        path = Path(source["path"]) if source.get("path") else None
        # A moved index can point at an unrelated file that now occupies its old path.
        # The original source digest is over the on-disk file, including its gzip envelope.
        original_hash = source.get("source_sha256")
        if path and path.suffix.lower() != ".gz" and not original_hash:
            original_hash = info.get("gtf_sha256")
        if (path and original_hash and path.is_file() and file_hash(path) == original_hash
                and exon_ids(path) != table_ids(table)):
            raise ValueError("旧版 STAR 索引与其登记 GTF 的外显子基因 ID 集合不符。")
