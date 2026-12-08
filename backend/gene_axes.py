"""Match captured expression feature IDs to the exon genes of a pinned or supplied GTF."""
import gzip
import hashlib
import json
from pathlib import Path

from .genome_sources import archive_fingerprint, candidates
from .inspection import expression_features
from .star_gene_ids import exon_ids, file_hash
from .storage import ROOT


FOLDER = ROOT / "resources" / "gene-axes"
TOOL = {
    "action": "compare_gene_ids", "title": "核对矩阵与基因注释", "engine": "外显子基因 ID 精确匹配",
    "ports": {
        "inputs": [{"id": "libraries", "label": "一个或多个捕获的表达特征", "type": "10x H5 / MEX / H5AD", "required": True},
                   {"id": "annotation", "label": "对照注释", "type": "已收录版本或自带 GTF", "required": True}],
        "outputs": [{"id": "report", "label": "逐捕获匹配数、双侧分母及指纹", "type": "JSON", "required": True}]
    }
}


def catalog():
    versions = {row["id"]: row for row in candidates()}
    result = []
    for item in json.loads((FOLDER / "manifest.json").read_bytes()):
        source = versions[item["id"]]
        algorithm, checksum = archive_fingerprint(source, "gtf")
        if item["source_" + algorithm] != checksum:
            raise ValueError(f"{source['label']} 的基因清单与已登记的 GTF 版本不符。")
        result.append({**item, **{k: source[k] for k in ("label", "species", "release", "assembly", "accession", "gtf_url")}})
    return result


def canonical(ids):
    if any(not value or any(c in value for c in "\n\r\0") for value in ids):
        raise ValueError("基因 ID 存在空值或无法区分的换行。")
    return ("\n".join(sorted(ids)) + "\n").encode("utf8")


def reference_ids(candidate, gtf):
    if bool(candidate) == bool(gtf):
        raise ValueError("请选择一个已收录的注释版本，或提供一份自己的 GTF。")
    if gtf:
        path = Path(gtf).resolve(strict=True)
        if not path.name.lower().endswith((".gtf", ".gtf.gz")):
            raise ValueError("自带注释需要 .gtf 或 .gtf.gz 文件。")
        before = file_hash(path)
        values = {value.decode("utf8") for value in exon_ids(path)}
        if file_hash(path) != before:
            raise ValueError("核对期间 GTF 已更改，请重新选择输入。")
        return values, {"path": str(path), "source_sha256": before, "label": path.name,
                        "axis_sha256": hashlib.sha256(canonical(values)).hexdigest()}
    item = next((r for r in catalog() if r["id"] == candidate), None)
    if item is None:
        raise ValueError("该基因清单未收录，请选择目录中的版本或提供 GTF。")
    with gzip.open(FOLDER / (item["id"] + ".txt.gz"), "rb") as stream:
        raw = stream.read()
    if hashlib.sha256(raw).hexdigest() != item["axis_sha256"]:
        raise ValueError("内置基因清单指纹不符，请核对安装文件。")
    values = set(raw.decode("utf8").removesuffix("\n").split("\n"))
    if len(values) != item["exon_genes"] or raw != canonical(values):
        raise ValueError("内置基因清单的长度或唯一性核对失败。")
    return values, item


def compare(libraries, candidate=None, gtf=None):
    reference, source = reference_ids(candidate, gtf)
    rows = []
    for lib in libraries:
        if lib.get("kind") == "fastq":
            raise ValueError("核对基因 ID 需要表达矩阵。")
        path = Path(lib["path"])
        if path.is_dir():
            from .qc import source_files
            source_files(path)
        field, ordered = expression_features(path)
        if not ordered:
            raise ValueError(f"{lib['id']} 缺少可读取的基因表达特征。")
        if any(not isinstance(s, str) or not s for s in ordered):
            raise ValueError(f"{lib['id']} 的表达特征含缺失或非文本基因 ID。")
        genes = set(ordered)
        matched = genes & reference
        rows.append({"id": lib["id"], "path": str(path), "matrix_genes": len(genes), "reference_genes": len(reference),
                     "matched": len(matched), "matrix_only": len(genes - reference), "reference_only": len(reference - genes),
                     "feature_field": field, "expression_rows": len(ordered), "duplicate_rows": len(ordered) - len(genes),
                     "matrix_axis_sha256": hashlib.sha256(canonical(genes)).hexdigest(),
                     "ordered_ids_sha256": hashlib.sha256(("\n".join(ordered) + "\n").encode()).hexdigest(),
                     "matrix_only_examples": sorted(genes - reference)[:5], "reference_only_examples": sorted(reference - genes)[:5]})
    return {"schema": "plant-sc-workbench/gene-id-comparison-v1", "reference": source,
            "unit": "distinct_gene_expression_feature_ids", "libraries": rows}
