"""Offline, assembly-specific organelle gene sets. IDs are matched literally."""
from __future__ import annotations

import csv
import gzip
import hashlib
import io
import json
from pathlib import Path
from .catalog import CHEMISTRY_LAYOUTS, V2_WHITELIST, V3_WHITELIST

ROOT = Path(__file__).resolve().parents[1] / "resources"
GROUPS = ("mitochondrial", "plastid")
ALIASES = {"mitochondria": "mitochondrial", "chloroplast": "plastid",
           "pt": "plastid", "mt": "mitochondrial", **{g: g for g in GROUPS}}
GENE_ID_CROSSWALKS = {
    "rice-rap-msu7-20260205": {
        "label": "水稻 RAP ↔ MSU7 基因座对照",
        "metadata_sha256": "6385078b4c981220022fca511c2fb83eadc4acbe70a0c5af83d323cdd3bd4a53",
        "compressed_sha256": "3082b259e41a080f1c98a0147d883493d052661b51eab11c6529cc7c44befb58",
    },
}


def gene_id_crosswalk(identifier):
    """Return the exact verified download bytes and their pinned source documentation."""
    registration = GENE_ID_CROSSWALKS[identifier]
    folder = ROOT / "gene-id-maps"
    metadata = (folder / (identifier + ".json")).read_bytes()
    if hashlib.sha256(metadata).hexdigest() != registration["metadata_sha256"]:
        raise ValueError("编号对照来源说明的 SHA-256 与登记值不符。")
    entry = json.loads(metadata)
    path = folder / (identifier + ".tsv.gz")
    if entry["id"] != identifier or entry["file"] != path.name:
        raise ValueError("编号对照的来源说明与登记文件不一致。")
    content = path.read_bytes()
    if len(content) != entry["compressed_bytes"] or hashlib.sha256(content).hexdigest() != registration["compressed_sha256"]:
        raise ValueError("编号对照下载文件的字节数或 SHA-256 与登记值不符。")
    raw = gzip.decompress(content)
    if hashlib.sha256(raw).hexdigest() != entry["table_sha256"]:
        raise ValueError("编号对照展开表的 SHA-256 与登记值不符。")
    return {**entry, **registration, "path": str(path), "available": True,
            "download_url": "/api/gene-id-crosswalk?id=" + identifier}, content


def gene_id_crosswalk_catalog():
    rows = []
    for identifier, registration in GENE_ID_CROSSWALKS.items():
        try:
            entry, _ = gene_id_crosswalk(identifier)
        except (OSError, ValueError) as error:
            entry = {**registration, "id": identifier, "available": False, "error": str(error)}
        rows.append(entry)
    return rows


def list_references():
    return [entry for catalog in ("references.json", "refseq-organelles.json", "study-organelles.json")
            for entry in json.loads((ROOT / catalog).read_text(encoding="utf-8"))]


def reference_assets():
    """Report installed reference products separately by their scientific use."""
    from .genome_sources import candidates, installed_archives
    from .gene_axes import catalog as gene_axes
    from .starsolo import ASSETS, BUILTIN_INDEXES, index_identity, installed_index
    organelles = []
    for entry in list_references():
        path = ROOT / entry["file"]
        valid = path.is_file() and hashlib.sha256(path.read_bytes()).hexdigest() == entry["sha256"]
        fields = ("id", "label", "species", "assembly", "release", "sha256", "accession",
                  "id_namespace", "scope_note", "counts", "source_url", "compartment_contigs", "auto_suggest",
                  "qc_only", "publication", "captures", "assembly_aliases", "assembly_source")
        organelles.append({**{k: entry[k] for k in fields if k in entry},
                          "path": str(path), "available": valid})
    whitelist = ASSETS / V3_WHITELIST
    barcode_whitelists = [
        {"name": name, "label": label, "path": str(ASSETS / name), "available": (ASSETS / name).is_file(),
         "chemistries": [key for key, layout in CHEMISTRY_LAYOUTS.items() if layout["whitelist"] == name]}
        for name, label in ((V2_WHITELIST, "10x 3′ v2"), (V3_WHITELIST, "10x 3′ v3/v3.1"))
    ]
    quantification = []
    for reference, relative in BUILTIN_INDEXES.items():
        index = ASSETS / relative
        try:
            identity = index_identity(index)
        except (OSError, ValueError) as error:
            identity = {"error":str(error)}
        quantification.append({"reference": reference, "engine": "STARsolo", "path": str(index),
            "available": installed_index(reference) is not None,
            "identity": identity,
            "whitelist": str(whitelist), "whitelist_available": whitelist.is_file()})
    discovery = json.loads((ROOT / "reference-sources.json").read_text(encoding="utf-8"))
    return {"organelles": organelles, "quantification": quantification, "gene_axes": gene_axes(),
            "gene_id_crosswalks": gene_id_crosswalk_catalog(),
            "barcode_whitelists": barcode_whitelists,
            "genome_candidates": [{**row, "installed_archives_available": bool(installed_archives(row))}
                                  for row in candidates()], "discovery_sources": discovery}


def _normalise(pairs):
    sets = {name: set() for name in GROUPS}
    for ident, group in pairs:
        group = ALIASES.get(str(group).strip().lower())
        if not isinstance(ident, str) or not ident.strip() or not group:
            raise ValueError("参考集每行应包含稳定 gene_id 和 mitochondrial 或 plastid。")
        sets[group].add(ident.strip())
    if sets["mitochondrial"] & sets["plastid"]:
        raise ValueError("参考集中同一基因同时属于两类细胞器。")
    if not any(sets.values()):
        raise ValueError("参考集缺少有效基因。")
    return {name: sorted(ids) for name, ids in sets.items()}


def _read_table(data):
    reader = csv.DictReader(io.StringIO(data.decode("utf-8-sig")), delimiter="\t")
    if not {"gene_id", "compartment"}.issubset(reader.fieldnames or []):
        raise ValueError("参考 TSV 需要 gene_id 和 compartment 表头。")
    return _normalise((row["gene_id"], row["compartment"]) for row in reader)


def resolve_reference(reference_id=None, custom_path=None):
    if custom_path:
        path = Path(custom_path).resolve(strict=True)
        data = path.read_bytes()
        if path.suffix.lower() == ".json":
            obj = json.loads(data.decode("utf-8-sig"))
            if not isinstance(obj, dict):
                raise ValueError("参考 JSON 应为包含细胞器分组的对象。")
            sets = obj.get("sets", obj)
            if not isinstance(sets, dict):
                raise ValueError("参考 JSON 的 sets 应为包含细胞器分组的对象。")
            pairs = []
            for group, ids in sets.items():
                if group in ALIASES:
                    if not isinstance(ids, list):
                        raise ValueError("参考 JSON 分组应为基因 ID 数组。")
                    pairs.extend((gene, group) for gene in ids)
            genes = _normalise(pairs)
        else:
            genes = _read_table(data)
        meta = {"id": "custom", "label": path.name, "species": "", "assembly": "",
                "path": str(path), "sha256": hashlib.sha256(data).hexdigest()}
    elif reference_id in (None, "", "none", "auto"):
        genes = {group: [] for group in GROUPS}
        meta = {"id": "none", "label": "未指定参考", "species": "", "assembly": ""}
    else:
        meta = next((row for row in list_references() if row["id"] == reference_id), None)
        if meta is None:
            raise ValueError(f"无法识别的参考版本：{reference_id}")
        data = (ROOT / meta["file"]).read_bytes()
        if hashlib.sha256(data).hexdigest() != meta["sha256"]:
            raise ValueError("内置参考文件 SHA-256 校验失败。")
        genes = _read_table(data)
    return {**meta, **genes, "mitochondria": genes["mitochondrial"], "chloroplast": genes["plastid"],
            "sets": genes, "counts": {g: len(genes[g]) for g in GROUPS}}


def reference_overlap(reference, gene_ids):
    """Report measurable coverage for each compartment on the matrix gene axis."""
    ids = set(gene_ids)
    return {g: {"matched": len(ids.intersection(reference[g])), "catalog": len(reference[g])}
            for g in GROUPS}


def resolve_quantification_reference(rid, custom_path=None):
    """A published assembly can be named even when it has no organelle QC gene set."""
    if rid in ("auto", "custom") or any(row["id"] == rid for row in list_references()):
        ref = resolve_reference(rid, custom_path)
        if ref.get("qc_only"):
            raise ValueError("所选参考用于计数矩阵的细胞器质控，请为读段定量选择参考组装或提供索引目录。")
        return ref
    from .genome_sources import candidates
    source = next((row for row in candidates() if row["id"] == rid), None)
    if source is None:
        raise ValueError(f"无法识别的定量参考版本：{rid}")
    return {key: source[key] for key in ("id", "label", "species", "assembly", "release", "accession")}
