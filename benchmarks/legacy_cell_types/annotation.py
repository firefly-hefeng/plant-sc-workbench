"""Historical downstream comparator for the frozen 011/012 experiments."""
import argparse
import hashlib
import json
from pathlib import Path
import tempfile

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

PANELS = Path(__file__).resolve().parents[2] / "resources" / "markers"
DEFAULT_MARKER_PANELS = frozenset({"arabidopsis-root", "leaf-scrna-literature-v1", "pollen-snrna-literature-v1"})
RULE = dict(min_cells=10, min_support=2, min_prevalence=.15, min_delta=.10, min_score=.10, min_margin=.08)

def assembly_for_scope(species, reference):
    from backend.resources import list_references
    return next((row["assembly"] for row in list_references()
                 if row["species"] == species and
                 (reference == row["id"] or reference in row.get("assembly_aliases", ()))), reference)


def registered_panel(species, organ, modality, reference, panel_id=None):
    reference = assembly_for_scope(species, reference)
    for path in sorted(PANELS.glob("*.json")):
        if (panel_id and path.stem != panel_id) or (not panel_id and path.stem not in DEFAULT_MARKER_PANELS):
            continue
        data = path.read_bytes()
        panel = json.loads(data)
        panel_assembly = assembly_for_scope(panel["species"], panel["reference"])
        if (species, organ, reference) == (panel["species"], panel["organ"], panel_assembly) and modality in panel["modalities"]:
            return path.stem, panel, data
        if panel_id:
            raise ValueError(f"内置面板 {panel_id} 的物种、器官、模态或组装与本次输入不匹配")
    if panel_id:
        raise ValueError(f"未找到内置标记面板 {panel_id}，请核对参考目录")
    return None, None, None


def matching_panel(species, organ, modality, reference):
    return registered_panel(species, organ, modality, reference)[1]


def read_external_panel(path):
    data = Path(path).read_bytes()
    panel = json.loads(data)
    if not isinstance(panel, dict):
        raise ValueError("标记面板需要 JSON 对象")
    if any(not isinstance(panel.get(k), str) or not panel[k].strip() for k in ("species", "organ", "reference")):
        raise ValueError("外部面板需声明物种、器官和组装")
    modes = panel.get("modalities")
    if not isinstance(modes, list) or not modes or any(not isinstance(m, str) or not m.strip() for m in modes):
        raise ValueError("外部面板的 modalities 应为非空的模态列表")
    types = panel.get("types")
    if not isinstance(types, dict) or not types:
        raise ValueError("外部面板需列出至少一种细胞类型")
    for label, markers in types.items():
        if not label.strip() or label.strip().lower() == "unknown" or not isinstance(markers, dict):
            raise ValueError("外部面板含无效细胞类型")
        if not isinstance(markers.get("source"), str) or not markers["source"].strip():
            raise ValueError(f"{label} 缺少标记来源")
        positive, negative = markers.get("positive"), markers.get("negative", [])
        for genes in (positive, negative):
            if (not isinstance(genes, list) or any(not isinstance(g, str) or not g.strip() for g in genes)
                    or len(genes) != len(set(genes))):
                raise ValueError(f"{label} 的标记需要唯一、非空的基因 ID 列表")
        if not positive or set(positive).intersection(negative):
            raise ValueError(f"{label} 需要正向标记，且正负标记不可重叠")
    return panel, data


def external_panel(path, species, organ, modality, reference):
    panel, data = read_external_panel(path)
    scope = (panel["species"], panel["organ"], assembly_for_scope(panel["species"], panel["reference"]))
    if scope != (species, organ, assembly_for_scope(species, reference)) or modality not in panel["modalities"]:
        raise ValueError("外部面板的物种、器官、组装或模态与本次选择不匹配")
    return panel, data

def panel_genes(panel):
    return pd.Index(sorted({gene for markers in panel["types"].values()
                            for key in ("positive","negative") for gene in markers.get(key,[])}))

def annotate_clusters(obj, panel, method="specificity"):
    if method not in ("prevalence", "specificity"):
        raise ValueError("Unknown annotation method")
    if not obj.n_obs or not obj.var_names.is_unique or obj.obs["leiden"].isna().any():
        raise ValueError("Require unique gene IDs and complete cluster membership")
    raw = sparse.csr_matrix(obj.layers["counts"], copy=False)
    if not np.isfinite(raw.data).all() or (raw.data < 0).any() or (
            not np.issubdtype(raw.dtype,np.integer) and (np.floor(raw.data) != raw.data).any()):
        raise ValueError("注释需要非负、有限的整数 UMI。请核对 H5AD 中保存原始计数的层名或 X。")
    if not panel:
        return pd.Series("unknown", index=obj.obs_names), pd.DataFrame({"reason":["unsupported_scope"]})
    genes=panel_genes(panel).intersection(obj.var_names,sort=False)
    counts=raw[:,obj.var_names.get_indexer(genes)]
    counts.sum_duplicates()
    counts.eliminate_zeros()
    position={}
    for label,markers in panel["types"].items():
        position[label]=[genes.get_indexer(genes.intersection(markers.get(key,[]),sort=False))
                         for key in ("positive","negative")]
    groups = obj.obs["leiden"].astype(str)
    total = counts.getnnz(axis=0)
    choices, evidence = {}, []
    for cluster in sorted(groups.unique()):
        mask = groups.eq(cluster).to_numpy()
        n = mask.sum()
        detected = counts[mask].getnnz(axis=0)
        inside = detected / n
        delta = inside - (total - detected) / max(1, len(groups) - n)
        rows = []
        for label, markers in panel["types"].items():
            pos, neg = position[label]
            support = int((inside[pos] >= RULE["min_prevalence"]).sum())
            score = float(inside[pos].mean()) if pos.size else 0.
            reason = "" if support else "weak_detection"
            if method == "specificity":
                support = int(((inside[pos] >= RULE["min_prevalence"]) & (delta[pos] >= RULE["min_delta"])).sum())
                score = (float(delta[pos].mean()) if pos.size else 0.) - (float(np.maximum(delta[neg], 0).mean()) if neg.size else 0.)
                criteria = [(n==len(groups), "no_comparison_cells"), (pos.size < RULE["min_support"], "marker_ids_missing"), (n < RULE["min_cells"], "small_cluster"),
                            (support < RULE["min_support"], "insufficient_supported_markers"), (score < RULE["min_score"], "weak_specificity")]
                reason = next((msg for fail, msg in criteria if fail), "")
            rows.append(dict(cluster=cluster, candidate=label, n_cells=int(n), score=score, support=support,
                             positive=",".join(genes[pos]), negative=",".join(genes[neg]),
                             reason=reason, source=markers["source"]))
        rows.sort(key=lambda r: (-r["score"], r["candidate"]))
        best = rows[0]
        margin = best["score"] - (rows[1]["score"] if len(rows)>1 else 0.)
        rejection = best["reason"] or ("competing_labels" if method=="specificity" and margin < RULE["min_margin"] else "")
        choices[cluster] = "unknown" if rejection else best["candidate"]
        evidence.extend(dict(row, top_margin=margin, rejection=rejection, assigned=choices[cluster]) for row in rows)
    return groups.map(choices), pd.DataFrame(evidence)

def marker_detection(obj,panel):
    columns=["cluster","gene","measured","n_inside","n_outside","detected_inside","detected_outside",
             "rate_inside","rate_outside","difference"]
    if not panel:
        return pd.DataFrame(columns=columns)
    genes=panel_genes(panel)
    measured=pd.Index(genes).isin(obj.var_names)
    indices=obj.var_names.get_indexer(np.asarray(genes)[measured])
    x=sparse.csr_matrix(obj.layers["counts"][:,indices],copy=True)
    x.sum_duplicates()
    x.eliminate_zeros()
    total=x.getnnz(axis=0)
    groups=obj.obs.leiden.astype(str)
    rows=[]
    for cluster in sorted(groups.unique()):
        mask=groups.eq(cluster).to_numpy()
        inside=int(mask.sum());outside=len(mask)-inside
        detected=x[mask].getnnz(axis=0)
        record=pd.DataFrame({"cluster":cluster,"gene":genes,"measured":measured,"n_inside":inside,"n_outside":outside})
        record.loc[measured,"detected_inside"]=detected
        record.loc[measured,"detected_outside"]=total-detected
        record["rate_inside"]=record.detected_inside/inside
        record["rate_outside"]=record.detected_outside/outside if outside else np.nan
        record["difference"]=record.rate_inside-record.rate_outside
        rows.append(record)
    return pd.concat(rows,ignore_index=True)[columns] if rows else pd.DataFrame(columns=columns)

def panel_support(detection, panel, method):
    """Identify type markers missing from the gene axis or silent in every retained cell."""
    columns = ["candidate", "positive_markers", "positive_measured", "positive_detected",
               "required_positive", "axis_sufficient", "detection_sufficient", "missing_ids", "silent_ids"]
    if not panel:
        return pd.DataFrame(columns=columns)
    # Each cluster row partitions the same cells into inside/outside, so their sum is global.
    genes = detection.drop_duplicates("gene").set_index("gene")
    measured = set(genes.index[genes.measured])
    detected = set(genes.index[(genes.detected_inside + genes.detected_outside) > 0])
    required = RULE["min_support"] if method == "specificity" else 1
    rows = []
    for label, markers in panel["types"].items():
        positive = set(markers.get("positive", []))
        on_axis = positive & measured
        expressed = positive & detected
        rows.append([label, len(positive), len(on_axis), len(expressed), required,
                     len(on_axis) >= required, len(expressed) >= required,
                     ",".join(sorted(positive - on_axis)), ",".join(sorted(on_axis - expressed))])
    return pd.DataFrame(rows, columns=columns)

def run_annotation(input_path, output_folder, species, organ, modality, reference, method="specificity",
                   panel_path=None, cluster_key="leiden", counts_layer="counts", panel_id=None):
    source, out = Path(input_path).resolve(strict=True), Path(output_folder).resolve()
    if out.exists():
        raise ValueError("请选择新的注释结果目录")
    if panel_id and panel_path:
        raise ValueError("内置面板 ID 与外部面板路径只能指定一项")
    resolved_id = None
    if panel_path:
        panel, panel_bytes = external_panel(panel_path, species, organ, modality, reference)
    else:
        resolved_id, panel, panel_bytes = registered_panel(species, organ, modality, reference, panel_id)
    obj = ad.read_h5ad(source)
    if not obj.n_obs or not obj.obs_names.is_unique or cluster_key not in obj.obs:
        raise ValueError(f"输入需要唯一条码及已有的 obs/{cluster_key} 分区")
    groups = obj.obs[cluster_key]
    if groups.isna().any() or groups.astype(str).str.strip().eq("").any():
        raise ValueError("输入分群含缺失的簇成员")
    if counts_layer != "X" and counts_layer not in obj.layers:
        raise ValueError(f"输入缺少指定的整数计数层 {counts_layer}")
    counts = obj.X if counts_layer == "X" else obj.layers[counts_layer]
    if counts is None:
        raise ValueError("输入缺少 X 矩阵，请指定保存原始整数计数的层，例如 counts。")
    if counts_layer == "X" and "log1p" in obj.uns:
        raise ValueError("X 带有 log1p 元数据。请选择有明确来源的原始整数计数层，例如 counts。")
    obj.obs["leiden"] = groups
    obj.layers["counts"] = counts
    labels, evidence = annotate_clusters(obj, panel, method)
    detection = marker_detection(obj, panel)
    support = panel_support(detection, panel, method)
    by_cluster = evidence.drop_duplicates("cluster").set_index("cluster")["rejection"] if panel else None
    reason = obj.obs.leiden.astype(str).map(by_cluster).fillna("") if panel else "unsupported_scope"
    capture = obj.obs.get("capture")
    if capture is None:
        capture = pd.Series("unspecified", index=obj.obs_names)
        n_cells_without_capture = obj.n_obs
    else:
        capture = capture.astype("string")
        capture = capture.mask(capture.str.strip().eq(""))
        n_cells_without_capture = int(capture.isna().sum())
    details = pd.DataFrame({"cell_type": labels, "cluster":obj.obs.leiden.astype(str),
                            "capture":capture,"reason":reason},index=obj.obs_names)
    decisions = details.assign(assigned=details.cell_type.ne("unknown"))
    coverage = decisions.groupby("capture",observed=True,dropna=False).assigned.agg(cells_after_qc="size", assigned="sum")
    coverage["unknown"] = coverage.cells_after_qc - coverage.assigned
    coverage["coverage_after_qc"] = coverage.assigned / coverage.cells_after_qc
    with source.open("rb") as stream:
        input_hash = hashlib.file_digest(stream, "sha256").hexdigest()
    receipt = dict(input=str(source), input_sha256=input_hash, method=method, rule=RULE,
                   cluster_key=cluster_key, counts_layer=counts_layer,
                   panel_origin="researcher" if panel_path else "registry" if panel else "unavailable",
                   panel_id=resolved_id, panel_selection="external" if panel_path else "explicit" if panel_id else "auto",
                   panel_sha256=hashlib.sha256(json.dumps(panel, sort_keys=True).encode()).hexdigest() if panel else None,
                   species=species, organ=organ, modality=modality, reference=reference,
                   reference_assembly=assembly_for_scope(species, reference), supported=bool(panel),
                   n_cells=len(labels), n_cells_without_capture=n_cells_without_capture,
                   n_assigned=int(decisions.assigned.sum()), output=str(out),
                   rejection_counts=decisions.loc[~decisions.assigned, "reason"].value_counts().to_dict(),
                   panel_type_count=len(support), types_with_required_measured_markers=int(support.axis_sufficient.sum()),
                   types_with_required_detected_markers=int(support.detection_sufficient.sum()))
    out.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(dir=out.parent) as temp:
        staged = Path(temp)/"annotation"
        staged.mkdir()
        details.to_csv(staged/"annotations.tsv",sep="\t",index_label="cell")
        coverage.to_csv(staged/"coverage.tsv",sep="\t")
        evidence.to_csv(staged/"evidence.tsv",sep="\t",index=False)
        detection.to_csv(staged/"marker_detection.tsv",sep="\t",index=False)
        support.to_csv(staged/"panel_support.tsv",sep="\t",index=False)
        if panel_bytes is not None:
            (staged/"reference-panel.json").write_bytes(panel_bytes)
            receipt.update(panel_file="reference-panel.json", panel_file_sha256=hashlib.sha256(panel_bytes).hexdigest())
            if panel_path:
                receipt["panel_path"] = str(Path(panel_path).resolve())
        (staged/"receipt.json").write_text(json.dumps(receipt,ensure_ascii=False,indent=2),encoding="utf8")
        staged.rename(out)
    return receipt

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("input", "out", "species", "organ", "modality", "reference"):
        parser.add_argument("--"+name, required=True)
    parser.add_argument("--method", choices=("specificity","prevalence"), default="specificity")
    parser.add_argument("--panel-path")
    parser.add_argument("--panel-id", help="Registered marker panel ID for the selected scope")
    parser.add_argument("--cluster-key", default="leiden")
    parser.add_argument("--counts-layer", default="counts")
    args = parser.parse_args()
    print(json.dumps(run_annotation(args.input,args.out,args.species,args.organ,args.modality,args.reference,args.method,
                                    args.panel_path, args.cluster_key, args.counts_layer, args.panel_id),
                     ensure_ascii=False))

if __name__=="__main__":
    main()

