"""Frozen, evidence-aware metrics for the plant full-flow bench."""
from pathlib import Path
import json

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse
from sklearn.metrics import adjusted_rand_score


def load_key(path):
    return pd.read_csv(path, sep="\t", dtype=str)


def object_audit(obj, expected_cells, expected_genes):
    counts = sparse.csr_matrix(obj.layers["counts"] if "counts" in obj.layers else obj.X)
    issues = []
    if obj.shape != (expected_cells, expected_genes):
        issues.append(f"形状 {obj.shape} 与冻结输入 {(expected_cells, expected_genes)} 不符")
    if not obj.obs_names.is_unique:
        issues.append("细胞 ID 不唯一")
    if not obj.var_names.is_unique:
        issues.append("基因 ID 不唯一")
    if not np.isfinite(counts.data).all():
        issues.append("计数含非有限值")
    if (counts.data < 0).any():
        issues.append("计数含负值")
    if (counts.data != np.floor(counts.data)).any():
        issues.append("计数含非整数")
    return {"cells": obj.n_obs, "genes": obj.n_vars, "nonzero": int(counts.nnz),
            "total_umi": float(counts.sum()), "issues": issues}


def _joined_structure(obj, key):
    # 分析对象会保留作者字段；评分时始终以冻结的作者键为准。
    predictions = obj.obs.drop(columns=key.columns, errors="ignore")
    if not predictions.index.equals(key.index) and "barcode" in predictions and predictions["barcode"].is_unique:
        predictions = predictions.copy()
        predictions.index = predictions["barcode"].astype(str)
    return predictions.join(key, how="left")


def structure_score(obj, key, author_cluster, author_cell_type, truth):
    joined = _joined_structure(obj, key)
    result = {}
    for name, column in (("cluster", author_cluster), ("cell_type_simple", author_cell_type), ("truth", truth)):
        reference = joined[column].astype("string")
        known = reference.notna() & ~reference.str.lower().isin(["", "unknown", "unassigned", "na", "nan"])
        prediction = joined.leiden.astype("string")
        common = known & prediction.notna()
        result[name] = {"input": len(joined), "reference": int(known.sum()), "common": int(common.sum()),
                        "clusters": int(prediction.nunique()), "ari": adjusted_rand_score(reference[common], prediction[common]) if common.any() else None}
    return result


def structure_errors(obj, key, author_cluster, author_cell_type, truth):
    joined = _joined_structure(obj, key)
    result = {}
    for name, column in (("cluster", author_cluster), ("cell_type_simple", author_cell_type), ("truth", truth)):
        reference = joined[column].astype("string")
        known = reference.notna() & ~reference.str.lower().isin(["", "unknown", "unassigned", "na", "nan"])
        common = known & joined.leiden.notna()
        frame = pd.DataFrame({"reference":reference[common].astype(str), "prediction":joined.loc[common, "leiden"].astype(str)})
        pairs = frame.value_counts().reset_index(name="cells")
        pairs["fraction_within_reference"] = pairs["cells"]/pairs["reference"].map(frame.groupby("reference").size())
        authors = []
        for label, group in frame.groupby("reference"):
            dominant = group["prediction"].value_counts()
            authors.append({"reference":label, "cells":len(group), "predicted_clusters":int(group["prediction"].nunique()),
                            "dominant_prediction":dominant.index[0], "dominant_cells":int(dominant.iloc[0]),
                            "dominant_fraction":float(dominant.iloc[0]/len(group))})
        result[name] = {"input":len(joined), "evaluated":len(frame), "missing_reference":int((~known).sum()),
                        "missing_prediction":int((known & joined.leiden.isna()).sum()), "pairs":pairs.to_dict("records"),
                        "author_groups":authors}
    return result


def marker_score(result_path, key, panel_path, truth, top_n=50):
    panel = json.loads(Path(panel_path).read_text(encoding="utf-8"))
    markers = pd.read_csv(result_path, sep="\t")
    rows = []
    for group in sorted(markers.group.unique()):
        ranked = markers[markers.group == group].sort_values("logfoldchanges", ascending=False).head(top_n)
        selected = set(ranked.names.astype(str))
        truth_values = set(key.loc[key[truth] == group, "original"].dropna().astype(str))
        for cell_type, definition in panel["types"].items():
            positive = set(definition.get("positive", []))
            if not positive:
                continue
            rows.append({"group": str(group), "cell_type": cell_type, "top_n": len(selected),
                         "panel_markers": len(positive), "recovered": len(selected & positive),
                         "recall": len(selected & positive)/len(positive),
                         "author_cells": len(truth_values)})
    return rows


def marker_diagnostics(result_path, panel_path, top_n=50):
    """Report full-rank evidence behind a thresholded marker recall score."""
    panel = json.loads(Path(panel_path).read_text(encoding="utf-8"))
    markers = pd.read_csv(result_path, sep="\t")
    rows = []
    for group in sorted(markers.group.unique()):
        ranked = markers[markers.group == group].sort_values("logfoldchanges", ascending=False).reset_index(drop=True)
        for cell_type, definition in panel["types"].items():
            for gene in definition.get("positive", []):
                hits = ranked.index[ranked.names.astype(str) == gene].tolist()
                row = {"group":str(group), "cell_type":cell_type, "gene":gene, "present":bool(hits),
                       "rank":hits[0]+1 if hits else None, "in_top_n":bool(hits and hits[0] < top_n)}
                if hits:
                    hit = ranked.iloc[hits[0]]
                    row.update(logfoldchanges=float(hit.logfoldchanges), pct_nz_group=float(hit.pct_nz_group),
                               pct_nz_reference=float(hit.pct_nz_reference))
                rows.append(row)
    return rows


def trajectory_score(summary, root_group, later_group):
    methods = summary["methods"] if "methods" in summary else summary
    rows = {row["group"]: row for row in methods["group_pseudotime"]}
    if root_group not in rows or later_group not in rows:
        raise ValueError("轨迹缺少先验根群或后发群")
    root, later = rows[root_group], rows[later_group]
    return {"root_group": root_group, "later_group": later_group, "root_median": root["median"],
            "later_median": later["median"], "later_minus_root": later["median"]-root["median"],
            "direction_supported": later["median"] > root["median"],
            "root_cell": methods["root_cell"], "root_method": methods["root_method"]}


def repeated_sample_score(summary):
    methods = summary["methods"] if "methods" in summary else summary
    rows = []
    for group in methods["groups"]:
        rows.append({"group": group["group"], "profiles": group["profiles"],
                     "reference_replicates": group["reference_replicates"], "test_replicates": group["test_replicates"],
                     "tested_genes": group["tested_genes"], "padj_0_05": group["padj_0_05"]})
    return rows


def communication_score(summary):
    methods = summary["methods"] if "methods" in summary else summary
    return {"pairs_in_resource": methods["pairs_in_resource"], "matched_pairs": methods["matched_pairs"],
            "tested_interactions": methods["tested_interactions"], "permutations": methods["permutations"],
            "padj_0_05": methods["padj_0_05"]}


def annotation_score(summary):
    methods = summary["methods"] if "methods" in summary else summary
    assigned = sum(cells for label, cells in methods["cell_types"].items() if label != "Unassigned")
    unassigned = methods["unassigned_cells"]
    return {"groups":len(methods["cell_types"]), "mapped_groups":len(methods["cell_types"])-("Unassigned" in methods["cell_types"]),
            "assigned_cells":assigned, "unassigned_cells":unassigned, "input_cells":assigned+unassigned,
            "cell_types":methods["cell_types"]}


def abundance_score(summary):
    methods = summary["methods"] if "methods" in summary else summary
    return {"groups":methods["groups"], "samples":methods["samples"], "engine":methods["engine"],
            "reference_level":methods["reference_level"], "test_level":methods["test_level"]}


def enrichment_score(summary):
    methods = summary["methods"] if "methods" in summary else summary
    return {"source":methods["source"], "group":methods["group"], "query_genes":methods["query_genes"],
            "background_genes":methods["background_genes"], "tested_sets":methods["tested_sets"],
            "excluded_query_genes":methods["excluded_query_genes"], "padj_0_05":methods["padj_0_05"]}


def integration_score(summary):
    methods = summary["methods"] if "methods" in summary else summary
    integration = methods["integration"]
    result = {"status":integration["status"], "selected":integration["selected"]}
    if "before" in integration:
        result.update(before=integration["before"], after=integration["after"],
                      neighbor_retention=integration["neighbor_retention"])
    return result


def partition_stability(objects):
    """Compare partitions from the same cells across seeds without using author labels."""
    labels = {}
    for seed, obj in objects.items():
        key = obj.obs.barcode.astype(str) if "barcode" in obj.obs else obj.obs_names.astype(str)
        if not key.is_unique:
            raise ValueError("稳定性比较要求唯一的细胞条码")
        labels[str(seed)] = pd.Series(obj.obs.leiden.astype(str).to_numpy(), index=key)
    if len(labels) < 2:
        raise ValueError("至少需要两个 seed 才能评价稳定性")
    common = set.intersection(*(set(series.index) for series in labels.values()))
    if not common or any(len(series) != len(common) for series in labels.values()):
        raise ValueError("各 seed 的细胞集合不一致")
    ordered = sorted(common)
    aligned = {seed:series.loc[ordered] for seed,series in labels.items()}
    rows = []
    seeds = sorted(aligned, key=int)
    for index, left in enumerate(seeds):
        for right in seeds[index+1:]:
            rows.append({"left_seed":int(left), "right_seed":int(right),
                         "ari":float(adjusted_rand_score(aligned[left], aligned[right]))})
    values = [row["ari"] for row in rows]
    return {"evaluated_cells":len(ordered), "pairs":rows,
            "median_ari":float(np.median(values)), "min_ari":float(np.min(values))}
