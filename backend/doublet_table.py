"""Bind reviewed, capture-specific Scrublet calls to the original barcode axis."""
import numpy as np
import pandas as pd


CALLS = ("predicted_doublet", "predicted_singlet", "score_only", "unassessed")


def apply_scores(obs, library):
    path = library.get("doublets_tsv")
    policy = library.get("doublet_policy") or "report"
    if policy not in ("report", "remove") or (policy == "remove" and not path):
        raise ValueError("双细胞处理需要选择配套评分表，并指定报告或剔除预测双细胞。")
    if not path:
        return {}
    scores = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    if not {"capture", "doublet_call", "doublet_score"} <= set(scores):
        raise ValueError("双细胞表需要 capture、doublet_score、doublet_call 及条码键。")
    capture = library["id"]
    scores = scores.loc[scores["capture"] == capture].copy()
    if scores.empty:
        raise ValueError(f"双细胞表缺少捕获 {capture}。")
    if "barcode" in scores:
        barcodes = scores["barcode"]
    elif "cell" in scores:
        # Earlier exports used the input obs_names, which can be bare or capture-qualified.
        keys = scores["cell"]
        bare = keys.isin(obs["barcode"]).all()
        qualified = keys.isin(obs.index).all()
        if bare and qualified and not keys.equals(keys.map(obs["barcode"])):
            raise ValueError(f"{capture} 的历史 cell 键有两种条码解释，请提供明确的 barcode 列。")
        if bare:
            barcodes = keys
        elif qualified:
            barcodes = keys.map(obs["barcode"])
        else:
            raise ValueError(f"{capture} 的历史双细胞表无法与原始条码对应。")
    else:
        raise ValueError("双细胞表需要 barcode 或历史 cell 列。")
    if barcodes.duplicated().any() or not barcodes.isin(obs["barcode"]).all():
        raise ValueError(f"{capture} 的双细胞表含重复条码或未登记条码。")
    if not obs.loc[obs["retained"], "barcode"].isin(barcodes).all():
        raise ValueError(f"{capture} 的双细胞表未覆盖全部拟保留条码。")
    scores.index = barcodes
    calls = scores["doublet_call"]
    if not calls.isin(CALLS).all():
        raise ValueError(f"{capture} 的 doublet_call 含未知判定。")
    values = pd.to_numeric(scores["doublet_score"].replace("", np.nan), errors="raise")
    if not values.dropna().between(0, 1).all() or (values.isna() & calls.ne("unassessed")).any():
        raise ValueError(f"{capture} 的已评分条码需要 0 到 1 之间的有限分数。")

    # Keep independent evidence separate from the QC tool's own score and decisions.
    by_barcode = obs["barcode"]
    obs["external_doublet_score"] = by_barcode.map(values).astype(float)
    obs["external_doublet_call"] = pd.Categorical(by_barcode.map(calls), categories=CALLS)
    before = obs["retained"].copy()
    if policy == "remove":
        positive = before & obs["external_doublet_call"].eq("predicted_doublet")
        unassessed = before & ~obs["external_doublet_call"].eq("predicted_singlet") & ~positive
        for mask, label in ((positive, "external_doublet"), (unassessed, "doublet_unassessed")):
            obs.loc[mask, "retained"] = False
            reasons = obs.loc[mask, "filter_reason"].fillna("").astype(str)
            obs.loc[mask, "filter_reason"] = np.where(reasons.eq(""), label, reasons + "|" + label)
    return {"policy": policy, "table_rows_for_capture": len(scores), "candidate_barcodes": len(obs),
            "retained_before_review": int(before.sum()), "retained_after_review": int(obs.retained.sum()),
            "removed_by_review": int((before & ~obs["retained"]).sum()),
            "calls": {label: int(calls.eq(label).sum()) for label in CALLS}}
