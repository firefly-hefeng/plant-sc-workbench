"""Single operations on existing AnnData objects using the workbench's scientific kernels."""
import numpy as np
import pandas as pd
from scipy import sparse

from .advanced import integrate_representation, normalize_expression, select_features
from .qc import doublets


def checked_counts(matrix, integer=True, *, slot=""):
    source = f"所选计数矩阵（{slot}）" if slot else "所选计数矩阵"
    values = matrix.data if sparse.issparse(matrix) else np.asarray(matrix)
    if not np.isfinite(values).all() or (values < 0).any():
        raise ValueError(f"{source}须为有限的非负值")
    if integer and (values != np.floor(values)).any():
        raise ValueError(f"{source}含非整数")
    return sparse.csr_matrix(matrix)


def score_captures(obj, matrix, cfg, out):
    import anndata as ad

    captures = obj.obs["capture"].astype("string")
    if captures.isna().any() or captures.str.strip().str.lower().isin({"", "unknown", "unspecified", "未登记"}).any():
        raise ValueError("每个条码都需要真实的物理捕获编号")
    result = pd.DataFrame(index=obj.obs_names)
    records = []
    for capture, positions in captures.groupby(captures, observed=True).indices.items():
        idx = np.asarray(positions)
        group = ad.AnnData(matrix[idx], obs=pd.DataFrame(index=obj.obs_names[idx]), var=pd.DataFrame(index=obj.var_names))
        metrics = pd.DataFrame(index=group.obs_names)
        eligible = np.asarray(group.X.sum(axis=1)).ravel() > 0
        outcome = doublets(group, metrics, eligible, cfg | {"doublet_mode":"report"})
        result.loc[metrics.index, "doublet_score"] = metrics.doublet_score
        result.loc[metrics.index, "doublet_call"] = metrics.doublet_call
        records.append({"capture":str(capture),"cells":len(idx),"eligible_nonempty":int(eligible.sum()),**outcome})
    obj.obs["doublet_score"] = result.doublet_score
    obj.obs["doublet_call"] = pd.Categorical(result.doublet_call)
    known = result.doublet_call.isin(["predicted_doublet","predicted_singlet"])
    obj.obs["predicted_doublet"] = result.doublet_call.eq("predicted_doublet").astype("boolean").where(known)
    result.insert(0, "capture", captures)
    barcodes = obj.obs["barcode"].astype("string") if "barcode" in obj.obs else obj.obs_names.to_series()
    result.insert(1, "barcode", barcodes)
    if barcodes.isna().any() or barcodes.str.strip().eq("").any() or result.duplicated(["capture", "barcode"]).any():
        raise ValueError("双细胞评分的捕获与原始条码组合必须非空且唯一。")
    result.to_csv(out/"doublets.tsv",sep="\t",index_label="cell")
    return {"captures":records,"cells":obj.n_obs,"mode":"report"}, {}


def run_matrix_tool(module, obj, cfg, slots, out, warnings):
    if not obj.n_obs or not obj.n_vars or not obj.obs_names.is_unique or not obj.var_names.is_unique:
        raise ValueError("需要非空且唯一的细胞和基因标识")
    if module == "integrate":
        pca = np.asarray(obj.obsm["X_pca"])
        if pca.ndim != 2 or pca.shape[1] < 2 or not np.isfinite(pca).all():
            raise ValueError("批次校正需要至少两个有限的主成分")
        rep, pcs, integration = integrate_representation(obj, cfg | {"integration":"harmony"}, warnings)
        if integration["status"] != "computed":
            raise ValueError("Harmony 未执行：" + integration["reason"])
        return {"integration":integration,"representation":rep,"pca_components":pcs}, {"representation":"obsm/"+rep}

    if "counts" in slots:
        raw = obj.X if slots["counts"] == "X" else obj.layers["counts"]
        counts = checked_counts(raw, slot=slots["counts"])
        if module == "doublets":
            return score_captures(obj, counts, cfg, out)
        obj.layers["counts"] = counts
    if "aligned_corrected" in slots:
        obj.layers["soupx"] = checked_counts(obj.layers["soupx"], slot=slots["aligned_corrected"], integer=module=="hvg")
    if module == "normalize":
        layer = normalize_expression(obj, cfg)
        obj.uns.setdefault("workbench", {})["analysis_layer"] = layer
        return {"analysis_layer":layer,"target_sum":cfg["target_sum"]}, {"expression":"X","log_transform":"uns/log1p"}
    if module != "hvg":
        raise ValueError("未知矩阵工具")
    if "expression" in slots:
        values = obj.X.data if sparse.issparse(obj.X) else np.asarray(obj.X)
        if not np.isfinite(values).all() or (values < 0).any():
            raise ValueError("离散度法需有限非负的 log1p 表达矩阵")
        layer = "X"
    else:
        layer = "soupx" if "aligned_corrected" in slots else "counts"
    for field in ("means","dispersions_norm","variances_norm","highly_variable_nbatches"):
        if field in obj.var:
            del obj.var[field]
    selected, flavor, _ = select_features(obj, cfg, layer)
    obj.uns.setdefault("workbench", {})["hvg_input"] = layer
    return {"hvg":int(selected.sum()),"hvg_method":flavor,"analysis_layer":layer}, {"hvg":"var/highly_variable"}
