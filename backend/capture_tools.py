"""Per-capture quality assessment and explicit, QC-table-driven count alignment."""
import numpy as np
import pandas as pd

from .analysis import _capture, _json, _library_list, _load_correction, _merge
from .qc import DESIGN_FIELDS, capture_design, capture_metrics, parameters, read_counts


def quality_tables(spec, out):
    cfg = parameters(spec["params"])
    records, warnings, frames = [], [], []
    for i, lib in enumerate(_library_list(spec, independent_qc=True), 1):
        obj, record, notes = _capture(lib, spec["reference"], cfg, predict=True, keep_design=True)
        folder = out / "captures" / f"{i:03d}"
        folder.mkdir(parents=True)
        obj.obs.to_csv(folder / "qc.tsv", sep="\t", index_label="cell_id")
        record["observed_design"] = {field:obj.obs[field].unique().tolist() for field in DESIGN_FIELDS if field in obj.obs}
        record["sample_from_capture_cells"] = int(obj.obs.sample_from_capture.sum())
        records.append(record)
        warnings.extend(notes)
        frames.append(obj.obs)
    _tables(out, pd.concat(frames), records, warnings, "qc")


def _read_decisions(lib, obj, reference=None):
    dtype = {k: str for k in ("cell_id", "barcode", "capture", "retained", *DESIGN_FIELDS)}
    if lib.get("qc_tsv"):
        table = pd.read_csv(lib["qc_tsv"], sep="\t", dtype=dtype, keep_default_na=False)
    else:
        table = pd.DataFrame({"barcode": obj.obs_names.tolist(), "retained": "true"})
    if not {"barcode", "retained"} <= set(table):
        raise ValueError("QC 表需要 barcode 和 retained 两列")
    if "capture" in table and not table["capture"].eq(lib["id"]).all():
        raise ValueError("QC 表与提供的捕获 ID 不匹配")
    if table["barcode"].duplicated().any() or set(table["barcode"]) != set(obj.obs_names):
        raise ValueError("QC 表必须为本捕获的每个原始条码恰好提供一次决定")
    table = table.set_index("barcode", drop=False).loc[obj.obs_names].copy()
    retained = table["retained"].str.strip().str.lower().map({"true": True, "false": False, "1": True, "0": False})
    if retained.isna().any():
        raise ValueError("retained 应填 True 或 False")
    totals = np.asarray(obj.X.sum(axis=1)).ravel()
    if "total_counts" in table and not np.array_equal(pd.to_numeric(table["total_counts"]), totals):
        raise ValueError("QC 表的逐条码 UMI 总数与本捕获输入不同")
    metrics, _ = capture_metrics(obj, reference)
    for column in ("n_genes", "top1_gene_pct", "mito_pct", "plastid_pct"):
        if column in table:
            actual = pd.to_numeric(table[column], errors="coerce").to_numpy()
            expected = metrics[column].to_numpy()
            if not np.allclose(actual, expected, rtol=1e-6, atol=1e-8, equal_nan=True):
                raise ValueError(f"QC 表的 {column} 与本捕获实际矩阵不符")
    table["retained"] = retained
    table["total_counts"] = totals
    table["capture"] = lib["id"]
    if "filter_reason" not in table:
        table["filter_reason"] = np.where(retained, "", "input_qc")
    for key, values in capture_design(obj, lib, table).items():
        table[key] = values
    table.index = pd.Index([f"{lib['id']}:{barcode}" for barcode in obj.obs_names], name="cell_id")
    if "cell_id" in table:
        if not table.index.equals(pd.Index(table.pop("cell_id"))):
            raise ValueError("QC 表的 cell_id 与捕获、条码不一致")
    # Numeric quality columns can be empty when a reference has zero coverage.
    for col in ("mito_pct", "plastid_pct", "doublet_score"):
        if col in table:
            table[col] = pd.to_numeric(table[col].mask(table[col].eq("")))
    if "predicted_doublet" in table:
        field = table["predicted_doublet"].astype("string").str.strip().str.lower()
        known = field.isin(["true", "1", "false", "0"])
        if (field.ne("") & ~known).any():
            raise ValueError("predicted_doublet 应填 True、False 或留空表示未判定")
        calls = field.map({"true": True, "1": True, "false": False, "0": False}).astype("boolean")
        # Earlier workbench QC tables wrote False for unassessed barcodes.
        if "doublet_score" in table and "doublet_call" not in table:
            calls = calls.mask(table.doublet_score.isna() & calls.eq(False))
        table["predicted_doublet"] = calls
    return table


def merge_counts(spec, out):
    from .doublet_table import apply_scores
    objects, records = [], []
    for lib in _library_list(spec):
        obj = read_counts(lib["path"], lib.get("counts_layer"), keep_design=True, capture_id=lib["id"])
        obj.obs = _read_decisions(lib, obj, spec.get("reference"))
        review = apply_scores(obj.obs, lib)
        if lib.get("corrected_path"):
            _load_correction(lib, obj)
        objects.append(obj)
        records.append({"id": lib["id"], "input_cells": obj.n_obs, "input_genes": obj.n_vars,
                        "sample_from_capture_cells": int(obj.obs.sample_from_capture.sum()),
                        "observed_design": {field:obj.obs[field].unique().tolist() for field in DESIGN_FIELDS if field in obj.obs},
                        "retention_input": "qc_tsv" if lib.get("qc_tsv") else "all_supplied_barcodes"})
        if review:
            records[-1]["doublet_review"] = review
    if len({"soupx" in obj.layers for obj in objects}) != 1:
        raise ValueError("每个捕获需提供同一组计数层")
    merged, qc = _merge(objects, records, parameters(spec["params"]), alignment_only=True)
    merged.uns["workbench_merged_counts"] = True
    merged.write_h5ad(out / "component.h5ad", compression="gzip")
    _tables(out, qc, records, [], "merge", genes=merged.n_vars)


def _tables(out, qc, records, warnings, module, **extra):
    qc.to_csv(out / "qc_cells.tsv", sep="\t", index_label="cell_id")
    simple = [{k: v for k, v in row.items() if not isinstance(v, dict)} for row in records]
    pd.DataFrame(simple).to_csv(out / "qc_libraries.tsv", sep="\t", index=False)
    _json(out / "summary.json", {"module": module, "input_cells": len(qc),
          "retained_cells": int(qc["retained"].sum()), "libraries": records, "warnings": warnings, **extra})
