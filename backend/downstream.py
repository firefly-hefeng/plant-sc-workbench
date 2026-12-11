"""Validated downstream analyses sharing the workbench's frozen H5AD handoff."""
from pathlib import Path
import json
import re

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse, stats

from .ports import artifact

ACTIONS = ("markers", "annotate", "score_genes", "pseudobulk", "abundance", "enrichment", "trajectory", "communication")


def _safe(value):
    text = re.sub(r"[^A-Za-z0-9_.-]+", "_", str(value)).strip("_")
    return text or "group"


def _bh(values):
    p = pd.Series(values, dtype="float64")
    result = pd.Series(np.nan, index=p.index, dtype="float64")
    good = p.notna()
    n = int(good.sum())
    if n:
        observed = p[good].to_numpy()
        order = np.argsort(observed, kind="stable")
        ranked = observed[order]
        adjusted = np.minimum.accumulate((ranked * n / np.arange(1, n + 1))[::-1])[::-1]
        restored = np.empty(n, dtype="float64")
        restored[order] = np.minimum(adjusted, 1)
        result.loc[good] = restored
    return result.to_numpy()


def _labels(obj, key, *, minimum=1):
    if not key or key not in obj.obs:
        raise ValueError(f"请选择存在的分组字段：{key or '未指定'}")
    values = obj.obs[key]
    if values.isna().any() or (values.astype(str).str.strip() == "").any():
        raise ValueError(f"分组字段 {key} 含缺失值")
    labels = values.astype(str)
    if labels.nunique() < minimum:
        raise ValueError(f"字段 {key} 至少需要 {minimum} 个不同分组")
    return labels


def _counts(obj, slots):
    matrix = obj.layers["counts"] if slots.get("counts") == "layers/counts" else obj.X
    if slots.get("counts") == "X" and "uns/log1p" in obj.uns:
        raise ValueError("对数表达不能作为原始计数，请提供 layers/counts")
    matrix = sparse.csr_matrix(matrix)
    if not np.isfinite(matrix.data).all() or (matrix.data < 0).any() or (matrix.data != np.floor(matrix.data)).any():
        raise ValueError("该分析需要有限、非负的原始整数 UMI")
    return matrix


def _expression(obj):
    if "log1p" not in obj.uns:
        raise ValueError("该分析需要已归一化的对数表达 X 及其 uns/log1p 元数据，请先完成归一化")
    matrix = sparse.csr_matrix(obj.X)
    if not np.isfinite(matrix.data).all():
        raise ValueError("表达矩阵含非有限值")
    return matrix


def _table(frame, path):
    frame.to_csv(path, sep="\t", index=False, encoding="utf-8")
    return [artifact(path)]


def _figure(fig, out, stem):
    for suffix in ("png", "svg"):
        fig.savefig(out/(stem+"."+suffix), dpi=180, bbox_inches="tight")
    return [artifact(out/(stem+".png")), artifact(out/(stem+".svg"))]


def _bar(frame, out, stem, title, value, label, color="#2b6f55"):
    import matplotlib.pyplot as plt
    frame = frame.copy()
    fig, ax = plt.subplots(figsize=(8, max(3.2, len(frame)*.34+1)))
    y = np.arange(len(frame))
    ax.barh(y, frame[value].to_numpy(), color=color)
    ax.set_yticks(y, frame[label].astype(str))
    ax.invert_yaxis()
    ax.set(xlabel=value.replace("_", " "), title=title)
    return _figure(fig, out, stem)


def _embedding(obj):
    if "X_umap" not in obj.obsm:
        return None
    return np.asarray(obj.obsm["X_umap"])[:, :2]


def _scatter(obj, values, out, stem, title, categorical=False):
    import matplotlib.pyplot as plt
    coords = _embedding(obj)
    if coords is None:
        return []
    fig, ax = plt.subplots(figsize=(7.2, 5.6))
    if categorical:
        for group in pd.unique(values):
            selected = np.asarray(values == group)
            ax.scatter(coords[selected, 0], coords[selected, 1], s=6, alpha=.7, label=str(group))
        ax.legend(markerscale=2, fontsize=8, frameon=False)
    else:
        points = ax.scatter(coords[:, 0], coords[:, 1], c=np.asarray(values, dtype=float), s=6, cmap="viridis")
        fig.colorbar(points, ax=ax)
    ax.set(xlabel="UMAP1", ylabel="UMAP2", title=title)
    return _figure(fig, out, stem)


def _markers(obj, cfg, slots, out):
    import scanpy as sc
    _expression(obj)
    groupby = cfg.get("groupby", "leiden")
    labels = _labels(obj, groupby, minimum=2)
    obj.obs[groupby] = pd.Categorical(labels)
    method = cfg.get("marker_method", "wilcoxon")
    if method != "wilcoxon":
        raise ValueError("探索性标记当前固定使用 Wilcoxon rank-sum")
    sc.tl.rank_genes_groups(obj, groupby, method="wilcoxon", pts=True, corr_method="benjamini-hochberg", tie_correct=True)
    groups = list(obj.uns["rank_genes_groups"]["names"].dtype.names)
    frames, tops = [], []
    min_logfc = float(cfg.get("marker_logfc", .5))
    min_pct = float(cfg.get("marker_min_pct", .25))
    max_ref = float(cfg.get("marker_max_reference_pct", .75))
    top_n = int(cfg.get("marker_top_n", 10))
    for group in groups:
        frame = sc.get.rank_genes_groups_df(obj, group=str(group))
        frame.insert(0, "group", str(group))
        frames.append(frame)
        selected = frame[(frame.logfoldchanges >= min_logfc) & (frame.pct_nz_group >= min_pct) &
                         (frame.pct_nz_reference <= max_ref)].head(top_n)
        tops.append(selected)
    markers = pd.concat(frames, ignore_index=True)
    top = pd.concat(tops, ignore_index=True) if any(len(x) for x in tops) else markers.head(0)
    outputs = {"marker_table": _table(markers, out/"markers.tsv"),
               "marker_shortlist": _table(top, out/"marker_shortlist.tsv")}
    var_names = {str(group): markers.loc[markers.group == group, "names"].tolist()[:5] for group in groups}
    var_names = {group: genes for group, genes in var_names.items() if genes}
    if var_names:
        sc.pl.dotplot(obj, var_names=var_names, groupby=groupby, show=False)
        import matplotlib.pyplot as plt
        outputs["marker_figure"] = _figure(plt.gcf(), out, "markers")
    methods = {"groupby": groupby, "groups": {str(group): int((labels == group).sum()) for group in groups},
               "ranked_rows": len(markers), "shortlist_rows": len(top),
               "filters": {"logfoldchanges": min_logfc, "pct_nz_group": min_pct, "pct_nz_reference": max_ref}}
    warnings = ["标记用于探索和人工注释；同一数据定义分组后的 p 值不作为细胞类型或条件差异的独立证据。"]
    return methods, outputs, warnings


def _read_mapping(path, groupby):
    with Path(path).open(encoding="utf-8-sig") as stream:
        header = stream.readline().rstrip("\r\n").split("\t")
    if len(header) != len(set(header)):
        raise ValueError("注释映射包含重复列名；来源列请命名为 group，目标列请命名为 cell_type")
    frame = pd.read_csv(path, sep=None, engine="python", dtype=str).fillna("")
    source = "group" if "group" in frame else groupby
    if source not in frame or "cell_type" not in frame:
        raise ValueError(f"注释映射需要列 {groupby}（或 group）和 cell_type")
    frame["source_group"] = frame[source].str.strip()
    frame["cell_type"] = frame["cell_type"].str.strip()
    if (frame.source_group == "").any() or (frame.cell_type == "").any():
        raise ValueError("注释映射的分组和 cell_type 不能为空")
    if frame.source_group.duplicated().any():
        raise ValueError("注释映射中同一分组出现多次")
    return frame


def _annotate(obj, cfg, slots, out, spec):
    groupby = cfg.get("groupby", "leiden")
    labels = _labels(obj, groupby)
    path = cfg.get("annotation_map")
    if not path or not Path(path).is_file():
        raise ValueError("请选择研究者审核后的注释映射 TSV")
    mapping = _read_mapping(path, groupby)
    assigned = labels.map(mapping.set_index("source_group").cell_type).fillna("Unassigned")
    obj.obs["annotation_source_group"] = labels.to_numpy()
    obj.obs["cell_type"] = pd.Categorical(assigned)
    evidence = mapping.set_index("source_group")
    review = pd.DataFrame({"group": pd.unique(labels)})
    review["cell_type"] = review.group.map(evidence.cell_type).fillna("Unassigned")
    if "evidence" in mapping:
        review["evidence"] = review.group.map(evidence.evidence).fillna("")
    counts = labels.value_counts()
    review["cells"] = review.group.map(counts).astype(int)
    obj.uns["cell_annotation"] = {"method": "researcher_reviewed_mapping", "groupby": groupby,
                                  "mapping_file": str(Path(path).resolve()), "unassigned_groups": int((review.cell_type == "Unassigned").sum())}
    outputs = {"annotation_table": _table(review, out/"annotation_review.tsv")}
    from .cell_table import write_cell_table
    write_cell_table(obj, out/"cells.tsv")
    outputs["cell_table"] = [artifact(out/"cells.tsv")]
    methods = {"groupby": groupby, "cell_types": assigned.value_counts().to_dict(),
               "unassigned_cells": int((assigned == "Unassigned").sum())}
    warnings = []
    if (assigned == "Unassigned").any():
        warnings.append("未映射分组保留为 Unassigned，未从分析对象中删除。")
    return methods, outputs, warnings


def read_gmt(path):
    sets = []
    with Path(path).open(encoding="utf-8-sig") as stream:
        for line in stream:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 3:
                continue
            genes = list(dict.fromkeys(gene.strip() for gene in fields[2:] if gene.strip()))
            sets.append((fields[0].strip(), fields[1].strip(), genes))
    if not sets:
        raise ValueError("GMT 文件没有有效基因集")
    return sets


def _score_genes(obj, cfg, slots, out, spec):
    import scanpy as sc
    _expression(obj)
    path = cfg.get("gene_sets")
    if not path or not Path(path).is_file():
        raise ValueError("请选择用于逐细胞评分的 GMT 文件")
    terms = read_gmt(path)
    keys = ["score_" + _safe(term) for term, _, _ in terms]
    duplicated = sorted({key for key in keys if keys.count(key) > 1})
    if duplicated:
        raise ValueError("基因集名称清洗后发生列名冲突：" + "、".join(duplicated))
    reports, columns = [], []
    for term, _, genes in terms:
        matched = [gene for gene in genes if gene in obj.var_names]
        missing = sorted(set(genes) - set(matched))
        if len(matched) < int(cfg.get("min_set_size", 3)):
            reports.append({"gene_set": term, "status": "insufficient_genes", "matched": len(matched), "missing_genes": ";".join(missing)})
            continue
        key = "score_" + _safe(term)
        try:
            sc.tl.score_genes(obj, matched, ctrl_size=min(50, max(1, obj.n_vars // 2)), n_bins=min(25, obj.n_vars),
                              score_name=key, random_state=int(cfg.get("seed", 42)))
            status = "scored"
        except RuntimeError as error:
            if "No control genes found" not in str(error):
                raise
            sc.tl.score_genes(obj, matched, ctrl_as_ref=False, score_name=key, random_state=int(cfg.get("seed", 42)))
            status = "scored_without_control_set"
        columns.append(key)
        reports.append({"gene_set": term, "status": status, "matched": len(matched), "missing_genes": ";".join(missing), "score_column": key})
    if not columns:
        raise ValueError("没有基因集达到当前数据的最少匹配基因数")
    outputs = {"gene_score_table": _table(pd.DataFrame(reports), out/"gene_score_report.tsv")}
    from .cell_table import write_cell_table
    write_cell_table(obj, out/"cells.tsv")
    outputs["cell_table"] = [artifact(out/"cells.tsv")]
    methods = {"scored_sets": len(columns), "score_columns": columns, "report": reports}
    return methods, outputs, ["模块分数是当前数据内的相对量，不能直接移植其他研究的绝对阈值。"]


def _design(obj, cfg, slots, *, counts=True):
    sample = _labels(obj, cfg.get("sample_key", "sample"))
    group = _labels(obj, cfg.get("groupby", "cell_type"))
    condition = _labels(obj, cfg.get("condition_key", "condition"), minimum=2)
    missing = {"", "unspecified", "未登记"}
    if sample.str.strip().str.lower().isin(missing).any():
        raise ValueError("独立生物样本未登记，请先补充 sample 映射，不能把占位符作为重复")
    if condition.str.strip().str.lower().isin(missing).any():
        raise ValueError("处理字段含未登记占位符，请先补充 condition 映射")
    if "sample_from_capture" in obj.obs:
        flags = obj.obs["sample_from_capture"].astype("string").str.strip().str.lower().map(
            {"true": True, "false": False, "1": True, "0": False})
        if flags.isna().any():
            raise ValueError("sample_from_capture 需要布尔值")
        if flags.any():
            raise ValueError("样本字段含物理捕获代填值，请先登记独立生物样本映射，不能把捕获作为生物学重复")
    reference, test = cfg.get("reference_level", ""), cfg.get("test_level", "")
    levels = set(condition)
    if not reference or not test or reference == test or not {reference, test} <= levels:
        raise ValueError("请从实际处理字段中选择不同的参照组和比较组")
    matrix = _counts(obj, slots) if counts else None
    meta = obj.obs.copy()
    meta["sample"] = sample.to_numpy()
    meta["group"] = group.to_numpy()
    meta["condition"] = condition.to_numpy()
    if meta.groupby("sample").condition.nunique().max() != 1:
        raise ValueError("同一独立样本不能同时属于多个处理")
    if meta.groupby(["sample", "group"]).condition.nunique().max() != 1:
        raise ValueError("同一样本的同一细胞群不能属于多个处理")
    return matrix, meta, reference, test


def _pseudobulk(obj, cfg, slots, out):
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.ds import DeseqStats
    matrix, meta, reference, test = _design(obj, cfg, slots)
    min_cells = int(cfg.get("min_cells", 10))
    min_reps = int(cfg.get("min_replicates", 2))
    combined, profiles, sample_rows, summaries = [], [], [], []
    warnings = []
    for group in sorted(meta.group.unique()):
        selected = meta.group == group
        groups = meta.loc[selected]
        conditions = groups.groupby("sample").condition.first()
        present = conditions.value_counts()
        if present.get(reference, 0) < min_reps or present.get(test, 0) < min_reps:
            continue
        rows, group_samples = [], []
        for sample in sorted(groups["sample"].unique()):
            idx = np.flatnonzero(selected.to_numpy() & (meta["sample"].to_numpy() == sample))
            if len(idx) < min_cells:
                continue
            total = np.asarray(matrix[idx].sum(axis=0)).ravel()
            rows.append((sample, total))
            group_samples.append({"group": group, "sample": sample, "condition": meta.iloc[idx[0]].condition,
                                  "cells": len(idx), "library_umi": int(total.sum())})
        actual_conditions = pd.Series({sample: next(row["condition"] for row in group_samples if row["sample"] == sample)
                                       for sample, _ in rows})
        if (actual_conditions == reference).sum() < min_reps or (actual_conditions == test).sum() < min_reps:
            continue
        if (actual_conditions == reference).sum() < 3 or (actual_conditions == test).sum() < 3:
            warnings.append(f"{group} 每组少于 3 个独立样本，统计功效和稳定性有限。")
        rows = [row for row in rows if actual_conditions[row[0]] in {reference, test}]
        sample_rows.extend(row for row in group_samples if row["condition"] in {reference, test})
        counts = pd.DataFrame(np.vstack([row[1] for row in rows]), index=[row[0] for row in rows], columns=obj.var_names)
        counts = counts.loc[:, counts.sum(axis=0) > 0]
        metadata = pd.DataFrame({"condition": pd.Categorical(actual_conditions.loc[counts.index], categories=[reference, test])}, index=counts.index)
        dds = DeseqDataSet(counts=counts.astype(int), metadata=metadata, design="~condition", refit_cooks=True, quiet=True)
        dds.deseq2()
        stat = DeseqStats(dds, contrast=["condition", test, reference], quiet=True)
        stat.summary()
        result = stat.results_df.copy()
        result["gene_id"] = dds.var_names.to_numpy()
        result.insert(0, "group", group)
        result.insert(1, "reference_level", reference)
        result.insert(2, "test_level", test)
        result["padj"] = _bh(result.pvalue)
        combined.append(result)
        profiles.append(counts.T.assign(group=group))
        summaries.append({"group": group, "profiles": len(counts), "reference_replicates": int((actual_conditions == reference).sum()),
                          "test_replicates": int((actual_conditions == test).sum()), "tested_genes": int((result.baseMean > 0).sum()),
                          "padj_0_05": int((result.padj < .05).sum())})
    if not combined:
        raise ValueError("没有细胞群满足每组重复数及每份 pseudobulk 最少细胞数")
    results = pd.concat(combined, ignore_index=True)
    counts_table = pd.DataFrame(sample_rows)
    outputs = {"differential_expression": _table(results, out/"differential_expression.tsv"),
               "pseudobulk_samples": _table(counts_table, out/"pseudobulk_samples.tsv")}
    counts_path = out/"pseudobulk_counts.tsv"
    pd.concat(profiles).to_csv(counts_path, sep="\t", encoding="utf-8")
    outputs["pseudobulk_counts"] = [artifact(counts_path)]
    import matplotlib.pyplot as plt
    plot_group = sorted(results.group.unique())[0]
    plot = results[results.group == plot_group].copy()
    plot["minus_log10_p"] = -np.log10(plot.pvalue.clip(lower=1e-300))
    fig, ax = plt.subplots(figsize=(7.2, 5.2))
    significant = plot.padj < .05
    ax.scatter(plot.loc[~significant, "log2FoldChange"], plot.loc[~significant, "minus_log10_p"], s=7, color="#8a9690", alpha=.55)
    ax.scatter(plot.loc[significant, "log2FoldChange"], plot.loc[significant, "minus_log10_p"], s=9, color="#a94b45", alpha=.75)
    ax.axvline(0, color="#52635b", linewidth=.6)
    ax.set(xlabel="log2 fold change", ylabel="-log10 raw p", title=f"{plot_group} · {test} vs {reference}")
    outputs["de_figure"] = _figure(fig, out, "differential_expression")
    group_metadata = {item["group"]: {key: value for key, value in item.items() if key != "group"} for item in summaries}
    obj.uns["pseudobulk"] = {"reference_level": reference, "test_level": test, "min_cells": min_cells, "groups": group_metadata}
    methods = {"reference_level": reference, "test_level": test, "groups": summaries,
               "engine": "PyDESeq2 Wald / BH", "contrast": f"{test} - {reference}"}
    return methods, outputs, warnings


def _abundance(obj, cfg, slots, out):
    _, meta, reference, test = _design(obj, cfg, slots, counts=False)
    meta = meta[meta.condition.isin([reference, test])].copy()
    min_reps = int(cfg.get("min_replicates", 2))
    rows = []
    for (sample, group), frame in meta.groupby(["sample", "group"]):
        rows.append({"sample": sample, "group": group, "condition": frame.condition.iloc[0], "cells": len(frame)})
    long = pd.DataFrame(rows)
    totals = long.groupby("sample").cells.sum().rename("sample_total")
    long = long.join(totals, on="sample")
    counts = long.groupby("sample").condition.first()
    if counts.value_counts().get(reference, 0) < min_reps or counts.value_counts().get(test, 0) < min_reps:
        raise ValueError("处理组与参照组均需达到当前最少独立样本数")
    if (counts == reference).sum() < 3 or (counts == test).sum() < 3:
        warnings = ["每组少于 3 个独立样本，差异丰度只作探索并须报告效应量与不确定性。"]
    else:
        warnings = []
    samples = sorted(long["sample"].unique())
    groups = sorted(long.group.unique())
    wide = long.pivot_table(index="sample", columns="group", values="cells", aggfunc="sum", fill_value=0).reindex(index=samples, columns=groups, fill_value=0)
    condition = long.groupby("sample").condition.first().loc[samples]
    total = wide.sum(axis=1).to_numpy()
    results = []
    for group in groups:
        proportion = wide[group].to_numpy() / total
        y = np.arcsin(np.sqrt(proportion))
        treatment = (condition == test).to_numpy(dtype=float)
        X = np.column_stack([np.ones(len(samples)), treatment])
        beta, *_ = np.linalg.lstsq(X, y, rcond=None)
        residual = y - X @ beta
        df = len(samples) - X.shape[1]
        if df <= 0:
            raise ValueError("差异丰度模型没有剩余自由度")
        sigma2 = float(residual @ residual / df)
        covariance = np.linalg.inv(X.T @ X) * sigma2
        se = float(np.sqrt(covariance[1, 1]))
        effect = float(beta[1])
        statistic = effect / se if se > 0 else np.nan
        pvalue = float(2 * stats.t.sf(abs(statistic), df)) if se > 0 else np.nan
        results.append({"group": group, "reference_level": reference, "test_level": test,
                        "reference_mean_proportion": float(proportion[condition.to_numpy() == reference].mean()),
                        "test_mean_proportion": float(proportion[condition.to_numpy() == test].mean()),
                        "proportion_difference": float(proportion[condition.to_numpy() == test].mean() - proportion[condition.to_numpy() == reference].mean()),
                        "arcsin_sqrt_effect": effect, "std_error": se, "t": statistic, "df": df, "pvalue": pvalue})
    results = pd.DataFrame(results)
    results["padj"] = _bh(results.pvalue)
    outputs = {"differential_abundance": _table(results, out/"differential_abundance.tsv"),
               "abundance_samples": _table(long, out/"abundance_samples.tsv")}
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(max(7, len(groups)*.85), 4.8))
    rng = np.random.default_rng(int(cfg.get("seed", 42)))
    for level, color in ((reference, "#657f73"), (test, "#a96c3d")):
        positions, values = [], []
        for i, group in enumerate(groups):
            subset = long[(long.group == group) & (long.condition == level)]
            proportion = subset.cells.to_numpy()/subset.sample_total.to_numpy()
            x = i*3 + (0 if level == reference else 1)
            positions.append(x)
            values.append(proportion.mean())
            ax.scatter(np.full(len(proportion), x)+rng.uniform(-.13, .13, len(proportion)), proportion,
                       s=12, color=color, alpha=.65, zorder=3)
        ax.bar(positions, values, width=.8, color=color, alpha=.3, label=level)
    ax.set_xticks([i*3+.5 for i in range(len(groups))], groups, rotation=55, ha="right")
    ax.set(ylabel="Cell-type proportion", title="Independent-sample abundance")
    ax.legend(frameon=False)
    outputs["abundance_figure"] = _figure(fig, out, "abundance")
    methods = {"reference_level": reference, "test_level": test, "groups": len(groups), "samples": len(samples),
               "engine": "arcsin-sqrt proportion / sample-level OLS / BH"}
    obj.uns["differential_abundance"] = {"reference_level": reference, "test_level": test, "samples": samples}
    return methods, outputs, warnings


def _source_table(spec, kind):
    source = Path(spec["source_h5ad"]).parent
    name = "markers.tsv" if kind == "markers" else "differential_expression.tsv"
    path = source/name
    if not path.is_file():
        raise ValueError(f"来源任务缺少 {name}，请先运行对应的上游模块")
    return pd.read_csv(path, sep="\t")


def _enrichment(obj, cfg, slots, out, spec):
    kind = cfg.get("enrichment_source", "markers")
    if kind not in ("markers", "pseudobulk"):
        raise ValueError("富集输入须为 markers 或 pseudobulk")
    frame = _source_table(spec, kind)
    group = cfg.get("group", "")
    if not group:
        raise ValueError("请指定要解释的标记群或 pseudobulk 细胞群")
    frame = frame[frame.group.astype(str) == str(group)]
    if frame.empty:
        raise ValueError(f"结果中没有分组 {group}")
    if kind == "markers":
        selected = (frame.logfoldchanges >= float(cfg.get("marker_logfc", .5))) & (frame.pct_nz_group >= float(cfg.get("marker_min_pct", .25)))
        matrix = sparse.csr_matrix(obj.X)
        detected = set(obj.var_names[np.asarray(matrix.getnnz(axis=0)).ravel() > 0].astype(str))
        background = set(frame.names.dropna().astype(str)) & detected
    else:
        selected = (frame.padj <= float(cfg.get("de_fdr", .05))) & (frame.log2FoldChange.abs() >= float(cfg.get("de_logfc", .5)))
        direction = cfg.get("de_direction", "both")
        if direction == "up":
            selected &= frame.log2FoldChange > 0
        elif direction == "down":
            selected &= frame.log2FoldChange < 0
        background = set(frame.gene_id.dropna().astype(str))
    query = set(frame.loc[selected, "names" if kind == "markers" else "gene_id"].dropna().astype(str))
    excluded = sorted(query - background)
    query &= background
    if not query:
        raise ValueError("当前阈值没有可用于富集的基因；请调整筛选或检查比较方向")
    gene_sets_path = cfg.get("gene_sets")
    if not gene_sets_path or not Path(gene_sets_path).is_file():
        raise ValueError("请选择与表达基因 ID 匹配的 GMT 文件")
    min_size, max_size = int(cfg.get("min_set_size", 3)), int(cfg.get("max_set_size", 500))
    rows = []
    for term, description, genes in read_gmt(gene_sets_path):
        overlap = query & set(genes)
        background_set = background & set(genes)
        if not min_size <= len(background_set) <= max_size:
            continue
        pvalue = stats.hypergeom.sf(len(overlap)-1, len(background), len(background_set), len(query))
        rows.append({"group": group, "source": kind, "gene_set": term, "description": description,
                     "set_size": len(background_set), "query_size": len(query), "overlap": len(overlap),
                     "background_size": len(background), "pvalue": float(pvalue), "genes": ";".join(sorted(overlap))})
    if not rows:
        raise ValueError("GMT 在当前检测背景上没有达到大小要求的基因集")
    results = pd.DataFrame(rows).sort_values("pvalue")
    results["padj"] = _bh(results.pvalue)
    results["fold_enrichment"] = (results.overlap/results.query_size)/(results.set_size/results.background_size)
    outputs = {"enrichment_table": _table(results, out/"enrichment.tsv")}
    plot = results.head(20).copy()
    plot["label"] = plot.gene_set + " (" + plot.overlap.astype(str) + "/" + plot.set_size.astype(str) + ")"
    plot["minus_log10_padj"] = -np.log10(plot.padj.clip(lower=1e-300))
    outputs["enrichment_figure"] = _bar(plot, out, "enrichment", group, "minus_log10_padj", "label")
    audit = pd.DataFrame([{"group": group, "source": kind, "query_genes": len(query), "background_genes": len(background),
                           "excluded_query_genes": len(excluded), "excluded_examples": ";".join(excluded[:50]), "gene_sets": str(Path(gene_sets_path).resolve())}])
    outputs["enrichment_audit"] = _table(audit, out/"enrichment_audit.tsv")
    methods = {"source": kind, "group": group, "query_genes": len(query), "background_genes": len(background),
               "tested_sets": len(results), "padj_0_05": int((results.padj < .05).sum()), "excluded_query_genes": len(excluded)}
    return methods, outputs, ["ORA 使用实际检测背景；富集表示相对过表达，不等于通路上调或因果激活。"]


def _trajectory(obj, cfg, slots, out):
    import scanpy as sc
    groupby = cfg.get("groupby", "cell_type")
    labels = _labels(obj, groupby)
    root_group = cfg.get("root_group", "")
    root_cell = cfg.get("root_cell", "")
    if not root_group and not root_cell:
        raise ValueError("请提供有正交证据支持的根群或根细胞")
    candidates = np.flatnonzero(labels.to_numpy() == str(root_group)) if root_group else np.arange(obj.n_obs)
    if root_group and not len(candidates):
        raise ValueError(f"根群 {root_group} 不在 {groupby} 中")
    if root_cell:
        if root_cell not in obj.obs_names:
            raise ValueError(f"根细胞 {root_cell} 不在对象中")
        root = int(obj.obs_names.get_loc(root_cell))
        if root_group and root not in candidates:
            raise ValueError(f"根细胞 {root_cell} 不属于声明的根群 {root_group}")
    else:
        rep = "X_pca" if "X_pca" in obj.obsm else next(iter(obj.obsm), None)
        if rep is None:
            raise ValueError("未指定根细胞时需要 PCA 表示用于在根群内定位")
        coords = np.asarray(obj.obsm[rep])[:, 0]
        root = int(candidates[np.argmin(coords[candidates] if cfg.get("root_extreme", "min") == "min" else -coords[candidates])])
    root_method = "root_cell" if root_cell else "pca_extreme"
    if not root_cell and cfg.get("time_key"):
        time_key = cfg["time_key"]
        if time_key not in obj.obs:
            raise ValueError(f"时间字段 {time_key} 不存在")
        times = pd.to_numeric(obj.obs[time_key].astype(str).str.extract(r"(-?\d+(?:\.\d+)?)", expand=False), errors="coerce").to_numpy()
        if not np.isfinite(times[candidates]).any():
            raise ValueError(f"根群在 {time_key} 中没有可比较的时间值")
        valid = candidates[np.isfinite(times[candidates])]
        root = int(valid[np.argmin(times[valid] if cfg.get("time_extreme", "earliest") == "earliest" else -times[valid])])
        root_method = "condition_" + cfg.get("time_extreme", "earliest")
    obj.obs[groupby] = pd.Categorical(labels)
    sc.tl.paga(obj, groups=groupby)
    n_dcs = min(int(cfg.get("n_dcs", 10)), obj.n_obs-1, obj.n_vars-1)
    sc.tl.diffmap(obj, n_comps=n_dcs)
    obj.uns["iroot"] = root
    sc.tl.dpt(obj, n_dcs=n_dcs, n_branchings=0)
    pseudotime = np.asarray(obj.obs.dpt_pseudotime, dtype=float)
    table = pd.DataFrame({"cell_id": obj.obs_names, "group": labels.to_numpy(), "dpt_pseudotime": pseudotime,
                          "sample": obj.obs[cfg.get("sample_key", "sample")].astype(str).to_numpy() if cfg.get("sample_key", "sample") in obj.obs else "",
                          "condition": obj.obs[cfg.get("condition_key", "condition")].astype(str).to_numpy() if cfg.get("condition_key", "condition") in obj.obs else ""})
    coords = _embedding(obj)
    if coords is not None:
        table["UMAP1"], table["UMAP2"] = coords[:, 0], coords[:, 1]
    outputs = {"trajectory_table": _table(table, out/"trajectory.tsv")}
    outputs["trajectory_figure"] = _scatter(obj, pseudotime, out, "trajectory", "Diffusion pseudotime")
    categories = obj.obs[groupby].cat.categories
    connect = pd.DataFrame(obj.uns["paga"]["connectivities"].toarray(), index=categories, columns=categories)
    outputs["paga_table"] = _table(connect.rename_axis("source").reset_index().melt(id_vars="source", var_name="target", value_name="connectivity"), out/"paga.tsv")
    summary = table.groupby("group").dpt_pseudotime.agg(["count", "median", "mean"]).reset_index()
    methods = {"groupby": groupby, "root_group": root_group, "root_cell": obj.obs_names[root], "root_method": root_method,
               "n_dcs": n_dcs, "group_pseudotime": summary.to_dict("records")}
    return methods, outputs, ["扩散拟时间是图几何排序，不是实际时长；根与连续结构必须结合正交证据复核。"]


def _lr_pairs(path):
    frame = pd.read_csv(path, sep=None, engine="python", dtype=str).fillna("")
    if not {"ligand", "receptor"} <= set(frame.columns):
        raise ValueError("配受体表需要 ligand, receptor 两列")
    frame = frame[["ligand", "receptor"]].drop_duplicates()
    frame = frame[(frame.ligand.str.strip() != "") & (frame.receptor.str.strip() != "")]
    if frame.empty:
        raise ValueError("配受体表没有有效记录")
    return frame


def _communication(obj, cfg, slots, out, spec):
    groupby = cfg.get("groupby", "cell_type")
    labels = _labels(obj, groupby, minimum=2).to_numpy()
    path = cfg.get("lr_pairs")
    if not path or not Path(path).is_file():
        raise ValueError("请选择植物配受体 TSV；不要直接套用人类数据库")
    pairs = _lr_pairs(path)
    genes = sorted(set(pairs.ligand) | set(pairs.receptor))
    indices = {gene: i for i, gene in enumerate(obj.var_names)}
    pairs = pairs[pairs.ligand.isin(indices) & pairs.receptor.isin(indices)].reset_index(drop=True)
    if pairs.empty:
        raise ValueError("配受体基因与当前表达轴完全不匹配")
    expression = _expression(obj)[:, [indices[gene] for gene in sorted(set(pairs.ligand) | set(pairs.receptor))]]
    gene_order = sorted(set(pairs.ligand) | set(pairs.receptor))
    gene_index = {gene: i for i, gene in enumerate(gene_order)}
    ligand_idx = pairs.ligand.map(gene_index).to_numpy()
    receptor_idx = pairs.receptor.map(gene_index).to_numpy()
    groups = np.array(sorted(pd.unique(labels)))
    group_index = {group: i for i, group in enumerate(groups)}
    codes = np.array([group_index[group] for group in labels])
    rng = np.random.default_rng(int(cfg.get("seed", 42)))
    n_perms = int(cfg.get("n_perms", 1000))
    min_pct = float(cfg.get("min_pct", .1))

    def summarize(codes):
        means = np.zeros((len(groups), expression.shape[1]))
        fractions = np.zeros_like(means)
        for code in range(len(groups)):
            selected = expression[codes == code]
            means[code] = np.asarray(selected.mean(axis=0)).ravel()
            fractions[code] = np.asarray((selected > 0).mean(axis=0)).ravel()
        return means, fractions
    observed, fractions = summarize(codes)
    observed_score = (observed[:, ligand_idx][:, None, :] + observed[:, receptor_idx][None, :, :]) / 2
    valid = (fractions[:, ligand_idx][:, None, :] >= min_pct) & (fractions[:, receptor_idx][None, :, :] >= min_pct)
    observed_score[~valid] = np.nan
    exceed = np.zeros(observed_score.shape, dtype=np.int32)
    valid_null = np.zeros(observed_score.shape, dtype=np.int32)
    for _ in range(n_perms):
        shuffled = rng.permutation(codes)
        means, _ = summarize(shuffled)
        score = (means[:, ligand_idx][:, None, :] + means[:, receptor_idx][None, :, :]) / 2
        exceed += (score >= observed_score) & valid
        valid_null += valid
    rows = []
    for pair_index, pair in pairs.iterrows():
        for sender_index, sender in enumerate(groups):
            for receiver_index, receiver in enumerate(groups):
                score = observed_score[sender_index, receiver_index, pair_index]
                if not np.isfinite(score):
                    continue
                pvalue = (1 + exceed[sender_index, receiver_index, pair_index]) / (1 + valid_null[sender_index, receiver_index, pair_index])
                rows.append({"ligand": pair.ligand, "receptor": pair.receptor, "sender": sender, "receiver": receiver,
                             "score": score, "ligand_mean": observed[sender_index, ligand_idx[pair_index]],
                             "receptor_mean": observed[receiver_index, receptor_idx[pair_index]],
                             "ligand_fraction": fractions[sender_index, ligand_idx[pair_index]],
                             "receptor_fraction": fractions[receiver_index, receptor_idx[pair_index]],
                             "pvalue": pvalue, "permutations": int(valid_null[sender_index, receiver_index, pair_index])})
    if not rows:
        raise ValueError("没有配体与受体同时达到各细胞群的检出比例要求")
    results = pd.DataFrame(rows)
    results["padj"] = _bh(results.pvalue)
    results = results.sort_values(["padj", "score"], ascending=[True, False])
    outputs = {"communication_table": _table(results, out/"communication.tsv")}
    plot = results.head(20).copy()
    plot["interaction"] = plot.ligand + " → " + plot.receptor + " · " + plot.sender + " → " + plot.receiver
    outputs["communication_figure"] = _bar(plot, out, "communication", "Ligand-receptor co-expression", "score", "interaction")
    methods = {"groupby": groupby, "groups": groups.tolist(), "pairs_in_resource": len(_lr_pairs(path)),
               "matched_pairs": len(pairs), "tested_interactions": len(results), "permutations": n_perms,
               "padj_0_05": int((results.padj < .05).sum()), "resource": str(Path(path).resolve())}
    obj.uns["communication"] = {"resource": methods["resource"], "groupby": groupby, "min_pct": min_pct, "seed": int(cfg.get("seed", 42))}
    return methods, outputs, ["配受体共表达只是候选通讯；缺少蛋白、空间与扰动证据时不能宣称发生信号传递。"]


def run_downstream(module, obj, cfg, slots, out, spec):
    if module == "markers":
        return _markers(obj, cfg, slots, out)
    if module == "annotate":
        return _annotate(obj, cfg, slots, out, spec)
    if module == "score_genes":
        return _score_genes(obj, cfg, slots, out, spec)
    if module == "pseudobulk":
        return _pseudobulk(obj, cfg, slots, out)
    if module == "abundance":
        return _abundance(obj, cfg, slots, out)
    if module == "enrichment":
        return _enrichment(obj, cfg, slots, out, spec)
    if module == "trajectory":
        return _trajectory(obj, cfg, slots, out)
    if module == "communication":
        return _communication(obj, cfg, slots, out, spec)
    raise ValueError("未知下游模块 " + module)
