"""Shared normalization for expression matrices with display and stable gene IDs."""
import pandas as pd


def stable_var(obj):
    """Use stable gene_ids as the axis while preserving display symbols."""
    var = obj.var.copy()
    if "gene_ids" not in var:
        return var
    if var["gene_ids"].isna().any():
        raise ValueError("var.gene_ids 含缺失值，不能生成稳定基因 ID")
    ids = var["gene_ids"].astype(str)
    if ids.str.strip().eq("").any():
        raise ValueError("var.gene_ids 含空白稳定基因 ID")
    original_names = obj.var_names.to_numpy(dtype=str)
    if "gene_symbol" not in var:
        var["gene_symbol"] = original_names
    else:
        symbols = var["gene_symbol"].astype("string")
        missing = symbols.isna() | symbols.str.strip().eq("")
        recoverable = missing & (original_names != ids.to_numpy())
        if recoverable.any():
            var["gene_symbol"] = var["gene_symbol"].astype(object).where(~recoverable, original_names)
    var.index = pd.Index(ids, name="gene_id")
    return var
