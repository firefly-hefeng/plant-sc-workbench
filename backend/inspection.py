"""Metadata-only reference recommendations; no expression data leave the host."""
from pathlib import Path
from itertools import islice
import gzip
import h5py
from .resources import list_references, resolve_reference

def h5ad_count_sources(handle, selected=None):
    """Inspect storage locations without claiming that a named matrix contains UMI."""
    if "var" not in handle or "obs" not in handle:
        raise ValueError("H5AD 需要细胞轴 obs 和基因轴 var")
    layers=handle.get("layers")
    if not isinstance(layers,h5py.Group):
        layers={}
    has_x="X" in handle
    logged="uns/log1p" in handle
    automatic="counts" if "counts" in layers else "X" if has_x and not logged else None
    if selected=="X" and (logged or not has_x):
        raise ValueError("X 缺失或带有 log1p 标记，请指定有来源的原始计数层")
    if selected and selected!="X" and selected not in layers:
        raise ValueError(f"H5AD 缺少指定的原始计数层 {selected}")
    if not automatic and not any(name!="X" for name in layers):
        raise ValueError("H5AD 缺少可选的原始计数层；请提供整数 UMI")
    return {"automatic":automatic,"has_x":has_x,"logged_x":logged,
            "layers":[name for name in islice(layers,64) if name!="X"],"truncated":len(layers)>64}

def count_source_issues(libraries, cell_calling):
    issues=[]
    for lib in libraries:
        source=lib.get("path")
        if lib.get("kind")=="fastq":
            continue
        if lib.get("kind")=="raw":
            source=lib.get("filtered_path") if cell_calling=="upstream" else None
        if not source or Path(source).suffix.lower()!=".h5ad":
            continue
        try:
            with h5py.File(source,"r") as handle:
                selected=lib.get("counts_layer")
                sources=h5ad_count_sources(handle,selected)
                if not selected and not sources["automatic"]:
                    listed="、".join(sources["layers"][:8])
                    raise ValueError(f"请明确指定包含原始 UMI 的 counts_layer。文件中的层包括 {listed}")
        except (ValueError,OSError) as error:
            issues.append(f"{lib['id']} · {error}")
    return issues

def _var_strings(node):
    import pandas as pd
    if isinstance(node, h5py.Dataset):
        return pd.Index(node.asstr()[:])
    if "categories" in node and "codes" in node:
        values = pd.Categorical.from_codes(node["codes"][:], node["categories"].asstr()[:])
        return pd.Index(values)
    if node.attrs.get("encoding-type") == "nullable-string-array":
        from anndata.io import read_elem
        return pd.Index(read_elem(node))
    raise ValueError("无法读取 H5AD 的基因轴文本列")

def expression_features(path):
    """Return the ID field and expression rows in physical order, including duplicates."""
    p=Path(path)
    if p.is_dir():
        options=("features.tsv.gz","features.tsv","genes.tsv.gz","genes.tsv")
        f=next((p/n for n in options if (p/n).is_file()),None)
        if not f:return "", []
        with (gzip.open if f.suffix==".gz" else open)(f,"rt",encoding="utf-8") as stream:
            return f.name + ":1", [parts[0] for line in stream if (parts:=line.rstrip("\r\n").split("\t")) and (len(parts)<3 or parts[2]=="Gene Expression")]
    if p.suffix.lower() not in (".h5",".h5ad"):return "", []
    with h5py.File(p) as f:
        if "matrix/features/id" in f:
            group=f["matrix/features"]
            ids=group["id"].asstr()[:]
            if "feature_type" in group:
                types=group["feature_type"].asstr()[:]
                if len(types)!=len(ids):raise ValueError("H5 的特征类型与基因 ID 行数不同")
                ids=ids[types=="Gene Expression"]
            return "matrix/features/id", ids.tolist()
        if "var" not in f:return "", []
        var=f["var"]
        id_column="gene_ids" if "gene_ids" in var else var.attrs.get("_index","_index")
        ids=_var_strings(var[id_column])
        if "feature_types" in var:
            types=_var_strings(var["feature_types"])
            if len(types)!=len(ids):raise ValueError("H5AD 的基因 ID 与 feature_types 行数不同")
            ids=ids[types.isin(["Gene Expression"])]
        return "var/"+str(id_column), ids.tolist()

def feature_ids(path):
    _, values = expression_features(path)
    return {value for value in values if isinstance(value, str)}
def inspect_reference_coverage(libraries, reference):
    """Inspect expression feature IDs, including raw droplets, without selecting barcodes."""
    from .qc import source_files
    from .resources import GROUPS, reference_overlap
    if reference.get("id") == "none":
        raise ValueError("请先选择细胞器参考基因集，或上传自己的基因集。")
    records = []
    for lib in libraries:
        path = Path(lib["path"])
        if lib.get("kind") == "fastq":
            raise ValueError("核对基因覆盖需要计数矩阵。")
        if path.is_dir():
            source_files(path)
        ids = feature_ids(path)
        ids.discard("")
        if not ids:
            raise ValueError(f"无法从 {lib['id']} 读取基因表达特征 ID，请检查计数矩阵格式。")
        overlap = reference_overlap(reference, ids)
        for group in GROUPS:
            values = overlap[group]
            values["measurable"] = values["matched"] > 0
        records.append(dict(id=lib["id"], kind=lib.get("kind","matrix"), path=str(path),
                            expression_gene_ids=len(ids), compartments=overlap))
    return {"stage":"reference_coverage", "reference":{k:reference.get(k) for k in ("id","label","sha256")},
            "libraries":records}


def recommendation(libs):
    candidates=[resolve_reference(r["id"]) for r in list_references()]
    explicit_only={r["id"] for r in candidates if not r.get("auto_suggest",True)}
    per_capture=[]
    for lib in libs:
        if lib.get("kind")=="fastq":return None
        ids=feature_ids(lib["path"])
        scores=[]
        for r in candidates:
            mt=len(ids.intersection(r["mitochondrial"]));pt=len(ids.intersection(r["plastid"]))
            if mt+pt:scores.append({"id":r["id"],"mitochondrial":mt,"plastid":pt,"matches":mt+pt})
        scores.sort(key=lambda x:-x["matches"])
        # Sparse overlap can arise from assembly-independent symbols. Only one unambiguous candidate is suggested.
        if not scores or scores[0]["id"] in explicit_only or scores[0]["matches"]<5 or (len(scores)>1 and scores[1]["matches"]*2>=scores[0]["matches"]):return None
        per_capture.append({"capture":lib["id"],**scores[0]})
    if not per_capture or len({r["id"] for r in per_capture})!=1:return None
    return {"id":per_capture[0]["id"],"reason":"各捕获基因轴与该集合的稳定 ID 匹配；请核对实际建库参考版本。","captures":per_capture}

