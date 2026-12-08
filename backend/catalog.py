"""Import discovery and parameter defaults for a local experiment."""
from pathlib import Path
import csv
import re
from collections import Counter
from .fastq_files import identify_read
from .split_manifest import split_source

V2_WHITELIST = "737K-august-2016.txt"
V3_WHITELIST = "3M-february-2018.txt"
CHEMISTRY_LAYOUTS = {
    "auto": {"umi_length": 12, "whitelist": V3_WHITELIST},
    "SC3Pv3": {"umi_length": 12, "whitelist": V3_WHITELIST},
    "SC3Pv3_10": {"umi_length": 10, "whitelist": V3_WHITELIST},
    "SC3Pv2": {"umi_length": 10, "whitelist": V2_WHITELIST},
}

DEFAULTS = dict(min_counts=1, min_genes=1, mad_multiplier=4.0, max_mito_pct=None,
                max_plastid_pct=None, doublet_mode="report", expected_doublet_rate=0.05,
                hvg=2000, n_pcs=30, n_neighbors=15, resolutions=[0.5, 1.0],
                seed=42, integration="none", feature_join="strict", cell_calling="upstream",
                ambient_mode="off", threads=4, memory_gb=16, include_introns=True, chemistry="auto",
                analysis_layer="counts",hvg_method="seurat",target_sum=10000,min_dist=0.5,lower=100,fdr=0.01,
                quantifier="starsolo",run_read_qc=True,graph_representation="auto")
def absolute(value):
    if not value or not str(value).strip():
        raise ValueError("请先选择本地文件或目录。")
    return Path(str(value).strip().strip('"')).expanduser().resolve(strict=True)

def is_mex(p):
    return p.is_dir() and any((p / name).is_file() for name in ("matrix.mtx", "matrix.mtx.gz"))

EXPORTED_MEX = re.compile(r"(?P<capture>.+)-(?P<job>[0-9a-f]{16})-(?P<level>raw|filtered)$")


def exported_mex(path):
    # The ZIP filename from mex_download.open_bundle is retained by normal folder extraction.
    return EXPORTED_MEX.fullmatch(path.name) if path.is_dir() else None


def raw_matrix(path):
    bundle = exported_mex(path)
    if bundle:
        return bundle["level"] == "raw"
    name=path.name.lower()
    return name=="raw" or "raw_feature" in name or "unfiltered" in name

TENX_MATRIX = re.compile(r"^(?:(.+?)[_.-])?(raw|filtered)_feature_bc_matrix$", re.I)
GEO_CAPTURE = re.compile(r"^(GSM[0-9]+)(?:$|[._-])", re.I)
LAYOUT_DIRS = {"outs", "solo.out", "gene", "genefull", "feature-barcode-matrices",
               "filtered", "raw", "matrix", "counts", "count", "per_sample_outs"}


def matrix_family(path):
    if not path.is_dir() and path.suffix.lower() != ".h5":
        return None
    stem = path.name if path.is_dir() else path.stem
    bundle = exported_mex(path)
    if bundle:
        return ("workbench", bundle["capture"], bundle["job"])
    match = TENX_MATRIX.fullmatch(stem)
    if match:
        return ("tenx", (match[1] or "").casefold())
    if stem.casefold() in {"raw", "filtered"}:
        return ("starsolo", "")
    return None


def matrix_capture(path, upload_root):
    if path == upload_root:
        return ""
    stem = path.name if path.is_dir() else path.stem
    bundle = exported_mex(path)
    if bundle:
        return bundle["capture"]
    match = TENX_MATRIX.fullmatch(stem)
    if match and match[1]:
        return match[1]
    if not match and stem.casefold() not in LAYOUT_DIRS and path != upload_root:
        return stem
    for folder in path.parents:
        if folder == upload_root or not folder.name:
            break
        if folder.parent == upload_root and re.fullmatch(r"__upload_file_[0-9]+", folder.name):
            continue
        if folder.name.casefold() not in LAYOUT_DIRS and not folder.name.startswith("."):
            return folder.name
    return ""

def discover(value, *, upload_root=None):
    root = absolute(value)
    if upload_root is None:
        # Reopening a previously uploaded path should give the same identifiers.
        upload_root = next((p for p in (root, *root.parents)
                            if p.parent.name == "imports" and re.fullmatch(r"[0-9a-f]{16}",p.name)),None)
    if root.is_dir():
        sheets=[]
        for candidate in root.iterdir():
            if candidate.is_file() and candidate.suffix.lower() in (".tsv",".csv") and candidate.stem.lower() not in ("barcodes","genes","features"):
                with candidate.open(encoding="utf-8-sig") as table:
                    header=table.readline(8192).rstrip("\r\n")
                if {"id","path"}<=set(next(csv.reader([header],delimiter="\t" if candidate.suffix.lower()==".tsv" else ","))):
                    sheets.append(candidate)
        if len(sheets)>1:raise ValueError("选区含多张样本表，请选择一张具体样本表")
        if sheets:root=sheets[0]
    if root.is_file() and root.suffix.lower() in (".csv", ".tsv"):
        with root.open(encoding="utf-8-sig", newline="") as f:
            records=list(csv.DictReader(f,delimiter="\t" if root.suffix.lower()==".tsv" else ","))
        if not records or not {"path","id"} <= records[0].keys():
            raise ValueError("样本表需含 id、path 两列，其余元数据可选。")
        for row in records:
            for key in ("path","filtered_path","raw_path","clusters_tsv","corrected_path","qc_tsv","doublets_tsv"):
                if row.get(key):
                    row[key]=str(absolute(root.parent/row[key]))
            row.setdefault("kind","fastq" if row.get("prefix") else ("raw" if raw_matrix(Path(row["path"])) else "matrix"))
            if not row.get("sample"):
                row.update(sample=row["id"],sample_is_capture_default=True)
            declared=split_source(Path(row["path"]))
            if declared is not None:
                if len(declared)!=1 or declared[0]["id"]!=row["id"]:
                    raise ValueError("样本表中的捕获 ID 与拆分清单不一致，请核对 "+row["id"])
                member=declared[0]
                # Empty sample-sheet metadata leaves the verified split design intact.
                explicit={k:v for k,v in row.items() if v and k not in {"id","path","kind","sample_is_capture_default","source_manifest","source_sample_by_barcode"}
                          and not (k=="sample" and row.get("sample_is_capture_default"))}
                if "sample" in explicit:member.pop("sample_is_capture_default",None)
                row.clear();row.update(member,**explicit)
        return records
    declared=split_source(root)
    if declared is not None:return declared
    selected_read = identify_read(root.name) if root.is_file() else None
    if root.is_file() and (root.name in ("matrix.mtx","matrix.mtx.gz") or selected_read):
        root=root.parent
    bundles=[]
    def rec(p,depth):
        if p!=root and p.is_dir() and (p/"libraries.json").is_file():
            declared=split_source(p)
            if declared is not None:
                bundles.extend(declared)
                return []
        if is_mex(p):
            inputs=[(p, "raw" if raw_matrix(p) else "matrix", "")]
            if p == upload_root:
                for item in sorted(p.iterdir()):
                    if item.is_dir() or item.suffix.lower() in (".h5", ".h5ad"):
                        inputs.extend(rec(item,depth-1))
            return inputs
        if p.is_file() and p.suffix.lower() in (".h5ad",".h5"):
            return [(p, "raw" if raw_matrix(p) else "matrix", "")]
        if depth==0 or not p.is_dir():
            return []
        kids=sorted((x for x in p.iterdir() if not x.name.startswith(".") and not x.is_symlink()),key=lambda x:x.name.lower())
        fq=sorted({read[0] for x in kids if x.is_file() and (read:=identify_read(x.name))
                   and (selected_read is None or read[0] == selected_read[0])})
        if fq:
            return [(p,"fastq",pre) for pre in fq]
        out=[]
        for x in kids:
            if x.name in ("runs","__pycache__","node_modules") or (x.is_dir() and x.name in ("analysis","cloupe","spatial")): continue
            if len(out)>256: raise ValueError("检测到过多输入，请选择具体项目的输入目录。")
            out.extend(rec(x,depth-1))
        return out
    candidates=rec(root,4)
    # Prefer one representation per 10x outs directory: MEX and H5 hold the same counts.
    bykey={}
    for p,kind,pre in candidates:
        # Only substitute MEX for its canonical 10x H5 representation.
        key=(p.parent,kind,p.name if p.is_dir() else p.stem,pre) if matrix_family(p) else (p,kind,pre)
        if key not in bykey or p.is_dir():bykey[key]=(p,kind,pre)
    candidates=list(bykey.values()); rows=bundles;used=set()
    for p,kind,pre in candidates:
        if (p,kind,pre) in used:continue
        pair=None
        family=matrix_family(p)
        # Flat file uploads lack original folder provenance. A shared generic basename
        # convention does not establish a physical raw/filtered pair across captures.
        if kind in ("matrix","raw") and family and (family[1] or p.parent != upload_root):
            pair=next((q for q in candidates if q[0].parent==p.parent and q[1] in {"raw","matrix"}
                       and q[1]!=kind and matrix_family(q[0])==family and q not in used), None)
        name=pre or matrix_capture(p, upload_root)
        row=dict(id=name,sample=name,sample_is_capture_default=True,path=str(p),kind=kind,counts_layer="")
        if pre:row["prefix"]=pre
        if pair:
            used.add(pair);raw=p if kind=="raw" else pair[0];filtered=pair[0] if kind=="raw" else p
            row.update(path=str(raw),kind="raw",filtered_path=str(filtered))
        rows.append(row)
    # A public sample accession provides a compact ID only when it uniquely identifies
    # one capture here. Multiple capture files under one accession retain their suffixes.
    inferred = [row for row in rows if not row.get("source_manifest") and row.get("kind")!="fastq"]
    accessions = Counter(match[1].upper() for row in inferred if (match:=GEO_CAPTURE.match(row["id"])))
    explicit = {row["id"] for row in rows if row.get("source_manifest") or row.get("kind")=="fastq"}
    for row in inferred:
        match=GEO_CAPTURE.match(row["id"])
        if (match and not exported_mex(Path(row["path"])) and accessions[match[1].upper()]==1
                and match[1].upper() not in explicit):
            row["id"]=match[1].upper()
    duplicates = Counter(row["id"] for row in rows)
    for row in inferred:
        if not row["id"] or duplicates[row["id"]]>1:
            row.update(id="capture",capture_id_needs_confirmation=True)
    declared_ids={row["id"] for row in rows if not row.get("capture_id_needs_confirmation")}
    seen=set()
    for row in rows:
        name=row["id"]
        no=1
        if row.get("source_manifest") and name in seen:
            raise ValueError("多个拆分清单含相同的物理捕获 ID，请选择具体输出目录："+name)
        while name in seen or (row.get("capture_id_needs_confirmation") and name in declared_ids):
            no+=1
            name=f"{row['id']}-{no}"
        seen.add(name);row["id"]=name
        if row.get("sample_is_capture_default"):
            row["sample"]=name
    if not rows:raise ValueError("未找到 10x MEX、GEX H5、H5AD、标准命名 FASTQ 或样本表。")
    return rows

