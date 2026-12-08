"""Recognize and check only the split tool's colocated numbered H5AD bundles."""
import json
from pathlib import PureWindowsPath

def split_source(path):
    if path.is_dir():
        manifest=path/"libraries.json"
        if manifest.is_file() and any(f.stem.isdigit() for f in path.glob("*.h5ad")):
            return split_manifest_libraries(manifest)
    elif path.name=="libraries.json":
        return split_manifest_libraries(path)
    elif path.suffix.lower()==".h5ad" and path.stem.isdigit() and (path.parent/"libraries.json").is_file():
        return split_manifest_libraries(path.parent/"libraries.json",path)
    return None


def check_member(path, record):
    import h5py
    from anndata.io import read_elem
    with h5py.File(path,"r") as handle:
        if not {"X","var","obs"}<=handle.keys() or "uns/log1p" in handle:
            raise ValueError(f"{path.name} 缺少拆分输出应有的原始计数或轴")
        captures=read_elem(handle["obs/capture"]) if "obs/capture" in handle else []
        if len(captures)==0 or any(str(value)!=record["id"] for value in captures):
            raise ValueError(f"{path.name} 的条码捕获编号与拆分清单中的 {record['id']} 不一致")
        if record["sample"]!=record["id"] or record.get("sample_is_capture_default"):
            return
        # Early split manifests recorded the inferred capture name without its provenance flag.
        if "obs/sample" not in handle:
            record["sample_is_capture_default"]=True
        elif "obs/sample_from_capture" in handle:
            from anndata import AnnData
            from .qc import capture_design
            flags=capture_design(AnnData(obs=read_elem(handle["obs"])),{"id":record["id"]})["sample_from_capture"]
            if flags.all():
                record["sample_is_capture_default"]=True
            elif flags.any():
                record["sample"]="unspecified"


def split_manifest_libraries(manifest, selected=None):
    """Resolve the split tool's numbered H5AD files beside their own manifest, including after a move."""
    rows=json.loads(manifest.read_text(encoding="utf-8-sig"))
    if not isinstance(rows,list) or not rows:
        raise ValueError("libraries.json 需要按物理捕获拆分工具生成的文库清单")
    libraries=[]
    ids=set()
    allowed={"id","path","kind","sample","condition","batch","modality","sample_is_capture_default"}
    for i,row in enumerate(rows,1):
        name=f"{i:03d}.h5ad"
        if (not isinstance(row,dict) or set(row)-allowed or not {"id","path","kind","sample","condition","batch","modality"}<=row.keys()
                or any(not isinstance(row[k],str) for k in row if k!="sample_is_capture_default")
                or row["kind"]!="h5ad" or PureWindowsPath(row["path"]).name!=name
                or type(row.get("sample_is_capture_default",False)) is not bool):
            raise ValueError(f"拆分清单第 {i} 项不符合物理捕获文库格式")
        ident=row["id"]
        if not ident or ident.strip()!=ident or any(c in ident for c in "/\\:\x00") or ident in ids:
            raise ValueError(f"拆分清单第 {i} 项需要有效且唯一的捕获编号")
        ids.add(ident)
        if selected is not None and selected.name!=name:
            continue
        path=(manifest.parent/name).resolve()
        if path.parent!=manifest.parent or not path.is_file():
            raise ValueError(f"请将清单及拆分的 {name} 放在同一目录，并选择该目录")
        record={**row,"path":str(path),"source_manifest":str(manifest)}
        check_member(path,record)
        if record["sample"]=="unspecified":
            record["source_sample_by_barcode"]=True
        libraries.append(record)
    if not libraries:
        raise ValueError("该 H5AD 不在所选目录的拆分清单中")
    return libraries
