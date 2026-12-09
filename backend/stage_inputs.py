"""Read stage inputs and publish one browser selection atomically on the local filesystem."""
from pathlib import Path
from collections import Counter
from tempfile import TemporaryDirectory
from uuid import uuid4
import json
import shutil

from .catalog import discover, absolute
from .fastq_files import paired_files
from .inspection import recommendation, h5ad_count_sources
from .ports import SINGLE_MODULES
from .project_views import safe_name
from .storage import child

LIBRARY_ROLES={"reads","counts","libraries"}
INDEX_DIRECTORY_ROLES = ("star_index", "reference_dir")
AUXILIARY={"fasta":(".fa",".fas",".fna",".fasta",".fa.gz",".fas.gz",".fna.gz",".fasta.gz"),"gtf":(".gtf",".gtf.gz"),"whitelist":(".txt",".gz",".tsv"),
           "custom_reference":(".tsv",".json"),"gene_id_map":(".json",),"clusters_tsv":(".tsv",),"qc_tsv":(".tsv",),"doublets_tsv":(".tsv",),
           "annotation_map":(".tsv",".csv"),"gene_sets":(".gmt",),"lr_pairs":(".tsv",".csv")}

class SettingsConflict(ValueError):
    """Two clients changed the same input since reading the project."""

AUXILIARY["comparison_gtf"] = AUXILIARY["gtf"]


_ABSENT = object()


def merge_settings(baseline, proposed, stored, path=()):
    if proposed == baseline or proposed == stored:
        return stored
    if stored == baseline:
        return proposed
    # A file, its parent job and the selected source mode describe one choice.
    source = (len(path) == 4 and path[0] == "bindings" and path[2] == "objects"
              or len(path) == 3 and path[0] == "bindings" and path[2] == "annotation_panel")
    if (not source and isinstance(proposed, dict) and isinstance(stored, dict)
            and (isinstance(baseline, dict) or baseline is _ABSENT)):
        old = baseline if isinstance(baseline, dict) else {}
        merged = {}
        for key in dict.fromkeys((*stored, *proposed, *old)):
            value = merge_settings(old.get(key, _ABSENT), proposed.get(key, _ABSENT),
                                   stored.get(key, _ABSENT), (*path, key))
            if value is not _ABSENT:
                merged[key] = value
        return merged
    if source:
        label = "注释参考面板" if path[-1] == "annotation_panel" else "工具 " + path[-1] + " 的输入来源"
    else:
        label = "项目输入设置（" + " / ".join(path) + "）"
    raise SettingsConflict(label + "已由另一窗口更改。本次选择尚未保存，请刷新项目，核对当前值后重新选择。")


def save_settings(store, request):
    project = request["project"]
    settings = request["settings"]
    if (not isinstance(settings, dict) or not isinstance(settings.get("libraries"), list)
            or not isinstance(settings.get("bindings"), dict)):
        raise ValueError("工作位输入清单无效")
    baseline = request.get("baseline", _ABSENT)
    if baseline is not _ABSENT and not isinstance(baseline, dict):
        raise ValueError("项目输入基线无效，请刷新后重试。")
    with store.connect() as db:
        # Serialize the comparison and the write across independent clients.
        db.execute("BEGIN IMMEDIATE")
        if not db.execute("SELECT 1 FROM projects WHERE id=?", (project,)).fetchone():
            raise KeyError("项目不存在。")
        if baseline is not _ABSENT:
            row = db.execute("SELECT data FROM stage_settings WHERE project=?", (project,)).fetchone()
            settings = merge_settings(baseline, settings, json.loads(row[0]) if row else {})
        db.execute("INSERT OR REPLACE INTO stage_settings VALUES (?,?)",
                   (project, json.dumps(settings, ensure_ascii=False)))
    if baseline is _ABSENT:
        return {"saved": True}
    return {"saved": True, "merge_supported": True, "settings": settings}


def describe(path, role, module=None, params=None, *, upload_root=None):
    p=absolute(path)
    if role in INDEX_DIRECTORY_ROLES:
        if not p.is_dir():
            raise ValueError("请选择已构建索引的根目录。")
        if role == "star_index":
            from .starsolo import validate_index
            validate_index(p)
        else:
            from .upstream import validate_cellranger_reference
            validate_cellranger_reference(p)
        return {"path": str(p)}
    if role=="object":
        from .component_jobs import validate_slots
        if module not in SINGLE_MODULES or not p.is_file() or p.suffix.lower()!=".h5ad":
            raise ValueError("请选择当前计算模块和一个 H5AD 文件")
        slots=validate_slots(p,module,params or {},external=True)
        return {"path":str(p),"slots":slots}
    if role in AUXILIARY:
        if not p.is_file() or not p.name.lower().endswith(AUXILIARY[role]):
            raise ValueError("此输入需要 "+"/".join(AUXILIARY[role])+" 文件")
        if role in ("fasta", "gtf", "comparison_gtf"):
            from .upstream import validate_reference_input
            validate_reference_input(p, "gtf" if role == "comparison_gtf" else role, verify_gzip=True)
        elif role=="custom_reference":
            from .resources import resolve_reference
            resolve_reference("custom",str(p))
        elif role == "gene_id_map":
            from .star_projection import read_mapping
            read_mapping(p)
        return {"path":str(p)}
    if role not in LIBRARY_ROLES:
        raise ValueError("未知的数据入口")
    libs=discover(p, upload_root=upload_root)
    if role!="libraries":
        libs=[l for l in libs if (l.get("kind")=="fastq")== (role=="reads")]
    if not libs:
        raise ValueError("此步骤需要成对的 10x FASTQ" if role=="reads" else "此步骤需要计数矩阵或文库样本表")
    count_sources=[None]*len(libs)
    for index,lib in enumerate(libs):
        source=Path(lib["path"])
        if lib.get("kind")=="fastq":
            pairs = paired_files(source, lib.get("prefix"))
            lib["input_files"] = [read.name for pair in pairs for read in pair]
        elif source.is_dir():
            from .qc import source_files
            lib["input_files"]=[entry.name for entry in source_files(source)]
        elif source.suffix.lower() in (".h5",".h5ad"):
            import h5py
            with h5py.File(source,"r") as handle:
                if source.suffix.lower()==".h5ad":
                    count_sources[index]=h5ad_count_sources(handle,lib.get("counts_layer"))
        else:
            raise ValueError("样本表中的文库需要计数矩阵或 FASTQ 目录")
    try:ref=recommendation(libs)
    except (KeyError,ValueError,OSError,TypeError):ref=None
    return {"path":str(p),"libraries":libs,"recommendation":ref,"recommended_reference":ref["id"] if ref else None,
            **({"h5ad_sources":count_sources} if any(count_sources) else {})}


def receive(store, query, stream, length):
    # A four-byte manifest length is followed by a UTF-8 file manifest and the file bytes.
    # Folder names are relative to the user's selection. No file is exposed before validation.
    project=store.project(query["project"])
    if query["role"] not in (*LIBRARY_ROLES, *AUXILIARY, *INDEX_DIRECTORY_ROLES, "object"):
        raise ValueError("未知的数据入口")
    if length<5:raise ValueError("上传内容不完整")
    size=int.from_bytes(stream.read(4),"big")
    if not 0<size<=min(1024*1024,length-4):raise ValueError("上传清单长度无效")
    manifest=json.loads(stream.read(size).decode("utf-8"))
    if not isinstance(manifest,dict):raise ValueError("无效的文件清单")
    files=manifest.get("files")
    if not isinstance(files,list) or not files:raise ValueError("请选择文件或文件夹")
    entries=[]
    for row in files:
        if not isinstance(row,dict) or not isinstance(row.get("name"),str) or type(row.get("size"))!=int or row["size"]<0:
            raise ValueError("文件清单无效")
        parts=row["name"].split("/")
        if any(not s or s.startswith(".") or safe_name(s)!=s for s in parts):raise ValueError("无效的相对文件名")
        entries.append((Path(*parts),row["size"]))
    if sum(n for _,n in entries)!=length-4-size:
        raise ValueError("文件大小不匹配")
    repeated = {name for name, count in Counter(str(p).casefold() for p,_ in entries).items() if count>1}
    duplicate_sources = {}
    if repeated:
        # A native multi-file picker provides basenames only, even when separate source
        # directories held identically named standalone matrices. Keep each file intact.
        if (query["role"] not in {"counts","libraries"} or any(len(p.parts)!=1 for p,_ in entries)
                or any(Path(name).suffix not in {".h5",".h5ad"} for name in repeated)):
            raise ValueError("选区中存在无法区分的重名文件。请上传保留原目录结构的文件夹。")
        entries=[(Path(f"__upload_file_{i}")/p if str(p).casefold() in repeated else p, n)
                 for i,(p,n) in enumerate(entries,1)]
        duplicate_sources={p:(i,n) for i,(p,n) in enumerate(entries,1) if len(p.parts)==2}
    if query["role"] in {"custom_reference", "fasta", "gtf", "comparison_gtf", "gene_id_map", "annotation_map", "gene_sets", "lr_pairs"} and len(entries) != 1:
        raise ValueError("每次请选择一份参考文件。")
    same_root = len({p.parts[0] for p, _ in entries}) == 1 and all(len(p.parts)>1 for p, _ in entries)
    index_directory = query["role"] in INDEX_DIRECTORY_ROLES
    if index_directory and not same_root:
        raise ValueError("请一次选择一个完整索引根目录，保留其内部的文件和子目录。")
    inbox=child(project["path"],"imports")
    inbox.mkdir(exist_ok=True)
    if sum(n for _,n in entries)>shutil.disk_usage(inbox).free:raise ValueError("项目磁盘可用空间不足")
    key=uuid4().hex[:16]
    with TemporaryDirectory(dir=inbox,prefix=".upload-") as temporary:
        # The data directory keeps the same name when promoted to the final location.
        bundle=Path(temporary)/key
        bundle.mkdir()
        for rel,amount in entries:
            target=bundle/rel
            target.parent.mkdir(parents=True,exist_ok=True)
            with target.open("xb") as dest:
                while amount:
                    chunk=stream.read(min(amount,1024*1024))
                    if not chunk:raise ValueError("上传中断，请重新选择文件")
                    dest.write(chunk);amount-=len(chunk)
        # For a single uploaded sample sheet, relative data paths must exist beside it.
        if index_directory or (same_root and len(entries)>1):
            chosen=bundle/entries[0][0].parts[0]
        else:
            chosen=bundle/entries[0][0] if len(entries)==1 else bundle
        info=describe(chosen,query["role"],query.get("module"),manifest.get("params"),upload_root=bundle)
        final=inbox/key
        def promote(path):
            path=Path(path)
            return str(final/path.relative_to(bundle)) if path.is_relative_to(bundle) else str(path)
        info["path"]=promote(info["path"])
        for lib in info.get("libraries",[]):
            source=Path(lib["path"])
            selection=duplicate_sources.get(source.relative_to(bundle)) if source.is_relative_to(bundle) else None
            if selection:
                lib["upload_file_index"],lib["upload_file_bytes"]=selection
            for field in ("path","filtered_path","raw_path","corrected_path","clusters_tsv","qc_tsv","doublets_tsv","source_manifest"):
                if lib.get(field):lib[field]=promote(lib[field])
        bundle.rename(final)
    directory = Path(info["path"]) if index_directory else final
    return {**info,"directory":directory.relative_to(project["path"]).as_posix(),"files":len(entries)}

