"""Stream a completed capture's three signed MEX files without staging an archive."""
from contextlib import ExitStack, contextmanager
import csv
from hashlib import file_digest
from io import StringIO
import json
import os
from pathlib import Path
import re
import shutil
from zipfile import ZIP_STORED, ZipFile, ZipInfo

from .project_views import job_base
from .storage import child, read_json


def _verify(stream, record):
    size = os.fstat(stream.fileno()).st_size
    if size != record.get("bytes") or file_digest(stream, "sha256").hexdigest() != record.get("sha256"):
        raise ValueError(f"文件与任务签收的字节数或 SHA-256 不符：{Path(stream.name).name}")
    stream.seek(0)
    return size


def _signed_quantification(store, project, job):
    row, root, base = job_base(store, project, job)
    if row["state"] != "succeeded" or base != child(root, Path("runs") / job):
        raise ValueError("请选择本项目已成功签收的作业。")
    receipt = read_json(child(base, "results/receipt.json"))
    if receipt.get("status") != "completed":
        raise ValueError("任务缺少已完成的签收记录。")
    signed = {Path(item["path"]): item for item in receipt["outputs"]}
    manifest = child(base, "results/task-io.json")
    if manifest in signed:
        with manifest.open("rb") as stream:
            _verify(stream, signed[manifest])
            io = json.load(stream)
    else:
        io = None
    return base, receipt, signed, io


def _bundle_stem(capture, job, port):
    label = re.sub(r'[<>:"/\\|?*\x00-\x1f]', "_", capture)[:100]
    level = "raw" if port == "raw" else "filtered"
    return f"{label}-{job}-{level}"


def sample_sheet(store, project, job):
    """Describe the extracted ZIPs relative to the sheet, with recorded design fields."""
    base, _, _, io = _signed_quantification(store, project, job)
    if io is None:
        raise ValueError("该历史作业缺少可核对的捕获接口清单。")
    request_path = base/"request.json"
    request = read_json(request_path) if request_path.is_file() else {}
    quantification_reference = (request.get("quantification_reference") or request.get("reference") or {}).get("id", "")
    libraries = {row["capture"]: row for row in io["inputs"]["libraries"]}
    design = ("sample", "modality", "species", "organ", "condition", "batch", "reference_id")
    content = StringIO(newline="")
    writer = csv.DictWriter(content, fieldnames=("id", "kind", "path", "filtered_path", *design), delimiter="\t")
    writer.writeheader()
    folders = set()
    for module in io["modules"]:
        if module["module"] != "quantify":
            continue
        capture = module["capture"]
        lib = libraries.get(capture)
        if lib is None:
            raise ValueError(f"缺少捕获 {capture} 的原始输入登记。")
        ports = {}
        for port in ("raw", "counts"):
            bindings = module["outputs"].get(port, [])
            if not bindings:
                continue
            stem = _bundle_stem(capture, job, port)
            if len(bindings) != 1 or stem.casefold() in folders:
                raise ValueError("解包目录无法唯一对应到作业的捕获，请分别核对原始任务记录。")
            folders.add(stem.casefold())
            ports[port] = stem
        if not ports:
            raise ValueError(f"捕获 {capture} 缺少已签收的定量矩阵。")
        row = {field: lib.get(field, "") for field in design}
        if not row["reference_id"] and quantification_reference != "none":
            row["reference_id"] = quantification_reference
        if lib.get("sample_is_capture_default"):
            row["sample"] = ""
        raw = ports.get("raw")
        writer.writerow(dict(row, id=capture, kind="raw" if raw else "matrix",
                             path=raw or ports["counts"], filtered_path=ports.get("counts", "") if raw else ""))
    if not folders:
        raise ValueError("该任务没有可导出的定量捕获。")
    return content.getvalue().encode("utf-8-sig")


@contextmanager
def open_bundle(store, project, job, capture, port):
    if not capture or port not in {"raw", "counts"}:
        raise ValueError("请指定定量捕获与 raw 或 counts 输出端口。")
    base, receipt, signed, io = _signed_quantification(store, project, job)
    if io is not None:
        dirs = [binding["path"] for module in io["modules"]
                if module["module"] == "quantify" and module.get("capture") == capture
                for binding in module["outputs"].get(port, [])]
        products = {Path(item["path"]) for item in io["outputs"]["products"]}
    else:
        # Older successful workers recorded module/capture bindings directly in the receipt.
        field = "raw_path" if port == "raw" else "filtered_path"
        dirs = [entry[field] for entry in receipt.get("upstream", [])
                if entry.get("component") == "quantify" and entry.get("capture") == capture and entry.get(field)]
        products = set(signed)
    if len(dirs) != 1:
        raise ValueError("本次定量签收中找不到该捕获的唯一矩阵端口。")
    folder = child(base, dirs[0])
    if folder == base or not folder.is_dir():
        raise ValueError("该定量端口未绑定本次作业的 MEX 目录。")
    members = []
    with ExitStack() as stack:
        for stems in (("matrix.mtx",), ("features.tsv", "genes.tsv"), ("barcodes.tsv",)):
            candidates = [folder/(stem+suffix) for stem in stems for suffix in (".gz", "")]
            match = next((p for p in candidates if p in products), None)
            if match is None or match not in signed or child(folder, match) != match:
                raise ValueError(f"矩阵缺少绑定并签收的 {stems[0]}。")
            stream = stack.enter_context(match.open("rb"))
            members.append((match.name, stream, _verify(stream, signed[match])))
        yield _bundle_stem(capture, job, port) + ".zip", members


def write_bundle(output, members):
    with ZipFile(output, "w", compression=ZIP_STORED) as archive:
        for name, stream, size in members:
            info = ZipInfo(name)
            info.file_size = size
            with archive.open(info, "w") as member:
                shutil.copyfileobj(stream, member, 1024 * 1024)
