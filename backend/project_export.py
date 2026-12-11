"""Stream a complete, self-describing project archive without staging a ZIP."""
from datetime import datetime, timezone
from hashlib import file_digest
from io import BytesIO
import json
from pathlib import Path
import shutil
from zipfile import ZIP_STORED, ZipFile, ZipInfo

from .run_evidence import file_id
from .storage import read_json, timestamp

EXPORT_README = "WORKBENCH-EXPORT-README.md"
EXPORT_METHODS = "WORKBENCH-EXPORT-METHODS.md"
EXPORT_PROJECT = "WORKBENCH-EXPORT-PROJECT.json"
EXPORT_JOBS = "WORKBENCH-EXPORT-JOBS.json"
EXPORT_MANIFEST = "WORKBENCH-EXPORT-MANIFEST.json"
GENERATED = {EXPORT_README, EXPORT_METHODS, EXPORT_PROJECT, EXPORT_JOBS, EXPORT_MANIFEST}


def _json_bytes(value):
    return (json.dumps(value, ensure_ascii=False, indent=2, allow_nan=False) + "\n").encode("utf-8")


def _readme(project):
    return f"""# {project['name']} · 完整项目归档

此 ZIP 由植物单细胞上游分析工作台生成，保留项目目录中的任务请求、实际参数、输入与输出清单、运行日志、代码快照、签收记录、图表、表格、H5AD 和已上传文件。

## 从这里开始

- `{EXPORT_METHODS}`：按时间列出每项任务及实际参数。
- `{EXPORT_PROJECT}`、`{EXPORT_JOBS}`：项目与任务登记。
- `runs/<任务号>/results/task-io.json`：任务和各模块的实际输入、输出、参数及观测值。
- `runs/<任务号>/results/receipt.json`：输入与输出的字节数和 SHA-256 签收记录。
- `runs/<任务号>/results/code/`：该次运行封存的 Python/R 实现；`replay.py` 用于按原输入复跑。
- `{EXPORT_MANIFEST}`：本归档全部项目文件及生成说明的 SHA-256 清单。

项目目录之外的原始输入不会复制进 ZIP；任务清单仍保留其原路径和指纹。换机器复跑前，请将这些输入放到可访问位置并核对 SHA-256，再调整任务请求中的路径。参考基因组和外部计算引擎也不随项目复制。

归档时项目没有排队或运行中的任务。失败、取消和中断任务按原状保留，其部分输出不等于已验收结果。科学阈值、参考版本和细胞身份解释仍须由研究者按实验设计审核。
"""


def _methods(project, jobs, root):
    lines = [f"# {project['name']} · 分析流程与参数", "",
             f"项目 ID：`{project['id']}`。导出时间：{timestamp()}。", "",
             "以下按任务创建顺序记录。完整机器可读请求、模块端口、输入输出指纹和代码在各任务目录中。", ""]
    for job in sorted(jobs, key=lambda row: (row.get("created") or "", row["id"])):
        lines += [f"## {job['action']} · `{job['id']}`", "",
                  f"- 状态：{job['state']}", f"- 创建：{job.get('created') or '未登记'}",
                  f"- 结束：{job.get('ended') or '未结束'}", f"- 消息：{job.get('message') or ''}", ""]
        request_path = root / "runs" / job["id"] / "request.json"
        if request_path.is_file():
            request = read_json(request_path)
            lines += ["### 实际请求参数", "", "```json", json.dumps(request.get("params", {}), ensure_ascii=False, indent=2, allow_nan=False), "```", ""]
            libraries = request.get("libraries", [])
            if libraries:
                lines += ["### 输入捕获", "", "| 捕获 | 类型 | 样本 | 模态 | 路径 |", "|---|---|---|---|---|"]
                for lib in libraries:
                    values = [lib.get("id", ""), lib.get("kind", "matrix"), lib.get("sample", ""), lib.get("modality", ""), lib.get("path", "")]
                    lines.append("| " + " | ".join(str(value).replace("|", "\\|") for value in values) + " |")
                lines.append("")
            if request.get("parent_job"):
                lines += [f"父任务：`{request['parent_job']}`。", ""]
        else:
            lines += ["此历史任务没有 `request.json`，请按任务目录中保留的原始记录解释。", ""]
    return "\n".join(lines).encode("utf-8")


def _verify_successful_outputs(root, jobs):
    for job in jobs:
        if job["state"] != "succeeded":
            continue
        output = job.get("output") or f"runs/{job['id']}/results"
        receipt_path = root/output/"receipt.json"
        if not receipt_path.is_file():
            continue
        receipt = read_json(receipt_path)
        for record in receipt.get("outputs", []):
            path = Path(record["path"]).resolve()
            if not path.is_file():
                raise ValueError(f"任务 {job['id']} 的签收输出不存在：{path}")
            actual = file_id(path)
            if actual["bytes"] != record.get("bytes") or actual["sha256"] != record.get("sha256"):
                raise ValueError(f"任务 {job['id']} 的签收输出字节数或 SHA-256 不符：{path}")


def prepare_export(store, project_id):
    project = store.project(project_id)
    jobs = store.jobs(project_id)
    active = [job["id"] for job in jobs if job["state"] in {"queued", "running"}]
    if active:
        raise ValueError("请等待项目任务结束后再导出完整项目。运行中任务：" + "、".join(active))
    root = Path(project["path"]).resolve()
    _verify_successful_outputs(root, jobs)
    files = []
    for path in sorted(root.rglob("*")):
        if any(part.startswith(".") for part in path.relative_to(root).parts) or path.is_symlink():
            continue
        if path.is_file():
            relative = path.relative_to(root).as_posix()
            if relative in GENERATED:
                raise ValueError(f"项目已有导出保留文件名，请先移走：{relative}")
            files.append(path)
    public_project = {key: value for key, value in project.items() if key != "last_spec"}
    return {"root": root, "project": public_project, "jobs": jobs, "files": files,
            "filename": f"{project_id}-complete-project.zip"}


def _write_bytes(archive, name, content):
    info = ZipInfo(name, datetime.now(timezone.utc).replace(tzinfo=None).timetuple()[:6])
    info.compress_type = ZIP_STORED
    with archive.open(info, "w") as member:
        member.write(content)
    return {"path": name, "bytes": len(content), "sha256": file_digest(BytesIO(content), "sha256").hexdigest()}


def write_export(output, prepared):
    """Write files and append a manifest covering both original and generated entries."""
    root, project, jobs = prepared["root"], prepared["project"], prepared["jobs"]
    manifest = []
    with ZipFile(output, "w", compression=ZIP_STORED, allowZip64=True) as archive:
        for name, content in ((EXPORT_README, _readme(project).encode("utf-8")),
                              (EXPORT_METHODS, _methods(project, jobs, root)),
                              (EXPORT_PROJECT, _json_bytes(project)),
                              (EXPORT_JOBS, _json_bytes(jobs))):
            manifest.append(_write_bytes(archive, name, content))
        for path in prepared["files"]:
            relative = path.relative_to(root).as_posix()
            before = path.stat()
            with path.open("rb") as stream:
                digest = file_digest(stream, "sha256")
                stream.seek(0)
                info = ZipInfo(relative, datetime.fromtimestamp(before.st_mtime, timezone.utc).replace(tzinfo=None).timetuple()[:6])
                info.file_size = before.st_size
                info.compress_type = ZIP_STORED
                with archive.open(info, "w") as member:
                    shutil.copyfileobj(stream, member, 1024 * 1024)
            after = path.stat()
            if (after.st_size, after.st_mtime_ns) != (before.st_size, before.st_mtime_ns):
                raise ValueError(f"导出期间文件发生变化，请重新导出：{relative}")
            manifest.append({"path": relative, "bytes": before.st_size, "sha256": digest.hexdigest()})
        content = _json_bytes({"schema": "plant-project-export/1", "generated": timestamp(),
                               "project_id": project["id"], "files": manifest})
        _write_bytes(archive, EXPORT_MANIFEST, content)
