"""Build self-contained scientific reports from signed project results."""
from base64 import b64encode
import csv
from html import escape
import json
import os
from pathlib import Path
from tempfile import TemporaryDirectory
from uuid import uuid4

from . import project_views
from .run_evidence import file_id
from .storage import read_json, timestamp, write_json

TABLES = (
    "qc_libraries.tsv", "qc_cells.tsv", "cluster_comparison.tsv", "cluster_samples.tsv",
    "pca_variance.tsv", "marker_shortlist.tsv", "annotation_review.tsv", "gene_score_report.tsv",
    "pseudobulk_samples.tsv", "differential_expression.tsv", "differential_abundance.tsv",
    "abundance_samples.tsv", "enrichment.tsv", "enrichment_audit.tsv", "paga.tsv", "communication.tsv",
)
PREVIEW_ROWS = 8


def _text(value):
    return escape(str(value if value is not None else ""), quote=True)


def _json(value):
    return _text(json.dumps(value, ensure_ascii=False, indent=2, allow_nan=False))


def _receipt_map(receipt):
    return {str(Path(row["path"]).resolve()):row for row in receipt.get("outputs", [])}


def _artifact(path, root, signed):
    path = Path(path).resolve()
    key = str(path)
    if key not in signed:
        raise ValueError(f"报告使用的文件不在原任务签收清单中：{path}")
    actual = file_id(path)
    if actual["sha256"] != signed[key]["sha256"]:
        raise ValueError(f"报告使用的文件与任务签收指纹不同：{path}")
    actual["relative_path"] = path.relative_to(root).as_posix()
    return actual


def _table_preview(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        fields = reader.fieldnames or []
        rows = list(reader)
    if "padj" in fields:
        def adjusted(row):
            try:
                return float(row.get("padj", "inf"))
            except (TypeError, ValueError):
                return float("inf")
        rows.sort(key=adjusted)
    return {"columns":fields, "rows":rows[:PREVIEW_ROWS], "total_rows":len(rows),
            "truncated":len(rows) > PREVIEW_ROWS}


def _table_html(number, title, relative, preview):
    head = "".join(f"<th>{_text(column)}</th>" for column in preview["columns"])
    body = []
    for row in preview["rows"]:
        body.append("<tr>"+"".join(f"<td>{_text(row.get(column, ''))}</td>" for column in preview["columns"])+"</tr>")
    note = f"共 {preview['total_rows']} 行；仅预览前 {len(preview['rows'])} 行。" if preview["truncated"] else f"共 {preview['total_rows']} 行，全部显示。"
    return (f"<section class='result-table' id='table-{number}'><h3>表 {number} · {_text(title)}</h3>"
            f"<p class='caption'>{_text(note)}完整表位于 <code>{_text(relative)}</code>。</p>"
            f"<div class='table-scroll'><table><thead><tr>{head}</tr></thead><tbody>{''.join(body)}</tbody></table></div></section>")


def _overview(summary):
    labels = {"input_cells":"输入细胞", "retained_cells":"保留细胞", "cells":"细胞", "genes":"基因",
              "clusters":"分区", "readback_verified":"回读核验"}
    rows = []
    for key, label in labels.items():
        if key in summary:
            value = summary[key]
            rows.append(f"<div><dt>{_text(label)}</dt><dd>{_text(value)}</dd></div>")
    return "<dl class='metrics'>"+"".join(rows)+"</dl>" if rows else ""


def write_report(store, payload):
    project_id = payload.get("project")
    project = store.project(project_id)
    root = Path(project["path"]).resolve()
    job_ids = list(dict.fromkeys(payload.get("jobs") or []))
    if not job_ids:
        raise ValueError("请至少选择一个已完成的分析任务")
    if len(job_ids) > 40:
        raise ValueError("一次报告最多汇总 40 个任务")
    title = str(payload.get("title") or project["name"]+" · 科研报告").strip()
    if not title or len(title) > 200:
        raise ValueError("报告标题须为 1–200 个字符")
    note = str(payload.get("note") or "").strip()
    if len(note) > 20000:
        raise ValueError("研究者备注不能超过 20,000 个字符")
    jobs, figure_html, table_html, manifest_jobs = [], [], [], []
    figure_number = table_number = 0
    for job_id in job_ids:
        row, _, base = project_views.job_base(store, project_id, job_id)
        if row["state"] != "succeeded":
            raise ValueError(f"任务 {job_id} 尚未成功完成，不能纳入科研报告")
        results = base/"results"
        receipt_path = results/"receipt.json"
        if not receipt_path.is_file():
            raise ValueError(f"任务 {job_id} 缺少签收记录")
        receipt = read_json(receipt_path)
        signed = _receipt_map(receipt)
        artifacts = []
        summary_path = results/"summary.json"
        if summary_path.is_file():
            artifacts.append(_artifact(summary_path, root, signed))
            summary = read_json(summary_path)
        else:
            summary = {}
        parameters_path = results/"parameters.json"
        if parameters_path.is_file():
            artifacts.append(_artifact(parameters_path, root, signed))
            parameters = read_json(parameters_path)
        else:
            parameters = read_json(base/"request.json")
        environment_path = results/"execution-environment.json"
        if environment_path.is_file():
            artifacts.append(_artifact(environment_path, root, signed))
            environment = read_json(environment_path)
        else:
            environment = {}
        io_path = results/"task-io.json"
        if io_path.is_file():
            artifacts.append(_artifact(io_path, root, signed))
            io_data = read_json(io_path)
        else:
            io_data = project_views.task_io(store, project_id, job_id)
        for item in project_views.plots(store, project_id, job_id)["items"]:
            if item["kind"] != "image":
                continue
            path = root/item["source"]
            artifact = _artifact(path, root, signed)
            artifacts.append(artifact)
            figure_number += 1
            mime = "image/png"
            encoded = b64encode(path.read_bytes()).decode("ascii")
            caption = f"{row['action']} · {item['title']} · 任务 {job_id}"
            vector = None
            if item.get("vector"):
                vector_path = root/item["vector"]
                vector = _artifact(vector_path, root, signed)
                artifacts.append(vector)
            figure_html.append(
                f"<figure id='figure-{figure_number}'><figcaption><b>图 {figure_number} · {_text(caption)}</b>"
                f"<span>源文件 <code>{_text(artifact['relative_path'])}</code>；SHA-256 <code>{_text(artifact['sha256'])}</code>"
                +(f"；矢量源 <code>{_text(vector['relative_path'])}</code>" if vector else "")+"</span></figcaption>"
                f"<img src='data:{mime};base64,{encoded}' alt='图 {figure_number}：{_text(caption)}'></figure>")
        for name in TABLES:
            path = results/name
            if not path.is_file():
                continue
            artifact = _artifact(path, root, signed)
            artifacts.append(artifact)
            table_number += 1
            preview = _table_preview(path)
            table_html.append(_table_html(table_number, f"{row['action']} · {name} · 任务 {job_id}", artifact["relative_path"], preview))
        modules = [{"module":module.get("module"), "engine":module.get("engine"),
                    "parameters":module.get("parameters"), "observed":module.get("observed")} for module in io_data.get("modules", [])]
        job_record = {"id":job_id, "action":row["action"], "created":row.get("created"), "ended":row.get("ended"),
                      "summary":summary, "parameters":parameters, "environment":environment,
                      "modules":modules, "warnings":summary.get("warnings", []), "artifacts":artifacts,
                      "receipt":receipt_path.relative_to(root).as_posix()}
        manifest_jobs.append(job_record)
        jobs.append({"row":row, "summary":summary, "parameters":parameters, "environment":environment,
                     "warnings":summary.get("warnings", []), "artifacts":artifacts,
                     "receipt":receipt_path.relative_to(root).as_posix()})
    if not figure_number and not table_number:
        raise ValueError("所选任务没有可用于报告的图表或结果表")
    sections = []
    for job in jobs:
        row, summary = job["row"], job["summary"]
        warnings = "".join(f"<li>{_text(item)}</li>" for item in job["warnings"])
        sections.append(
            f"<details class='job'><summary>{_text(row['action'])} · <code>{_text(row['id'])}</code></summary>"
            f"{_overview(summary)}<h4>实际参数</h4><pre>{_json(job['parameters'])}</pre>"
            f"<h4>执行环境</h4><pre>{_json(job['environment'])}</pre>"
            f"<h4>科学警告与解释边界</h4><ul>{warnings or '<li>本任务未登记额外警告；仍须按实验设计审核。</li>'}</ul>"
            f"<p>签收记录：<code>{_text(job['receipt'])}</code></p></details>")
    generated = timestamp()
    note_html = f"<section id='note'><h2>研究者备注</h2><p class='note'>{_text(note)}</p><p class='caption'>此段为研究者填写内容，不是工作台自动生成的科学结论。</p></section>" if note else ""
    html = f"""<!doctype html>
<html lang='zh-CN'><head><meta charset='utf-8'><meta name='viewport' content='width=device-width,initial-scale=1'>
<title>{_text(title)}</title><style>
:root{{--ink:#17251d;--muted:#5b6c61;--line:#c9d5cc;--paper:#fff;--wash:#f3f7f4;--accent:#245b41}}
*{{box-sizing:border-box}}body{{margin:0;background:#edf2ee;color:var(--ink);font:15px/1.65 system-ui,-apple-system,'Segoe UI','Microsoft YaHei',sans-serif}}
main{{max-width:1120px;margin:24px auto;padding:0 20px}}header,.result-table,figure,.job,#note,#overview,#provenance{{background:var(--paper);border:1px solid var(--line);border-radius:10px;padding:20px;margin:0 0 18px}}
h1{{font-size:28px;line-height:1.25;margin:0 0 8px}}h2{{font-size:21px;margin:0 0 14px}}h3{{font-size:17px}}h4{{margin-bottom:6px}}
.meta,.caption,footer{{color:var(--muted);font-size:13px}}code{{overflow-wrap:anywhere}}nav ul{{columns:2;list-style:none;padding:0}}nav a{{color:var(--accent)}}
.metrics{{display:flex;flex-wrap:wrap;gap:12px 24px}}.metrics div{{min-width:120px}}.metrics dt{{color:var(--muted);font-size:12px}}.metrics dd{{font-weight:650;margin:0}}
figure{{break-inside:avoid}}figure img{{display:block;width:100%;height:auto;border:1px solid var(--line);margin-top:12px}}figcaption span{{display:block;color:var(--muted);font-size:12px;margin-top:5px}}
table{{border-collapse:collapse;width:100%;font-size:12px}}th,td{{padding:6px 8px;border-bottom:1px solid var(--line);text-align:left;vertical-align:top}}th{{background:var(--wash);position:sticky;top:0}}.table-scroll{{overflow-x:auto}}
pre{{white-space:pre-wrap;overflow-wrap:anywhere;background:var(--wash);padding:12px;border-radius:6px;font-size:11px}}details summary{{cursor:pointer;font-weight:650}}.note{{white-space:pre-wrap}}footer{{text-align:center;padding:16px}}
@media(max-width:640px){{main{{padding:0 8px}}nav ul{{columns:1}}header,.result-table,figure,.job,#note,#overview,#provenance{{padding:12px}}h1{{font-size:23px}}}}
@media print{{@page{{size:A4;margin:16mm}}body{{background:white;font-size:10.5pt}}main{{max-width:none;margin:0;padding:0}}header,.result-table,figure,.job,#note,#overview,#provenance{{border:0;border-radius:0;padding:0;margin-bottom:12px}}nav{{display:none}}figure,.result-table{{break-inside:avoid}}details{{break-inside:avoid}}details>summary{{display:none}}details>*:not(summary){{display:block!important}}pre{{font-size:8pt}}footer{{display:none}}}}
</style></head><body><main>
<header><h1>{_text(title)}</h1><p class='meta'>{_text(project['name'])} · 项目 <code>{_text(project_id)}</code> · 生成时间 {_text(generated)}</p>
<p>本报告由签收任务的真实产物生成，不重跑分析。图和表保留源文件及指纹；研究问题、统计功效和生物学结论仍由研究者审核。</p></header>
<nav><h2>内容导航</h2><ul><li><a href='#overview'>任务概览</a></li><li><a href='#figures'>学术图表（{figure_number}）</a></li><li><a href='#tables'>结果表预览（{table_number}）</a></li><li><a href='#methods'>方法与限制</a></li><li><a href='#provenance'>来源与复现</a></li></ul></nav>
{note_html}
<section id='overview'><h2>任务概览</h2><p>共选择 {len(jobs)} 个成功任务。每个任务的实际参数、执行环境和警告在“方法与限制”中展开。</p>{''.join(_overview(job['summary']) for job in jobs)}</section>
<section id='figures'><h2>学术图表</h2><p class='caption'>PNG 用于自包含阅读；SVG 矢量源路径在图注中保留，可从项目文件管理器下载。图号仅用于本报告，不代表期刊排版已经审核。</p>{''.join(figure_html)}</section>
<section id='tables'><h2>结果表预览</h2><p class='caption'>大表仅显示有明确说明的预览行，完整表及指纹以项目归档为准。差异结果表按 padj 排序；预览不替代完整统计结果。</p>{''.join(table_html)}</section>
<section id='methods'><h2>方法与限制</h2>{''.join(sections)}</section>
<section id='provenance'><h2>来源与复现</h2><p>报告目录中的 <code>manifest.json</code> 记录本报告使用的任务、图、表、实际参数、执行环境和 SHA-256。完整代码、原始表、H5AD 和任务回执通过“导出完整项目”交付。</p>
<p>描述性标记、条件推断、轨迹方向和配受体共表达具有不同证据边界；不能将共表达或模型输出自动解释为独立生物学证明。特定期刊的图宽、字体、分辨率和文件格式须在投稿前另按官方要求核验。</p></section>
<footer>植物单细胞工作台 · 自包含科研报告 · 项目 {_text(project_id)}</footer>
</main></body></html>"""
    reports = root/"reports"
    reports.mkdir(exist_ok=True)
    with TemporaryDirectory(dir=reports, prefix=".building-") as temporary:
        stage = Path(temporary)
        destination = reports/uuid4().hex[:16]
        report_path = stage/"report.html"
        report_path.write_text(html, encoding="utf-8")
        report_id = file_id(report_path)
        manifest = {"schema":"plant-scientific-report/1", "title":title, "note":note, "generated":generated,
                    "project":{"id":project_id, "name":project["name"]}, "report":{"path":"report.html", **report_id},
                    "jobs":manifest_jobs, "figure_count":figure_number, "table_count":table_number,
                    "preview_rows_per_table":PREVIEW_ROWS}
        write_json(stage/"manifest.json", manifest)
        stage.rename(destination)
    relative = (destination/"report.html").relative_to(root).as_posix()
    return {"path":relative, "manifest":(destination/"manifest.json").relative_to(root).as_posix(),
            "bytes":report_id["bytes"], "sha256":report_id["sha256"],
            "figures":figure_number, "tables":table_number, "jobs":len(jobs)}
