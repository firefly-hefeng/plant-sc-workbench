"""Run plant-bench v3 across rice, maize and scientific reporting."""
from pathlib import Path
import json
import os
import subprocess

import pandas as pd

from . import run_plant_bench_v2 as base
from .plant_bench import abundance_score, annotation_score, repeated_sample_score

ROOT = Path(__file__).resolve().parents[1]
WORK = Path(os.environ.get("PLANT_BENCH_V3_WORK", ROOT/"validation"/"plant-bench-v3"))
HOST = os.environ.get("PLANT_BENCH_V3_URL", "http://127.0.0.1:8897")
base.WORK = WORK
base.common.WORK = WORK
base.common.HOST = HOST


def run_markers(project, parent, groupby, top_n):
    job = base.common.submit(project, "markers", {"groupby":groupby, "marker_top_n":top_n}, parent=parent)
    summary = base.read_summary(project, job["id"])
    return job, {"groupby":summary["methods"]["groupby"], "groups":len(summary["methods"]["groups"]),
                 "ranked_rows":summary["methods"]["ranked_rows"], "shortlist_rows":summary["methods"]["shortlist_rows"]}


def main():
    protocol = json.loads((ROOT/"benchmarks/plant-bench-v3.json").read_text(encoding="utf-8"))
    from .attempt import prepare_attempt
    WORK = prepare_attempt(WORK)
    (WORK/"protocol.json").write_text(json.dumps(protocol, ensure_ascii=False, indent=2), encoding="utf-8")
    defaults = protocol["defaults"]
    rice = base.run_structure("rice_case", protocol["rice_case"], defaults)
    maize = base.run_structure("maize_case", protocol["maize_case"], defaults)
    case = protocol["rice_case"]
    project = rice["project"]
    parent = rice["analysis"]["id"]
    rice["marker_job"], rice["marker_summary"] = run_markers(project, parent, case["truth"], defaults["marker_top_n"])
    annotate = base.common.submit(project, "annotate", {"groupby":case["truth"], "annotation_map":str(ROOT/case["annotation_resource"])}, parent=parent)
    rice["annotation_job"] = annotate
    rice["annotation_score"] = annotation_score(base.read_summary(project, annotate["id"]))
    pb = base.common.submit(project, "pseudobulk", {"groupby":case["truth"], "sample_key":"sample", "condition_key":"condition",
                                                    "reference_level":case["reference_level"], "test_level":case["test_level"],
                                                    "min_cells":10, "min_replicates":2}, parent=parent)
    rice["pseudobulk_job"] = pb
    rice["pseudobulk_score"] = repeated_sample_score(base.read_summary(project, pb["id"]))
    abundance = base.common.submit(project, "abundance", {"groupby":case["truth"], "sample_key":"sample", "condition_key":"condition",
                                                          "reference_level":case["reference_level"], "test_level":case["test_level"],
                                                          "min_replicates":2}, parent=parent)
    rice["abundance_job"] = abundance
    rice["abundance_score"] = abundance_score(base.read_summary(project, abundance["id"]))
    maize["marker_job"], maize["marker_summary"] = run_markers(maize["project"], maize["analysis"]["id"], "cluster", defaults["marker_top_n"])
    jobs = {"rice":rice, "maize":maize}
    all_jobs = [rice["analysis"], rice["marker_job"], annotate, pb, abundance, maize["analysis"], maize["marker_job"]]
    report = {}
    for role, title, note in (("rice", "plant-bench v3 · 水稻材料比较", "水稻为材料/品种比较，每组 n=2；不作为处理效应或自动注释准确率。"),
                              ("maize", "plant-bench v3 · 玉米技术对照", "玉米仅作原始整数与同条码作者分区技术对照，不开展条件统计。")):
        role_jobs = all_jobs[:5] if role == "rice" else all_jobs[5:]
        report[role] = base.common.api("/api/project-report", {"project":jobs[role]["project"], "jobs":[row["id"] for row in role_jobs],
                                                               "title":title, "note":note})
    expected = [base.output(rice["project"], rice["analysis"]["id"], "analysis.h5ad"),
                base.output(maize["project"], maize["analysis"]["id"], "analysis.h5ad"),
                base.output(rice["project"], rice["marker_job"]["id"], "markers.tsv"),
                base.output(maize["project"], maize["marker_job"]["id"], "markers.tsv"),
                base.output(rice["project"], annotate["id"], "summary.json"),
                base.output(rice["project"], pb["id"], "summary.json"),
                base.output(rice["project"], abundance["id"], "summary.json"),
                WORK/"workspace"/"projects"/rice["project"]/report["rice"]["path"],
                WORK/"workspace"/"projects"/maize["project"]/report["maize"]["path"]]
    missing = [str(path) for path in expected if not path.is_file()]
    engineering = {"planned_tasks":defaults["planned_tasks"], "recorded_tasks":len(all_jobs),
                   "succeeded":sum(row["state"] == "succeeded" for row in all_jobs),
                   "failed":sum(row["state"] == "failed" for row in all_jobs),
                   "nonterminal":sum(row["state"] not in ("succeeded", "failed") for row in all_jobs),
                   "missing_tasks":defaults["planned_tasks"]-len(all_jobs), "missing_files":missing}
    sources = {}
    for role, case_name in (("rice", "rice_case"), ("maize", "maize_case")):
        case = protocol[case_name]
        sources[role] = {name:{"path":case[name], "sha256":base.common.file_sha256(ROOT/case[name])}
                         for name in ("matrix", "author_key", "annotation_resource", "umi_evidence") if name in case}
    result = {"schema":"plant-fullflow-bench-result/3", "protocol":"plant-bench-v3", "jobs":jobs,
              "scientific_report":report, "sources":sources, "engineering":engineering,
              "code":{"commit":subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
                      "dirty":bool(subprocess.check_output(["git", "status", "--porcelain"], cwd=ROOT, text=True).strip()),
                      "protocol_sha256":base.common.file_sha256(ROOT/"benchmarks/plant-bench-v3.json"),
                      "scorer_sha256":base.common.file_sha256(ROOT/"benchmarks/plant_bench.py"),
                      "runner_sha256":base.common.file_sha256(ROOT/"benchmarks/run_plant_bench_v3.py"),
                      "runner_dependencies_sha256":{name:base.common.file_sha256(ROOT/"benchmarks"/name) for name in
                          ("run_plant_bench.py", "run_plant_bench_v2.py")}}}
    (WORK/"results.json").write_text(json.dumps(result, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps({"results":str(WORK/"results.json"), "engineering":engineering,
                      "rice":rice["historical_comparison"], "maize":maize["historical_comparison"],
                      "report":report}, ensure_ascii=True))


if __name__ == "__main__":
    main()
