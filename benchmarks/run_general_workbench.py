"""Real snRNA, stable-ID, MCP and scientific negative controls for general workbench use."""
from pathlib import Path
import json
import os
import subprocess

import anndata as ad

from . import run_plant_bench_v2 as base
from .plant_bench import object_audit

ROOT = Path(__file__).resolve().parents[1]
WORK = Path(os.environ.get("PLANT_GENERAL_WORK", ROOT/"validation"/"general-workbench"))
HOST = os.environ.get("PLANT_GENERAL_URL", "http://127.0.0.1:8895")
base.WORK = WORK
base.common.WORK = WORK
base.common.HOST = HOST
EXAMPLE = ROOT/"examples"/"GSM5320262.h5ad"


def submit_single(project, action, params, external):
    spec = {"project":project, "action":action, "external_h5ad":external, "libraries":[],
            "reference":"none", "params":params}
    plan = base.common.api("/api/tool-plan", spec)
    if not plan["ready"]:
        raise ValueError({"action":action, "issues":[block["issues"] for block in plan["blocks"]]})
    job = base.common.api("/api/tool-jobs", spec)["id"]
    return base.common.wait(job)


def main():
    from .attempt import prepare_attempt
    WORK = prepare_attempt(WORK)
    project = base.common.api("/api/projects", {"name":"General workbench · snRNA and stable IDs", "path":""})["id"]
    library = {"id":"flower", "kind":"matrix", "path":str(EXAMPLE), "sample":"flower",
               "condition":"control", "batch":"flower1", "species":"Arabidopsis thaliana", "organ":"root"}
    params = {"min_counts":1, "min_genes":1, "doublet_mode":"report", "integration":"none", "threads":4,
              "seed":42, "selected_resolution":0.5, "reference":"ath-tair10-62"}
    spec = {"project":project, "action":"analysis", "libraries":[library], "reference":params["reference"],
            "params":params, "modality":"snRNA"}
    plan = base.common.api("/api/recipe", spec)
    if not plan["ready"]:
        raise ValueError(plan)
    analysis = base.common.wait(base.common.api("/api/jobs", spec)["id"])
    if analysis["state"] != "succeeded":
        raise RuntimeError(analysis)
    analysis_path = base.output(project, analysis["id"], "analysis.h5ad")
    obj = ad.read_h5ad(analysis_path)
    modality = sorted(set(obj.obs.modality.astype(str)))
    if modality != ["snRNA"]:
        raise ValueError(f"顶层 snRNA 未正确交接：{modality}")
    obj.var["gene_ids"] = obj.var_names.astype(str)
    obj.var_names = ["display_"+str(index) for index in range(obj.n_vars)]
    double_ids = WORK/"inputs"/"double-ids.h5ad"
    double_ids.parent.mkdir(parents=True, exist_ok=True)
    obj.write_h5ad(double_ids, compression="gzip")
    gmt = WORK/"inputs"/"stable-ids.gmt"
    gmt.write_text("stable_test\tArabidopsis stable IDs\tAT1G01010\tAT1G01020\tAT1G01030\n", encoding="utf-8")
    lr = WORK/"inputs"/"ligand-receptor.tsv"
    lr.write_text("ligand\treceptor\nAT1G01010\tAT1G01020\n", encoding="utf-8")
    collision = WORK/"inputs"/"collision.gmt"
    collision.write_text("root:development\tA\tAT1G01010\tAT1G01020\nroot development\tB\tAT1G01020\tAT1G01030\n", encoding="utf-8")
    score = submit_single(project, "score_genes", {"gene_sets":str(gmt), "min_set_size":2, "seed":42}, str(double_ids))
    markers = submit_single(project, "markers", {"groupby":"leiden", "marker_top_n":10}, str(double_ids))
    communication = submit_single(project, "communication", {"groupby":"leiden", "lr_pairs":str(lr), "min_pct":0, "n_perms":10, "seed":42}, str(double_ids))
    first_group = str(obj.obs.leiden.iloc[0])
    other_cell = next(name for name, group in zip(obj.obs_names, obj.obs.leiden.astype(str)) if group != first_group)
    trajectory = submit_single(project, "trajectory", {"groupby":"leiden", "root_group":first_group,
                                                        "root_cell":other_cell, "n_dcs":4}, str(double_ids))
    if trajectory["state"] != "failed" or "不属于声明的根群" not in trajectory["message"]:
        raise ValueError(f"跨群根细胞未被拒绝：{trajectory}")
    collision_job = submit_single(project, "score_genes", {"gene_sets":str(collision), "min_set_size":2, "seed":42}, str(double_ids))
    if collision_job["state"] != "failed" or "列名冲突" not in collision_job["message"]:
        raise ValueError(f"基因集列名冲突未被拒绝：{collision_job}")
    successful = [analysis, score, markers, communication]
    if any(job["state"] != "succeeded" for job in successful):
        raise RuntimeError(successful)
    report = base.common.api("/api/project-report", {"project":project, "jobs":[job["id"] for job in successful],
        "title":"通用工作台 · snRNA、稳定 ID 与科学负例",
        "note":"真实拟南芥 snRNA；稳定 ID、MCP 参数、跨群根细胞和基因集列名冲突均有明确验收，不把负例写成生物学结论。"})
    expected = [analysis_path, base.output(project, score["id"], "component.h5ad"),
                base.output(project, markers["id"], "markers.tsv"),
                base.output(project, communication["id"], "communication.tsv"),
                WORK/"workspace"/"projects"/project/report["path"]]
    all_jobs = [analysis, score, markers, communication, trajectory, collision_job]
    engineering = {"planned_tasks":6, "recorded_tasks":len(all_jobs),
                   "succeeded":sum(job["state"] == "succeeded" for job in all_jobs),
                   "failed":sum(job["state"] == "failed" for job in all_jobs),
                   "expected_failures":2,
                   "nonterminal":sum(job["state"] not in ("succeeded", "failed") for job in all_jobs),
                   "missing_files":[str(path) for path in expected if not path.is_file()]}
    result = {"schema":"plant-general-workbench-result/1", "project":project,
              "jobs":{"analysis":analysis, "score_genes":score, "markers":markers, "communication":communication,
                      "trajectory_negative":trajectory, "collision_negative":collision_job},
              "modality":modality, "output_audit":object_audit(obj, obj.n_obs, obj.n_vars),
              "report":report, "engineering":engineering,
              "sources":{"example":{"path":str(EXAMPLE), "sha256":base.common.file_sha256(EXAMPLE)},
                         "double_ids":{"path":str(double_ids), "sha256":base.common.file_sha256(double_ids)},
                         "gmt":{"path":str(gmt), "sha256":base.common.file_sha256(gmt)},
                         "lr_pairs":{"path":str(lr), "sha256":base.common.file_sha256(lr)}},
              "code":{"commit":subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
                      "dirty":bool(subprocess.check_output(["git", "status", "--porcelain"], cwd=ROOT, text=True).strip()),
                      "scorer_sha256":base.common.file_sha256(ROOT/"benchmarks/plant_bench.py"),
                      "runner_sha256":base.common.file_sha256(ROOT/"benchmarks/run_general_workbench.py"),
                      "runner_dependencies_sha256":{name:base.common.file_sha256(ROOT/"benchmarks"/name) for name in
                          ("run_plant_bench.py", "run_plant_bench_v2.py")}}}
    (WORK/"results.json").write_text(json.dumps(result, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps({"results":str(WORK/"results.json"), "engineering":engineering, "modality":modality}, ensure_ascii=False))


if __name__ == "__main__":
    main()
