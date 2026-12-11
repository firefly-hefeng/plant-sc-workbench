"""Run frozen QC and multi-seed sensitivity controls for soybean nodule."""
from pathlib import Path
import json
import os
import subprocess

import anndata as ad
import pandas as pd

from . import run_plant_bench_v2 as base
from .plant_bench import marker_diagnostics, marker_score, object_audit, partition_stability

ROOT = Path(__file__).resolve().parents[1]
WORK = Path(os.environ.get("PLANT_BENCH_SENSITIVITY_WORK", ROOT/"validation"/"plant-bench-v4-sensitivity"))
HOST = os.environ.get("PLANT_BENCH_SENSITIVITY_URL", "http://127.0.0.1:8899")
base.WORK = WORK
base.common.WORK = WORK
base.common.HOST = HOST


def prepare_soy(case):
    from .mex_evidence import stage_soybean_mex
    return stage_soybean_mex(case["matrix"], WORK/"inputs"/"soybean-nodule2")


def panel_evidence(rows):
    by_gene = {}
    for row in rows:
        if not row["present"]:
            continue
        current = by_gene.setdefault(row["gene"], {"best_rank":row["rank"], "best_logfc":row["logfoldchanges"]})
        current["best_rank"] = min(current["best_rank"], row["rank"])
        current["best_logfc"] = max(current["best_logfc"], row["logfoldchanges"])
    return {"present_rows":sum(row["present"] for row in rows),
            "top50_rows":sum(row["in_top_n"] for row in rows),
            "best_rank_median":float(pd.Series([row["best_rank"] for row in by_gene.values()]).median()),
            "best_logfc_mean":float(pd.Series([row["best_logfc"] for row in by_gene.values()]).mean()),
            "genes":by_gene}


def run_arm(case, name, settings, protocol):
    path = str(prepare_soy(case))
    library = {"id":"nodule2", "kind":"matrix", "path":path, "raw_path":path,
               "sample":"nodule2", "condition":"nodule", "batch":"nodule2", "modality":case["modality"],
               "species":case["species"], "organ":case["organ"]}
    params = {"min_counts":settings["min_counts"], "min_genes":settings["min_genes"],
              "doublet_mode":"report", "ambient_mode":"off", "integration":"none", "threads":4,
              "cell_calling":"emptydrops", "seed":42, "selected_resolution":protocol["selected_resolution"],
              "reference":case["reference"]}
    project = base.common.api("/api/projects", {"name":f"Soybean sensitivity · {name}", "path":""})["id"]
    analysis = base.common.submit(project, "analysis", params, libraries=[library])
    marker = base.common.submit(project, "markers", {"groupby":"leiden", "marker_top_n":50}, parent=analysis["id"])
    recluster_jobs = {}
    objects = {42:ad.read_h5ad(base.output(project, analysis["id"], "analysis.h5ad"))}
    for seed in protocol["seeds"][1:]:
        job = base.common.submit(project, "recluster", {"resolutions":protocol["resolutions"],
                                 "selected_resolution":protocol["selected_resolution"], "seed":seed}, parent=analysis["id"])
        recluster_jobs[str(seed)] = job
        objects[seed] = ad.read_h5ad(base.output(project, job["id"], "analysis.h5ad"))
    key = pd.DataFrame({"truth":objects[42].obs.leiden.astype(str).to_numpy(),
                        "original":objects[42].obs.barcode.astype(str).to_numpy()}, index=objects[42].obs.barcode.astype(str))
    marker_path = base.output(project, marker["id"], "markers.tsv")
    panel = ROOT/case["marker_panel_refseq"]
    score = marker_score(marker_path, key, panel, "truth")
    for row in score:
        row["group_cells"] = row.pop("author_cells")
        row["evidence"] = "group-level descriptive panel recall; not per-cell identity accuracy"
    diagnostics = marker_diagnostics(marker_path, panel)
    diagnostic_path = WORK/(name+"-marker-diagnostics.tsv")
    pd.DataFrame(diagnostics).to_csv(diagnostic_path, sep="\t", index=False)
    all_jobs = [analysis, marker, *recluster_jobs.values()]
    report = base.common.api("/api/project-report", {"project":project, "jobs":[row["id"] for row in all_jobs],
        "title":f"plant-bench v4 敏感性 · {name}",
        "note":"QC 与多 seed 开发对照；完整排名和分区稳定性共同评价，不以作者细胞数或单次 ARI 升级默认。"})
    return {"project":project, "analysis":analysis, "marker_job":marker, "recluster_jobs":recluster_jobs,
            "analysis_summary":base.read_summary(project, analysis["id"]), "stability":partition_stability(objects),
            "marker_score":score, "marker_diagnostics":diagnostics, "panel_evidence":panel_evidence(diagnostics),
            "marker_diagnostics_path":str(diagnostic_path),
            "output_audit":object_audit(objects[42], objects[42].n_obs, objects[42].n_vars),
            "report":report, "jobs":all_jobs}


def main():
    protocol = json.loads((ROOT/"benchmarks/plant-bench-v4-sensitivity.json").read_text(encoding="utf-8"))
    from .attempt import prepare_attempt
    WORK = prepare_attempt(WORK)
    (WORK/"protocol.json").write_text(json.dumps(protocol, ensure_ascii=False, indent=2), encoding="utf-8")
    case = protocol["soy_case"]
    from .mex_evidence import audit_soybean_mex, mex_provenance
    soy_path = prepare_soy(case)
    input_audit = audit_soybean_mex(soy_path, case)
    baseline = run_arm(case, "baseline", protocol["baseline"], protocol)
    candidate = run_arm(case, "candidate", protocol["candidate"], protocol)
    stable_improved = candidate["stability"]["median_ari"] > baseline["stability"]["median_ari"]
    evidence_not_weaker = (candidate["panel_evidence"]["best_logfc_mean"] >= baseline["panel_evidence"]["best_logfc_mean"] and
                           candidate["panel_evidence"]["best_rank_median"] <= baseline["panel_evidence"]["best_rank_median"])
    counts_valid = not candidate["output_audit"]["issues"]
    adopt = stable_improved and evidence_not_weaker and counts_valid
    comparison = {"baseline_median_ari":baseline["stability"]["median_ari"],
                  "candidate_median_ari":candidate["stability"]["median_ari"],
                  "median_ari_delta":candidate["stability"]["median_ari"]-baseline["stability"]["median_ari"],
                  "baseline_min_ari":baseline["stability"]["min_ari"], "candidate_min_ari":candidate["stability"]["min_ari"],
                  "baseline_panel":baseline["panel_evidence"], "candidate_panel":candidate["panel_evidence"],
                  "stable_improved":stable_improved, "evidence_not_weaker":evidence_not_weaker,
                  "counts_valid":counts_valid,
                  "decision":"candidate_recommended_for_optional_preset" if adopt else "retain_baseline_reject_default_change"}
    all_jobs = baseline["jobs"] + candidate["jobs"]
    expected = [base.output(arm["project"], arm["analysis"]["id"], "analysis.h5ad") for arm in (baseline, candidate)]
    expected += [base.output(arm["project"], arm["marker_job"]["id"], "markers.tsv") for arm in (baseline, candidate)]
    expected += [Path(arm["marker_diagnostics_path"]) for arm in (baseline, candidate)]
    expected += [WORK/"workspace"/"projects"/arm["project"]/arm["report"]["path"] for arm in (baseline, candidate)]
    missing = [str(path) for path in expected if not path.is_file()]
    engineering = {"planned_tasks":protocol["planned_tasks"], "recorded_tasks":len(all_jobs),
                   "succeeded":sum(row["state"] == "succeeded" for row in all_jobs),
                   "failed":sum(row["state"] == "failed" for row in all_jobs),
                   "nonterminal":sum(row["state"] not in ("succeeded", "failed") for row in all_jobs),
                   "missing_tasks":protocol["planned_tasks"]-len(all_jobs), "missing_files":missing}
    result = {"schema":"plant-sensitivity-result/1", "protocol":"plant-bench-v4-sensitivity",
              "jobs":{"baseline":baseline, "candidate":candidate}, "comparison":comparison, "engineering":engineering,
              "sources":{"matrix":{"path":case["matrix"], "sha256":base.common.file_sha256(ROOT/case["matrix"]/"GSM7065811_Nodule_sample2_matrix.mtx.gz")},
                         "mex_files":mex_provenance(case["matrix"], soy_path), "input_audit":input_audit,
                         "marker_panel":{"path":case["marker_panel_refseq"], "sha256":base.common.file_sha256(ROOT/case["marker_panel_refseq"])},
                         "v4_results":{"path":"validation/plant-bench-v4/results.json",
                                       "sha256":base.common.file_sha256(ROOT/"validation/plant-bench-v4/results.json")}},
              "code":{"commit":subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
                      "dirty":bool(subprocess.check_output(["git", "status", "--porcelain"], cwd=ROOT, text=True).strip()),
                      "protocol_sha256":base.common.file_sha256(ROOT/"benchmarks/plant-bench-v4-sensitivity.json"),
                      "scorer_sha256":base.common.file_sha256(ROOT/"benchmarks/plant_bench.py"),
                      "runner_sha256":base.common.file_sha256(ROOT/"benchmarks/run_plant_bench_v4_sensitivity.py"),
                      "runner_dependencies_sha256":{name:base.common.file_sha256(ROOT/"benchmarks"/name) for name in
                          ("run_plant_bench.py", "run_plant_bench_v2.py", "mex_evidence.py")}}}
    (WORK/"results.json").write_text(json.dumps(result, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps({"results":str(WORK/"results.json"), "comparison":comparison, "engineering":engineering}, ensure_ascii=False))


if __name__ == "__main__":
    main()
