"""Run plant-bench v4 full-droplet, ambient and Harmony diagnostics."""
from pathlib import Path
import json
import os
import subprocess

import anndata as ad
import pandas as pd
from scipy import sparse

from . import run_plant_bench_v2 as base
from .plant_bench import integration_score, marker_diagnostics, marker_score, object_audit

ROOT = Path(__file__).resolve().parents[1]
WORK = Path(os.environ.get("PLANT_BENCH_V4_WORK", ROOT/"validation"/"plant-bench-v4"))
HOST = os.environ.get("PLANT_BENCH_V4_URL", "http://127.0.0.1:8897")
base.WORK = WORK
base.common.WORK = WORK
base.common.HOST = HOST


def prepare_denyer(case):
    frame = pd.read_csv(ROOT/case["matrix"], index_col=0)
    if frame.shape != (case["expected_genes"], case["expected_cells"]):
        raise ValueError(f"Denyer 输入形状 {frame.shape} 与冻结定义不符")
    libraries = []
    for index, batch in enumerate(case["batch_levels"], 1):
        suffix = f"-{index}"
        positions = [i for i, name in enumerate(frame.columns) if name.endswith(suffix)]
        if not positions:
            raise ValueError(f"Denyer 缺少捕获 {batch}")
        part = frame.iloc[:, positions]
        obs = pd.DataFrame({"capture":batch, "sample":case["condition"], "condition":case["condition"],
                            "batch":batch, "modality":case["modality"]}, index=part.columns)
        obj = ad.AnnData(sparse.csr_matrix(part.to_numpy().T), obs=obs, var=pd.DataFrame(index=part.index))
        path = WORK/"inputs"/"denyer-wt"/(batch+".h5ad")
        path.parent.mkdir(parents=True, exist_ok=True)
        obj.write_h5ad(path, compression="gzip")
        libraries.append({"id":batch, "kind":"matrix", "path":str(path), "sample":case["condition"],
                          "condition":case["condition"], "batch":batch, "modality":case["modality"],
                          "species":case["species"], "organ":case["organ"]})
    return libraries


def prepare_soy(case):
    from .mex_evidence import stage_soybean_mex
    return stage_soybean_mex(case["matrix"], WORK/"inputs"/"soybean-nodule2")


def run_analysis(case, libraries, integration, project_name, *, project=None, ambient_mode=None, defaults=None):
    defaults = defaults or json.loads((ROOT/"benchmarks/plant-bench-v4.json").read_text(encoding="utf-8"))["defaults"]
    params = {"min_counts":1, "min_genes":1, "doublet_mode":"report", "ambient_mode":"off", "integration":integration,
              "threads":4, "seed":defaults["seed"], "selected_resolution":defaults["resolution"],
              "reference":case["reference"]}
    if case["id"] == "soybean-nodule2":
        params.update(cell_calling="emptydrops", ambient_mode="soupx")
    if ambient_mode is not None:
        params["ambient_mode"] = ambient_mode
    project = project or base.common.api("/api/projects", {"name":project_name, "path":""})["id"]
    job = base.common.submit(project, "analysis", params, libraries=libraries)
    summary = base.read_summary(project, job["id"])
    return project, job, summary


def main():
    protocol = json.loads((ROOT/"benchmarks/plant-bench-v4.json").read_text(encoding="utf-8"))
    from .attempt import prepare_attempt
    WORK = prepare_attempt(WORK)
    (WORK/"protocol.json").write_text(json.dumps(protocol, ensure_ascii=False, indent=2), encoding="utf-8")
    soy = protocol["soy_case"]
    soy_path = str(prepare_soy(soy))
    from .mex_evidence import audit_soybean_mex, mex_provenance
    soy_input_audit = audit_soybean_mex(soy_path, soy)
    soy_lib = {"id":"nodule2", "kind":"matrix", "path":soy_path, "raw_path":soy_path,
               "sample":"nodule2", "condition":"nodule", "batch":"nodule2", "modality":soy["modality"],
               "species":soy["species"], "organ":soy["organ"]}
    soy_soupx_failure = None
    try:
        soy_project, soy_analysis, soy_summary = run_analysis(soy, [soy_lib], "none", "Soybean nodule · full droplets")
    except RuntimeError as error:
        failure = error.args[0] if error.args else None
        if not isinstance(failure, dict) or "Extremely high contamination estimated" not in failure.get("message", ""):
            raise
        soy_soupx_failure = failure
        soy_project = failure["project"]
        soy_project, soy_analysis, soy_summary = run_analysis(
            soy, [soy_lib], "none", "Soybean nodule · full droplets", project=soy_project, ambient_mode="off")
    soy_marker = base.common.submit(soy_project, "markers", {"groupby":"leiden", "marker_top_n":50}, parent=soy_analysis["id"])
    soy_obj = ad.read_h5ad(base.output(soy_project, soy_analysis["id"], "analysis.h5ad"))
    soy_key = pd.DataFrame({"truth":soy_obj.obs.leiden.astype(str).to_numpy(),
                            "original":soy_obj.obs.barcode.astype(str).to_numpy()}, index=soy_obj.obs.barcode.astype(str))
    soy_marker_path = base.output(soy_project, soy_marker["id"], "markers.tsv")
    soy_panel = ROOT/soy["marker_panel_refseq"]
    soy_score = marker_score(soy_marker_path, soy_key, soy_panel, "truth")
    for row in soy_score:
        row["group_cells"] = row.pop("author_cells")
        row["evidence"] = "group-level descriptive panel recall; not per-cell identity accuracy"
    soy_diagnostics = marker_diagnostics(soy_marker_path, soy_panel)
    soy_diagnostic_path = WORK/"soy-marker-panel-diagnostics.tsv"
    pd.DataFrame(soy_diagnostics).to_csv(soy_diagnostic_path, sep="\t", index=False)
    denyer = protocol["denyer_case"]
    libraries = prepare_denyer(denyer)
    denyer_project, denyer_baseline, denyer_base_summary = run_analysis(denyer, libraries, "none", "Denyer WT · PCA")
    denyer_project_h, denyer_harmony, denyer_h_summary = run_analysis(denyer, libraries, "harmony", "Denyer WT · Harmony")
    denyer_marker = base.common.submit(denyer_project_h, "markers", {"groupby":"leiden", "marker_top_n":50},
                                       parent=denyer_harmony["id"])
    jobs = {"soy": {"project":soy_project, "analysis":soy_analysis, "marker_job":soy_marker,
                    "soupx_failure":soy_soupx_failure, "analysis_summary":soy_summary, "marker_score":soy_score,
                    "marker_diagnostics":soy_diagnostics, "marker_diagnostics_path":str(soy_diagnostic_path),
                    "output_audit":object_audit(soy_obj, soy_obj.n_obs, soy_obj.n_vars)},
            "denyer": {"project":denyer_project, "baseline":denyer_baseline, "baseline_summary":denyer_base_summary,
                       "harmony_project":denyer_project_h, "harmony":denyer_harmony, "harmony_summary":denyer_h_summary,
                       "marker_job":denyer_marker,
                       "baseline_integration":integration_score(denyer_base_summary),
                       "harmony_integration":integration_score(denyer_h_summary)}}
    soy_note = "EmptyDrops 和双细胞仅有诊断，无逐条码真值；空间标记为群级证据。"
    if soy_soupx_failure:
        soy_note += " SoupX 自动估计 rho=0.61 且后验宽泛，未强制接受；成功分析保留原始 counts，不使用校正层。"
    soy_report = base.common.api("/api/project-report", {"project":soy_project, "jobs":[soy_analysis["id"], soy_marker["id"]],
                                                          "title":"plant-bench v4 · 大豆根瘤全液滴上游", "note":soy_note})
    denyer_report = base.common.api("/api/project-report", {"project":denyer_project_h, "jobs":[denyer_harmony["id"], denyer_marker["id"]],
                                                             "title":"plant-bench v4 · Denyer WT 批次诊断",
                                                             "note":"两个 WT 物理重复；Harmony 只评价局部批次混合、条件一致性和邻域保留。"})
    expected = [base.output(soy_project, soy_analysis["id"], "analysis.h5ad"),
                base.output(soy_project, soy_marker["id"], "markers.tsv"), soy_diagnostic_path,
                base.output(denyer_project, denyer_baseline["id"], "analysis.h5ad"),
                base.output(denyer_project_h, denyer_harmony["id"], "analysis.h5ad"),
                base.output(denyer_project_h, denyer_marker["id"], "markers.tsv"),
                WORK/"workspace"/"projects"/soy_project/soy_report["path"],
                WORK/"workspace"/"projects"/denyer_project_h/denyer_report["path"]]
    if soy_soupx_failure:
        expected.append(WORK/"workspace"/"projects"/soy_project/"runs"/soy_soupx_failure["id"]/"run.log")
    missing = [str(path) for path in expected if not path.is_file()]
    all_jobs = ([soy_soupx_failure] if soy_soupx_failure else []) + [
        soy_analysis, soy_marker, denyer_baseline, denyer_harmony, denyer_marker]
    failed = sum(row["state"] == "failed" for row in all_jobs)
    expected_failures = int(soy_soupx_failure is not None)
    planned = 5 + expected_failures
    engineering = {"planned_tasks":planned, "recorded_tasks":len(all_jobs),
                   "succeeded":sum(row["state"] == "succeeded" for row in all_jobs), "failed":failed,
                   "expected_diagnostic_failures":expected_failures, "unexpected_failures":failed-expected_failures,
                   "nonterminal":sum(row["state"] not in ("succeeded", "failed") for row in all_jobs),
                   "missing_tasks":planned-len(all_jobs), "missing_files":missing}
    sources = {"soy": {"matrix":{"path":soy["matrix"], "sha256":base.common.file_sha256(ROOT/soy["matrix"]/"GSM7065811_Nodule_sample2_matrix.mtx.gz")},
                       "mex_files":mex_provenance(soy["matrix"], soy_path), "input_audit":soy_input_audit,
                       "marker_panel":{"path":soy["marker_panel"], "sha256":base.common.file_sha256(ROOT/soy["marker_panel"])},
                       "marker_panel_refseq":{"path":soy["marker_panel_refseq"], "sha256":base.common.file_sha256(ROOT/soy["marker_panel_refseq"])}},
               "denyer": {"matrix":{"path":denyer["matrix"], "sha256":base.common.file_sha256(ROOT/denyer["matrix"])}}}
    result = {"schema":"plant-fullflow-bench-result/4", "protocol":"plant-bench-v4", "jobs":jobs,
              "scientific_report":{"soy":soy_report, "denyer":denyer_report}, "sources":sources, "engineering":engineering,
              "code":{"commit":subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
                      "dirty":bool(subprocess.check_output(["git", "status", "--porcelain"], cwd=ROOT, text=True).strip()),
                      "protocol_sha256":base.common.file_sha256(ROOT/"benchmarks/plant-bench-v4.json"),
                      "scorer_sha256":base.common.file_sha256(ROOT/"benchmarks/plant_bench.py"),
                      "runner_sha256":base.common.file_sha256(ROOT/"benchmarks/run_plant_bench_v4.py"),
                      "runner_dependencies_sha256":{name:base.common.file_sha256(ROOT/"benchmarks"/name) for name in
                          ("run_plant_bench.py", "run_plant_bench_v2.py", "mex_evidence.py")}}}
    (WORK/"results.json").write_text(json.dumps(result, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps({"results":str(WORK/"results.json"), "engineering":engineering,
                      "denyer_integration":jobs["denyer"]["harmony_integration"],
                      "soy_output":jobs["soy"]["output_audit"]}, ensure_ascii=True))


if __name__ == "__main__":
    main()
