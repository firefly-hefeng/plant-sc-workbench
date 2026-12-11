"""Run the frozen v2 modality, organ and condition bench in an isolated workspace."""
from pathlib import Path
import json
import os
import subprocess

import anndata as ad
import pandas as pd

from . import run_plant_bench as common
from .plant_bench import (abundance_score, annotation_score, enrichment_score, marker_diagnostics,
                          marker_score, object_audit, repeated_sample_score, structure_errors, structure_score)

ROOT = Path(__file__).resolve().parents[1]
WORK = Path(os.environ.get("PLANT_BENCH_V2_WORK", ROOT/"validation"/"plant-bench-v2"))
HOST = os.environ.get("PLANT_BENCH_V2_URL", "http://127.0.0.1:8898")
common.WORK = WORK
common.HOST = HOST


def output(project, job, filename):
    return WORK/"workspace"/"projects"/project/"runs"/job/"results"/filename


def read_summary(project, job):
    return json.loads(output(project, job, "summary.json").read_text(encoding="utf-8"))


def run_structure(key_name, case, defaults):
    matrix, libraries = common.prepare(case)
    params = {key:defaults[key] for key in ("min_counts", "min_genes", "doublet_mode", "ambient_mode", "integration", "threads")}
    params.update(seed=defaults["seed"], selected_resolution=defaults["resolution"], reference=case["reference"])
    project = common.api("/api/projects", {"name":case["id"]+" · Bench v2", "path":""})["id"]
    analysis = common.submit(project, "analysis", params, libraries=libraries)
    key = pd.read_csv(ROOT/case["author_key"], sep="\t", dtype=str).set_index("cell")
    source_obj = ad.read_h5ad(matrix)
    result_obj = ad.read_h5ad(output(project, analysis["id"], "analysis.h5ad"))
    score = structure_score(result_obj, key, case["author_cluster"], case["author_cell_type"], case["truth"])
    errors = structure_errors(result_obj, key, case["author_cluster"], case["author_cell_type"], case["truth"])
    historical = case["historical"]
    comparison = {"historical_cluster_ari":historical["cluster_ari"],
                  "current_cluster_ari":score["cluster"]["ari"],
                  "cluster_ari_delta":score["cluster"]["ari"]-historical["cluster_ari"],
                  "historical_clusters":historical["clusters"], "current_clusters":score["cluster"]["clusters"]}
    if historical.get("cell_type_ari") is not None:
        comparison.update(historical_cell_type_ari=historical["cell_type_ari"],
                          current_cell_type_ari=score["cell_type_simple"]["ari"],
                          cell_type_ari_delta=score["cell_type_simple"]["ari"]-historical["cell_type_ari"])
    return {"case":key_name, "project":project, "analysis":analysis, "score":score, "errors":errors,
            "historical_comparison":comparison,
            "input_audit":object_audit(source_obj, case["expected_cells"], case["expected_genes"])}


def run_downstream(leaf, case, defaults):
    project = leaf["project"]
    parent = leaf["analysis"]["id"]
    key = pd.read_csv(ROOT/case["author_key"], sep="\t", dtype=str).set_index("cell")
    marker = common.submit(project, "markers", {"groupby":case["truth"], "marker_top_n":defaults["marker_top_n"]}, parent=parent)
    marker_path = output(project, marker["id"], "markers.tsv")
    leaf.update(marker_job=marker,
                marker_score=marker_score(marker_path, key, ROOT/case["marker_panel"], case["truth"], defaults["marker_top_n"]),
                marker_diagnostics=marker_diagnostics(marker_path, ROOT/case["marker_panel"], defaults["marker_top_n"]))
    annotate = common.submit(project, "annotate", {"groupby":case["truth"], "annotation_map":str(ROOT/case["annotation_resource"])}, parent=parent)
    leaf["annotation_job"] = annotate
    leaf["annotation_score"] = annotation_score(read_summary(project, annotate["id"]))
    pb = common.submit(project, "pseudobulk", {"groupby":case["truth"], "sample_key":"sample", "condition_key":"condition",
                                               "reference_level":case["reference_level"], "test_level":case["test_level"],
                                               "min_cells":10, "min_replicates":2}, parent=parent)
    leaf["pseudobulk_job"] = pb
    leaf["pseudobulk_score"] = repeated_sample_score(read_summary(project, pb["id"]))
    abundance = common.submit(project, "abundance", {"groupby":case["truth"], "sample_key":"sample", "condition_key":"condition",
                                                     "reference_level":case["reference_level"], "test_level":case["test_level"],
                                                     "min_replicates":2}, parent=parent)
    leaf["abundance_job"] = abundance
    leaf["abundance_score"] = abundance_score(read_summary(project, abundance["id"]))
    ora = common.submit(project, "enrichment", {"enrichment_source":"markers", "group":case["enrichment_group"],
                                                "gene_sets":str(ROOT/case["gene_sets"]), "marker_logfc":.5,
                                                "marker_min_pct":.1, "min_set_size":2}, parent=marker["id"])
    leaf["enrichment_job"] = ora
    leaf["enrichment_score"] = enrichment_score(read_summary(project, ora["id"]))


def finalize_result(jobs, protocol):
    defaults = protocol["defaults"]
    leaf = jobs["condition"]
    project = leaf["project"]
    marker_path = output(project, leaf["marker_job"]["id"], "markers.tsv")
    technical = protocol["technical_quantification"]
    technical_score = json.loads((ROOT/technical["evidence"]).read_text(encoding="utf-8"))
    historical_mex = json.loads((ROOT/technical["historical_mex_check"]).read_text(encoding="utf-8"))
    expected_files = [output(jobs[role]["project"], jobs[role]["analysis"]["id"], "analysis.h5ad") for role in ("modality", "condition")]
    expected_files += [marker_path]
    for key_name in ("annotation_job", "pseudobulk_job", "abundance_job", "enrichment_job"):
        expected_files.append(output(project, leaf[key_name]["id"], "summary.json"))
    receipts = [jobs["modality"]["analysis"], leaf["analysis"], leaf["marker_job"], leaf["annotation_job"],
                leaf["pseudobulk_job"], leaf["abundance_job"], leaf["enrichment_job"]]
    missing_files = [str(path) for path in expected_files if not path.is_file()]
    engineering = {"planned_tasks":defaults["planned_tasks"], "recorded_tasks":len(receipts),
                   "succeeded":sum(row["state"] == "succeeded" for row in receipts),
                   "failed":sum(row["state"] == "failed" for row in receipts),
                   "nonterminal":sum(row["state"] not in ("succeeded", "failed") for row in receipts),
                   "missing_tasks":defaults["planned_tasks"]-len(receipts), "missing_files":missing_files,
                   "superseded_failed":len(leaf.get("superseded_failures", []))}
    sources = {}
    for role, case_name in (("modality", "modality_case"), ("condition", "condition_case")):
        item = protocol[case_name]
        sources[role] = {name:{"path":item[name], "sha256":common.file_sha256(ROOT/item[name])}
                         for name in ("matrix", "author_key", "marker_panel", "annotation_resource", "gene_sets") if name in item}
    result = {"schema":"plant-fullflow-bench-result/2", "protocol":"plant-bench-v2", "jobs":jobs,
              "sources":sources,
              "technical_quantification":{"evidence":technical["evidence"], "sra_spots":technical_score["sra_spots"],
                                          "metrics":technical_score["metrics"], "acceptance":technical_score["acceptance"],
                                          "all_passed":technical_score["all_passed"], "historical_mex_check":historical_mex},
              "engineering":engineering,
              "code":{"commit":subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
                      "dirty":bool(subprocess.check_output(["git", "status", "--porcelain"], cwd=ROOT, text=True).strip()),
                      "protocol_sha256":common.file_sha256(ROOT/"benchmarks/plant-bench-v2.json"),
                      "scorer_sha256":common.file_sha256(ROOT/"benchmarks/plant_bench.py"),
                      "runner_sha256":common.file_sha256(ROOT/"benchmarks/run_plant_bench_v2.py"),
                      "runner_dependencies_sha256":{"run_plant_bench.py":common.file_sha256(ROOT/"benchmarks/run_plant_bench.py")}}}
    (WORK/"results.json").write_text(json.dumps(result, ensure_ascii=False, indent=2), encoding="utf-8")
    return result


def main():
    protocol = json.loads((ROOT/"benchmarks/plant-bench-v2.json").read_text(encoding="utf-8"))
    from .attempt import prepare_attempt
    WORK = prepare_attempt(WORK)
    (WORK/"protocol.json").write_text(json.dumps(protocol, ensure_ascii=False, indent=2), encoding="utf-8")
    defaults = protocol["defaults"]
    jobs = {"modality":run_structure("modality_case", protocol["modality_case"], defaults)}
    case = protocol["condition_case"]
    jobs["condition"] = run_structure("condition_case", case, defaults)
    run_downstream(jobs["condition"], case, defaults)
    result = finalize_result(jobs, protocol)
    print(json.dumps({"results":str(WORK/"results.json"), "engineering":result["engineering"],
                      "modality":jobs["modality"]["historical_comparison"],
                      "condition":jobs["condition"]["historical_comparison"]}, ensure_ascii=True))


if __name__ == "__main__":
    main()
