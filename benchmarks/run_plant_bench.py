"""Run the frozen plant full-flow bench in an isolated workspace."""
from pathlib import Path
import json
import os
import subprocess
import sys
import time
from urllib.request import Request, urlopen

import anndata as ad
import pandas as pd

from .plant_bench import object_audit, structure_score, marker_score, trajectory_score, repeated_sample_score, communication_score

ROOT = Path(__file__).resolve().parents[1]
WORK = Path(os.environ.get("PLANT_BENCH_WORK", ROOT/"validation"/"plant-bench"))
HOST = os.environ.get("PLANT_BENCH_URL", "http://127.0.0.1:8896")


def api(path, payload=None):
    data = None if payload is None else json.dumps(payload, ensure_ascii=False).encode()
    request = Request(HOST+path, data=data, headers={"Content-Type":"application/json"} if data else {})
    with urlopen(request, timeout=300) as response:
        return json.load(response)


def wait(job):
    for _ in range(900):
        final = api("/api/jobs/"+job)
        if final["state"] not in ("queued", "running"):
            return final
        time.sleep(1)
    raise TimeoutError(job)


def prepare(case):
    from backend.capture_inputs import split_captures

    source = ROOT/case["matrix"]
    key_path = ROOT/case["author_key"]
    obj = ad.read_h5ad(source)
    key = pd.read_csv(key_path, sep="\t", dtype=str).set_index("cell")
    if not obj.obs_names.equals(key.index):
        raise ValueError(f"{case['id']} 的作者键与矩阵顺序不同")
    for column in key.columns:
        obj.obs[column] = key[column].to_numpy()
    obj.layers["counts"] = obj.X.copy()
    out = WORK/"inputs"/(case["id"]+".h5ad")
    out.parent.mkdir(parents=True, exist_ok=True)
    obj.write_h5ad(out, compression="gzip")
    split_dir = WORK/"inputs"/(case["id"]+"-captures")
    if split_dir.exists():
        libraries = json.loads((split_dir/"libraries.json").read_text(encoding="utf-8"))
    else:
        libraries = split_captures(obj, split_dir, modality=case["modality"])
    for lib in libraries:
        lib.update(species=case["species"], organ=case.get("organ", "root"))
        lib.setdefault("modality", case["modality"])
    return out, libraries


def submit(project, action, params, parent=None, libraries=None):
    spec = {"project":project, "action":action, "libraries":libraries or [], "reference":"none", "params":params}
    if parent:
        spec["parent_job"] = parent
    workflow = action in ("analysis", "recluster")
    if action == "analysis":
        spec["reference"] = params.pop("reference")
    plan = api("/api/recipe" if workflow else "/api/tool-plan", spec)
    if not plan["ready"]:
        raise ValueError({"action":action, "issues":[b["issues"] for b in plan["blocks"]]})
    job = api("/api/jobs" if workflow else "/api/tool-jobs", spec)["id"]
    final = wait(job)
    if final["state"] != "succeeded":
        raise RuntimeError(final)
    return final


def file_sha256(path):
    import hashlib

    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for chunk in iter(lambda:stream.read(1024*1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def supplement_mechanism(jobs, protocol):
    """Complete annotation, abundance and ORA, also usable after an interrupted run."""
    from .plant_bench import annotation_score, abundance_score, enrichment_score

    mech = protocol["mechanism"]
    project = jobs["project"]
    analysis = jobs["analysis"]
    base = WORK/"workspace"/"projects"/project/"runs"
    if "annotate" not in jobs:
        jobs["annotate"] = submit(project, "annotate", {"groupby":"cell_type", "annotation_map":str(ROOT/mech["annotation_resource"])},
                                  parent=analysis["id"])
    if "abundance" not in jobs:
        jobs["abundance"] = submit(project, "abundance", {"groupby":"cell_type", "sample_key":"sample", "condition_key":"condition",
                                                         "reference_level":mech["reference_level"], "test_level":mech["test_level"],
                                                         "min_replicates":2}, parent=analysis["id"])
    if "enrichment" not in jobs:
        jobs["enrichment"] = submit(project, "enrichment", {"enrichment_source":"pseudobulk", "group":mech["enrichment_group"],
                                                           "gene_sets":str(ROOT/mech["gene_sets"]), "de_fdr":.05, "de_logfc":.5,
                                                           "de_direction":"both", "min_set_size":2}, parent=jobs["pseudobulk"]["id"])
    summaries = {action:json.loads((base/jobs[action]["id"]/"results"/"summary.json").read_text(encoding="utf-8"))
                 for action in ("annotate", "abundance", "enrichment")}
    jobs["annotation_score"] = annotation_score(summaries["annotate"])
    jobs["abundance_score"] = abundance_score(summaries["abundance"])
    jobs["enrichment_score"] = enrichment_score(summaries["enrichment"])


def finalize_result(result, protocol):
    """Attach reproducibility fingerprints and error denominators without rerunning jobs."""
    from .plant_bench import structure_errors

    jobs = result["jobs"]
    base = WORK/"workspace"/"projects"
    expected_files = []
    for role in ("development", "holdout"):
        case = protocol[role]
        key = pd.read_csv(ROOT/case["author_key"], sep="\t", dtype=str).set_index("cell")
        project = jobs[role]["project"]
        for arm in ("baseline", "candidate"):
            path = base/project/"runs"/jobs[role][arm]["id"]/"results"/"analysis.h5ad"
            obj = ad.read_h5ad(path)
            jobs[role][arm+"_errors"] = structure_errors(obj, key, case["author_cluster"], case["author_cell_type"], case["truth"])
            expected_files.append(path)
        result["input_audit"][role]["sources"] = {name:{"path":case[name], "sha256":file_sha256(ROOT/case[name])}
                                                   for name in ("matrix", "author_key", "marker_panel") if name in case}
        if role == "development":
            expected_files.append(base/project/"runs"/jobs[role]["marker_job"]["id"]/"results"/"markers.tsv")
    mech = protocol["mechanism"]
    mech_obj = ad.read_h5ad(ROOT/mech["matrix"])
    result["input_audit"]["mechanism"] = object_audit(mech_obj, mech["expected_cells"], mech["expected_genes"])
    result["input_audit"]["mechanism"]["sources"] = {name:{"path":mech[name], "sha256":file_sha256(ROOT/mech[name])}
                                                      for name in ("matrix", "annotation_resource", "gene_sets", "lr_resource")}
    mech_base = base/jobs["mechanism"]["project"]/"runs"
    expected_files.append(mech_base/jobs["mechanism"]["analysis"]["id"]/"results"/"analysis.h5ad")
    downstream_actions = ("annotate", "pseudobulk", "abundance", "enrichment", "trajectory", "communication")
    for action in downstream_actions:
        expected_files.append(mech_base/jobs["mechanism"][action]["id"]/"results"/"summary.json")
    receipts = []
    for role in ("development", "holdout"):
        for action in ("baseline", "candidate", "marker_job"):
            if action in jobs[role]:
                receipts.append(jobs[role][action])
    for action in ("analysis", *downstream_actions):
        receipts.append(jobs["mechanism"][action])
    missing_files = [str(path) for path in expected_files if not path.is_file()]
    result["engineering"] = {"planned_tasks":12, "recorded_tasks":len(receipts),
                             "succeeded":sum(row["state"] == "succeeded" for row in receipts),
                             "failed":sum(row["state"] == "failed" for row in receipts),
                             "nonterminal":sum(row["state"] not in ("succeeded", "failed") for row in receipts),
                             "missing_tasks":12-len(receipts), "missing_files":missing_files}
    result["code"] = {"commit":subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
                      "dirty":bool(subprocess.check_output(["git", "status", "--porcelain"], cwd=ROOT, text=True).strip()),
                      "protocol_sha256":file_sha256(ROOT/"benchmarks/plant-bench-v1.json"),
                      "scorer_sha256":file_sha256(ROOT/"benchmarks/plant_bench.py"),
                      "runner_sha256":file_sha256(ROOT/"benchmarks/run_plant_bench.py")}
    (WORK/"results.json").write_text(json.dumps(result, ensure_ascii=False, indent=2), encoding="utf-8")
    return result


def main():
    protocol = json.loads((ROOT/"benchmarks/plant-bench-v1.json").read_text(encoding="utf-8"))
    from .attempt import prepare_attempt
    WORK = prepare_attempt(WORK)
    (WORK/"protocol.json").write_text(json.dumps(protocol, ensure_ascii=False, indent=2), encoding="utf-8")
    jobs = {}
    audits = {}
    base = WORK/"workspace"/"projects"
    for role in ("development", "holdout"):
        case = protocol[role]
        matrix, libraries = prepare(case)
        params = {"min_counts":1, "min_genes":1, "doublet_mode":"report", "ambient_mode":"off", "integration":"none", "threads":4, "seed":42, "selected_resolution":0.5,
                  "reference":"ath-tair10-62" if role == "development" else "tae-ke2025-aggregate"}
        project = api("/api/projects", {"name":case["id"]+" · Bench", "path":""})["id"]
        job = submit(project, "analysis", params, libraries=libraries)
        key = pd.read_csv(ROOT/case["author_key"], sep="\t", dtype=str).set_index("cell")
        obj = ad.read_h5ad(matrix)
        audits[role] = object_audit(obj, case["expected_cells"], case["expected_genes"])
        baseline_obj = ad.read_h5ad(base/project/"runs"/job["id"]/"results"/"analysis.h5ad")
        candidate = submit(project, "recluster", {"resolutions":[.75,.5,1.0], "selected_resolution":.75, "seed":42}, parent=job["id"])
        candidate_obj = ad.read_h5ad(base/project/"runs"/candidate["id"]/"results"/"analysis.h5ad")
        jobs[role] = {"project":project, "baseline":job, "candidate":candidate,
                      "baseline_score":structure_score(baseline_obj, key, case["author_cluster"], case["author_cell_type"], case["truth"]),
                      "candidate_score":structure_score(candidate_obj, key, case["author_cluster"], case["author_cell_type"], case["truth"])}
        if role == "development":
            marker = submit(project, "markers", {"groupby":"truth", "marker_top_n":50}, parent=job["id"])
            jobs[role]["marker_job"] = marker
            marker_path = base/project/"runs"/marker["id"]/"results"/"markers.tsv"
            jobs[role]["marker_score"] = marker_score(marker_path, key, ROOT/case["marker_panel"], case["truth"])
    mech = protocol["mechanism"]
    project = api("/api/projects", {"name":"GSE158761 · Bench downstream", "path":""})["id"]
    matrix = ROOT/mech["matrix"]
    lib = {"id":"GSE158761", "kind":"matrix", "path":str(matrix), "sample":"unspecified", "condition":"unspecified", "batch":"unspecified",
           "modality":"scRNA", "species":"Arabidopsis thaliana", "organ":"root bend", "reference_id":"ath-tair10-62"}
    analysis = submit(project, "analysis", {"min_counts":1, "min_genes":1, "doublet_mode":"report", "ambient_mode":"off", "integration":"none", "threads":4, "seed":42, "selected_resolution":0.5,
                                            "reference":"ath-tair10-62"}, libraries=[lib])
    jobs["mechanism"] = {"project":project, "analysis":analysis}
    pb = submit(project, "pseudobulk", {"groupby":"cell_type", "sample_key":"sample", "condition_key":"condition",
                                       "reference_level":mech["reference_level"], "test_level":mech["test_level"],
                                       "min_cells":10, "min_replicates":2}, parent=analysis["id"])
    tr = submit(project, "trajectory", {"groupby":"cell_type", "root_group":mech["root_group"], "time_key":mech["time_key"],
                                       "time_extreme":"earliest", "n_dcs":10, "sample_key":"sample", "condition_key":"condition"}, parent=analysis["id"])
    comm = submit(project, "communication", {"groupby":"cell_type", "lr_pairs":str(ROOT/mech["lr_resource"]),
                                            "min_pct":.1, "n_perms":protocol["candidate"]["permutations"], "seed":42}, parent=analysis["id"])
    base = WORK/"workspace"/"projects"/project/"runs"
    jobs["mechanism"].update(pseudobulk=pb, trajectory=tr, communication=comm,
        pseudobulk_score=repeated_sample_score(json.loads((base/pb["id"]/"results"/"summary.json").read_text(encoding="utf-8"))),
        trajectory_score=trajectory_score(json.loads((base/tr["id"]/"results"/"summary.json").read_text(encoding="utf-8")), mech["root_group"], mech["later_group"]),
        communication_score=communication_score(json.loads((base/comm["id"]/"results"/"summary.json").read_text(encoding="utf-8"))))
    supplement_mechanism(jobs["mechanism"], protocol)
    dev_delta = jobs["development"]["candidate_score"]["cluster"]["ari"]-jobs["development"]["baseline_score"]["cluster"]["ari"]
    hold_delta = jobs["holdout"]["candidate_score"]["cluster"]["ari"]-jobs["holdout"]["baseline_score"]["cluster"]["ari"]
    decision = {"dev_ari_delta":dev_delta, "holdout_ari_delta":hold_delta,
                "adopt_candidate":dev_delta > 0 and hold_delta >= 0 and all(not audits[r]["issues"] for r in audits),
                "note":"候选只有开发改善且留出不退化才进入默认；否则只保留对照记录"}
    result = {"schema":"plant-fullflow-bench-result/1", "protocol":"plant-bench-v1", "jobs":jobs,
              "input_audit":audits, "candidate_decision":decision}
    finalize_result(result, protocol)
    print(json.dumps({"results":str(WORK/"results.json"), "candidate_decision":decision}, ensure_ascii=True))


if __name__ == "__main__":
    main()
