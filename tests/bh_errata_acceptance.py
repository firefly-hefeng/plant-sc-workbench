"""End-to-end acceptance for the independent v2 statistical errata attempt."""
import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path
from urllib.parse import quote
from urllib.request import Request, urlopen
from zipfile import ZipFile

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from backend.downstream import _bh

WORK = Path(os.environ.get("PLANT_BENCH_V2_WORK", ROOT/"validation"/"plant-bench-v2-bh-errata"))
HOST = os.environ.get("PLANT_BENCH_V2_URL", "http://127.0.0.1:8898")
OUT = WORK/"acceptance"
OUT.mkdir(parents=True, exist_ok=True)


def api(path, payload=None, timeout=120):
    data = None if payload is None else json.dumps(payload).encode()
    request = Request(HOST+path, data=data, headers={"Content-Type":"application/json"})
    with urlopen(request, timeout=timeout) as response:
        return json.load(response)


def sha256(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def main():
    result = json.loads((WORK/"results.json").read_text(encoding="utf-8"))
    engineering = result["engineering"]
    assert engineering["planned_tasks"] == engineering["recorded_tasks"] == 7, engineering
    assert engineering["succeeded"] == 7 and engineering["failed"] == 0, engineering
    assert engineering["nonterminal"] == 0 and not engineering["missing_files"], engineering
    leaf = result["jobs"]["condition"]
    project = leaf["project"]
    for role in ("modality", "condition"):
        job = result["jobs"][role]["analysis"]
        parameters = json.loads((WORK/"workspace"/"projects"/result["jobs"][role]["project"]/"runs"/job["id"]/"results"/"parameters.json").read_text(encoding="utf-8"))
        params = parameters.get("params", parameters)
        assert params["seed"] == 42 and params["selected_resolution"] == 0.5, params
    checks = {"engineering":engineering, "padj_modules":{}}
    for key, filename in (("pseudobulk_job", "differential_expression.tsv"),
                          ("abundance_job", "differential_abundance.tsv"),
                          ("enrichment_job", "enrichment.tsv")):
        path = WORK/"workspace"/"projects"/project/"runs"/leaf[key]["id"]/"results"/filename
        frame = pd.read_csv(path, sep="\t")
        corrected = frame.groupby("group", sort=False).pvalue.transform(_bh).to_numpy() if key == "pseudobulk_job" else _bh(frame.pvalue)
        np.testing.assert_allclose(frame.padj.to_numpy(), corrected, rtol=1e-12, atol=1e-12, equal_nan=True)
        checks["padj_modules"][key] = {"job":leaf[key]["id"], "rows":len(frame),
                                      "significant":int((frame.padj < .05).sum())}
    samples = pd.read_csv(WORK/"workspace"/"projects"/project/"runs"/leaf["pseudobulk_job"]["id"]/"results"/"pseudobulk_samples.tsv", sep="\t")
    assert not samples.condition.astype(str).str.lower().isin(["", "unspecified", "未登记"]).any()
    checks["explicit_samples"] = sorted(samples["sample"].astype(str).unique().tolist())

    job_ids = [leaf["analysis"]["id"], leaf["marker_job"]["id"], leaf["annotation_job"]["id"],
               leaf["pseudobulk_job"]["id"], leaf["abundance_job"]["id"], leaf["enrichment_job"]["id"]]
    report = api("/api/project-report", {"project":project, "jobs":job_ids,
        "title":"plant-bench v2 · 统计正确性勘误",
        "note":"独立 attempt；BH、独立样本、双组模型、对数表达和实际检测背景均按修正后的实现重算，历史结果不回写。"})
    report_path = WORK/"workspace"/"projects"/project/report["path"]
    assert report_path.is_file()
    manifest = json.loads((WORK/"workspace"/"projects"/project/report["manifest"]).read_text(encoding="utf-8"))
    assert len(manifest["jobs"]) == 6
    for job in manifest["jobs"]:
        artifacts = {row["relative_path"] for row in job["artifacts"]}
        assert any(path.endswith("parameters.json") for path in artifacts), job
        assert any(path.endswith("execution-environment.json") for path in artifacts), job
    checks["report"] = report

    with urlopen(HOST+"/api/project-export?project="+quote(project), timeout=180) as response:
        archive_bytes = response.read()
    archive_path = OUT/"condition-complete-project.zip"
    archive_path.write_bytes(archive_bytes)
    with ZipFile(archive_path) as archive:
        names = archive.namelist()
        manifest_name = next(name for name in names if name.endswith("WORKBENCH-EXPORT-MANIFEST.json"))
        exported = json.loads(archive.read(manifest_name))
        mismatches = []
        for row in exported["files"]:
            archived_name = next(name for name in names if name.endswith(row["path"]))
            actual = hashlib.sha256(archive.read(archived_name)).hexdigest()
            if actual != row["sha256"]:
                mismatches.append(row["path"])
        assert not mismatches, mismatches
        checks["export"] = {"entries":len(names), "manifest_files":len(exported["files"]), "hash_mismatches":mismatches}

    replay = WORK/"replay-marker"
    if replay.exists():
        raise RuntimeError(f"复跑目录已存在，拒绝覆盖：{replay}")
    source = WORK/"workspace"/"projects"/project/"runs"/leaf["marker_job"]["id"]/"results"
    subprocess.run([str(ROOT/".venv/Scripts/python.exe"), "-B", "backend/replay_run.py", str(replay), "--from", str(source)],
                   cwd=ROOT, check=True, timeout=300)
    comparison = json.loads((replay/"replay-comparison.json").read_text(encoding="utf-8"))
    assert comparison["core_scientific_outputs_identical"] is True
    marker = next(row for row in comparison["artifacts"] if row["artifact"] == "results/markers.tsv")
    assert marker["conclusion"] == "byte_identical"
    checks["replay"] = {"core_scientific_outputs_identical":True,
                        "all_outputs_byte_identical":comparison["all_outputs_byte_identical"],
                        "markers_sha256":marker["replay_sha256"]}
    (OUT/"acceptance.json").write_text(json.dumps(checks, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(checks, ensure_ascii=False))


if __name__ == "__main__":
    main()
