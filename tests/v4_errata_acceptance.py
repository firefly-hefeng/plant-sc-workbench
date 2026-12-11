"""Acceptance for independent v4 MEX, Denyer design, reports, export and replay."""
import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path
from urllib.request import Request, urlopen
from zipfile import ZipFile

import anndata as ad

ROOT = Path(__file__).resolve().parents[1]
WORK = Path(os.environ.get("PLANT_BENCH_V4_WORK", ROOT/"validation"/"plant-bench-v4-statistical-errata"))
HOST = os.environ.get("PLANT_BENCH_V4_URL", "http://127.0.0.1:8897")
OUT = WORK/"acceptance"
OUT.mkdir(parents=True, exist_ok=True)


def api(path, payload=None, timeout=180):
    data = None if payload is None else json.dumps(payload).encode()
    request = Request(HOST+path, data=data, headers={"Content-Type":"application/json"})
    with urlopen(request, timeout=timeout) as response:
        return json.load(response)


def main():
    result = json.loads((WORK/"results.json").read_text(encoding="utf-8"))
    engineering = result["engineering"]
    assert engineering["planned_tasks"] == engineering["recorded_tasks"] == 6, engineering
    assert engineering["succeeded"] == 5 and engineering["failed"] == 1, engineering
    assert engineering["expected_diagnostic_failures"] == 1 and engineering["unexpected_failures"] == 0, engineering
    assert engineering["nonterminal"] == 0 and not engineering["missing_files"], engineering
    soy = result["jobs"]["soy"]
    denyer = result["jobs"]["denyer"]
    audit = result["sources"]["soy"]["input_audit"]
    assert audit == {"genes":57147, "droplets":1883871, "nonzero":35712040, "umi":48565100,
                     "feature_rows":57147, "barcode_rows":1883871, "declared_nonzero":35712040}, audit
    for row in result["sources"]["soy"]["mex_files"]:
        assert row["source_sha256"] == row["staged_sha256"], row
    checks = {"engineering":engineering, "soy_input_audit":audit}

    for project, job in ((denyer["project"], denyer["baseline"]), (denyer["harmony_project"], denyer["harmony"])):
        run = WORK/"workspace"/"projects"/project/"runs"/job["id"]
        request = json.loads((run/"request.json").read_text(encoding="utf-8"))
        assert all(lib["sample"] == "WT" for lib in request["libraries"]), request["libraries"]
        parameters = json.loads((run/"results"/"parameters.json").read_text(encoding="utf-8"))
        params = parameters.get("params", parameters)
        assert params["seed"] == 42 and params["selected_resolution"] == 0.5, params
        obj = ad.read_h5ad(run/"results"/"analysis.h5ad")
        assert set(obj.obs["sample"].astype(str)) == {"WT"}
        assert set(obj.obs["condition"].astype(str)) == {"WT"}
        assert set(obj.obs["batch"].astype(str)) == {"dc1", "dc2"}
    checks["denyer_sample_batch"] = {"sample":"WT", "condition":"WT", "batch":["dc1", "dc2"]}

    for name, project in (("soy", soy["project"]), ("denyer", denyer["harmony_project"])):
        report = result["scientific_report"][name]
        assert (WORK/"workspace"/"projects"/project/report["path"]).is_file()
        manifest = json.loads((WORK/"workspace"/"projects"/project/report["manifest"]).read_text(encoding="utf-8"))
        for job in manifest["jobs"]:
            artifacts = {row["relative_path"] for row in job["artifacts"]}
            assert any(path.endswith("parameters.json") for path in artifacts)
            assert any(path.endswith("execution-environment.json") for path in artifacts)
        with urlopen(HOST+"/api/project-export?project="+project, timeout=240) as response:
            content = response.read()
        archive_path = OUT/(name+"-complete-project.zip")
        archive_path.write_bytes(content)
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
        checks[name+"_export"] = {"entries":len(names), "manifest_files":len(exported["files"]), "hash_mismatches":mismatches}

    replay = WORK/"replay-denyer-marker"
    if replay.exists():
        raise RuntimeError(f"复跑目录已存在：{replay}")
    source = WORK/"workspace"/"projects"/denyer["harmony_project"]/"runs"/denyer["marker_job"]["id"]/"results"
    subprocess.run([sys.executable, "-B", "backend/replay_run.py", str(replay), "--from", str(source)], cwd=ROOT, check=True, timeout=300)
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
