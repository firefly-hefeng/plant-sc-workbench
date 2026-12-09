"""Structured acceptance for a completed plant-bench v4 results.json."""
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
WORK = ROOT/"validation"/"plant-bench-v4"


def main():
    result = json.loads((WORK/"results.json").read_text(encoding="utf-8"))
    assert result["schema"] == "plant-fullflow-bench-result/4"
    engineering = result["engineering"]
    assert engineering["planned_tasks"] == engineering["recorded_tasks"] == 6, engineering
    assert engineering["succeeded"] == 5, engineering
    assert engineering["failed"] == engineering["expected_diagnostic_failures"] == 1, engineering
    assert engineering["unexpected_failures"] == engineering["nonterminal"] == 0, engineering
    assert engineering["missing_tasks"] == 0 and not engineering["missing_files"], engineering

    soy = result["jobs"]["soy"]
    assert soy["soupx_failure"]["state"] == "failed"
    assert "Extremely high contamination estimated" in soy["soupx_failure"]["message"]
    assert soy["analysis"]["state"] == soy["marker_job"]["state"] == "succeeded"
    assert not soy["output_audit"]["issues"], soy["output_audit"]
    assert soy["output_audit"]["cells"] > 0 and soy["output_audit"]["total_umi"] > 0
    doublets = soy["analysis_summary"]["libraries"][0]["doublets"]
    assert doublets["status"] == "scored" and doublets["eligible"] == soy["output_audit"]["cells"] == 64471, doublets
    assert doublets["mode"] == "report" and doublets["predicted"] >= 0, doublets
    assert soy["marker_score"], "大豆标记评分不能为空"
    for row in soy["marker_score"]:
        assert "group_cells" in row and "author_cells" not in row, row
        assert "not per-cell identity accuracy" in row["evidence"], row
        assert 0 <= row["recall"] <= 1, row
    diagnostics = soy["marker_diagnostics"]
    assert len(diagnostics) == 60 and sum(row["present"] for row in diagnostics) == 60
    assert Path(soy["marker_diagnostics_path"]).is_file()

    denyer = result["jobs"]["denyer"]
    baseline = denyer["baseline_integration"]
    harmony = denyer["harmony_integration"]
    assert denyer["baseline"]["state"] == denyer["harmony"]["state"] == denyer["marker_job"]["state"] == "succeeded"
    assert baseline["selected"] == "X_pca", baseline
    assert harmony["status"] == "computed" and harmony["selected"] == "X_pca_harmony", harmony
    for key in ("before", "after"):
        assert 0 <= harmony[key]["batch_mixing"] <= 1, harmony
        assert harmony[key]["condition_agreement"] == 1, harmony
    assert 0 <= harmony["neighbor_retention"] <= 1, harmony

    for role, project in (("soy", soy["project"]), ("denyer", denyer["harmony_project"])):
        report = result["scientific_report"][role]
        assert report["jobs"] == 2 and report["figures"] > 0 and report["tables"] > 0, report
        path = WORK/"workspace"/"projects"/project/report["path"]
        manifest = WORK/"workspace"/"projects"/project/report["manifest"]
        assert path.is_file() and manifest.is_file(), report
    print(json.dumps({"engineering":engineering, "soy_output":soy["output_audit"],
                      "denyer_harmony":harmony}, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
