"""Structured acceptance for the frozen soybean sensitivity comparison."""
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
WORK = ROOT/"validation"/"plant-bench-v4-sensitivity"


def main():
    result = json.loads((WORK/"results.json").read_text(encoding="utf-8"))
    assert result["schema"] == "plant-sensitivity-result/1"
    engineering = result["engineering"]
    assert engineering["planned_tasks"] == engineering["recorded_tasks"] == engineering["succeeded"] == 8, engineering
    assert engineering["failed"] == engineering["nonterminal"] == engineering["missing_tasks"] == 0, engineering
    assert not engineering["missing_files"], engineering
    baseline = result["jobs"]["baseline"]
    candidate = result["jobs"]["candidate"]
    assert baseline["output_audit"]["cells"] == 64471 and not baseline["output_audit"]["issues"]
    assert candidate["output_audit"]["cells"] > 0 and not candidate["output_audit"]["issues"]
    assert baseline["stability"]["evaluated_cells"] == 64471
    assert candidate["stability"]["evaluated_cells"] == candidate["output_audit"]["cells"]
    for arm in (baseline, candidate):
        assert len(arm["recluster_jobs"]) == 2
        assert len(arm["stability"]["pairs"]) == 3
        expected_rows = 60 if arm is baseline else 100
        assert len(arm["marker_diagnostics"]) == expected_rows
        assert sum(row["present"] for row in arm["marker_diagnostics"]) == expected_rows
        assert Path(arm["marker_diagnostics_path"]).is_file()
        assert arm["report"]["jobs"] == 4 and arm["report"]["figures"] > 0 and arm["report"]["tables"] > 0
        assert (WORK/"workspace"/"projects"/arm["project"]/arm["report"]["path"]).is_file()
    comparison = result["comparison"]
    expected = (candidate["stability"]["median_ari"] > baseline["stability"]["median_ari"] and
                candidate["panel_evidence"]["best_logfc_mean"] >= baseline["panel_evidence"]["best_logfc_mean"] and
                candidate["panel_evidence"]["best_rank_median"] <= baseline["panel_evidence"]["best_rank_median"] and
                not candidate["output_audit"]["issues"])
    assert comparison["decision"] == ("candidate_recommended_for_optional_preset" if expected else "retain_baseline_reject_default_change")
    print(json.dumps({"engineering":engineering, "comparison":comparison}, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
