"""Structured acceptance for general snRNA and stable-ID controls."""
import json
import os
from pathlib import Path

import anndata as ad

ROOT = Path(__file__).resolve().parents[1]
WORK = Path(os.environ.get("PLANT_GENERAL_WORK", ROOT/"validation"/"general-workbench"))


def main():
    result = json.loads((WORK/"results.json").read_text(encoding="utf-8"))
    engineering = result["engineering"]
    assert engineering["planned_tasks"] == engineering["recorded_tasks"] == 6, engineering
    assert engineering["succeeded"] == 4 and engineering["failed"] == engineering["expected_failures"] == 2, engineering
    assert engineering["nonterminal"] == 0 and not engineering["missing_files"], engineering
    assert result["modality"] == ["snRNA"]
    assert not result["output_audit"]["issues"]
    project = result["project"]
    score = result["jobs"]["score_genes"]
    obj = ad.read_h5ad(WORK/"workspace"/"projects"/project/"runs"/score["id"]/"results"/"component.h5ad")
    assert "score_stable_test" in obj.obs
    assert obj.var_names[:3].tolist() == ["AT1G01010", "AT1G01020", "AT1G03987"]
    assert obj.var.gene_ids[:3].tolist() == obj.var_names[:3].tolist()
    assert obj.var_names[0] != obj.var.gene_symbol[0]
    communication = result["jobs"]["communication"]
    summary = json.loads((WORK/"workspace"/"projects"/project/"runs"/communication["id"]/"results"/"summary.json").read_text(encoding="utf-8"))
    assert summary["methods"]["permutations"] == 10
    assert "不属于声明的根群" in result["jobs"]["trajectory_negative"]["message"]
    assert "列名冲突" in result["jobs"]["collision_negative"]["message"]
    assert result["report"]["jobs"] == 4 and result["report"]["figures"] > 0 and result["report"]["tables"] > 0
    assert (WORK/"workspace"/"projects"/project/result["report"]["path"]).is_file()
    print(json.dumps({"engineering":engineering, "modality":result["modality"],
                      "score_cells":obj.n_obs, "communication_permutations":summary["methods"]["permutations"]}, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
