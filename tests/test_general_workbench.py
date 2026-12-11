import json
import tempfile
import unittest
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

from backend.blocks import INDEX
from backend.component_jobs import run_component
from backend.downstream import _score_genes, _trajectory
from backend.feature_axis import stable_var
from backend.ports import SINGLE_TOOLS
from backend.workspace import normalize_spec
from harness.server import schemas


class GeneralWorkbenchTests(unittest.TestCase):
    def test_mcp_schema_covers_every_public_block_setting(self):
        run_tool = next(tool for tool in schemas() if tool["name"] == "run_tool")
        properties = run_tool["inputSchema"]["properties"]["params"]["properties"]
        missing = {key for action, module in SINGLE_TOOLS.items()
                   for key in INDEX[module].settings if key != "reference_dir" and key not in properties}
        self.assertEqual(missing, set())
        for key in ("annotation_map", "gene_sets", "lr_pairs", "root_group", "reference_level", "n_perms"):
            self.assertIn(key, properties)

    def test_external_component_uses_stable_gene_ids(self):
        obj = ad.AnnData(np.array([[1, 0, 2], [0, 3, 0], [1, 1, 1], [0, 0, 2]]),
                         obs=pd.DataFrame(index=["c1", "c2", "c3", "c4"]),
                         var=pd.DataFrame({"gene_ids":["G1", "G2", "G3"], "feature_types":["Gene Expression"]*3},
                                          index=["SymbolA", "SymbolB", "SymbolC"]))
        obj.uns["log1p"] = {"base": None}
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            source = root/"double-ids.h5ad"
            obj.write_h5ad(source)
            gmt = root/"sets.gmt"
            gmt.write_text("test\tstable IDs\tG1\tG2\n", encoding="utf-8")
            spec = {"external_h5ad":str(source), "source_h5ad":str(source), "action":"score_genes",
                    "params":{"gene_sets":str(gmt), "min_set_size":1},
                    "source_sha256":"test", "source_slots":{}, "parent_job":""}
            (root/"out").mkdir()
            run_component(spec, root/"out")
            back = ad.read_h5ad(root/"out"/"component.h5ad")
            self.assertEqual(back.var_names.tolist(), ["G1", "G2", "G3"])
            self.assertEqual(back.var.gene_symbol.tolist(), ["SymbolA", "SymbolB", "SymbolC"])
            self.assertIn("score_test", back.obs)
        normalized = stable_var(obj)
        self.assertEqual(normalized.index.tolist(), ["G1", "G2", "G3"])

    def test_root_cell_must_belong_to_declared_root_group(self):
        obj = ad.AnnData(np.eye(3), obs=pd.DataFrame({"leiden":["A", "A", "B"]}, index=["a1", "a2", "b1"]))
        with tempfile.TemporaryDirectory() as directory:
            with self.assertRaisesRegex(ValueError, "不属于声明的根群"):
                _trajectory(obj, {"groupby":"leiden", "root_group":"A", "root_cell":"b1"}, {}, Path(directory))

    def test_gene_score_name_collision_is_rejected(self):
        obj = ad.AnnData(np.ones((3, 3)), var=pd.DataFrame(index=["G1", "G2", "G3"]))
        obj.uns["log1p"] = {"base": None}
        with tempfile.TemporaryDirectory() as directory:
            gmt = Path(directory)/"sets.gmt"
            gmt.write_text("root:development\tA\tG1\tG2\nroot development\tB\tG2\tG3\n", encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "列名冲突"):
                _score_genes(obj, {"gene_sets":str(gmt), "min_set_size":1}, {}, Path(directory), {})

    def test_top_level_modality_is_default_and_library_wins(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            a, b = root/"a.h5ad", root/"b.h5ad"
            a.write_text("a")
            b.write_text("b")
            spec = normalize_spec({"action":"analysis", "modality":"snRNA",
                                   "libraries":[{"id":"a", "path":str(a)}, {"id":"b", "path":str(b), "modality":"scRNA"}]})
            self.assertEqual([lib["modality"] for lib in spec["libraries"]], ["snRNA", "scRNA"])
            default = normalize_spec({"action":"analysis", "libraries":[{"id":"a", "path":str(a)}]})
            self.assertEqual(default["libraries"][0]["modality"], "scRNA")


if __name__ == "__main__":
    unittest.main()
