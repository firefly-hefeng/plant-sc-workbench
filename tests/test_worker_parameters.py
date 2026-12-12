import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from backend import worker


class WorkerParameterTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.addCleanup(worker.trace_to, None)
        self.base = Path(self.tmp.name)/"job"
        self.base.mkdir()

    def execute(self, action, params, libraries):
        spec = {"action":action, "params":params, "libraries":libraries, "reference":{"id":"none"}}
        (self.base/"request.json").write_text(json.dumps(spec), encoding="utf-8")
        with patch.object(worker, "recipe", return_value={"ready":True, "blocks":[]}), \
             patch.object(worker, "implementation_identities", return_value={}), \
             patch.object(worker, "input_identities", return_value=[]), \
             patch.object(worker, "archive_implementation"), \
             patch.object(worker, "output_identities", return_value=[]), \
             patch.object(worker, "concrete_manifest", return_value={}), \
             patch.object(worker.upstream, "capabilities", return_value={}):
            worker.run(self.base)
        receipt = json.loads((self.base/"results"/"receipt.json").read_text(encoding="utf-8"))
        self.assertEqual(receipt["status"], "completed")

    def test_single_call_forwards_retain(self):
        with patch.object(worker.upstream, "call_droplets", return_value={"kept":1}) as call:
            self.execute("call", {"fdr":0.01, "lower":100, "seed":7, "niters":1000, "retain":"auto"},
                         [{"id":"capture", "path":"raw"}])
        self.assertEqual(call.call_args.kwargs["retain"], "auto")
        self.assertEqual(call.call_args.kwargs["niters"], 1000)

    def test_joint_call_forwards_niters_and_retain(self):
        params = {"cell_calling":"emptydrops", "ambient_mode":"off", "fdr":0.01, "lower":80,
                  "seed":7, "niters":1000, "retain":"Inf"}
        with patch.object(worker.upstream, "call_droplets", return_value={"filtered_path":"called"}) as call, \
             patch("backend.analysis.run_analysis"):
            self.execute("quality", params, [{"id":"capture", "kind":"raw", "path":"raw"}])
        self.assertEqual(call.call_args.kwargs["niters"], 1000)
        self.assertEqual(call.call_args.kwargs["retain"], "Inf")

    def test_single_ambient_forwards_range_rho_and_seed(self):
        with patch.object(worker.upstream, "correct_ambient", return_value={"rho":0.2}) as correct:
            self.execute("ambient", {"rho":0.2, "soup_range":"0,200", "seed":7},
                         [{"id":"capture", "path":"raw", "filtered_path":"filtered", "clusters_tsv":"clusters.tsv"}])
        self.assertEqual(correct.call_args.kwargs["rho"], 0.2)
        self.assertEqual(correct.call_args.kwargs["soup_range"], "0,200")
        self.assertEqual(correct.call_args.kwargs["seed"], 7)

    def test_joint_ambient_forwards_manual_rho(self):
        libraries = [{"id":"capture", "kind":"raw", "path":"raw", "raw_path":"raw",
                      "filtered_path":"filtered", "clusters_tsv":"clusters.tsv"}]
        params = {"cell_calling":"off", "ambient_mode":"soupx", "rho":0.25,
                  "soup_range":"0,200", "seed":7}
        with patch.object(worker.upstream, "correct_ambient",
                          return_value={"rho":0.25, "corrected_path":"corrected"}) as correct, \
             patch("backend.analysis.run_analysis"):
            self.execute("quality", params, libraries)
        self.assertEqual(correct.call_args.kwargs["rho"], 0.25)
        self.assertEqual(correct.call_args.kwargs["soup_range"], "0,200")
        self.assertEqual(correct.call_args.kwargs["seed"], 7)


if __name__ == "__main__":
    unittest.main()
