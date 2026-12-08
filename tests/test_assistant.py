import io
import json
import os
import tempfile
import unittest
from pathlib import Path
from unittest.mock import MagicMock, patch
from urllib.error import HTTPError

from backend import assistant


def question(tool, fields, **extra):
    return {"tool": tool, "question": "这些参数应如何设置？",
            "fields": [{"key": k, "value": v} for k, v in fields.items()], **extra}


class AssistantTests(unittest.TestCase):
    def test_status_only_reports_presence(self):
        with patch.object(assistant, "_credential", return_value="private-value"):
            self.assertEqual(assistant.configuration_status(), {
                "configured": True, "model": assistant.MODEL, "provider": "DeepSeek"})
        with patch.object(assistant, "_credential", return_value=""), patch.object(assistant, "_complete") as complete:
            with self.assertRaises(assistant.AssistantError) as caught:
                assistant.ask(question("catalog", {}))
            self.assertEqual(caught.exception.status, 503)
            complete.assert_not_called()

    def test_credential_precedence_and_named_profile_value(self):
        with tempfile.TemporaryDirectory() as temp:
            profile = Path(temp) / "profiles/headless/.env"
            profile.parent.mkdir(parents=True)
            profile.write_text("ANOTHER_KEY=other\nDEEPSEEK_API_KEY='profile-value'\n", encoding="utf-8-sig")
            with patch.dict(os.environ, {"DSH_HOME": temp, assistant.KEY_NAME: "process-value"}):
                self.assertEqual(assistant._credential(), "process-value")
                del os.environ[assistant.KEY_NAME]
                if os.name == "nt":
                    with patch("winreg.QueryValueEx", side_effect=FileNotFoundError):
                        self.assertEqual(assistant._credential(), "profile-value")
                    with patch("winreg.QueryValueEx", return_value=("registry-value", 1)):
                        self.assertEqual(assistant._credential(), "registry-value")
                else:
                    self.assertEqual(assistant._credential(), "profile-value")

    def test_only_visible_tool_fields_and_explicit_history_leave_process(self):
        payload = question("qc", {"min_genes": 300, "n_pcs": 30, "project": "some-project",
                           "fastq": "C:/sensitive-dir", "rho": 0.1}, libraries=["some-file"],
                           history=[{"question": "上面所说的参数？", "answer": "检测基因数。", "path": "hidden"}])
        payload["fields"][0]["label"] = "C:/foo"
        with patch.object(assistant, "_credential", return_value="local-token"), patch.object(assistant, "_complete") as complete:
            complete.return_value = {"answer": "尝试比较筛选前后的分布。", "suggestions": [
                {"key": "min_genes", "value": 200, "reason": "比较浅测序捕获。"},
                {"key": "min_counts", "value": 100}, {"key": "path", "value": "secret"},
                {"key": "min_genes", "value": "222; do something"}]}
            response = assistant.ask(payload)
        context, token = complete.call_args.args
        self.assertEqual(token, "local-token")
        self.assertEqual([f["key"] for f in context["fields"]], ["min_genes"])
        self.assertEqual(response["suggestions"], [{"key": "min_genes", "value": 200, "reason": "比较浅测序捕获。"}])
        for text in ("some-project", "sensitive-dir", "some-file", "hidden", "C:/foo", "local-token"):
            self.assertNotIn(text, json.dumps(context))

    def test_types_limits_and_cross_tool_membership(self):
        for tool, key, value in [
            ("qc", "min_genes", True), ("qc", "min_counts", 1.1), ("qc", "min_genes", -1),
            ("qc", "max_mito_pct", 101), ("graph", "n_neighbors", "30"),
            ("normalize", "target_sum", float("nan")), ("normalize", "analysis_layer", "/tmp/private"),
            ("call", "fdr", 0), ("ambient", "rho", 1), ("leiden", "resolutions", [0.5, 0.5]),
            ("leiden", "resolutions", [True]), ("leiden", "resolutions", [0])]:
            with self.subTest(tool=tool, key=key, value=value), self.assertRaises(assistant.AssistantError):
                assistant._context(question(tool, {key: value}))
        fields = {"min_counts": 100, "n_pcs": 20, "run_read_qc": True, "star_index": "/private",
                  "chemistry": "SC3Pv2", "selected_resolution": "", "graph_n_pcs": ""}
        expected = {"quality": {"min_counts", "run_read_qc", "chemistry"},
                    "from_qc": {"n_pcs", "selected_resolution"},
                    "analysis": {"min_counts", "run_read_qc", "chemistry", "n_pcs", "selected_resolution"},
                    "graph": {"graph_n_pcs"}, "compare_gene_ids": set()}
        for tool, keys in expected.items():
            with self.subTest(tool=tool):
                _, current = assistant._context(question(tool, fields))
                self.assertEqual(set(current), keys)

    def test_assists_with_blank_required_field_without_clearing_other_required_values(self):
        req = question("pca", {"n_pcs": None, "seed": 42})
        with patch.object(assistant, "_credential", return_value="test"), patch.object(assistant, "_complete") as complete:
            complete.return_value = {"answer": "填入 30。", "suggestions": [
                {"key": "n_pcs", "value": 30}, {"key": "seed", "value": None}]}
            response = assistant.ask(req)
        self.assertEqual([(r["key"], r["value"]) for r in response["suggestions"]], [("n_pcs", 30)])

    def test_selected_resolution_and_list_remain_consistent(self):
        req = question("leiden", {"resolutions": [0.5, 1], "selected_resolution": 1, "seed": 42})
        with patch.object(assistant, "_credential", return_value="test"), patch.object(assistant, "_complete") as complete:
            for proposed, accepted in [
                ({"resolutions": [0.25], "selected_resolution": 1}, {}),
                ({"selected_resolution": 0.25}, {}),
                ({"resolutions": [0.25], "selected_resolution": 0.25}, {"resolutions": [0.25], "selected_resolution": 0.25}),
                ({"resolutions": [0.25], "selected_resolution": None}, {"resolutions": [0.25], "selected_resolution": None}),
            ]:
                complete.return_value = {"answer": "比较两组分辨率。", "suggestions": [
                    {"key": k, "value": v} for k, v in proposed.items()]}
                response = assistant.ask(req)
                self.assertEqual({r["key"]: r["value"] for r in response["suggestions"]}, accepted)

    def test_history_and_tool_validation_precedes_any_network_request(self):
        for payload in [question("qc", {}, history=[{}]*3), question("not-a-tool", {}), [],
                        question("qc", {}, history=[{"question": [], "answer": "x"}]),
                        {**question("qc", {}), "question": "sk-" + "a"*32}]:
            with self.subTest(payload=payload), patch.object(assistant, "_complete") as complete:
                with self.assertRaises(assistant.AssistantError) as caught:
                    assistant.ask(payload)
                self.assertEqual(caught.exception.status, 400)
                complete.assert_not_called()

    def test_official_request_has_no_tool_or_file_access(self):
        opener = MagicMock()
        answer = {"answer": "解释", "suggestions": []}
        reply = {"choices": [{"finish_reason": "stop", "message": {"content": json.dumps(answer)}}]}
        opener.open.return_value.__enter__.return_value.read.return_value = json.dumps(reply).encode()
        context, _ = assistant._context(question("catalog", {}))
        with patch.object(assistant, "build_opener", return_value=opener):
            result = assistant._complete(context, "token")
        request = opener.open.call_args.args[0]
        self.assertEqual(request.full_url, "https://api.deepseek.com/chat/completions")
        self.assertEqual(request.get_method(), "POST")
        self.assertEqual(request.get_header("Authorization"), "Bearer token")
        body = json.loads(request.data)
        self.assertEqual(body["response_format"], {"type": "json_object"})
        self.assertEqual(body["model"], assistant.MODEL)
        self.assertNotIn("tools", body)
        self.assertNotIn("Authorization", json.dumps(body))
        self.assertEqual(result, answer)

    def test_provider_errors_hide_raw_body_and_invalid_json_is_not_success(self):
        for response in [b"{}", b"xxx", json.dumps({"choices": [{"finish_reason": "length",
                         "message": {"content": "{}"}}]}).encode()]:
            with patch.object(assistant, "build_opener") as builder:
                builder.return_value.open.return_value.__enter__.return_value.read.return_value = response
                with self.assertRaises(assistant.AssistantError) as caught:
                    assistant._complete({}, "test")
                self.assertEqual(caught.exception.status, 502)
        with patch.object(assistant, "build_opener") as builder:
            builder.return_value.open.side_effect = HTTPError("secret-url", 429, "private-body", {},
                                                               io.BytesIO(b"secret-details"))
            with self.assertRaises(assistant.AssistantError) as caught:
                assistant._complete({}, "test")
            self.assertEqual(caught.exception.status, 429)
            self.assertNotIn("private", str(caught.exception))
            self.assertNotIn("secret", str(caught.exception))
