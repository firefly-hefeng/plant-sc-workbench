"""DeepSeek advice for the currently visible upstream tool. No workspace or job access."""
import json
import math
import os
import re
from http.client import HTTPException
from pathlib import Path
from urllib.error import HTTPError, URLError
from urllib.request import HTTPRedirectHandler, Request, build_opener

from .blocks import single_definition
from .catalog import CHEMISTRY_LAYOUTS
from .ports import SINGLE_TOOLS, WORKFLOWS


MODEL = "deepseek-flash"
ENDPOINT = "https://api.deepseek.com/chat/completions"
KEY_NAME = "DEEPSEEK_API_KEY"


class AssistantError(ValueError):
    def __init__(self, status, message):
        super().__init__(message)
        self.status = status


def _credential():
    value = os.environ.get(KEY_NAME, "").strip()
    if value:
        return value
    if os.name == "nt":
        import winreg
        try:
            with winreg.OpenKey(winreg.HKEY_CURRENT_USER, "Environment") as key:
                value, kind = winreg.QueryValueEx(key, KEY_NAME)
            if kind == winreg.REG_SZ and value.strip():
                return value.strip()
        except OSError:
            pass
    profile = Path(os.environ.get("DSH_HOME") or Path.home() / ".dsh") / "profiles/headless/.env"
    try:
        with profile.open(encoding="utf-8-sig") as handle:
            for line in handle:
                name, sep, value = line.partition("=")
                if sep and name.strip() == KEY_NAME:
                    return value.strip().strip("\"'")
    except (OSError, UnicodeError):
        pass
    return ""


def configuration_status():
    return {"configured": bool(_credential()), "model": MODEL, "provider": "DeepSeek"}


# Keys outside this table (including paths, identifiers and free text) never go to the model.
# The tool catalog also determines which of these keys belong to a particular tool.
MAX_INT = 2**31 - 1
INTEGERS = {
    "threads": (1, MAX_INT), "memory_gb": (1, MAX_INT), "seed": (0, MAX_INT),
    "min_counts": (0, MAX_INT), "min_genes": (0, MAX_INT), "lower": (1, 1000000),
    "niters": (100, 1000000), "hvg": (3, 100000), "min_cells_per_gene": (1, MAX_INT),
    "n_pcs": (2, 500), "graph_n_pcs": (1, MAX_INT), "n_neighbors": (2, 1000),
}
NUMBERS = {
    "rho": (0, 1), "fdr": (0, 1), "expected_doublet_rate": (0.00001, 0.49999),
    "max_mito_pct": (0, 100), "max_plastid_pct": (0, 100), "mad_multiplier": (0, 100),
    "min_dist": (0, 1), "target_sum": (1, 1000000000), "selected_resolution": (0, 100),
}
CHOICES = {
    "chemistry": tuple(CHEMISTRY_LAYOUTS), "analysis_layer": ("counts", "soupx"),
    "feature_join": ("strict", "intersection"), "doublet_mode": ("off", "report", "remove"),
    "integration": ("none", "harmony"), "graph_representation": ("auto", "X_pca", "X_pca_harmony"),
    "hvg_method": ("seurat", "seurat_v3"), "modality": ("scRNA", "snRNA"),
    "cell_calling": ("upstream", "emptydrops"), "ambient_mode": ("off", "soupx"),
    "quantifier": ("starsolo",),
}
BOOLS = {"include_introns", "preserve_gene_ids", "batch_hvg", "run_read_qc", "batch_from_capture"}
OPTIONAL = {"rho", "max_mito_pct", "max_plastid_pct", "graph_n_pcs", "selected_resolution"}
SAFE = set(INTEGERS) | set(NUMBERS) | set(CHOICES) | BOOLS | {"resolutions"}

QUALITY = {
    "threads", "memory_gb", "run_read_qc", "quantifier", "chemistry", "include_introns",
    "cell_calling", "lower", "fdr", "ambient_mode", "min_genes", "min_counts", "mad_multiplier",
    "max_mito_pct", "max_plastid_pct", "doublet_mode", "expected_doublet_rate", "feature_join", "seed",
}
STRUCTURE = {
    "target_sum", "analysis_layer", "hvg_method", "hvg", "batch_hvg", "min_cells_per_gene",
    "n_pcs", "integration", "n_neighbors", "min_dist", "resolutions", "selected_resolution", "seed",
}
PAGES = {
    "catalog": ("上游工具目录", set()),
    "split_captures": ("按物理捕获拆分 H5AD", {"modality", "batch_from_capture"}),
    "compare_gene_ids": ("核对矩阵与基因注释", set()),
    "joint": ("联合分析入口", QUALITY | STRUCTURE),
    "analysis": ("从捕获到结构的联合分析", QUALITY | STRUCTURE),
    "quality": ("联合分析到质控交接", QUALITY),
    "from_qc": ("从已完成的质控对象继续获取结构", STRUCTURE),
}


def _tool_context(tool):
    if tool in SINGLE_TOOLS:
        entry = single_definition(tool)
        context = {k: entry[k] for k in ("title", "engine", "consumes", "produces")}
        context["practice"] = entry["practice"]["review"]
        return context, SAFE.intersection(entry["settings"])
    if tool not in PAGES:
        raise AssistantError(400, "当前页面不在助手的工具目录中。")
    title, allowed = PAGES[tool]
    context = {"title": title}
    if tool == "catalog":
        context["workflows"] = {
            group["title"]: [
                single_definition(k)["title"] if k in SINGLE_TOOLS else PAGES[k][0]
                for k in group["actions"]
            ] for group in WORKFLOWS
        }
    return context, allowed


def _rule(key):
    if key in CHOICES:
        return {"choices": CHOICES[key]}
    if key in BOOLS:
        return {"type": "boolean"}
    if key == "resolutions":
        return {"type": "number[]", "max_items": 16, "exclusive_min": 0, "max": 100}
    integer = key in INTEGERS
    low, high = (INTEGERS if integer else NUMBERS)[key]
    return {"type": "integer" if integer else "number",
            "exclusive_min" if key in {"fdr", "rho", "selected_resolution"} else "min": low,
            "exclusive_max" if key in {"fdr", "rho"} else "max": high}


def _finite_number(value):
    return type(value) is int or (type(value) is float and math.isfinite(value))


def _valid(key, value):
    if value is None:
        return key in OPTIONAL
    if key in CHOICES:
        return type(value) is str and value in CHOICES[key]
    if key in BOOLS:
        return type(value) is bool
    if key == "resolutions":
        return (isinstance(value, list) and 1 <= len(value) <= 16
                and all(_finite_number(r) and 0 < r <= 100 for r in value)
                and len(set(value)) == len(value))
    if key in INTEGERS:
        low, high = INTEGERS[key]
        return type(value) is int and low <= value <= high
    if not _finite_number(value):
        return False
    low, high = NUMBERS[key]
    if key in {"fdr", "rho"}:
        return low < value < high
    if key == "selected_resolution":
        return low < value <= high
    return low <= value <= high


def _message(value, limit):
    if not isinstance(value, str) or not value.strip() or len(value) > limit:
        raise AssistantError(400, f"问题或对话须为 1 至 {limit} 个字符。")
    if re.search(r"\bsk-[A-Za-z0-9_-]{16,}", value):
        raise AssistantError(400, "对话中含有疑似 API 密钥，请移除后再发送。")
    return value.strip()


def _context(payload):
    if not isinstance(payload, dict):
        raise AssistantError(400, "请提供助手问题。")
    tool = payload.get("tool") or "catalog"
    if not isinstance(tool, str):
        raise AssistantError(400, "工具标识须为文本。")
    info, allowed = _tool_context(tool)
    question = _message(payload.get("question"), 4000)
    fields = payload.get("fields", [])
    if not isinstance(fields, list) or len(fields) > 64:
        raise AssistantError(400, "当前工具参数列表无效。")
    current = {}
    for field in fields:
        if not isinstance(field, dict) or not isinstance(field.get("key"), str):
            raise AssistantError(400, "当前工具参数缺少字段名。")
        key = field["key"]
        if key not in allowed:
            continue
        value = field.get("value")
        if value == "":
            value = None
        # An empty visible control may itself be the subject of a question.
        # Suggestions are still checked against the full rule, including nullability.
        if key in current or (value is not None and not _valid(key, value)):
            raise AssistantError(400, f"请先核对表单中的 {key}，当前值无效或重复。")
        current[key] = value
    history = payload.get("history", [])
    if not isinstance(history, list) or len(history) > 2 or not all(isinstance(turn, dict) for turn in history):
        raise AssistantError(400, "仅支持当前页面最近两轮问答。")
    history = [{"question": _message(turn.get("question"), 4000), "answer": _message(turn.get("answer"), 6000)}
               for turn in history]
    context = {"tool": tool, **info, "fields": [
        {"key": k, "value": v, **_rule(k), "nullable": k in OPTIONAL} for k, v in current.items()
    ], "question": question, "history": history}
    return context, current


INSTRUCTIONS = """你是植物单细胞和单核上游工作台的中文研究助手。简洁回答研究者的问题，说明建议针对的输入、
变化的生物学含义和必要的质量复核；证据不足时说明需要观察什么，不得假称看过数据、运行了分析或代替用户操作。
服务端提供当前工具、可见参数和此前至多两轮问答。只在研究者要求选值或调整时给出确有依据的字段建议；
沿用目录中确有的选项，同时避免把猜测的物种、测序化学、阈值或实验批次当作事实。文件、密钥、数据表及外部命令均不可访问。
返回一个 JSON 对象，例如 {"answer":"建议先比较相邻分辨率下成员的稳定性。","suggestions":[{"key":"resolutions","value":[0.5,1.0],"reason":"在同一张图上比较两个尺度。"}]}。
只提出当前 fields 中能在表单填入的合法 JSON 值。解释性问题或无可填参数时用空列表。不要输出代码、HTML 或工具调用。"""


class _NoRedirects(HTTPRedirectHandler):
    def redirect_request(self, req, fp, code, msg, headers, newurl):
        return None


def _complete(context, token):
    body = {"model": MODEL, "messages": [{"role": "system", "content": INSTRUCTIONS},
            {"role": "user", "content": json.dumps(context, ensure_ascii=False, allow_nan=False)}],
            "response_format": {"type": "json_object"}, "thinking": {"type": "disabled"},
            "stream": False, "max_tokens": 1600}
    request = Request(ENDPOINT, data=json.dumps(body, ensure_ascii=False).encode("utf-8"), method="POST",
                      headers={"Authorization": "Bearer " + token, "Content-Type": "application/json"})
    try:
        with build_opener(_NoRedirects()).open(request, timeout=45) as response:
            raw = response.read(256 * 1024 + 1)
    except HTTPError as error:
        messages = {401: "DeepSeek 凭据无效，请检查本机配置。", 402: "DeepSeek 账户余额不足。",
                    403: "DeepSeek 拒绝了这次请求。", 429: "DeepSeek 当前请求过多，请稍后重试。"}
        error.close()
        raise AssistantError(429 if error.code == 429 else 502,
                             messages.get(error.code, f"DeepSeek 服务返回 HTTP {error.code}，请稍后重试。")) from None
    except (HTTPException, URLError, OSError, ValueError) as error:
        timed_out = isinstance(getattr(error, "reason", error), TimeoutError)
        raise AssistantError(504 if timed_out else 502, "连接 DeepSeek 超时，请重试。" if timed_out
                             else "无法连接 DeepSeek，请检查服务端网络和凭据配置。") from None
    try:
        if len(raw) > 256 * 1024:
            raise ValueError
        reply = json.loads(raw)["choices"][0]
        if reply.get("finish_reason") != "stop":
            raise ValueError
        content = json.loads(reply["message"]["content"])
        if not isinstance(content, dict):
            raise ValueError
        return content
    except (ValueError, TypeError, IndexError, KeyError, AttributeError):
        raise AssistantError(502, "DeepSeek 回复不完整或格式不正确，请重试。") from None


def ask(payload):
    context, current = _context(payload)
    token = _credential()
    if not token:
        raise AssistantError(503, "尚未配置 DeepSeek，请在服务端设置 DEEPSEEK_API_KEY。")
    response = _complete(context, token)
    answer = response.get("answer")
    proposed = response.get("suggestions", [])
    if not isinstance(answer, str) or not answer.strip() or len(answer) > 6000 or not isinstance(proposed, list):
        raise AssistantError(502, "DeepSeek 未返回完整的回答，请重试。")
    suggestions = {}
    for item in proposed:
        if not isinstance(item, dict):
            continue
        key = item.get("key")
        if not isinstance(key, str) or key not in current or "value" not in item or not _valid(key, item["value"]):
            continue
        reason = item.get("reason", "")
        if isinstance(reason, str) and len(reason) <= 600:
            suggestions[key] = {"key": key, "value": item["value"], "reason": reason.strip()}
    values = {**current, **{key: item["value"] for key, item in suggestions.items()}}
    if values.get("selected_resolution") is not None and values["selected_resolution"] not in values.get("resolutions", []):
        suggestions.pop("selected_resolution", None)
        if current.get("selected_resolution") is not None and current["selected_resolution"] not in values.get("resolutions", []):
            suggestions.pop("resolutions", None)
    return {"answer": answer.strip(), "suggestions": list(suggestions.values()), "model": MODEL}
