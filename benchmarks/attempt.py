"""Protect frozen benchmark receipts from accidental same-directory reruns."""
import os
from pathlib import Path


def prepare_attempt(work):
    work = Path(work)
    results = work/"results.json"
    if results.exists() and os.environ.get("PLANT_BENCH_ALLOW_EXISTING_RESULTS") != "1":
        raise RuntimeError(f"{results} 已存在；请用对应的 *_WORK 环境变量指定独立 attempt，禁止覆盖历史成功回执")
    work.mkdir(parents=True, exist_ok=True)
    return work
