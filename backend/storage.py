"""Shared filesystem operations for the project registry and compute jobs."""
from datetime import datetime, timezone
import json
import os
from pathlib import Path
from tempfile import NamedTemporaryFile
from time import sleep


ROOT = Path(__file__).resolve().parents[1]


def timestamp():
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def read_json(path):
    return json.loads(Path(path).read_text(encoding="utf-8-sig"))


def write_json(path, value):
    path = Path(path)
    temporary = None
    try:
        with NamedTemporaryFile(mode="w", encoding="utf-8", dir=path.parent,
                                prefix=".psw-", suffix=".tmp", delete=False) as stream:
            temporary = Path(stream.name)
            json.dump(value, stream, ensure_ascii=False, indent=2, allow_nan=False)
        # Windows can briefly deny replacement while another writer closes its handle.
        for delay in (0.005, 0.02, 0.05, 0.1, None):
            try:
                os.replace(temporary, path)
                break
            except PermissionError as error:
                if delay is None or getattr(error, "winerror", None) not in (5, 32, 33):
                    raise
                sleep(delay)
    finally:
        if temporary is not None:
            temporary.unlink(missing_ok=True)


def child(root, relative):
    root = Path(root).resolve()
    target = (root / str(relative)).resolve()
    if not target.is_relative_to(root):
        raise ValueError("路径超出当前选择的目录。")
    return target
