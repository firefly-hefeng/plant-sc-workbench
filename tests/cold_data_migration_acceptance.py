"""Verify completed cold-data moves and original-path junctions."""
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT/"validation"/"cold-data-migration"
NAMES = ("wheat-agents", "guillotin-sc-agents", "leaf-agents", "guillotin-sc-replication-20")


def main():
    results = []
    for name in NAMES:
        manifest = json.loads((OUT/(name+".json")).read_text(encoding="utf-8"))
        source = Path(manifest["source"])
        destination = Path(manifest["destination"])
        assert source.is_dir() and destination.is_dir(), manifest
        assert source.samefile(destination), manifest
        files = sum(1 for path in destination.rglob("*") if path.is_file())
        bytes_actual = sum(path.stat().st_size for path in destination.rglob("*") if path.is_file())
        assert files == manifest["files"], (files, manifest["files"])
        assert bytes_actual == manifest["bytes"], (bytes_actual, manifest["bytes"])
        assert manifest["source"].startswith("C:") and manifest["verified"], manifest
        results.append({"name":name, "files":files, "bytes":bytes_actual, "junction_verified":True})
    (OUT/"acceptance.json").write_text(json.dumps(results, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(results, ensure_ascii=False))


if __name__ == "__main__":
    main()
