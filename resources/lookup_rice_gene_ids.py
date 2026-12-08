"""按两份已核验资料核对水稻 RAP / MSU7 基因座编号，输出独立对照 TSV。"""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path
import shutil
import tempfile


FOLDER = Path(__file__).resolve().parent / "gene-id-maps"
RESOURCE = "rice-rap-msu7-20260205"
COLUMNS = ["input_row", "input_gene_id", "status", "target_gene_id", "published_candidates"]


def load_lookup(namespace):
    if namespace not in ("rap", "msu"):
        raise ValueError("输入命名体系应为 rap 或 msu。")
    manifest = json.loads((FOLDER / f"{RESOURCE}.json").read_bytes())
    with gzip.open(FOLDER / manifest["file"], "rb") as handle:
        data = handle.read()
    if hashlib.sha256(data).hexdigest() != manifest["table_sha256"]:
        raise ValueError("基因座对照表指纹与版本清单不一致。")
    grouped = defaultdict(list)
    records = csv.DictReader(io.StringIO(data.decode("utf-8")), delimiter="\t")
    for edge in records:
        rap, msu = edge["rap_gene_id"], edge["msu_gene_id"]
        source, target = (rap, msu) if namespace == "rap" else (msu, rap)
        if source:
            grouped[source].append((edge["status"], target))
    lookup = {}
    for source, edges in grouped.items():
        status = edges[0][0] if len(edges) == 1 else "ambiguous"
        published = sorted({partner for _, partner in edges if partner})
        target = published[0] if status == "reciprocal_unique" else ""
        lookup[source] = (status, target, ",".join(published))
    return manifest, lookup


def lookup_rows(rows, lookup):
    for ordinal, fields in enumerate(rows, 1):
        if len(fields) > 3:
            raise ValueError(f"第 {ordinal} 行超过三列，请提供一列 gene ID 或 10x features.tsv。")
        gene = fields[0] if fields else ""
        if len(fields) == 3 and fields[2] != "Gene Expression":
            status, target, candidates = "not_gene_expression", "", ""
        elif not gene:
            status, target, candidates = "empty_input", "", ""
        else:
            status, target, candidates = lookup.get(gene, ("not_in_resource", "", ""))
        yield ordinal, gene, status, target, candidates


def compare(input_path, output_path, namespace):
    """Maintain order and duplicates. Publish only when the whole input was read."""
    manifest, lookup = load_lookup(namespace)
    source = Path(input_path).resolve(strict=True)
    output = Path(output_path)
    if output.exists():
        raise FileExistsError(f"请选择新的核对结果文件：{output}")
    read = gzip.open if source.suffix.lower() == ".gz" else open
    totals = Counter()
    with tempfile.TemporaryFile(dir=output.parent, mode="w+t", encoding="utf-8", newline="") as staged:
        writer = csv.writer(staged, delimiter="\t", lineterminator="\n")
        writer.writerow(COLUMNS)
        with read(source, "rt", encoding="utf-8-sig", newline="") as handle:
            for row in lookup_rows(csv.reader(handle, delimiter="\t"), lookup):
                writer.writerow(row)
                totals[row[2]] += 1
        if not totals:
            raise ValueError("输入中没有可核对的行。")
        staged.seek(0)
        with output.open("x", encoding="utf-8", newline="") as dest:
            try:
                shutil.copyfileobj(staged, dest)
                dest.flush()
            except (OSError, KeyboardInterrupt):
                dest.close()
                output.unlink()
                raise
    return {"resource":manifest["id"], "table_sha256":manifest["table_sha256"], "input_namespace":namespace,
            "input_rows":sum(totals.values()), "status_counts":dict(totals), "output":str(output.resolve())}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--from", dest="namespace", choices=["rap","msu"], required=True,
                        help="按矩阵实际基因 ID 选择来源命名体系")
    parser.add_argument("input", type=Path, help="无表头的基因 ID 清单或 10x features.tsv，可 gzip 压缩")
    parser.add_argument("output", type=Path, help="新 TSV 文件；逐行保留输入编号、状态及可核验的候选")
    args = parser.parse_args()
    print(json.dumps(compare(args.input, args.output, args.namespace), ensure_ascii=False, indent=2))
