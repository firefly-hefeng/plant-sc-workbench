"""Hash-stable MEX staging and streaming input audits for frozen benchmarks."""
from pathlib import Path
import gzip
import hashlib
import shutil

MEX_NAMES = ("matrix.mtx.gz", "features.tsv.gz", "barcodes.tsv.gz")
SOY_PREFIX = "GSM7065811_Nodule_sample2_"


def file_sha256(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024*1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def stage_soybean_mex(source, destination):
    source, destination = Path(source), Path(destination)
    destination.mkdir(parents=True, exist_ok=True)
    for name in MEX_NAMES:
        original = source/(SOY_PREFIX+name)
        target = destination/name
        if not original.is_file():
            raise ValueError(f"缺少 MEX 来源文件：{original}")
        source_hash = file_sha256(original)
        if target.exists() and file_sha256(target) != source_hash:
            raise ValueError(f"暂存 MEX 与来源指纹不符，拒绝复用陈旧缓存：{target}")
        if not target.exists():
            temporary = target.with_suffix(target.suffix+".tmp")
            shutil.copyfile(original, temporary)
            if file_sha256(temporary) != source_hash:
                temporary.unlink(missing_ok=True)
                raise ValueError(f"MEX 复制后指纹不符：{target}")
            temporary.replace(target)
    return destination


def mex_provenance(source, destination):
    records = []
    for name in MEX_NAMES:
        original, staged = Path(source)/(SOY_PREFIX+name), Path(destination)/name
        records.append({"name":name, "source_path":str(original), "source_sha256":file_sha256(original),
                        "staged_path":str(staged), "staged_sha256":file_sha256(staged)})
    return records


def _lines(path):
    with gzip.open(path, "rt", encoding="utf-8") as stream:
        for line in stream:
            if line.strip():
                yield line.rstrip("\r\n")


def audit_soybean_mex(directory, case):
    directory = Path(directory)
    matrix = directory/"matrix.mtx.gz"
    lines = _lines(matrix)
    first = next(lines, None)
    if first != "%%MatrixMarket matrix coordinate integer general":
        raise ValueError("大豆 MEX 需要整数 coordinate MatrixMarket")
    header = next((line for line in lines if not line.startswith("%")), None)
    if header is None:
        raise ValueError("大豆 MEX 缺少维度行")
    genes, droplets, declared_nonzero = map(int, header.split())
    nonzero, total_umi = 0, 0
    for line in lines:
        _, _, value = line.split()
        count = int(value)
        if count < 0:
            raise ValueError("大豆 MEX 含负计数")
        nonzero += 1
        total_umi += count
    features = sum(1 for _ in _lines(directory/"features.tsv.gz"))
    barcodes = sum(1 for _ in _lines(directory/"barcodes.tsv.gz"))
    actual = {"genes":genes, "droplets":droplets, "nonzero":nonzero, "umi":total_umi,
              "feature_rows":features, "barcode_rows":barcodes, "declared_nonzero":declared_nonzero}
    expected = {"genes":case["expected_genes"], "droplets":case["expected_droplets"],
                "nonzero":case["expected_nonzero"], "umi":case["expected_umi"],
                "feature_rows":case["expected_genes"], "barcode_rows":case["expected_droplets"],
                "declared_nonzero":case["expected_nonzero"]}
    if actual != expected:
        raise ValueError(f"大豆 MEX 总量与冻结定义不符：{actual} != {expected}")
    return actual
