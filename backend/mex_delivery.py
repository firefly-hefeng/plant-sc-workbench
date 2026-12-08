"""Publish byte-preserving 10x v3 gzip MEX directories from native STARsolo output."""
import gzip
import hashlib
from pathlib import Path
from tempfile import TemporaryDirectory

from .star_projection import dimensions, mex_file, plain


NAMES = ("matrix.mtx", "features.tsv", "barcodes.tsv")


def publish(native, destination):
    levels = {}
    with TemporaryDirectory(dir=destination.parent) as scratch:
        bundle = Path(scratch) / "mex"
        bundle.mkdir()
        for level in ("raw", "filtered"):
            directory = native / level
            if level == "filtered" and not any((directory / (name + suffix)).is_file()
                    for name in NAMES for suffix in ("", ".gz")):
                levels[level] = None
                continue
            sources = {name: mex_file(directory, name) for name in NAMES}
            n_features, n_barcodes, nnz = dimensions(sources["matrix.mtx"])
            target = bundle / level
            target.mkdir()
            digests = {}
            for name, source in sources.items():
                digest = hashlib.sha256()
                lines, last = 0, b""
                with plain(source) as inp, (target / (name + ".gz")).open("xb") as file, gzip.GzipFile(
                        filename="", mode="wb", fileobj=file, mtime=0, compresslevel=1) as output:
                    while chunk := inp.read(1024 * 1024):
                        output.write(chunk)
                        digest.update(chunk)
                        if name != "matrix.mtx":
                            lines += chunk.count(b"\n")
                            last = chunk[-1:]
                expected = {"features.tsv": n_features, "barcodes.tsv": n_barcodes}.get(name)
                if expected is not None and lines + int(last not in (b"", b"\n")) != expected:
                    raise ValueError(f"STARsolo MEX 轴长度与矩阵维度不符：{source}")
                digests[name] = digest.hexdigest()
            levels[level] = dict(native=str(directory), path=str(destination / level),
                                 features=n_features, barcodes=n_barcodes, nnz=nnz, plain_sha256=digests)
        bundle.rename(destination)
    return levels
