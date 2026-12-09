"""Find and fingerprint the exact files that a worker consumes and publishes."""
from hashlib import file_digest
from pathlib import Path
from shutil import copy2

from . import upstream


LIBRARY_SIDECARS = ("raw_path", "filtered_path", "corrected_path", "clusters_tsv", "qc_tsv", "doublets_tsv")
PARENT_SIDECARS = ("summary.json", "qc_cells.tsv", "qc_libraries.tsv")
GRAPH_SIDECARS = ("environment.json", "pca_variance.tsv", "qc.png", "qc.svg")
INDEX_NAMES = {"Genome", "SA", "SAindex", "reference.json", "index-source.json", "genomeParameters.txt", "gene-id-audit.json", "original-gene-ids.json"}
INDEX_SUFFIXES = {".tab", ".gtf", ".fa", ".fai", ".gz", ".bed", ".txt"}


def file_id(path):
    path = Path(path)
    with path.open("rb") as stream:
        digest = file_digest(stream, "sha256").hexdigest()
    return {"path": str(path), "bytes": path.stat().st_size, "sha256": digest}


def _matrix_files(source):
    path = Path(source)
    if path.is_file():
        return [path]
    from .qc import source_files

    return source_files(path)


def _index_files(params):
    if params["quantifier"] == "starsolo":
        from .starsolo import quantification_assets

        index, whitelist = quantification_assets(params)
        yield whitelist
        if params.get("gene_id_map"):
            yield Path(params["gene_id_map"])
    else:
        index = Path(params["reference_dir"])

    for path in index.rglob("*"):
        if path.is_file() and (path.name in INDEX_NAMES
                              or path.name.startswith("chr") or path.suffix in INDEX_SUFFIXES):
            yield path


def _parent_files(spec):
    checkpoint = spec.get("checkpoint_h5ad")
    parent = checkpoint or spec.get("graph_h5ad")
    if parent:
        source = Path(parent)
        yield source
        sidecars = ("receipt.json",) if checkpoint else GRAPH_SIDECARS
        for name in (*PARENT_SIDECARS, *sidecars):
            path = source.parent / name
            if path.is_file():
                yield path


def input_identities(spec):
    """Identify consumed external files once, including parent sidecars and index assets."""
    params = spec["params"]
    paths = set()
    has_reads = False
    for library in spec["libraries"]:
        if library.get("kind") == "fastq":
            has_reads = True
            plan = upstream.plan_fastq(library["path"], library["prefix"], None, chemistry=params["chemistry"],
                                       validate_layout=spec["action"]!="read_qc")
            paths.update(map(Path, plan["files"]))
        else:
            paths.update(_matrix_files(library["path"]))
        for field in LIBRARY_SIDECARS:
            if library.get(field):
                paths.update(_matrix_files(library[field]))

    if has_reads and spec["action"] in ("analysis", "quality", "quantify"):
        paths.update(_index_files(params))
    paths.update(_parent_files(spec))
    paths.update(Path(spec[key]) for key in ("source_h5ad", "custom_reference") if spec.get(key))
    paths.update(Path(params[key]) for key in ("fasta", "gtf", "clusters_tsv", "annotation_map", "gene_sets", "lr_pairs") if params.get(key))
    if spec["action"] == "enrichment":
        source = Path(spec["source_h5ad"]).parent
        result = source/("markers.tsv" if params.get("enrichment_source", "markers") == "markers" else "differential_expression.tsv")
        if result.is_file():
            paths.add(result)
    return [file_id(path) for path in sorted({path.resolve() for path in paths})]


def implementation_identities(root):
    paths = [p for p in sorted((root / "backend").glob("*.py")) if p.name != "annotation.py"]
    paths.extend(sorted((root / "resources" / "r").glob("*.R")))
    return [file_id(path) for path in paths]


def archive_implementation(root, code, initial):
    """Create the flat snapshot consumed by replay.py and verify the copied bytes."""
    if implementation_identities(root) != initial:
        raise RuntimeError("计算期间组件版本发生变化，请使用冻结版本重试。")
    code.mkdir()
    for entry in initial:
        src = Path(entry["path"])
        archived = code / src.name
        copy2(src, archived)
        actual = file_id(archived)
        if (actual["bytes"], actual["sha256"]) != (entry["bytes"], entry["sha256"]):
            raise RuntimeError("计算期间组件版本发生变化，请使用冻结版本重试。")


def output_identities(results, intermediates):
    # The receipt describes this inventory and cannot include its own hash.
    return [
        file_id(path)
        for folder in (results, intermediates)
        for path in sorted(folder.rglob("*"))
        if path.is_file() and path != results / "receipt.json"
    ]
