"""Execute version probes and verify the active references using the production loader."""
import argparse
import hashlib
from importlib.metadata import version
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from backend.resources import reference_assets, resolve_reference
from backend.starsolo import ASSETS, linux_path
from backend.upstream import _core_wsl, _detected_tools, _python_packages, _r_env, _rscript, capabilities, core_command, read_tools


def probe(args, env=None):
    process = subprocess.run(args, capture_output=True, text=True, errors="replace", env=env, timeout=180, check=True)
    return (process.stdout.strip() or process.stderr.strip()).strip()


def check_backed_counts():
    import anndata
    import numpy as np
    import scipy
    from scipy import sparse

    counts = np.array([[0, 2, 0], [5, 0, 7], [1, 0, 4]], dtype=np.int32)
    with TemporaryDirectory() as directory:
        for layout in (sparse.csr_matrix, sparse.csc_matrix):
            path = Path(directory) / (layout.__name__ + ".h5ad")
            anndata.AnnData(layout(counts)).write_h5ad(path)
            backed = anndata.read_h5ad(path, backed="r")
            try:
                np.testing.assert_array_equal(backed.X[:, [0, 2]].toarray(), counts[:, [0, 2]])
                np.testing.assert_array_equal(backed[[0, 2], :].X.toarray(), counts[[0, 2], :])
            except (AttributeError, IndexError, TypeError, AssertionError) as error:
                raise RuntimeError(
                    f"Cannot slice on-disk H5AD {layout.__name__} counts with "
                    f"AnnData {version('anndata')} and SciPy {scipy.__version__}. "
                    "Run Setup.ps1 to install the tested versions."
                ) from error
            finally:
                backed.file.close()
    return {"layouts": ["csr", "csc"], "row_and_column_values_checked": True}


def check(requested):
    import scanpy
    from skimage.filters import threshold_minimum
    assert callable(scanpy.pp.scrublet) and callable(threshold_minimum)
    backed_counts = check_backed_counts()
    current = capabilities()
    core = _core_wsl()
    fast, multi = read_tools()
    if not (fast and multi) and not core:
        raise ValueError("FastQC/MultiQC unavailable. Run Setup.ps1 to prepare the read-QC environment.")
    fast_version = ([fast[0],"-Dfastqc.show_version=true",*fast[1:]] if len(fast)>1 else
                    [*fast,"--version"] if fast else core_command(core,"fastqc","--version"))
    versions = {"fastqc":probe(fast_version),
                "multiqc":probe([multi,"--version"] if multi else core_command(core,"multiqc","--version"))}
    if "FastQC v" not in versions["fastqc"] or "multiqc" not in versions["multiqc"].lower():
        raise ValueError("Read-QC executables did not report software versions")
    star = linux_path(ASSETS/"STAR")
    versions["starsolo"] = probe(["wsl.exe","-e",star,"--version"] if os.name=="nt" else [star,"--version"])
    if versions["starsolo"] != "2.7.11b":
        raise ValueError("STAR version mismatch")
    soup = ROOT/".runtime/soupx-linux/runtime.json"
    for package,name in (("DropletUtils","emptydrops"),("SoupX","soupx")):
        args = ["Rscript","--vanilla","-e",f"suppressPackageStartupMessages(library({package}));cat(as.character(packageVersion('{package}')))"]
        if package=="SoupX" and os.name=="nt" and soup.is_file():
            worker = json.loads(soup.read_bytes())
            cmd=core_command(worker,*args)
        elif package=="DropletUtils" and not _detected_tools()["emptydrops"]["available"] and core:
            cmd=core_command(core,*args)
        else:
            cmd=[_rscript(),*args[1:]]
        versions[name]=probe(cmd,env=_r_env())
    for name,entry in _python_packages().items():
        if not entry["available"]:
            raise ValueError(f"Missing active package {name}")
    assets=reference_assets()
    published=json.loads((ROOT/"resources/quantification-sources.json").read_bytes())
    for item in assets["barcode_whitelists"]:
        source=next(row for row in published if row["name"].removesuffix(".gz")==item["name"])
        with Path(item["path"]).open("rb") as stream:
            if hashlib.file_digest(stream,"sha256").hexdigest()!=source.get("uncompressed_sha256",source["sha256"]):
                raise ValueError(f"Barcode whitelist differs from the release: {item['name']}")
    for item in assets["organelles"]:
        resolve_reference(item["id"])
        if not item["available"]:
            raise ValueError(f"Organelle set unavailable {item['id']}")
    for rid in requested:
        row=next(x for x in assets["quantification"] if x["reference"]==rid)
        if not row["available"] or not row["whitelist_available"]:
            raise ValueError(f"Incomplete quantification reference {rid}")
        pair=(ASSETS/"TAIR10.fa", ASSETS/"TAIR10.62.gtf") if rid=="ath-tair10-62" else tuple(
            Path(item["path"]) for item in row["identity"]["source_files"])
        for path,key in zip(pair,("fasta_sha256","gtf_sha256"),strict=True):
            with path.open("rb") as stream:
                if hashlib.file_digest(stream,"sha256").hexdigest()!=row["identity"][key]:
                    raise ValueError(f"Index source mismatch {rid} {key}")
    return {"checked_references":requested,"versions":versions,"tools":current,
            "reference_assets":assets,"backed_counts":backed_counts}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--references",nargs="+",choices=["ath-tair10-62","osa-irgsp1-62","zma-b73v4-48"],required=True)
    print(json.dumps(check(parser.parse_args().references),ensure_ascii=False,indent=2))
