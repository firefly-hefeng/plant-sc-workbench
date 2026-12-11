"""RNA UMI quantification with a local Linux/WSL STARsolo worker."""
from pathlib import Path
from contextlib import ExitStack
from functools import lru_cache
from tempfile import TemporaryDirectory
import json
import os
import shutil
import subprocess
import sys
from .storage import ROOT, write_json
from .blocks import block
from . import upstream
from . import star_gene_ids
from .catalog import CHEMISTRY_LAYOUTS, V2_WHITELIST, V3_WHITELIST

ASSETS=ROOT/".runtime"/"starsolo"

BUILTIN_INDEXES = {
    "ath-tair10-62": "TAIR10-62-index",
    "osa-irgsp1-62": "osa-irgsp1-62/index",
    "zma-b73v4-48": "zma-b73v4-48/index",
}

SOURCE_HASHES = {
    "ath-tair10-62": ("85c83b6dd6820769dae5df190adda7ca0762872d61e5634a91f1d14c8f4fd8ce",
                     "d3debfc7893018bb08722dfb114d14f32fea10651010e3b379a1f591b6a17a39"),
    "osa-irgsp1-62": ("cabc137e78383e7aede0568c21fd2567e5dcd809ab4abd82b541f5c92d5c5286",
                      "eda9e7589be29d244e5ebdfc06a3f601e2232ddb12b81c470fbe6ad9ccbe5077"),
    "zma-b73v4-48": ("190b769983901407f9b96ee33001202c80b509be02d358f2a98b2a2bf03d8e03",
                      "094a086a6491f136b0674fb0be1e5e4ec9a3cffac642eebeae42f157e542cef4"),
}

# Uncompressed FASTA and encoded GTF from the independently verified full-index build.
# The inverse GTF was byte-identical to the original RefSeq release.
PROJECTED_SOURCES = {
    ("a34723e828ba1e0e2f32fc84c043f822b4b7e71a7517808db507568caff56b6d",
     "5cc89311056f091a30bacabb0a24c7db0ac7cd79bba2743f5019778da6e029ba"):
        ("gma-v40-rs202501", star_gene_ids.SOY_GTF,
         "1e100bfbf04a14fa230b9d0cb8e77a3d72d5655951f84f6d16f38d832564352a"),
}


def index_identity(path):
    from .star_gtf import MAP_FILE
    path = Path(path)
    manifest = path / "index-source.json"
    if not manifest.is_file():
        star_gene_ids.validate_published(path, {})
        return {}
    info = json.loads(manifest.read_bytes())
    if not isinstance(info, dict):
        raise ValueError(f"STAR 索引来源清单必须是 JSON 对象：{manifest}")
    star_gene_ids.validate_published(path, info)
    hashes = (info.get("fasta_sha256"), info.get("gtf_sha256"))
    preparation = info.get("gene_id_preparation")
    if preparation is not None:
        if (not isinstance(preparation,dict) or not (path/MAP_FILE).is_file()
                or star_gene_ids.file_hash(path/MAP_FILE) != preparation.get("map_sha256")
                or star_gene_ids.file_hash(path/"transcriptInfo.tab") != preparation.get("transcript_info_sha256")
                or preparation.get("source_gtf_sha256") != info.get("sources",{}).get("gtf",{}).get("uncompressed_sha256")):
            raise ValueError("索引内原始基因 ID 映射、转录本归属或 GTF 来源指纹不符，请使用完整建库产物。")
    source_gtf = preparation["source_gtf_sha256"] if preparation else hashes[1]
    known = next((rid for rid, expected in SOURCE_HASHES.items() if (hashes[0],source_gtf) == expected), None)
    declared = info.get("reference_id")
    info.pop("projection_source_gtf_sha256", None)
    if preparation:
        info["projection_source_gtf_sha256"] = source_gtf
    projected = PROJECTED_SOURCES.get(hashes)
    if projected:
        from .genome_sources import candidates
        rid, original_gtf, signed_table = projected
        # A fresh build may order the same exon IDs differently. An archived copy
        # without its audit can still be identified by the full published table.
        if not info.get("gene_id_audit") and star_gene_ids.file_hash(path / "geneInfo.tab") != signed_table:
            raise ValueError(f"可逆编码索引的基因表与已签收的参考版本 {rid} 不符。")
        if declared and declared != rid:
            raise ValueError(f"索引登记版本 {declared} 与可逆编码 FASTA/GTF 来源指纹对应的 {rid} 不一致")
        row = next(candidate for candidate in candidates() if candidate["id"] == rid)
        info.update(reference_id=rid, projection_source_gtf_sha256=original_gtf,
                    **{key: row[key] for key in ("species", "assembly", "release", "accession")})
    if declared in SOURCE_HASHES and declared != known:
        raise ValueError(f"索引登记版本 {declared} 与 FASTA/GTF 来源指纹不一致")
    if known:
        from .resources import list_references
        meta = next(r for r in list_references() if r["id"] == known)
        info.update(reference_id=known, species=meta["species"], assembly=meta["assembly"], release=meta["release"])
    if info.get("genome_source"):
        from .genome_sources import archive_fingerprint, candidates
        pinned = next((row for row in candidates() if row["id"] == declared), None)
        if pinned:
            for role in ("fasta", "gtf"):
                source = info.get("sources", {}).get(role, {})
                algorithm, expected = archive_fingerprint(pinned, role)
                build_hash = source_gtf if role=="gtf" else hashes[0]
                if source.get(f"source_{algorithm}") != expected or source.get("uncompressed_sha256") != build_hash:
                    raise ValueError(f"索引登记的 {role.upper()} 来源与组装 {declared} 的指纹不一致")
            info.update({key: pinned[key] for key in ("species", "assembly", "release", "accession")})
    return info


def installed_index(reference_id):
    if reference_id not in BUILTIN_INDEXES:
        return None
    path = ASSETS / BUILTIN_INDEXES[reference_id]
    if (path / "index-source.json").is_file():
        try:
            if validate_index(path).get("reference_id") != reference_id:
                return None
        except (OSError, ValueError):
            return None
        return path


def validate_index(path):
    """Check the files needed to use a STAR-generated index and its recorded binary sizes."""
    path = Path(path)
    identity = index_identity(path)
    required = ("Genome", "SA", "SAindex", "genomeParameters.txt", "chrName.txt", "chrLength.txt", "chrStart.txt",
                "geneInfo.tab", "exonInfo.tab", "transcriptInfo.tab", "exonGeTrInfo.tab")
    for name in required:
        item = path / name
        if not item.is_file() or not item.stat().st_size:
            raise ValueError(f"STAR 索引缺少有效的 {name} 文件：{path}")
    with (path / "genomeParameters.txt").open(encoding="utf8") as stream:
        for line in stream:
            fields = line.split()
            if fields[:1] == ["genomeFileSizes"]:
                observed = [(path / name).stat().st_size for name in ("Genome", "SA")]
                if fields[1:] != [str(size) for size in observed]:
                    raise ValueError(f"STAR Genome 或 SA 大小与建库回执不符：{path}")
                break
    # STAR 2.7.11b loadSJDB opens sjdbInfo whenever Genome extends past the chromosome sentinel.
    junctions = path / "sjdbInfo.txt"
    if not junctions.is_file() or not junctions.stat().st_size:
        last = b""
        with (path / "chrStart.txt").open("rb") as stream:
            for row in stream:
                if row.strip():
                    last = row.strip()
        if not last.isdigit():
            raise ValueError(f"STAR chrStart.txt 缺少有效的染色体末端坐标：{path}")
        if int(last) != (path / "Genome").stat().st_size:
            raise ValueError(f"STAR 索引需要有效的剪接位点文件 sjdbInfo.txt：{path}")
    return identity


def builtin_index_issue(spec):
    """Reject a mismatched species or assembly for any of the installed indices."""
    if spec["action"] not in ("analysis", "quality", "quantify"):
        return None
    params = spec["params"]
    index = params.get("star_index")
    reference = spec.get("quantification_reference") or spec["reference"]
    if (params.get("quantifier") != "starsolo" or not index or not reference.get("species")
            or not any(lib.get("kind") == "fastq" for lib in spec["libraries"])):
        return None
    for rid,path in BUILTIN_INDEXES.items():
        if Path(index).resolve()==(ASSETS/path).resolve() and reference.get("id")!=rid:
            return f"已选内置定量索引 {rid}，与登记物种或组装 {reference.get('species')} / {reference.get('id')} 不符。请选择与本捕获匹配的 STAR 索引。"
    try:
        identity = index_identity(index)
        known = identity.get("reference_id")
    except (OSError,ValueError) as err:
        return str(err)
    registered = known and (known in SOURCE_HASHES or identity.get("genome_source") or identity.get("projection_source_gtf_sha256"))
    if registered and known != reference.get("id"):
        return f"索引 FASTA/GTF 来源指纹对应 {known}，与所选参考 {reference.get('id')} 不符"
    return None


def linux_path(p):
    path=Path(p).resolve()
    if os.name!="nt":return str(path)
    if len(path.drive)!=2:raise ValueError("WSL 计算端需要可挂载的本地盘符路径。")
    return "/mnt/"+path.drive[0].lower()+"/"+"/".join(path.parts[1:])
def runtime():
    bundled=ASSETS/"STAR";found=str(bundled) if bundled.is_file() else shutil.which("STAR")
    if not found or (os.name=="nt" and not shutil.which("wsl")):return False
    return True
def call(job,out):
    out=Path(out).resolve();out.mkdir(parents=True,exist_ok=True)
    job.update(output=linux_path(out),binary=linux_path(ASSETS/"STAR") if (ASSETS/"STAR").is_file() else "STAR")
    config=out/"star-run.json";write_json(config,job)
    driver=ROOT/"backend"/"star_driver.py"
    args=["wsl.exe","-e","python3",linux_path(driver),linux_path(config)] if os.name=="nt" else [sys.executable,str(driver),str(config)]
    with (out/"star.log").open("wb") as log:p=subprocess.run(args,stdout=log,stderr=subprocess.STDOUT)
    if p.returncode:raise ValueError("STARsolo 执行失败，见 "+str(out/"star.log"))
def index_assets(fasta,gtf,out,threads=4,memory_gb=16,preserve_gene_ids=False):
    out=Path(out).resolve()
    if (out/"Genome").exists():raise ValueError("请选择新的索引目录。")
    out.mkdir(parents=True, exist_ok=True)
    write_json(out / star_gene_ids.AUDIT, {"status": "pending"})
    preparation = None
    with ExitStack() as stack:
        paths,sources = stack.enter_context(upstream.reference_build_inputs(fasta,gtf,out))
        structure = upstream.reference_exon_structure(paths["fasta"], paths["gtf"])
        annotation = paths["gtf"]
        gtf_sha = sources["gtf"]["uncompressed_sha256"]
        if preserve_gene_ids:
            from . import star_gtf
            scratch = Path(stack.enter_context(TemporaryDirectory(dir=out,prefix=".gene-ids-")))
            annotation = scratch/"genes.gtf"
            mapping,parents = star_gtf.prepare(paths["gtf"],annotation,gtf_sha,sources["fasta"]["uncompressed_sha256"])
            gtf_sha = mapping["prepared_gtf_sha256"]
        call(dict(mode="index",fasta=linux_path(paths["fasta"]),gtf=linux_path(annotation),
                  threads=threads,memory_gb=memory_gb),out)
        if preserve_gene_ids and star_gene_ids.file_hash(annotation) != gtf_sha:
            raise ValueError("STAR 执行期间编码 GTF 的内容发生变化。")
        audit = star_gene_ids.audit_build(annotation,out,gtf_sha)
        if preserve_gene_ids:
            preparation = star_gtf.verify_transcripts(out,mapping,parents)
    if not (out/"Genome").is_file() or not (out/"SAindex").is_file():raise ValueError("STAR 索引不完整。")
    desc={"reference_dir":str(out),"fasta_sha256":sources["fasta"]["uncompressed_sha256"],
          "gtf_sha256":gtf_sha,"engine":"STAR 2.7.11b","sources":sources,
          "exon_structure":structure,"gene_id_audit":audit}
    if preparation:
        from .star_projection import bind
        desc["gene_id_preparation"] = preparation
        bind(out/star_gtf.MAP_FILE,out,desc,preparation["map_sha256"])
    write_json(out/"index-source.json",desc);return desc
def quantification_assets(params):
    index = Path(params.get("star_index") or ASSETS/"TAIR10-62-index").resolve()
    layout = CHEMISTRY_LAYOUTS.get(params.get("chemistry", "auto"))
    if layout is None:
        raise ValueError("请选择支持的 10x 3′ 条码布局。")
    whitelist = Path(params.get("whitelist") or ASSETS/layout["whitelist"]).resolve()
    return index, whitelist


# Plain-byte identities of the two shipped barcode lists. Uploaded copies may be renamed.
_KNOWN_WHITELISTS = {
    12533760: ("b0dda4b114d8fc7ea8def94fb472e6205c1831a72e3ac245ed13cc332d9f20d1", V2_WHITELIST),
    115512960: ("843a6f7038db8cb3c06f3dc21cc69d04139ffa10689780518d7a9e42dc2e819b", V3_WHITELIST),
}


@lru_cache(maxsize=16)
def _whitelist_digest(path, size, mtime_ns, ctime_ns):
    return upstream._file_sha(path)


def validate_whitelist(path, chemistry):
    if not path.is_file() or not path.stat().st_size:
        raise ValueError(f"所选 10x 3′ 布局的条码白名单缺失或为空：{path}")
    expected = CHEMISTRY_LAYOUTS[chemistry]["whitelist"]
    if path == (ASSETS / expected).resolve():
        return
    other = V2_WHITELIST if expected == V3_WHITELIST else V3_WHITELIST
    matches_other = path == (ASSETS / other).resolve()
    stat = path.stat()
    known = _KNOWN_WHITELISTS.get(stat.st_size)
    if not matches_other and known and known[1] == other:
        matches_other = _whitelist_digest(path, stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns) == known[0]
    if matches_other:
        raise ValueError(f"所选布局 {chemistry} 使用 {expected}，实际选择了 {other}。请核对捕获的建库记录并修改布局或白名单。")


def read_layout(lib, params, whitelist):
    chemistry = params["chemistry"]
    plan = upstream.plan_fastq(lib["path"], lib.get("prefix", ""), None, threads=params["threads"],
                               memory_gb=params["memory_gb"], include_introns=params["include_introns"], chemistry=chemistry)
    return dict(capture=lib["id"], chemistry=chemistry, barcode_read="R1", cdna_read="R2",
                cb_start=1, cb_length=16, umi_start=17, umi_length=CHEMISTRY_LAYOUTS[chemistry]["umi_length"],
                feature="GeneFull" if params["include_introns"] else "Gene", whitelist=str(whitelist),
                read_pairs=plan["read_pairs"])


def quantification_preflight(spec):
    """Return capture layouts and blocking issues before writing a STARsolo job to the queue."""
    params = spec["params"]
    libs = [lib for lib in spec["libraries"] if lib.get("kind") == "fastq"]
    if not libs or params["quantifier"] != "starsolo" or spec["action"] not in {"analysis", "quality", "quantify"}:
        return [], []
    if not params.get("star_index") and ("quantification_reference" in spec or spec["reference"].get("id") != "ath-tair10-62"):
        return [], ["请选择与本捕获匹配的 STAR 索引；拟南芥 TAIR10 可选内置版本。"]
    try:
        index_issue = builtin_index_issue(spec)
        if index_issue:
            return [], [index_issue]
        index, whitelist = quantification_assets(params)
        validate_index(index)
        validate_whitelist(whitelist, params["chemistry"])
    except (OSError, ValueError) as error:
        return [], [str(error)]
    layouts, issues = [], []
    for lib in libs:
        try:
            layouts.append(read_layout(lib, params, whitelist))
        except (OSError, ValueError) as error:
            issues.append(f"{lib['id']} · {error}")
    return layouts, issues


@block("quantify")
def quantify(lib,params,out):
    if not runtime():raise ValueError("需要 Linux 或 WSL 和 STAR 2.7.11b。")
    idx, wl = quantification_assets(params)
    identity = validate_index(idx)
    projection = None
    preparation = identity.get("gene_id_preparation",{})
    if preparation or params.get("gene_id_map"):
        from .star_gtf import MAP_FILE
        from . import star_projection
        projection = star_projection.bind(params.get("gene_id_map") or idx/MAP_FILE,idx,identity,params.get("gene_id_map_sha256"))
        if preparation and projection.sha256 != preparation["map_sha256"]:
            raise ValueError("所选映射与建库时签收的原始基因 ID 映射不同。")
    validate_whitelist(wl, params["chemistry"])
    layout = read_layout(lib, params, wl)
    pairs = [[linux_path(p["r1"]), linux_path(p["r2"])] for p in layout["read_pairs"]]
    feature = layout["feature"]
    out = Path(out)
    geometry = {key: layout[key] for key in ("cb_start", "cb_length", "umi_start", "umi_length")}
    call(dict(mode="count", pairs=pairs, **geometry, feature=feature, index=linux_path(idx), whitelist=linux_path(wl), threads=params["threads"]), out)
    raw=out/"Solo.out"/feature/"raw"
    if not any((raw / file).is_file() for file in ("matrix.mtx", "matrix.mtx.gz")):
        raise ValueError("STARsolo 没有产生原始计数矩阵。")
    meta={"feature":feature,"umi_length":layout["umi_length"],"chemistry":params["chemistry"],"engine":"STARsolo 2.7.11b","index":str(idx),"whitelist_sha256":upstream._file_sha(wl),
          "input_fastqs":[p[mate] for p in layout["read_pairs"] for mate in ("r1","r2")],"whitelist":str(wl),"read_layout":layout}
    identity=index_identity(idx)
    if projection:
        if (upstream._file_sha(projection.path) != projection.sha256 or
                identity.get("gene_id_audit", {}).get("gene_info_sha256") != projection.index_digests["gene_info_sha256"] or
                identity.get("fasta_sha256") != projection.index_digests["fasta_sha256"] or
                identity.get("gtf_sha256") != projection.index_digests["prepared_gtf_sha256"]):
            raise ValueError("定量期间原始基因 ID 映射或索引身份发生变化。")
        published = star_projection.publish(raw.parent, out / "original-gene-ids", projection)
        levels = published["levels"]
        meta.update(raw_path=levels["raw"]["decoded"], filtered_path=levels["filtered"]["decoded"] if levels["filtered"] else None,
                    native_raw_path=levels["raw"]["native"], native_filtered_path=levels["filtered"]["native"] if levels["filtered"] else None,
                    gene_id_projection=published)
    else:
        from .mex_delivery import publish
        levels = publish(raw.parent, out / "feature-barcode-matrices")
        called = levels["filtered"]
        has_calls = called and called["barcodes"] > 0
        meta.update(raw_path=levels["raw"]["path"], native_raw_path=levels["raw"]["native"],
                    filtered_path=called["path"] if has_calls else None,
                    native_filtered_path=called["native"] if has_calls else None, mex_delivery=levels)
    if identity:meta["reference_identity"]=identity
    write_json(out/"quantification.json",meta);return meta

