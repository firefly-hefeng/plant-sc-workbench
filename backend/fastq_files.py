"""Discover compressed paired reads using filenames, without inferring chemistry."""
from pathlib import Path
import re


_PATTERNS = {
    "illumina": re.compile(r"(?P<sample>.+?)_S(?P<number>\d+)_(?:L(?P<lane>\d{3})_)?R(?P<mate>[12])_(?P<chunk>\d{3})", re.I),
    "paired": re.compile(r"(?P<sample>.+?)(?:_L(?P<lane>\d{3}))?_R(?P<mate>[12])(?:_(?P<chunk>\d{3}))?", re.I),
    "archive": re.compile(r"(?P<sample>(?:SRR|ERR|DRR)\d+)_(?P<mate>[12])", re.I),
}


def identify_read(name):
    stem = re.fullmatch(r"(.+)\.(?:fastq|fq)\.gz", name, re.I)
    if stem:
        for style, pattern in _PATTERNS.items():
            match = pattern.fullmatch(stem[1])
            if match:
                fields = match.groupdict(default="")
                key = (fields.get("number", ""), fields.get("lane", ""), fields.get("chunk", ""))
                return fields["sample"], style, key, fields["mate"]
    return None


def paired_files(directory, sample, *, legacy_names=False):
    """Return stable (R1, R2) pairs. Reject duplicate mates and mixed exports."""
    pairs = {}
    naming = None
    archive = re.fullmatch(r"(?:SRR|ERR|DRR)\d+", sample or "", re.I)
    for path in sorted(Path(directory).iterdir()):
        if archive and re.fullmatch(
            re.escape(sample) + r"_(?:[3-9]|\d{2,})\.(?:fastq|fq)\.gz", path.name, re.I
        ) and path.is_file():
            raise ValueError(f"{sample} 含额外编号的读段 {path.name}，请核实建库布局并单独选择条码和 cDNA 配对。")
        identity = identify_read(path.name)
        if not identity or identity[0] != sample or not path.is_file():
            continue
        _, style, key, mate = identity
        if legacy_names and (style != "illumina" or not path.name.endswith(".fastq.gz")):
            raise ValueError("此旧版定量引擎需要标准 Illumina 命名的 .fastq.gz 文件。")
        if naming and naming != style:
            raise ValueError(f"{sample} 混有不同命名规则的读段，请选择同一批导出的配对文件。")
        naming = style
        lane = pairs.setdefault(key, {})
        if mate in lane:
            raise ValueError(f"{sample} 同一 lane 和分片内有重复 R{mate}：{lane[mate].name}、{path.name}")
        lane[mate] = path
    if not pairs or any(set(lane) != {"1", "2"} for lane in pairs.values()):
        raise ValueError(f"{sample} 缺少配套 R1/R2，请核对捕获、lane 与分片。")
    return [(pairs[key]["1"], pairs[key]["2"]) for key in sorted(pairs)]
