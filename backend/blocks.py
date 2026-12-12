"""Versioned scientific block catalog, input-aware recipe and execution trace."""
from contextlib import contextmanager
from contextvars import ContextVar
from dataclasses import asdict,dataclass
from datetime import datetime, timezone
from functools import wraps
import json
import time
from .ports import module_definition, contract, SINGLE_MODULES, SINGLE_TOOLS
from .integration import graph_preflight_issue

@dataclass(frozen=True)
class Block:
    id:str
    title:str
    engine:str
    consumes:str
    produces:str
    settings:tuple=()

BLOCKS=[
    Block("normalize","归一化表达","Scanpy normalize_total / log1p","整数计数或有来源的校正层","归一化自然对数表达",("target_sum","analysis_layer")),
    Block("hvg","选择高变基因","Scanpy highly_variable_genes","对数表达或整数计数","全基因轴上的 HVG 掩码",("hvg","hvg_method","batch_hvg","analysis_layer","min_cells_per_gene")),
    Block("integrate","校正已有 PCA 的批次效应","Harmony","已有 PCA、真实批次与条件","校正表示、邻域混合诊断",("seed",)),
    Block("doublets","按捕获检测双细胞","Scrublet","整数计数与各细胞的物理捕获","逐条码评分及判定",("expected_doublet_rate","seed")),
    Block("reads","测序质量","FastQC / MultiQC","成对 FASTQ","测序质量报告",("threads",)),
    Block("reference","参考索引构建","Cell Ranger mkref","同版本 FASTA、GTF","可复用的参考索引",("ref_name","threads","memory_gb","preserve_gene_ids")),
    Block("quantify","比对与 UMI 定量","Cell Ranger count","FASTQ、参考索引","原始及已过滤液滴计数",("quantifier","chemistry","include_introns","threads","memory_gb","star_index","reference_dir","whitelist","gene_id_map")),
    Block("call","有效条码识别","DropletUtils emptyDrops","未过滤液滴计数","候选细胞与 FDR",("lower","fdr","seed","niters","retain")),
    Block("ambient","环境 RNA 估计与校正","SoupX","背景液滴、候选计数与粗聚类","校正层、污染估计",("ambient_mode","analysis_layer","rho","soup_range","seed")),
    Block("qc","质控、双细胞与筛选","SciPy / Scanpy Scrublet","候选原始 UMI 与参考集","逐条码指标、保留名单",("min_counts","min_genes","mad_multiplier","max_mito_pct","max_plastid_pct","doublet_mode","expected_doublet_rate")),
    Block("merge","对齐文库基因轴","AnnData","逐捕获整数矩阵，可附质控去留表、双细胞评分及校正计数","同轴计数对象、逐捕获保留数和基因轴损失表",("feature_join",)),
    Block("features","归一化与特征选择","Scanpy","选定的细胞及计数层","对数表达与 HVG 掩码",("hvg_method","hvg","analysis_layer","target_sum","batch_hvg","min_cells_per_gene")),
    Block("pca","主成分与批次诊断","Scanpy PCA / Harmony","表达与特征掩码","PCA 或批次校正表示",("n_pcs","integration","seed")),
    Block("graph","近邻图","Scanpy neighbors","选定的主成分表示","稀疏近邻图",("n_neighbors","seed","graph_representation","graph_n_pcs")),
    Block("umap","二维嵌入","Scanpy UMAP","近邻图","UMAP 坐标",("min_dist","seed")),
    Block("leiden","分区与稳定性比较","igraph Leiden / scikit-learn","近邻图","分区、成员重叠、ARI",("resolutions","selected_resolution","seed")),
    Block("markers","探索性标记排名","Scanpy Wilcoxon","对数表达与分组","完整标记表、短名单和 dotplot",("groupby","marker_logfc","marker_min_pct","marker_max_reference_pct","marker_top_n")),
    Block("annotate","研究者审核细胞身份","AnnData","分组及审核后的 TSV 映射","cell_type、映射证据与逐细胞表",("groupby","annotation_map")),
    Block("score_genes","逐细胞基因集评分","Scanpy score_genes","对数表达与 GMT","逐细胞分数及基因匹配报告",("gene_sets","min_set_size","seed")),
    Block("pseudobulk","细胞群内样本级差异表达","PyDESeq2","原始整数、独立样本、细胞群与处理","pseudobulk 计数、Wald 与 BH",("groupby","sample_key","condition_key","reference_level","test_level","min_cells","min_replicates")),
    Block("abundance","细胞群差异丰度","样本级 arcsin-sqrt 模型","每样本群计数与处理","比例差、模型统计与 BH",("groupby","sample_key","condition_key","reference_level","test_level","min_replicates")),
    Block("enrichment","功能过表达富集","SciPy hypergeom / BH","标记或 pseudobulk 结果与 GMT","ORA、命中基因与背景审计",("enrichment_source","group","gene_sets","de_fdr","de_logfc","de_direction","marker_logfc","marker_min_pct","min_set_size","max_set_size")),
    Block("trajectory","PAGA 与扩散拟时间","Scanpy PAGA / DPT","既有图、分组与根群或根细胞","PAGA 连接与逐细胞拟时间",("groupby","root_group","root_cell","root_extreme","time_key","time_extreme","n_dcs","sample_key","condition_key")),
    Block("communication","植物配受体共表达","表达均值 / 标签置换","对数表达、细胞群与配受体 TSV","候选互作、置换 p 与 BH",("groupby","lr_pairs","min_pct","n_perms","seed")),
    Block("export","图、表与交接对象","AnnData / Matplotlib","计数、表示、图与分区","H5AD、图表、回读记录")
]
INDEX={b.id:b for b in BLOCKS}


def single_definition(action):
    module = SINGLE_TOOLS[action]
    block = INDEX[module]
    entry = {**asdict(block), **module_definition(module), "action": action,
             "module": module, "task_ports": contract(action, task=True)}
    if module == "reference":
        entry.update(engine="STAR genomeGenerate", settings=("quantifier", "genome_candidate", "fasta", "gtf", *block.settings))
    if module == "quantify":
        entry.update(engine="STARsolo", settings=tuple(k for k in block.settings if k != "reference_dir"))
    if module == "ambient":
        entry["settings"] = ("rho", "soup_range", "seed")
    if module == "call":
        entry["settings"] = block.settings
    if module == "qc":
        entry.update(title="逐捕获质控与筛选",engine="SciPy / Scanpy",consumes="候选细胞整数计数与可选细胞器参考集",
                     settings=tuple(k for k in block.settings if k not in ("doublet_mode","expected_doublet_rate")))
    if module == "pca":
        entry.update(title="主成分分析",engine="Scanpy PCA",produces="PCA 坐标与解释方差",
                     settings=("n_pcs","seed"))
    return entry


def single_tools():
    return [single_definition(action) for action in SINGLE_TOOLS]


def recipe(spec,tools,*,requires_call=False):
    libs=spec["libraries"];cfg=spec["params"];a=spec["action"];out=[]
    fast=any(l.get("kind")=="fastq" for l in libs)
    call=(requires_call or cfg["cell_calling"]=="emptydrops" or any(l.get("kind")=="raw" and not l.get("filtered_path") for l in libs))
    use={"analysis":{"qc","merge","features","pca","graph","umap","leiden","export"},
         "quality":{"qc","merge","export"},"from_qc":{"features","pca","graph","umap","leiden","export"},
         "recluster":{"leiden","export"},"features":{"features"},**{action:{module} for action,module in SINGLE_TOOLS.items()}}[a].copy()
    if fast and a in ("analysis","quality"):use.add("quantify")
    if fast and cfg.get("run_read_qc") and a in ("analysis","quality","quantify"):use.add("reads")
    if a in ("analysis","quality") and (call or (fast and cfg["cell_calling"]=="emptydrops")):use.add("call")
    if a in ("analysis","quality") and cfg["ambient_mode"]=="soupx":use.add("ambient")
    required={"reads":("fastqc","multiqc"),"reference":("cellranger",),"quantify":("cellranger",),"call":("emptydrops",),"ambient":("soupx",)}
    use.add("export")
    for b in BLOCKS:
        if b.id not in use:continue
        engine=b.engine
        needs=required.get(b.id,())
        star=b.id in ("reference","quantify") and cfg.get("quantifier")=="starsolo"
        if star:needs=("starsolo",);engine="STARsolo 2.7.11b"
        missing=[name for name in needs if not tools.get(name,{}).get("available")]
        issues=["缺少 "+x for x in missing]
        if b.id=="qc" or (a=="merge" and b.id=="merge"):
            from .inspection import count_source_issues
            issues.extend(count_source_issues(libs,cfg.get("cell_calling")))
        if b.id=="quantify" and not star and cfg["chemistry"]=="SC3Pv3_10":issues.append("短 UMI 布局需要选择 STARsolo")
        if b.id=="quantify" and not star and not cfg.get("reference_dir"):issues.append("请选择已构建的 Cell Ranger 参考索引")
        read_layouts = None
        if b.id=="quantify" and star:
            from .starsolo import quantification_preflight
            read_layouts, input_issues = quantification_preflight(spec)
            issues.extend(input_issues)
        if b.id=="call" and cfg["cell_calling"]=="emptydrops":
            missing_raw=[l["id"] for l in libs if l.get("kind") not in ("raw","fastq") and not l.get("raw_path")]
            if missing_raw:issues.append("重新判定条码需要背景液滴："+"、".join(missing_raw))
        if b.id=="ambient":
            missing_raw=[l["id"] for l in libs if l.get("kind") not in ("raw","fastq") and not l.get("raw_path")]
            if missing_raw:issues.append("以下捕获需要匹配的原始液滴矩阵："+"、".join(missing_raw))
        if a in ("read_qc","quantify") and b.id in ("reads","quantify"):
            if any(l.get("kind")!="fastq" or not l.get("prefix") for l in libs):
                issues.append("需要成对 FASTQ 与对应捕获的样本名前缀")
        if a in ("call","ambient") and b.id==a:
            for lib in libs:
                if lib.get("kind")!="raw":
                    issues.append(f"{lib['id']} 需提供 kind=raw 的原始液滴矩阵")
                if a=="ambient" and not (lib.get("filtered_path") and lib.get("clusters_tsv")):
                    issues.append(f"{lib['id']} 需提供同捕获的 filtered_path 与 clusters_tsv")
        if a in ("qc","merge") and b.id==a:
            for lib in libs:
                if lib.get("kind") in ("raw","fastq"):
                    issues.append(f"{lib['id']} 需提供候选细胞的整数计数矩阵")
        if b.id=="reference":
            if not (cfg.get("fasta") and cfg.get("gtf")):
                issues.append("需要 FASTA 和 GTF")
            elif not spec.get("genome_source"):
                from .upstream import validate_reference_input
                for role in ("fasta", "gtf"):
                    try:
                        validate_reference_input(cfg[role], role)
                    except (OSError, ValueError) as error:
                        issues.append(str(error))
        if b.id=="graph":
            graph_issue=graph_preflight_issue(spec)
            if graph_issue:
                issues.append(graph_issue)
        definition = {**asdict(b), **module_definition(b.id), "engine":engine}
        if spec.get("single_tool") and b.id == SINGLE_TOOLS.get(a):
            definition = single_definition(a)
            if b.id in ("reference", "quantify"):
                definition["engine"] = engine
                if not star:  # Preserve explicit legacy requests and their actual parameters.
                    definition["settings"] = (*definition["settings"], "reference_dir")
        defaults = {"rho": None, "niters": 10000}
        if b.id=="qc" and (cfg.get("doublet_mode")=="off" or spec.get("single_tool")):
            definition["engine"]="SciPy"
            definition["title"]="逐捕获质控与筛选"
        if b.id=="pca" and cfg.get("integration")=="none":
            definition["engine"]="Scanpy PCA"
        parameters={k:cfg.get(k,defaults.get(k)) for k in definition["settings"] if k in cfg or k in defaults}
        if spec.get("single_tool") and a == "hvg" and b.id == "hvg" and cfg.get("hvg_method","seurat") == "seurat":
            # The standalone dispersion method always reads log-normalized X.
            parameters.pop("analysis_layer", None)
        out.append({**definition,"version":definition["ports"]["version"],"state":"blocked" if issues else "ready","issues":issues,
                    "parameters":parameters, **({"read_layouts":read_layouts} if read_layouts is not None else {})})
    plan={"schema":"plant-workflow/1","action":a,"ports":contract(a,True),"blocks":out,"ready":all(x["state"]=="ready" for x in out)}
    if a in ("analysis", "quality") and fast and cfg.get("gene_id_map_sha256"):
        plan["gene_id_map_sha256"] = cfg["gene_id_map_sha256"]
    return plan

_trace=ContextVar("plant_workflow_trace",default=None)
def trace_to(file):_trace.set(file)
def event(block,state,**fields):
    target=_trace.get()
    if target:
        with target.open("a",encoding="utf-8") as f:
            f.write(json.dumps({"at":datetime.now(timezone.utc).isoformat(),"block":block,"state":state,**fields},ensure_ascii=False)+"\n")
@contextmanager
def step(block):
    start=time.monotonic();event(block,"started")
    try:yield
    except Exception as ex:
        event(block,"failed",message=str(ex),seconds=round(time.monotonic()-start,3));raise
    else:event(block,"completed",seconds=round(time.monotonic()-start,3))
def block(name):
    if name not in INDEX:raise KeyError(name)
    def decorate(fn):
        @wraps(fn)
        def wrapped(*args,**kwargs):
            with step(name):return fn(*args,**kwargs)
        return wrapped
    return decorate

