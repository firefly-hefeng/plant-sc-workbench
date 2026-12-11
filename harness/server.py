"""MCP stdio adapter for the local scientific service (newline-delimited JSON-RPC)."""
import argparse
import json
from pathlib import Path
import sys
from urllib.error import HTTPError
from urllib.parse import urlencode
from urllib.request import Request,urlopen

ROOT=Path(__file__).resolve().parents[1]
TYPES={"project":{"type":"string"},"path":{"type":"string"},"name":{"type":"string"},"job":{"type":"string"},
       "libraries":{"type":"array","items":{"type":"object","properties":{"id":{"type":"string"},"path":{"type":"string"},"kind":{"enum":["matrix","raw","fastq","filtered","h5ad","mex","h5"]},"sample":{"type":"string"},"modality":{"enum":["scRNA","snRNA"]}},"required":["id","path"]}},
       "reference":{"type":"string","description":"质控使用 tool_catalog.reference_assets.organelles 的 ID、none 或 custom。读段定量可声明 genome_candidates 中的组装 ID，或用 none 指定自带索引；quantification 显示本机已安装索引。"},
       "custom_reference":{"type":"string","description":"质控时配合 reference=custom，填写本机细胞器基因集的完整路径。TSV 表头为 gene_id 和 compartment，JSON 可按 mitochondrial、plastid 分组列出基因 ID。"},
       "params":{"type":"object","description":"分析参数覆盖值；省略以采用 catalog 中的默认值。"},
       "action":{"type":"string"},"parent_job":{"type":"string"}}
# MCP discovery describes each callable operation and its arguments.
sys.path.insert(0,str(ROOT))
from backend.catalog import CHEMISTRY_LAYOUTS, DEFAULTS
from backend.ports import SINGLE_TOOLS, TASKS
TYPES["action"]["enum"]=list(TASKS)
TYPES["modality"]={"enum":["scRNA","snRNA"],"description":"默认为 scRNA，文库级设置优先。"}
settings={}
for key,value in DEFAULTS.items():
    if value is None:kind=["number","null"]
    elif isinstance(value,bool):kind="boolean"
    elif isinstance(value,int):kind="integer"
    elif isinstance(value,float):kind="number"
    elif isinstance(value,list):kind="array"
    else:kind="string"
    settings[key]={"type":kind,"default":value}
settings["graph_representation"]={"type":"string","enum":["auto","X_pca","X_pca_harmony"],"default":"auto"}
settings["graph_n_pcs"]={"type":["integer","null"],"minimum":1,"description":"建图只使用输入表示的前 K 维；留空或 null 使用全部维度。graph 单步也接受显式 n_pcs，优先采用 graph_n_pcs。"}
for key,choices in {
    "quantifier":["starsolo","cellranger"],"chemistry":list(CHEMISTRY_LAYOUTS),
    "cell_calling":["upstream","emptydrops"],"doublet_mode":["report","remove","off"],
    "ambient_mode":["off","soupx"],"analysis_layer":["counts","soupx"],"hvg_method":["seurat","seurat_v3"],
    "integration":["none","harmony"],"feature_join":["strict","intersection"]}.items():
    settings[key]["enum"]=choices
settings["chemistry"]["description"]="SC3Pv2 使用 737K-august-2016 和 10 nt UMI。SC3Pv3 用 3M-february-2018 和 12 nt UMI，SC3Pv3_10 保留 v3 白名单并取 10 nt，仅支持 STARsolo。auto 在 STARsolo 为标准 v3，在 Cell Ranger 交给引擎识别。"
for key,lower,upper in (("hvg",3,100000),("n_pcs",2,500),("n_neighbors",2,1000),("threads",1,512),
                        ("max_mito_pct",0,100),("max_plastid_pct",0,100),("expected_doublet_rate",.00001,.49999),
                        ("min_counts",0,2**31-1),("min_genes",0,2**31-1),("mad_multiplier",0,100),
                        ("seed",0,2**31-1),("memory_gb",1,4096),("lower",1,1000000),("min_dist",0,1)):
    settings[key].update(minimum=lower,maximum=upper)
settings["resolutions"].update(items={"type":"number","exclusiveMinimum":0,"maximum":100},minItems=1,maxItems=16)
for key in ("clusters_tsv","ref_name"):
    settings[key]={"type":"string"}
for key, description in {
    "genome_candidate": "构建参考时可选择 tool_catalog.reference_assets.genome_candidates 的 id。执行时核验已保存的 FASTA 和 GTF。可配置公共参考目录供不同项目复用同一版本。自带参考时改填 fasta、gtf。",
    "fasta": "研究者提供的本机基因组 FASTA 文件，与 gtf 配对，可为 gzip 压缩文件。",
    "gtf": "研究者提供的同组装 GTF 注释文件，与 fasta 配对，可为 gzip 压缩文件。",
    "star_index": "quantify 使用的本机 STAR 索引目录。自建索引可填写目录的完整路径。",
    "reference_dir": "quantify 使用的本机 Cell Ranger 参考目录，配合 quantifier=cellranger。",
    "whitelist": "STARsolo 使用的细胞条码白名单文件路径，须与本捕获的测序化学匹配。",
    "gene_id_map": "STARsolo 单步定量可选的 PSWID-hex-v1-study 原始基因 ID 映射 JSON 路径。启用后保留原生矩阵并交付恢复原 ID 的 MEX。",
    "gene_id_map_sha256": "可选，定量前核对所选原始基因 ID 映射的已知 SHA-256。",
}.items():
    settings[key]={"type":"string","description":description}
settings["batch_hvg"]={"type":"boolean"}
settings["preserve_gene_ids"]={"type":"boolean","description":"仅限 STAR 建库。显式启用时可逆编码容易被引擎截短的 gene_id，核对转录本归属，并将原始 ID 映射随索引交付；定量自动使用配套映射。默认关闭。"}
settings["min_cells_per_gene"]={"type":"integer","minimum":1}
settings["rho"]={"type":["number","null"],"exclusiveMinimum":0,"exclusiveMaximum":1}
settings["niters"]={"type":"integer","minimum":100,"maximum":1000000}
settings["soup_range"]={"type":"string","description":"SoupX 背景液滴 UMI 开区间，格式为 lower,upper；需与原始液滴背景分布匹配。"}
settings["retain"]={"type":"string","description":"emptyDrops 高 UMI 强制保留阈值；auto 使用 knee，Inf 禁用。"}
settings["selected_resolution"]={"type":"number","exclusiveMinimum":0}
for key in ("groupby", "annotation_map", "gene_sets", "sample_key", "condition_key", "reference_level", "test_level",
            "group", "root_group", "root_cell", "time_key", "lr_pairs"):
    settings.setdefault(key, {"type":"string"})
for key in ("marker_top_n", "min_cells", "min_replicates", "min_set_size", "max_set_size", "n_dcs"):
    settings.setdefault(key, {"type":"integer", "minimum":1})
settings.setdefault("n_perms", {"type":"integer", "minimum":0})
for key in ("marker_logfc", "marker_min_pct", "marker_max_reference_pct", "de_logfc", "min_pct"):
    settings.setdefault(key, {"type":"number"})
settings.setdefault("de_fdr", {"type":"number", "minimum":0, "maximum":1})
settings.setdefault("de_direction", {"type":"string", "enum":["both", "up", "down"]})
settings.setdefault("enrichment_source", {"type":"string", "enum":["markers", "pseudobulk"]})
settings.setdefault("root_extreme", {"type":"string", "enum":["min", "max"]})
settings.setdefault("time_extreme", {"type":"string", "enum":["earliest", "latest"]})
settings.setdefault("marker_method", {"type":"string", "enum":["wilcoxon"]})
TYPES["params"].update(properties=settings,additionalProperties=False)
library=TYPES["libraries"]["items"]["properties"]
for key in ("condition","batch","species","organ","counts_layer","prefix","filtered_path","raw_path","clusters_tsv","corrected_path","corrected_counts_layer","qc_tsv","doublets_tsv"):
    library[key]={"type":"string"}
library["doublet_policy"]={"type":"string","enum":["report","remove"],"description":"合并时应用该捕获的 doublets_tsv。默认报告；remove 只剔除明确预测的双细胞。"}
library["reference_id"]={"type":"string","description":"此捕获已采用的组装或参考版本，作为文库设计字段登记。本次工具使用的参考另在顶层 reference 选择。"}
library["params"]={"type":"object","properties":{k:settings[k] for k in ("min_counts","min_genes","mad_multiplier","max_mito_pct","max_plastid_pct","doublet_mode","expected_doublet_rate")},"additionalProperties":False}
TYPES["parent_job"]["description"]="from_qc 需要本项目已成功的 quality 任务；recluster 需要本项目已成功的含邻居图任务。features、pca、graph、umap、leiden 分别从已成功父任务读取所需字段，可串接或分支。"
TYPES["libraries"]["description"]="每个物理捕获一项。优先使用 discover 返回的完整记录；FASTQ 需 prefix，raw 可指定同一捕获的 filtered_path。"
TYPES["module"]={"type":"string","description":"可选，只读取一个计算模块，如 qc、graph 或 leiden。"}
TYPES["capture"]={"type":"string","description":"可选，按物理捕获 ID 筛选模块。"}
TYPES["include_inventory"]={"type":"boolean","default":False,"description":"包含逐文件列表和指纹，大任务优先使用清单路径。"}
TYPES["annotation_id"]={"type":"string","minLength":1,"description":"表达基因 ID 对照使用的 tool_catalog.reference_assets.gene_axes 版本 ID。"}
TYPES["comparison_gtf"]={"type":"string","minLength":1,"description":"本机自带 GTF 或 GTF.gz，按外显子 gene_id 精确匹配。"}
TYPES["external_h5ad"]={"type":"string","description":"单模块可直接选取本地 H5AD，与 parent_job 二选一。按动作检查必需字段、记录来源指纹。"}
SPEC=["project","external_h5ad","libraries","reference","custom_reference","modality","params","action","parent_job"]
TYPES.update(output_folder={"type":"string","description":"本次结果的新目录，使用其在工作台计算机上的完整路径。"},
             capture_key={"type":"string","default":"capture"},
             counts_layer={"type":"string"},batch_from_capture={"type":"boolean","default":False})
DEFS={
"tool_catalog":("查看单步工具及参考目录。reference_assets 提供成对基因组来源 genome_candidates、细胞器基因集 organelles、本机定量索引、条码白名单和表达基因 ID 清单 gene_axes。gene_id_crosswalks 提供已发表的基因编号对照及其本机路径、下载位置、关系分母、来源和 SHA-256。",[],[]),
"plan_tool":("检查指定单步工具的输入、参数、所需环境及输出。",SPEC,["project","action"]),
"run_tool":("仅执行所选独立分析工具，返回异步任务号；用 task_io 查看产物路径或 H5AD 字段。",SPEC,["project","action"]),
"split_captures":("按用户指定的物理捕获字段拆分整数 H5AD，返回可直接传给 run_tool 的 libraries 清单。",
                 ["external_h5ad","output_folder","capture_key","counts_layer","modality","batch_from_capture"],["external_h5ad","output_folder"]),
"catalog":("查看工作台内置模块、默认参数、已安装工具和当前项目。",[],[]),
"new_project":("在本地建立工作目录，返回项目 ID。",["name","path"],["name"]),
"discover":("发现本地 FASTQ、MEX、H5 或 H5AD 并匹配参考。",["path"],["path"]),
"plan":("按输入检查流程配方，查看模块顺序、参数和缺项。",SPEC,["project"]),
"preview_qc":("预览分捕获过滤影响，返回生物学诊断摘要。",SPEC,["project","libraries"]),
"reference_coverage":("按捕获核对计数矩阵的表达特征 ID 与细胞器质控表。支持原始液滴和候选条码，返回匹配数和参考分母。",["libraries","reference","custom_reference"],["libraries","reference"]),
"compare_gene_ids":("独立核对一个或多个表达矩阵与已收录注释或自带 GTF 的基因 ID。返回逐捕获的双侧分母、唯一 ID 交集、重复行数及指纹。",["libraries","annotation_id","comparison_gtf"],["libraries"]),
"run":("执行已选配方。返回可查询的异步任务 ID；从质控继续 from_qc 和重分群 recluster 需提供 parent_job。",SPEC,["project"]),
"status":("检查任务状态和结果目录。",["job"],["job"]),
"task_io":("读取任务接口及实际端口。可按模块和捕获查询，并获取完整清单路径。",["project","job","module","capture","include_inventory"],["project","job"]),
"list_results":("查看工作项目中的目录及产物。",["project","path"],["project"]),
"read_table":("查看项目内的结果表或文本摘要。",["project","path"],["project","path"])}
LEGACY_RECIPES = {"catalog", "plan", "run", "preview_qc"}


def schemas(legacy_recipes=False):
    tools=[]
    for name,(description,fields,required) in DEFS.items():
        if not legacy_recipes and name in LEGACY_RECIPES:
            continue
        props={f:TYPES[f] for f in fields}
        if name in ("plan_tool","run_tool"):
            props["action"]={"type":"string","enum":list(SINGLE_TOOLS)}
            public_settings = {key: value for key, value in settings.items() if key != "reference_dir"}
            public_settings["quantifier"] = {**settings["quantifier"], "enum": ["starsolo"]}
            public_settings["chemistry"] = {**settings["chemistry"], "description":
                "按实际建库记录选择 10x 3′ v2、v3 或短 v3。auto 使用标准 v3 的 12 nt UMI。"}
            props["params"] = {**TYPES["params"], "properties": public_settings}
        if name=="split_captures":
            props["external_h5ad"]={"type":"string","description":"输入 H5AD 在工作台计算机上的完整文件路径。"}
        schema={"type":"object","properties":props,"required":required,"additionalProperties":False}
        if name=="compare_gene_ids":
            schema["oneOf"]=[{"required":["annotation_id"]},{"required":["comparison_gtf"]}]
        tools.append({"name":name,"description":description,"inputSchema":schema})
    return tools
def api(method,path,data=None):
    b=json.dumps(data,ensure_ascii=False).encode() if data is not None else None
    req=Request(BASE+path,data=b,method=method,headers={"Content-Type":"application/json"})
    try:
        with urlopen(req,timeout=150) as res:return json.load(res)
    except HTTPError as e:
        raise ValueError(json.load(e).get("error",str(e))) from e
def call(name,a):
    if name not in DEFS:raise ValueError("未知工具")
    if name=="tool_catalog":
        data=api("GET","/tool-catalog")
        data["references"]=[{k:r.get(k) for k in ("id","name","assembly","counts")} for r in data["references"]]
        return data
    if name in ("plan_tool","run_tool"):
        return api("POST","/tool-plan" if name=="plan_tool" else "/tool-jobs",a)
    if name=="compare_gene_ids":return api("POST","/compare-gene-ids",a)
    if name=="split_captures":
        from backend.utilities import execute
        return execute(name,a)
    if name=="catalog":
        d=api("GET","/bootstrap")
        d["references"]=[{k:r.get(k) for k in ("id","name","assembly","counts")} for r in d["references"]]
        return d
    if name=="status":return api("GET","/jobs/"+str(a["job"]))
    if name=="task_io":
        data=api("GET","/task-io?"+urlencode({k:a[k] for k in ("project","job")}))
        data["modules"]=[m for m in data["modules"] if all(not a.get(k) or m.get(k)==a[k] for k in ("module","capture"))]
        if not a.get("include_inventory"):
            for row in [data,*data["modules"]]:
                for field in ("inputs","outputs"):
                    if "products" in row[field]:
                        row[field]["product_count"]=len(row[field].pop("products"))
            data["input_file_count"]=len(data.pop("input_files",[]))
            if "partial_outputs" in data:
                data["partial_file_count"]=len(data.pop("partial_outputs"))
        if data["schema"]=="plant-task-io/1":
            data["manifest_path"]="runs/"+a["job"]+"/results/task-io.json"
        return data
    if name in ("list_results","read_table"):
        d=api("GET",("/files?" if name=="list_results" else "/preview?")+urlencode(a))
        if "text" in d and len(d["text"])>18000:d.update(text=d["text"][:18000],truncated=True)
        return d
    route={"new_project":"/projects","discover":"/discover","preview_qc":"/qc-preview","reference_coverage":"/reference-coverage","run":"/jobs","plan":"/recipe"}[name]
    if name=="run":
        p=api("POST","/recipe",a)
        if not p["ready"]:raise ValueError("；".join(s for x in p["blocks"] for s in x["issues"]))
    d=api("POST",route,a)
    if name=="preview_qc":
        for lib in d["libraries"]:lib.pop("preview_points",None)
    return d
def main(legacy_recipes=False):
    for line in sys.stdin.buffer:
        msg = {}
        try:
            msg=json.loads(line)
            if "id" not in msg:continue
            m=msg.get("method");a=msg.get("params",{})
            if m=="initialize":
                supported=["2025-11-25","2025-06-18","2025-03-26","2024-11-05"]
                requested=a.get("protocolVersion")
                result={"protocolVersion":requested if requested in supported else supported[0],"capabilities":{"tools":{}},"serverInfo":{"name":"plant-workbench","version":"0.1.0"}}
            elif m=="tools/list":result={"tools":schemas(legacy_recipes)}
            elif m=="tools/call":
                try:
                    if not legacy_recipes and a["name"] in LEGACY_RECIPES:
                        raise ValueError("当前入口提供独立工具。请用 tool_catalog、plan_tool 和 run_tool 选择本次操作。")
                    result={"content":[{"type":"text","text":json.dumps(call(a["name"],a.get("arguments",{})),ensure_ascii=False)}]}
                except Exception as e:result={"isError":True,"content":[{"type":"text","text":str(e)}]}
            elif m=="ping":result={}
            else:raise ValueError("Unsupported method: "+str(m))
            reply={"jsonrpc":"2.0","id":msg["id"],"result":result}
        except json.JSONDecodeError as e:
            reply={"jsonrpc":"2.0","id":None,"error":{"code":-32700,"message":str(e)}}
        except Exception as e:
            reply={"jsonrpc":"2.0","id":msg.get("id") if isinstance(msg,dict) else None,"error":{"code":-32601,"message":str(e)}}
        sys.stdout.buffer.write(json.dumps(reply,ensure_ascii=False).encode()+b"\n");sys.stdout.buffer.flush()
if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--port",type=int)
    p.add_argument("--print-config",action="store_true")
    p.add_argument("--legacy-recipes", action="store_true", help="Enable historical compound recipe calls for replay.")
    a=p.parse_args()
    settings_file=ROOT/".runtime"/"workbench-launch.json"
    launch=json.loads(settings_file.read_bytes()) if settings_file.is_file() else {}
    if a.port is None:
        a.port=int(launch.get("port",8876))
    BASE=f"http://127.0.0.1:{a.port}/api"
    if a.print_config:
        command_args=[str(Path(__file__).resolve()),"--port",str(a.port)]
        if a.legacy_recipes:
            command_args.append("--legacy-recipes")
        executable=launch.get("python",sys.executable) if a.port==launch.get("port") else sys.executable
        print(json.dumps([{"id":"mcp-plant-workbench","name":"@deepseek-ai/dsh-mcp-client","config":{"serverName":"plantsc","transport":"stdio","command":executable,"args":command_args}}],ensure_ascii=False,indent=2))
    else:main(a.legacy_recipes)

