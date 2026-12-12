"""A reproducible, isolated analysis process. The parent owns cancellation."""
from pathlib import Path
import os
import platform
import shutil
import sys
import traceback
from importlib.metadata import version, PackageNotFoundError
from .storage import ROOT, read_json, timestamp, write_json
from . import upstream
from .ports import concrete_manifest, SINGLE_MODULES
from .blocks import event, recipe, trace_to, step
from .run_evidence import archive_implementation, file_id, implementation_identities, input_identities, output_identities

def run(base):
    base=Path(base).resolve(); spec=read_json(base/"request.json");action=spec["action"];params=spec["params"]
    out=base/"results";out.mkdir(exist_ok=False)
    trace_to(base/"block-events.jsonl")
    tools=upstream.capabilities()
    workflow=recipe(spec,tools)
    write_json(base/"workflow.json",workflow)
    if not workflow["ready"]:
        raise ValueError("；".join(reason for row in workflow["blocks"] for reason in row["issues"]))
    initial_sources=implementation_identities(ROOT)
    def progress(value,message=""):
        if isinstance(value,str) and not isinstance(message,str):value,message=message,value
        if isinstance(value,str):value,message=5,value
        write_json(base/"progress.json",dict(progress=max(0,min(99,int(value))),message=str(message)))
    progress(1,"核对输入与参考");started=timestamp()
    receipts=[]
    if action == "build_reference" and spec.get("genome_source"):
        from .genome_sources import prepare_pair
        prepare_pair(spec, base, progress)
    ids=input_identities(spec)
    write_json(base/"inputs.json",ids)
    if action in SINGLE_MODULES:
        from .component_jobs import run_component
        source=next(r for r in ids if r["path"]==spec["source_h5ad"])
        if source["sha256"]!=spec["source_sha256"]:
            raise ValueError("来源计算对象的指纹与提交时的登记值不符")
        run_component(spec,out)
    elif action in ("qc","merge"):
        from .capture_tools import quality_tables, merge_counts
        if action=="qc":
            quality_tables(spec,out)
        else:
            merge_counts(spec,out)
    elif action in ("call","ambient"):
        for idx, lib in enumerate(spec["libraries"],1):
            folder=out/f"capture-{idx:03d}"
            if action=="call":
                data=upstream.call_droplets(lib["path"],folder,fdr=params["fdr"],lower=params["lower"],
                                            seed=params["seed"],niters=params.get("niters",10000),retain=params.get("retain"))
            else:
                data=upstream.correct_ambient(lib["path"],lib["filtered_path"],lib["clusters_tsv"],
                                              folder,rho=params.get("rho"),soup_range=params.get("soup_range",(0,100)),
                                              seed=int(params["seed"]))
                data["clusters_tsv"]=lib["clusters_tsv"]
            receipts.append(dict(data,component=action,capture=lib["id"]))
    elif action=="recluster":
        from .analysis import recluster
        recluster(spec["graph_h5ad"],out,params["resolutions"],seed=params["seed"],progress=progress)
    elif action=="build_reference":
        with step("reference"):
            engine_name = "STAR" if params["quantifier"] == "starsolo" else "Cell Ranger"
            progress(10, f"正在准备输入并使用 {engine_name} 构建索引")
            if params["quantifier"]=="starsolo":
                from .starsolo import index_assets
                receipts.append(index_assets(params["fasta"],params["gtf"],out/"reference",int(params["threads"]),int(params["memory_gb"]),
                                             preserve_gene_ids=params.get("preserve_gene_ids",False)))
            else:
                receipts.append(upstream.build_reference(params["fasta"],params["gtf"],out/"reference",name=params.get("ref_name","plant_ref"),threads=int(params["threads"]),memory_gb=int(params["memory_gb"])))
        receipts[-1]["component"]="reference"
        if spec.get("genome_source"):
            from .genome_sources import record_candidate_index
            record_candidate_index(spec["genome_source"], receipts[-1])
    else:
        for idx,lib in enumerate(spec["libraries"]):
            stage=base/"intermediate"/f"capture-{idx+1:03d}";kind=lib.get("kind","matrix")
            if action in ("read_qc","quantify") and kind!="fastq":raise ValueError("测序质检和定量动作需要 FASTQ 文库。")
            if kind=="fastq":
                if not lib.get("prefix"):raise ValueError("请核对该捕获的 FASTQ 样本名前缀。")
                dest=out if action in ("read_qc","quantify") else stage
                loc=dest/f"capture-{idx+1:03d}"
                if action=="read_qc":
                    # read_qc only needs FASTQs. Preserve actual prefix and read identities.
                    plan=upstream.plan_fastq(lib["path"],lib["prefix"],None,threads=params["threads"],validate_layout=False)
                    receipts.append(dict(upstream.read_qc(plan,loc,progress=progress),component="reads",capture=lib["id"]));continue
                if params["quantifier"]=="starsolo":
                    from .starsolo import quantify
                    if params.get("run_read_qc"):
                        plan=upstream.plan_fastq(lib["path"],lib["prefix"],None,threads=params["threads"],chemistry=params["chemistry"])
                        receipts.append(dict(upstream.read_qc(plan,loc/"read_qc",progress=progress),component="reads",capture=lib["id"]))
                    data=quantify(lib,params,loc/"quantification")
                else:
                    plan=upstream.plan_fastq(lib["path"],lib["prefix"],params["reference_dir"],include_introns=params["include_introns"],
                              chemistry=params["chemistry"],threads=params["threads"],memory_gb=params["memory_gb"])
                    if params.get("run_read_qc"):
                        receipts.append(dict(upstream.read_qc(plan,loc/"read_qc",progress=progress),component="reads",capture=lib["id"]))
                    data=upstream.run_fastq(plan,loc/"count",progress=progress,run_read_qc=False)
                receipts.append(dict(data,component="quantify",capture=lib["id"]))
                if action=="quantify":continue
                if "quantification_reference" in spec:
                    assembly = data.get("reference_identity", {}).get("reference_id") or spec["quantification_reference"]["id"]
                    if assembly and assembly != "none":
                        lib["reference_id"] = assembly
                lib.update(path=data["raw_path"],filtered_path=data["filtered_path"],kind="raw");kind="raw"
            if kind not in ("raw","fastq") and params["cell_calling"]=="emptydrops" and lib.get("raw_path"):
                lib.update(filtered_path=lib["path"],path=lib["raw_path"],kind="raw");kind="raw"
            if kind=="raw":
                raw=lib["path"];filtered=lib.get("filtered_path")
                if not filtered or params["cell_calling"]=="emptydrops":
                    if not any(b["id"]=="call" for b in workflow["blocks"]):
                        workflow=recipe(read_json(base/"request.json"),tools,requires_call=True)
                        write_json(base/"workflow.json",workflow)
                        if not workflow["ready"]:
                            raise ValueError("上游未产生候选细胞矩阵，需要安装 DropletUtils 或提供过滤矩阵")
                    data=upstream.call_droplets(raw,stage/"called",fdr=float(params.get("fdr",0.01)),lower=int(params.get("lower",100)),
                                                seed=int(params["seed"]),niters=params.get("niters",10000),retain=params.get("retain"))
                    filtered=data["filtered_path"];receipts.append(dict(data,component="call",capture=lib["id"]))
                lib.update(raw_path=raw,path=str(filtered),kind="matrix")
            if action in ("analysis","quality") and params["ambient_mode"]=="soupx":
                if not lib.get("raw_path"):raise ValueError("SoupX 需要同一次捕获的未过滤液滴矩阵。")
                clusters=lib.get("clusters_tsv") or params.get("clusters_tsv")
                if not clusters:
                    from .ambient import provisional_groups
                    clusters=provisional_groups(lib["path"],stage,int(params["seed"]))
                data=upstream.correct_ambient(lib["raw_path"],lib["path"],clusters,stage/"soupx",
                                              rho=params.get("rho") if params.get("rho") not in (None,"") else None,
                                              soup_range=params.get("soup_range",(0,100)),seed=int(params["seed"]))
                lib["corrected_path"]=str(data["corrected_path"]);receipts.append(dict(data,component="ambient",capture=lib["id"],clusters_tsv=str(clusters)))
        if action in ("analysis","quality","from_qc"):
            from .analysis import run_analysis
            run_analysis(spec,out,progress=progress)
    event("export","started")
    env={"python":sys.version,"platform":platform.platform(),"threads":{k:os.getenv(k) for k in ("OMP_NUM_THREADS","NUMBA_NUM_THREADS","OPENBLAS_NUM_THREADS")}}
    for pkg in ("scanpy","numpy","h5py","pandas","scipy","anndata","matplotlib","igraph","leidenalg","harmonypy","umap-learn","scikit-learn","pynndescent","scikit-misc","pydeseq2","statsmodels"):
        try:env[pkg]=version(pkg)
        except PackageNotFoundError:pass
    write_json(out/"execution-environment.json",env)
    shutil.copyfile(base/"request.json",out/"parameters.json")
    shutil.copyfile(base/"inputs.json",out/"inputs.json")
    shutil.copyfile(base/"workflow.json",out/"workflow.json")
    shutil.copyfile(ROOT/"backend"/"replay_run.py",out/"replay.py")
    archive_implementation(ROOT,out/"code",initial_sources)
    write_json(out/"source-versions.json",initial_sources)
    event("export","completed")
    shutil.copyfile(base/"block-events.jsonl",out/"block-events.jsonl")
    outputs=output_identities(out,base/"intermediate")
    plan=read_json(base/"workflow.json")
    manifest=concrete_manifest(base,spec,plan,receipts,ids,outputs)
    write_json(out/"task-io.json",manifest)
    outputs.append(file_id(out/"task-io.json"))
    def jsonable(item):
        if isinstance(item,Path):return str(item)
        if isinstance(item,dict):return {k:jsonable(v) for k,v in item.items()}
        if isinstance(item,(list,tuple)):return [jsonable(v) for v in item]
        return item
    write_json(out/"receipt.json",dict(status="completed",action=action,started=started,finished=timestamp(),inputs=ids,outputs=outputs,
        reference=spec["reference"].get("id"),parent_job=spec.get("parent_job"),upstream=jsonable(receipts),
        **({"quantification_reference":spec["quantification_reference"]["id"]} if "quantification_reference" in spec else {})))
    progress(99,"结果已写入并计算校验值")
if __name__=="__main__":
    directory=Path(sys.argv[1])
    try:run(directory)
    except Exception as e:
        write_json(directory/"error.json",{"type":type(e).__name__,"message":str(e),"time":timestamp()})
        traceback.print_exc();sys.exit(1)

