"""Replay a result with its checked implementation. Usage: replay.py NEW_DIRECTORY [--from RESULT]."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

def read(path):
    return json.loads(path.read_text(encoding="utf-8"))

def matches(file,digest):
    if not file.is_file():
        return False
    with file.open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()==digest

def output_location(record,results):
    """Map a receipt output to a stable results/intermediate key and its local file."""
    recorded=Path(record["path"])
    bases=((results,"results"),(results.parent/"intermediate","intermediate"))
    for base,label in bases:
        try:
            relative=recorded.resolve().relative_to(base.resolve())
            return f"{label}/{relative.as_posix()}",base/relative
        except ValueError:
            pass
    # A results directory may have been copied away from its recorded location.
    parts=recorded.parts
    for label in ("results","intermediate"):
        if label in parts:
            index=len(parts)-1-parts[::-1].index(label)
            relative=Path(*parts[index+1:])
            base=results if label=="results" else results.parent/"intermediate"
            return f"{label}/{relative.as_posix()}",base/relative
    raise ValueError("无法定位签收产物："+str(recorded))


def output_inventory(results):
    inventory={}
    for record in read(results/"receipt.json").get("outputs",[]):
        key,path=output_location(record,results)
        if key in inventory:
            raise ValueError("签收产物路径重复："+key)
        inventory[key]=path
    return inventory


def output_identity(path):
    if path is None or not path.is_file():
        return {"bytes":None,"sha256":None}
    with path.open("rb") as stream:
        digest=hashlib.file_digest(stream,"sha256").hexdigest()
    return {"bytes":path.stat().st_size,"sha256":digest}


def core_scientific_output(key):
    return key.lower().endswith((".tsv",".csv",".tsv.gz",".csv.gz",".h5ad",".png"))


def compare_replay(original,replay):
    """Compare receipt-listed outputs and write a report beside the replay results."""
    original=Path(original).resolve()
    replay=Path(replay).resolve()
    originals=output_inventory(original)
    replays=output_inventory(replay/"results")
    artifacts=[]
    for key in sorted(set(originals)|set(replays)):
        original_path=originals.get(key)
        replay_path=replays.get(key)
        original_id=output_identity(original_path)
        replay_id=output_identity(replay_path)
        core=core_scientific_output(key)
        if original_path is None:
            conclusion="missing_original"
        elif replay_path is None:
            conclusion="missing_replay"
        elif original_id["sha256"] is None:
            conclusion="original_file_missing"
        elif replay_id["sha256"] is None:
            conclusion="replay_file_missing"
        elif original_id==replay_id:
            conclusion="byte_identical"
        elif key.lower().endswith(".svg"):
            conclusion="nondeterministic_metadata_or_ids"
        else:
            conclusion="byte_different"
        artifacts.append({
            "artifact":key,
            "original_path":str(original_path) if original_path is not None else None,
            "replay_path":str(replay_path) if replay_path is not None else None,
            "original_bytes":original_id["bytes"],
            "replay_bytes":replay_id["bytes"],
            "original_sha256":original_id["sha256"],
            "replay_sha256":replay_id["sha256"],
            "comparison_method":"bytes_and_sha256",
            "core_scientific_output":core,
            "conclusion":conclusion,
        })
    core=[row for row in artifacts if row["core_scientific_output"]]
    report={
        "schema":"plant-replay-comparison/1",
        "original_receipt":str(original/"receipt.json"),
        "replay_receipt":str(replay/"results"/"receipt.json"),
        "comparison_scope":"receipt.outputs; receipts and this report are listed under uncompared",
        "core_scientific_outputs_identical":all(row["conclusion"]=="byte_identical" for row in core) if core else None,
        "all_outputs_byte_identical":bool(artifacts) and all(row["conclusion"]=="byte_identical" for row in artifacts),
        "core_scientific_output_count":len(core),
        "artifact_count":len(artifacts),
        "artifacts":artifacts,
        "uncompared":[
            {"artifact":"results/receipt.json","original_path":str(original/"receipt.json"),
             "replay_path":str(replay/"results"/"receipt.json"),"reason":"run-specific timestamps and paths"},
            {"artifact":"replay-comparison.json","original_path":None,
             "replay_path":str(replay/"replay-comparison.json"),"reason":"comparison report generated after replay"},
        ],
        "svg_note":"SVG byte differences are reported as nondeterministic_metadata_or_ids; scientific equivalence is not inferred.",
    }
    (replay/"replay-comparison.json").write_text(json.dumps(report,ensure_ascii=False,indent=2)+"\n",encoding="utf-8")
    return report


def code_path(root,filename):
    return root/("resources/r" if filename.suffix==".R" else "backend")/filename.name

def archived_engine(here,root,dest,sources):
    engine=dest/"engine"
    (engine/"backend").mkdir(parents=True)
    shutil.copytree(root/"resources",engine/"resources")
    for entry in sources:
        filename=Path(entry["path"])
        archived=here/"code"/filename.name
        if not matches(archived,entry["sha256"]):
            raise ValueError("未找到与记录一致的归档组件："+filename.name)
        shutil.copyfile(archived,code_path(engine,filename))
    for stage in read(here/"receipt.json").get("upstream",[]):
        if "r_script_sha256" in stage:
            name="soupx.R" if "rho_mode" in stage else "emptydrops.R"
            if not matches(engine/"resources/r"/name,stage["r_script_sha256"]):
                raise ValueError("原运行所用的 R 组件版本无法还原："+name)
    # The historical Python implementation uses the runtime next to its source.
    # Keep external scientific runtimes in their original installation.
    runtime=(root/".runtime").resolve()
    if runtime.is_dir():
        alias=engine/".runtime"
        if os.name=="nt":
            env=dict(os.environ,PLANT_REPLAY_ALIAS=str(alias),PLANT_REPLAY_RUNTIME=str(runtime))
            subprocess.run(["powershell.exe","-NoProfile","-Command",
                            "New-Item -ItemType Junction -Path $env:PLANT_REPLAY_ALIAS -Target $env:PLANT_REPLAY_RUNTIME -ErrorAction Stop | Out-Null"],env=env,check=True)
        else:
            alias.symlink_to(runtime,target_is_directory=True)
        if not alias.samefile(runtime):
            raise ValueError("计算环境路径不一致")
    return engine

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination",type=Path)
    parser.add_argument("--from",dest="result",type=Path,default=Path(__file__).resolve().parent)
    args=parser.parse_args()
    here=args.result.resolve()
    sources=read(here/"source-versions.json")
    root=Path(os.environ.get("PLANT_WORKBENCH_ROOT",Path(sources[0]["path"]).parents[1])).resolve()
    request = read(here/"parameters.json")
    params = request.get("params", {})
    archived_map = None
    for entry in read(here/"inputs.json"):
        if not matches(Path(entry["path"]),entry["sha256"]):
            if (entry["path"] == params.get("gene_id_map") and entry["sha256"] == params.get("gene_id_map_sha256")):
                archived_map = next((p for p in sorted(here.glob("capture-*/quantification/original-gene-ids/gene-id-map.json"))
                                     if matches(p, entry["sha256"])), None)
                if archived_map is not None:
                    continue
            raise ValueError("输入文件版本已变化："+entry["path"])
    dest=args.destination.resolve()
    dest.mkdir(parents=True,exist_ok=False)
    current=all(matches(code_path(root,Path(e["path"])),e["sha256"]) for e in sources)
    execution_root=root if current else archived_engine(here,root,dest,sources)
    if archived_map is None:
        shutil.copyfile(here/"parameters.json",dest/"request.json")
    else:
        params["gene_id_map"] = str(archived_map)
        (dest/"request.json").write_text(json.dumps(request, ensure_ascii=False, indent=2), encoding="utf8")
    target_env=os.environ.copy()
    limits=read(here/"execution-environment.json").get("threads",{})
    target_env.update({k:v for k,v in limits.items() if v})
    subprocess.run([sys.executable,"-m","backend.worker",str(dest)],cwd=execution_root,env=target_env,check=True)
    compare_replay(here,dest)
if __name__=="__main__":main()
