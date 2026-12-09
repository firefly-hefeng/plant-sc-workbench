"""Local HTTP workbench. Start with the project launcher or python app.py."""
import argparse
import json
import mimetypes
from http.server import BaseHTTPRequestHandler,ThreadingHTTPServer
from pathlib import Path
import re
import shutil
import subprocess
import sys
from urllib.parse import parse_qsl, quote, urlsplit
from backend.catalog import CHEMISTRY_LAYOUTS, DEFAULTS, discover
from backend.inspection import recommendation
from backend.native_reports import report_service
from backend.resources import gene_id_crosswalk, list_references, reference_assets
from backend.blocks import BLOCKS, recipe, single_tools
from dataclasses import asdict
from backend.upstream import capabilities
from backend.scheduler import registry_owner
from backend.ports import TASKS, SINGLE_TOOLS, WORKFLOWS, contract, module_definition
from backend import project_views, stage_inputs, stage_files, utilities
from backend import assistant, gene_axes
from backend.workspace import ROOT, Workspace, child, normalize_spec, preview_file


class WorkbenchHTTPServer(ThreadingHTTPServer):
    # Cold browser tabs open parallel connections for the tool's scripts and styles.
    request_queue_size = 64


class API:
    def __init__(self,home,max_jobs=2,reference_cache=None):
        self.store=Workspace(home,max_jobs,reference_cache)
    def get(self,path,q):
        w=self.store
        locations={"home":str(w.home),"reference_cache":str(w.reference_cache) if w.reference_cache else None}
        if path=="/api/assistant":
            return assistant.configuration_status()
        if path=="/api/health":return {"ok":True,"product":"plant-sc-workbench","version":"0.1","python":sys.executable,**locations}
        if path in ("/api/bootstrap","/api/tool-catalog"):
            refs=[{**r,"name":r["label"]+" · "+r["assembly"]} for r in list_references()]
            engines = {name: info for name, info in capabilities().items() if name != "cellranger"}
            catalog={"workflows":WORKFLOWS,"references":refs,"defaults":DEFAULTS,"tools":engines,"chemistry_layouts":CHEMISTRY_LAYOUTS,
                     "single_tools":single_tools(),"inspections":[gene_axes.TOOL],"utilities":utilities.catalog(),"reference_assets":reference_assets()}
            if path=="/api/tool-catalog":
                return catalog
            return {**catalog,"projects":w.projects(),"stage_settings_merge":True,"quantification_mex_download":True,"quantification_sample_sheet":True,"assistant":assistant.configuration_status(),
                    "reference_upload_roles":["custom_reference","comparison_gtf"],
                    "index_directory_roles":list(stage_inputs.INDEX_DIRECTORY_ROLES),
                    "blocks":[{**asdict(b),**module_definition(b.id)} for b in BLOCKS],"tasks":{k:contract(k,True) for k in TASKS},
                    "demo_reference":"ath-tair10-62","demo_project_path":str(ROOT/"workspace"/"花分生组织示例"),
                    "demo_path":str(ROOT/"examples"/"GSM5320262.h5ad"),**locations}
        if path=="/api/project":
            project = w.project(q["project"])
            location = Path(project["path"])
            try:
                project["storage"] = {"drive": location.drive, "free_bytes": shutil.disk_usage(location).free}
            except OSError:
                project["storage"] = None
            return project
        if path=="/api/projects":return {"projects":w.projects()}
        if path=="/api/queue":return w.queue.status()
        if path=="/api/jobs":return {"jobs":w.jobs(q["project"])}
        if re.fullmatch(r"/api/jobs/[a-z0-9]+",path):return w.job(path.split("/")[-1])
        if path=="/api/stage-files":return stage_files.list_files(w,q["project"],q["job"],int(q["step"]))
        if path=="/api/files":return w.files(q)
        if path=="/api/preview":return preview_file(w.locate(q)[1])
        if path=="/api/plots":return project_views.plots(w,q["project"],q["job"])
        if path=="/api/task-io":return project_views.task_io(w,q["project"],q["job"])
        if path=="/api/run-summary":
            j=w.job(q["job"])
            if j["state"]!="succeeded" or j["project"]!=q["project"]:
                raise ValueError("请选择当前项目已完成的任务。")
            p=w.project(q["project"])
            return json.loads((child(p["path"],j["output"])/"summary.json").read_text(encoding="utf-8"))
        if path=="/api/embedding":
            from backend.plots import embedding_table
            j=w.job(q["job"])
            if j["state"]!="succeeded" or j["project"]!=q["project"]:raise ValueError("请选择本项目已完成的聚类任务。")
            p=w.project(q["project"]);return embedding_table(child(p["path"],j["output"])/"cells.tsv")
        raise KeyError("接口不存在。")
    def post(self,path,b):
        if path=="/api/assistant":
            return assistant.ask(b)
        if path.startswith("/api/utility/"):
            return utilities.execute(path.removeprefix("/api/utility/"),b)
        if path in ("/api/tool-plan","/api/tool-jobs"):
            b={**b,"single_tool":True}
            action=b.get("action")
            if action not in SINGLE_TOOLS:
                raise ValueError("请选择一项独立工具")
            single_settings={"quantify":{"run_read_qc":False}, "pca":{"integration":"none"}, "qc":{"doublet_mode":"off"}}
            if action in single_settings:
                b={**b,"params":{**b.get("params",{}),**single_settings[action]}}
            if action=="qc" and b.get("libraries"):
                b={**b,"libraries":[{**lib,"params":{**lib.get("params",{}),"doublet_mode":"off"}} for lib in b["libraries"]]}
            spec=self.store.prepare(b)[1]
            plan=recipe(spec,capabilities())
            if action == "quantify" and spec["params"].get("gene_id_map_sha256"):
                plan["gene_id_map_sha256"] = spec["params"]["gene_id_map_sha256"]
                b["params"] = {**b["params"], "gene_id_map_sha256": plan["gene_id_map_sha256"]}
            plan["blocks"]=[block for block in plan["blocks"] if block["id"]==SINGLE_TOOLS[action]]
            if (action=="read_qc" or (action=="quantify" and spec["params"]["quantifier"]=="cellranger")) and plan["ready"]:
                from backend.upstream import plan_fastq
                for lib in spec["libraries"]:
                    params=spec["params"]
                    try:
                        plan_fastq(lib["path"],lib["prefix"],params.get("reference_dir") if
                                   action=="quantify" and params["quantifier"]=="cellranger" else None,
                                   chemistry=params["chemistry"],validate_layout=action=="quantify")
                    except (OSError,ValueError) as error:
                        plan["blocks"][0]["issues"].append(f"{lib['id']} · {error}")
                        plan["blocks"][0]["state"]="blocked"
                        plan["ready"]=False
            if path=="/api/tool-plan":
                return plan
            if not plan["ready"]:
                raise ValueError("；".join(issue for block in plan["blocks"] for issue in block["issues"]))
            return self.store.submit(b)
        if path=="/api/stage-source":
            self.store.project(b["project"])
            return stage_inputs.describe(b["path"],b["role"],b.get("module"),b.get("params"))
        if path=="/api/stage-settings":
            return stage_inputs.save_settings(self.store,b)
        if path=="/api/projects":return self.store.create_project(b["name"],b.get("path"))
        if path=="/api/project-report":
            from backend.project_report import write_report
            return write_report(self.store,b)
        if path=="/api/files/mkdir":return project_views.make_dir(self.store,b)
        if path=="/api/files/copy":return project_views.copy_file(self.store,b)
        if path=="/api/files/reveal":return project_views.reveal(self.store,b)
        if path=="/api/project-inputs":
            proj=self.store.project(b["project"]);normalize_spec(b)
            with self.store.connect() as db:
                db.execute("UPDATE projects SET last_spec=? WHERE id=?",(json.dumps(b,ensure_ascii=False),proj["id"]))
            return self.store.project(proj["id"])
        if path=="/api/discover":
            libs=discover(b["path"])
            for lib in libs:
                if Path(lib["path"]).resolve()==(ROOT/"examples"/"GSM5320262.h5ad").resolve():
                    lib.update(modality="snRNA",species="Arabidopsis thaliana",organ="花分生组织")
            try:ref=recommendation(libs)
            except (KeyError,ValueError,OSError,TypeError):ref=None
            return {"libraries":libs,"recommendation":ref,"recommended_reference":ref["id"] if ref else None}
        if path=="/api/compare-gene-ids":
            spec=normalize_spec({"action":"qc", "libraries":b.get("libraries"), "single_tool":True}, bind_qc_candidates=False)
            return gene_axes.compare(spec["libraries"], b.get("annotation_id"), b.get("comparison_gtf"))
        if path=="/api/reference-coverage":
            from backend.inspection import inspect_reference_coverage
            spec=normalize_spec({**b,"action":"qc"})
            return inspect_reference_coverage(spec["libraries"],spec["reference"])
        if path=="/api/qc-preview":
            from backend.analysis import preview_qc
            spec=normalize_spec(b)
            for lib in spec["libraries"]:
                if lib.get("kind")=="raw" and lib.get("filtered_path"):
                    lib.update(path=lib["filtered_path"],kind="matrix")
            return preview_qc(spec)
        if path=="/api/recipe":
            spec=self.store.prepare(b)[1] if b.get("project") else normalize_spec(b)
            return recipe(spec,capabilities())
        if path=="/api/jobs":return self.store.submit(b)
        if re.fullmatch(r"/api/jobs/[a-z0-9]+/cancel",path):
            return self.store.cancel(path.split("/")[3])
        if path=="/api/pick":
            if b.get("kind") not in ("file","directory"):raise ValueError("未知选择器类型。")
            # Tk dialogs live in an independent main thread of a short-lived helper.
            p=subprocess.run([sys.executable,str(ROOT/"backend"/"picker.py"),b["kind"]],capture_output=True,timeout=180)
            if p.returncode:raise ValueError("系统文件选择器不可用，请粘贴本地完整路径。")
            return {"path":p.stdout.decode("utf-8").strip()}
        raise KeyError("接口不存在。")
class Handler(BaseHTTPRequestHandler):
    def json(self,code,obj):
        b=json.dumps(obj,ensure_ascii=False,allow_nan=False).encode("utf-8")
        self.send_response(code);self.send_header("Content-Type","application/json; charset=utf-8")
        self.send_header("Cache-Control","no-store");self.send_header("X-Content-Type-Options","nosniff")
        self.send_header("Content-Length",str(len(b)));self.end_headers();self.wfile.write(b)
    def serve_file(self,p,data=False,download=False):
        if not p.is_file():raise FileNotFoundError("找不到文件。")
        self.send_response(200)
        mime=mimetypes.guess_type(str(p))[0] or "application/octet-stream"
        if p.suffix==".js":mime="text/javascript"
        self.send_header("Content-Type",mime+("; charset=utf-8" if mime.startswith("text/") else ""))
        if data:
            self.send_header("Content-Security-Policy","sandbox; default-src 'none'; img-src 'self' data:; style-src 'unsafe-inline'")
            self.send_header("Content-Disposition",("attachment" if download else "inline")+"; filename*=UTF-8''"+quote(p.name))
        self.send_header("X-Content-Type-Options","nosniff");self.send_header("Content-Length",str(p.stat().st_size));self.end_headers()
        with p.open("rb") as f:shutil.copyfileobj(f,self.wfile,128*1024)
    def dispatch(self,post):
        try:
            host=self.headers.get("Host","").split(":")[0].lower()
            if host not in ("localhost","127.0.0.1"):return self.json(403,{"error":"仅限本机工作台访问。"})
            parsed=urlsplit(self.path);path=parsed.path;q=dict(parse_qsl(parsed.query,keep_blank_values=True))
            if post:
                origin=self.headers.get("Origin")
                if origin and urlsplit(origin).netloc.lower()!=self.headers.get("Host","").lower():return self.json(403,{"error":"页面来源不匹配。"})
                length=int(self.headers.get("Content-Length","0"))
                if path=="/api/stage-upload":
                    if self.headers.get_content_type()!="application/octet-stream":raise ValueError("请选择二进制文件批次")
                    return self.json(200,stage_inputs.receive(self.server.api.store,q,self.rfile,length))
                if not 0<length<=1500000 or self.headers.get_content_type()!="application/json":return self.json(400,{"error":"需要 JSON 请求。"})
                return self.json(200,self.server.api.post(path,json.loads(self.rfile.read(length))))
            if path=="/api/native-preview":return self.json(200,self.server.reports.document(self.server.api.store.locate(q)[1]))
            if path=="/api/gene-id-crosswalk":
                if len(parse_qsl(parsed.query,keep_blank_values=True))!=1 or not q.get("id"):
                    return self.json(400,{"error":"请提供登记的基因编号对照 ID。"})
                try:
                    crosswalk,content=gene_id_crosswalk(q["id"])
                except KeyError:
                    return self.json(404,{"error":"未登记的基因编号对照 ID。"})
                except (OSError,ValueError) as error:
                    return self.json(503,{"error":str(error)})
                self.send_response(200)
                self.send_header("Content-Type","application/gzip")
                self.send_header("Content-Disposition","attachment; filename*=UTF-8''"+quote(crosswalk["file"]))
                self.send_header("Cache-Control","no-store")
                self.send_header("X-Content-Type-Options","nosniff")
                self.send_header("Content-Length",str(len(content)))
                self.end_headers()
                self.wfile.write(content)
                return
            if path=="/api/quantification-sample-sheet":
                from backend.mex_download import sample_sheet
                data=sample_sheet(self.server.api.store,q["project"],q["job"])
                name=quote(q["job"]+"-libraries.tsv",safe="")
                self.send_response(200)
                self.send_header("Content-Type","text/tab-separated-values; charset=utf-8")
                self.send_header("Content-Disposition","attachment; filename*=UTF-8''"+name)
                self.send_header("X-Content-Type-Options","nosniff")
                self.send_header("Cache-Control","no-store")
                self.send_header("Content-Length",str(len(data)))
                self.end_headers()
                self.wfile.write(data)
                return
            if path=="/api/project-export":
                from backend.project_export import prepare_export, write_export
                prepared=prepare_export(self.server.api.store,q["project"])
                self.send_response(200)
                self.send_header("Content-Type","application/zip")
                self.send_header("Content-Disposition","attachment; filename*=UTF-8''"+quote(prepared["filename"],safe=""))
                self.send_header("Cache-Control","no-store")
                self.send_header("X-Content-Type-Options","nosniff")
                self.send_header("Connection","close")
                self.close_connection=True
                self.end_headers()
                try:
                    write_export(self.wfile,prepared)
                except (OSError,ValueError):
                    # Once ZIP headers are committed, an inconsistent source ends the transfer.
                    self.close_connection=True
                return
            if path=="/api/quantification-mex":
                from backend.mex_download import open_bundle, write_bundle
                with open_bundle(self.server.api.store,q["project"],q["job"],q["capture"],q["port"]) as (name,members):
                    self.send_response(200)
                    self.send_header("Content-Type","application/zip")
                    self.send_header("Content-Disposition","attachment; filename*=UTF-8''"+quote(name,safe=""))
                    self.send_header("Cache-Control","no-store")
                    self.send_header("X-Content-Type-Options","nosniff")
                    self.send_header("Connection","close")
                    self.close_connection=True
                    self.end_headers()
                    try:
                        write_bundle(self.wfile,members)
                    except OSError:
                        # The HTTP headers are committed. End an interrupted transfer on this connection.
                        self.close_connection=True
                return
            if path=="/api/file":return self.serve_file(self.server.api.store.locate(q)[1],True,q.get("download")=="1")
            if path.startswith("/api/"):return self.json(200,self.server.api.get(path,q))
            if path in ("/files","/plots","/jobs","/panes","/report"):return self.serve_file(ROOT/"web"/"index.html")
            return self.serve_file(child(ROOT/"web",path.lstrip("/") or "index.html"))
        except (BrokenPipeError,ConnectionResetError,ConnectionAbortedError):pass
        except assistant.AssistantError as e:self.json(e.status,{"error":str(e)})
        except stage_inputs.SettingsConflict as e:self.json(409,{"error":str(e)})
        except FileNotFoundError as e:self.json(404,{"error":str(e)})
        except (ValueError,KeyError,TypeError,PermissionError,OSError) as e:self.json(400,{"error":str(e)})
        except Exception as e:
            import traceback
            traceback.print_exc();self.json(500,{"error":str(e)})
    def do_GET(self):self.dispatch(False)
    def do_POST(self):self.dispatch(True)
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--port",type=int,default=8876)
    p.add_argument("--home",default=str(ROOT/"workspace"))
    p.add_argument("--reference-cache", help="共享公开基因组压缩原件的目录，可使用独立数据盘")
    p.add_argument("--max-jobs",type=int,default=2)
    args=p.parse_args()
    with registry_owner(args.home), WorkbenchHTTPServer(("127.0.0.1",args.port),Handler) as server:
        server.api=API(args.home,args.max_jobs,args.reference_cache)
        print(f"植物单细胞工作台 http://127.0.0.1:{server.server_port}",flush=True)
        with report_service(server.server_port) as server.reports:
            try:server.serve_forever()
            except KeyboardInterrupt:pass
            finally:
                for jid in server.api.store.queue.stop():server.api.store.cancel(jid)
if __name__=="__main__":main()

