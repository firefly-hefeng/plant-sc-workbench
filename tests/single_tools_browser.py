"""Exercise the tool catalog and the independent QC and merge interfaces in Edge."""
from datetime import datetime
import argparse
import csv
import json
import os
from pathlib import Path
import subprocess
import sys
from time import monotonic, sleep
from urllib.parse import urlsplit, parse_qs
from urllib.request import Request, urlopen

try:
    from playwright.sync_api import sync_playwright
except ImportError:
    sys.path.append(str(Path(sys.base_prefix) / "Lib/site-packages"))
    from playwright.sync_api import sync_playwright

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))


def read(url):
    with urlopen(url) as response:
        return json.load(response)


def wait_job(base, job):
    deadline = monotonic() + 180
    while monotonic() < deadline:
        status = read(base + "/api/jobs/" + job)
        if status["state"] not in ("running", "queued"):
            assert status["state"] == "succeeded", status
            return status
        sleep(1)
    raise TimeoutError(job)


def submit(page, action, base):
    with page.expect_response(lambda r: r.url.endswith("/api/tool-jobs")) as event:
        page.locator(f'[data-act="job-{action}"]').click()
    response = event.value
    assert response.ok, response.text()
    job = response.json()["id"]
    return wait_job(base, job)


def run_file_tool(page, action, values):
    page.locator('#workflowNav [data-flow="qc"]').click()
    page.locator(f'#workflowNav [data-tool="{action}"]').click()
    for key, value in values.items():
        field = page.locator(f'[data-utility-param="{key}"]')
        if field.evaluate("el=>el.tagName==='SELECT'"):
            field.select_option(value)
        else:
            field.fill(str(value))
    with page.expect_response(lambda r: r.url.endswith("/api/utility/" + action)) as event:
        page.locator('[data-act="utility-run"]').click()
    response = event.value
    assert response.ok, response.text()
    page.locator('[data-act="utility-folder"]').wait_for()
    return response.json()


def check_utilities(page, project_root, merged):
    import anndata
    from scipy.sparse import csr_matrix
    source = project_root / merged["output"] / "component.h5ad"
    data = run_file_tool(page, "split_captures", {"external_h5ad": source, "capture_key":"capture"})
    original = anndata.read_h5ad(source)
    assert len(data["libraries"]) == original.obs.capture.nunique()
    total = 0
    for lib in data["libraries"]:
        part = anndata.read_h5ad(lib["path"])
        expected = original[original.obs.capture.astype(str).eq(lib["id"])]
        assert part.var_names.equals(original.var_names) and part.obs_names.equals(expected.obs_names)
        assert (csr_matrix(part.X) - csr_matrix(expected.X)).count_nonzero() == 0
        total += part.n_obs
    assert total == original.n_obs
    assert json.loads((Path(data["libraries"][0]["path"]).parent/"libraries.json").read_bytes()) == data["libraries"]
    result = {"split":{"cells":total,"genes":original.n_vars,"libraries":data["libraries"],"integer_differences":0}}
    return result


def check_quantification(page, base, project_root, source):
    page.locator('#workflowNav [data-flow="reads"]').click()
    page.locator('#workflowNav [data-tool="quantify"]').click()
    page.locator(".stage-path summary").click()
    page.locator("#stagePath-reads").fill(str(source))
    page.locator('[data-act="stage-path"]').click()
    page.locator("[data-stage-lib]:checked").wait_for()
    page.locator(".accordion").filter(has=page.locator("#referenceSelect")).locator("summary").click()
    page.locator("#referenceSelect").select_option("ath-tair10-62")
    page.locator('[data-param="chemistry"]').select_option("SC3Pv3_10")
    job = submit(page, "quantify", base)
    folder = project_root / job["output"]
    spec = json.loads((folder.parent/"request.json").read_bytes())
    receipt = json.loads((folder/"receipt.json").read_bytes())
    assert spec["params"]["run_read_qc"] is False
    assert [e["component"] for e in receipt["upstream"]] == ["quantify"]
    log = next(folder.rglob("Log.final.out"))
    assert any("Number of input reads" in line and line.split("|")[-1].strip()=="1000000"
               for line in log.read_text("utf8").splitlines())
    return {"job":job["id"],"log":str(log),"read_pairs":1000000,"quantify":1,"read_qc":0}


def check_catalog(page, base, project, folder):
    catalog = read(base + "/api/tool-catalog")
    tools = catalog["single_tools"] + catalog["inspections"] + [{**u, "ports": u} for u in catalog["utilities"]]
    workflows = catalog["workflows"]
    ids = [flow["id"] for flow in workflows]
    assert ids == ["reads", "qc", "matrix", "structure", "identity", "comparison", "dynamics"]
    page.goto(f"{base}/?project={project}")
    page.locator("#serverDot.ready").wait_for()
    assert page.locator('main [data-flow]').evaluate_all("links=>links.map(a=>a.dataset.flow)") == ids
    assert page.locator('#workflowNav [data-flow]').evaluate_all("links=>links.map(a=>a.dataset.flow)") == ids
    assert page.locator('.flow-tile strong').all_inner_texts() == ["原始读段与定量", "质量控制与清洗", "矩阵对齐与合并", "降维与聚类", "细胞身份与标记", "样本比较与功能富集", "轨迹与细胞通讯"]
    page.screenshot(path=folder / "catalog.png", full_page=True)
    checks = {}
    for flow in workflows:
        page.locator('[data-view="catalog"]').click()
        page.locator(f'main [data-flow="{flow["id"]}"]').click()
        assert page.locator("h1").inner_text() == flow["title"]
        if flow["id"] == "qc":
            prep = page.get_by_role("heading", name="矩阵输入与准备").locator("..")
            assert prep.locator("[data-tool]").evaluate_all("a=>a.map(t=>t.dataset.tool)") == ["qc","compare_gene_ids","split_captures"]
            page.screenshot(path=folder / "qc-flow.png")
        assert parse_qs(urlsplit(page.url).query) == {"project":[project], "flow":[flow["id"]]}
        for selector in ("main a.tool-tile", "#workflowNav a[data-tool]"):
            links = page.locator(selector).evaluate_all("links=>links.map(a=>[a.dataset.tool,a.href])")
            assert [action for action, _ in links] == flow["actions"]
            for action, url in links:
                assert urlsplit(url).path == "/" and parse_qs(urlsplit(url).query) == {"project": [project], "tool": [action]}
        for action in flow["actions"]:
            tool = next(t for t in tools if t["action"] == action)
            page.locator(f'#workflowNav [data-tool="{action}"]').click()
            assert page.locator("h1").inner_text() == tool["title"]
            assert page.locator('#crumbParent a').inner_text() == flow["title"]
            for side, ports in enumerate((tool["ports"]["inputs"], tool["ports"]["outputs"])):
                actual = page.locator(".tool-signature section").nth(side).locator("li strong").all_text_contents()
                assert actual == [port["label"] for port in ports], (action, actual)
            control = {"compare_gene_ids":"compare-gene-ids", "split_captures":"utility-run"}.get(action, "job-"+action)
            assert page.locator('[data-act^="job-"],[data-act="utility-run"],[data-act="compare-gene-ids"]').count() == 1
            assert page.locator(f'[data-act="{control}"]').count() == 1
            if action in ("build_reference","quantify"):
                assert page.locator('[data-param="quantifier"] option').evaluate_all("opts=>opts.map(o=>o.value)") == ["starsolo"]
            assert action not in checks
            checks[action] = {"flow": flow["id"], "inputs": len(tool["ports"]["inputs"]), "outputs": len(tool["ports"]["outputs"])}
    assert set(checks) == {tool["action"] for tool in tools}
    return checks


def check_links(page, base, project):
    routes = {}
    for route, view, action in [
        ("flow=matrix","flow",None), ("flow=qc","flow",None),
        ("tool=split_captures","work","split_captures"), ("tool=compare_gene_ids","work","compare_gene_ids"),
        ("tool=merge","work","merge"), ("tool=graph","work","graph"),
        ("step=1","work","quantify"), ("step=2","work","qc"), ("step=3","catalog",None),
        ("step=4","work","graph"), ("step=5","catalog",None),
    ]:
        page.goto(f"{base}/?project={project}&{route}")
        page.locator("#serverDot.ready").wait_for()
        active = page.locator('#workflowNav [data-tool][aria-current="page"]')
        if action:
            assert active.get_attribute("data-tool") == action
        elif view == "flow":
            assert page.locator('#workflowNav [data-flow][aria-current="page"]').get_attribute("data-flow") == route.split("=")[1]
        else:
            assert page.locator(".flow-tile").count() == 7
        routes[route] = page.locator("main h1").inner_text()
    return routes


def check_doublet_handoff(page, base, project_root, merged, folder):
    import pandas as pd

    page.locator('#workflowNav [data-flow="qc"]').click()
    page.locator('#workflowNav [data-tool="doublets"]').click()
    page.locator('[data-act="choose-upstream"]').click()
    page.locator("#handoffSource").select_option(merged["id"])
    page.locator(f'#handoffItems [data-source-job="{merged["id"]}"]').click()
    page.wait_for_function("id=>document.querySelector('#componentParent')?.value===id", arg=merged["id"])
    scored = submit(page, "doublets", base)
    score_path = project_root / scored["output"] / "doublets.tsv"
    scores = pd.read_csv(score_path, sep="\t", dtype={"barcode":str})
    page.wait_for_function("id=>S.jobs.some(j=>j.id===id&&j.state==='succeeded')",arg=scored["id"])
    page.locator('#workflowNav [data-flow="matrix"]').click()
    page.locator('#workflowNav [data-tool="merge"]').click()
    original = pd.read_csv(project_root / merged["output"] / "qc_cells.tsv",sep="\t",dtype={"barcode":str}).set_index("barcode")
    called = scores.set_index("barcode")["doublet_call"].reindex(original.index)
    review = {}
    for policy in ["report","remove"]:
        page.locator('.stage-lib:has([data-stage-lib]:checked) [data-act="edit-lib"]').click()
        field = page.locator('#libForm [name="doublet_policy"]')
        assert field.input_value() == "report"
        if policy == "report":
            field.select_option("remove")
            page.locator('#libForm [type="submit"]').click()
            page.get_by_role("alert").filter(has_text="需先选择本捕获的双细胞评分表").wait_for()
            field.select_option("report")
            page.locator("#libDoubletsJob").select_option(label=page.locator("#libDoubletsJob option").filter(has_text=scored["id"]).inner_text())
            assert Path(page.locator("#libDoublets").input_value()).resolve() == score_path
            assert page.locator("#libErr").inner_text() == "" and page.locator("#libDoublets").get_attribute("aria-invalid") is None
            page.screenshot(path=folder / "merge-doublet-binding.png")
        else:
            assert Path(page.locator("#libDoublets").input_value()).resolve() == score_path
            field.select_option(policy)
        page.locator('#libForm [type="submit"]').click()
        page.locator("#libForm").wait_for(state="hidden")
        assert "doublets.tsv" in page.locator("#stageInputList").text_content()
        job = submit(page, "merge", base)
        output = project_root / job["output"]
        lib = json.loads((output.parent / "request.json").read_bytes())["libraries"][0]
        assert lib["doublet_policy"] == policy and Path(lib["doublets_tsv"]).resolve() == score_path
        assert Path(lib["qc_tsv"]).is_file()
        table = pd.read_csv(output / "qc_cells.tsv",sep="\t",dtype={"barcode":str}).set_index("barcode")
        expected = original.retained if policy == "report" else original.retained & ~called.eq("predicted_doublet")
        assert table.index.equals(original.index) and table.retained.equals(expected)
        assert table.external_doublet_call.fillna("").equals(called.fillna(""))
        review[policy] = {"job":job["id"],"retained":int(expected.sum()),"doublets_tsv":lib["doublets_tsv"],
                          "qc_tsv":lib["qc_tsv"],"doublet_policy":lib["doublet_policy"]}
    return {"scoring_job":scored["id"],"scoring_parent":merged["id"],"calls":scores.doublet_call.value_counts().to_dict(),
            "original_barcodes":len(original),"merges":review}


def check_sample_sheet(page, base, project_root, review):
    prior = project_root / "runs" / review["merges"]["remove"]["job"] / "request.json"
    library = json.loads(prior.read_bytes())["libraries"][0]
    sheet = project_root / "doublet-review.tsv"
    with sheet.open("x",encoding="utf8",newline="") as handle:
        writer = csv.DictWriter(handle,fieldnames=["id","path","qc_tsv","doublets_tsv","doublet_policy"],delimiter="\t")
        writer.writeheader()
        writer.writerow({"id":library["id"],"doublet_policy":"remove",
                         **{key:os.path.relpath(library[key],project_root) for key in ("path","qc_tsv","doublets_tsv")}})
    page.locator('main [data-act="new-project"]').click()
    page.locator("#newName").fill("合并评分样本表复测")
    page.locator('#projectForm [type="submit"]').click()
    page.locator("#projectForm").wait_for(state="hidden")
    page.wait_for_function("()=>document.querySelector('#projectName')?.textContent==='合并评分样本表复测'")
    binding = page.locator("#workSettings .stage-input")
    binding.locator(".stage-path summary").click()
    binding.locator("#stagePath-counts").fill(str(sheet))
    binding.locator('[data-act="stage-path"]').click()
    binding.locator("[data-stage-lib]:checked").wait_for()
    page.locator('[data-act="edit-lib"]').click()
    assert page.locator('[name="doublet_policy"]').input_value() == "remove"
    assert Path(page.locator("#libDoublets").input_value()).resolve() == Path(library["doublets_tsv"]).resolve()
    page.locator('#libForm [data-act="close"]').click()
    done = submit(page, "merge", base)
    project_id = parse_qs(urlsplit(page.url).query)["project"][0]
    new_project = read(f"{base}/api/project?project={project_id}")
    output = Path(new_project["path"]) / done["output"]
    received = json.loads((output.parent/"request.json").read_bytes())["libraries"][0]
    assert received["doublet_policy"] == "remove"
    assert all(Path(received[key]).resolve() == Path(library[key]).resolve() for key in ("path","qc_tsv","doublets_tsv"))
    retained = json.loads((output/"summary.json").read_bytes())["retained_cells"]
    assert retained == review["merges"]["remove"]["retained"]
    return {"sheet":str(sheet),"project":project_id,"job":done["id"],"retained":retained}


def exercise(base, project, project_root, folder, args):
    errors = []
    with sync_playwright() as pw:
        browser = pw.chromium.launch(channel="msedge")
        page = browser.new_page(viewport={"width": 1440, "height": 936})
        page.on("pageerror", lambda error: errors.append(str(error)))
        checks = check_catalog(page, base, project, folder)
        routes = check_links(page, base, project)
        page.locator('main [data-flow="qc"]').click()
        entry = page.get_by_role("link", name="输入已有矩阵做质控")
        entry.focus()
        page.keyboard.press("Enter")
        assert page.locator("#content").evaluate("e=>document.activeElement===e")
        binding = page.locator("#workSettings .stage-input")
        assert binding.get_by_role("heading").inner_text() == "绑定已有矩阵"
        for action in ["compare_gene_ids","split_captures"]:
            binding.locator(f'[data-tool="{action}"]').click()
            assert page.locator('#workflowNav [aria-current="page"]').get_attribute("data-tool") == action
            page.go_back()
            binding.wait_for()
        binding.locator(".stage-path summary").click()
        binding.locator("#stagePath-counts").fill(str(ROOT / "examples/GSM5320262.h5ad"))
        binding.locator('[data-act="stage-path"]').click()
        page.locator("[data-stage-lib]:checked").wait_for()
        page.screenshot(path=folder / "qc-binding.png")
        # Revising a valid control to an invalid value must never submit the old threshold.
        threshold = page.locator('[data-param="min_counts"]')
        default = threshold.input_value()
        attempts = []
        def watch_threshold(request):
            if request.url.endswith(("/api/tool-plan", "/api/tool-jobs", "/api/qc-preview")):
                attempts.append(request.url)
        page.on("request", watch_threshold)
        threshold.fill("-1")
        page.locator('[data-act="job-qc"]').click()
        page.locator('[data-act="qc-preview"]').click()
        assert threshold.input_value() == "-1" and threshold.get_attribute("aria-invalid") == "true"
        assert attempts == []
        page.remove_listener("request", watch_threshold)
        threshold.fill(default)
        done = submit(page, "qc", base)
        page.locator("#tab-stage").click()
        page.locator('[data-stage-artifact$="/qc.tsv"]').first.wait_for()
        qc_path = project_root / done["output"] / "captures/001/qc.tsv"
        assert qc_path.is_file()
        page.locator('#workflowNav [data-flow="matrix"]').click()
        page.locator('#workflowNav [data-tool="merge"]').click()
        page.locator('[data-act="edit-lib"]').first.click()
        page.locator('[name="qc_tsv"]').fill(str(qc_path))
        page.locator('#libForm [type="submit"]').click()
        page.locator("#libForm").wait_for(state="hidden")
        page.locator('[data-act="choose-upstream"]').click()
        page.locator("#handoffSource").select_option(done["id"])
        page.locator(f'#handoffItems [data-source-job="{done["id"]}"]').click()
        page.wait_for_function("()=>document.querySelectorAll('[data-stage-lib]:checked').length===1 && document.querySelector('[data-stage-lib]:checked')?.dataset.stageLib.endsWith('-2')")
        merged = submit(page, "merge", base)
        io = read(f"{base}/api/task-io?project={project}&job={merged['id']}")
        assert io["action"] == "merge" and (project_root / merged["output"] / "component.h5ad").is_file()
        page.locator("#tab-stage").click()
        page.locator('[data-stage-artifact$="/component.h5ad"]').first.wait_for()
        page.screenshot(path=folder / "merge.png")
        module_jobs = {}
        page.locator('#workflowNav [data-flow="structure"]').click()
        for module, parent in (("normalize", "merge"), ("hvg", "normalize"), ("pca", "hvg"), ("graph", "pca"),
                               ("umap", "graph"), ("leiden", "graph")):
            parent_id = merged["id"] if parent == "merge" else module_jobs[parent]
            page.locator(f'#workflowNav [data-tool="{module}"]').click()
            page.locator('[data-act="choose-upstream"]').click()
            page.locator("#handoffSource").select_option(parent_id)
            page.locator(f'#handoffItems [data-source-job="{parent_id}"]').click()
            page.wait_for_function("id=>document.querySelector('#componentParent')?.value===id", arg=parent_id)
            selected = submit(page, module, base)
            source = read(f"{base}/api/task-io?project={project}&job={selected['id']}")
            assert source["action"] == module and source["parent_job"] == parent_id
            module_jobs[module] = selected["id"]
            # The following tool may need the updated list of available object fields.
            page.wait_for_function("id=>S.jobs.some(j=>j.id===id&&j.state==='succeeded')", arg=selected["id"])
        extras = check_utilities(page, project_root, merged)
        extras["doublet_review"] = check_doublet_handoff(page, base, project_root, merged, folder)
        if args.fastq_prefix:
            extras["quantification"] = check_quantification(page, base, project_root, args.fastq_prefix)
        page.locator('#workflowNav [data-flow="matrix"]').click()
        page.locator('#workflowNav [data-tool="merge"]').click()
        page.set_viewport_size({"width": 390, "height": 844})
        page.reload()
        page.locator('#workflowNav [data-tool="merge"][aria-current="page"]').wait_for(state="attached")
        assert page.locator('main h1').inner_text() == page.locator('#workflowNav [data-tool="merge"]').text_content()
        assert page.evaluate("document.documentElement.scrollWidth<=window.innerWidth")
        page.screenshot(path=folder / "mobile.png")
        page.set_viewport_size({"width":1440,"height":936})
        extras["sample_sheet"] = check_sample_sheet(page, base, project_root, extras["doublet_review"])
        assert not errors, errors
        browser.close()
    return {"tools": checks, "routes": routes, "qc_job": done["id"], "merge_job": merged["id"], "project": project,
            "project_root": str(project_root), "browser_errors": errors, "module_jobs": module_jobs, "additional": extras}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fastq-prefix",type=Path,help="SRR14574910 short-UMI, 1,000,000-pair test directory")
    parser.add_argument("--evidence-dir",type=Path,help="Write screenshots and result.json to a new directory here")
    args = parser.parse_args()
    stamp = datetime.now().strftime("%Y%m%d-%H%M%S")
    run = ROOT / "validation/single-tools" / stamp
    folder = args.evidence_dir / stamp if args.evidence_dir else run
    folder.mkdir(parents=True)
    run.mkdir(parents=True,exist_ok=True)
    cmd = [sys.executable,"-X","utf8","-B","-u","app.py","--port","0","--home",str(run / "workspace"),"--max-jobs","1"]
    with (folder / "server.log").open("w",encoding="utf8") as log, subprocess.Popen(
            cmd,cwd=ROOT,stdout=subprocess.PIPE,stderr=log,encoding="utf8") as app:
        try:
            base = app.stdout.readline().strip().split()[-1]
            request = Request(base + "/api/projects",data=json.dumps({"name":"单步工具界面验收"}).encode(),
                              headers={"Content-Type":"application/json"})
            with urlopen(request) as response:
                project = json.load(response)
            result = exercise(base, project["id"], Path(project["path"]), folder, args)
            result["server"] = base
            (folder / "result.json").write_text(json.dumps(result, ensure_ascii=False, indent=2), encoding="utf8")
            print(folder / "result.json")
        finally:
            app.terminate()


if __name__ == "__main__":
    main()
