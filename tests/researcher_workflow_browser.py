"""Real researcher interactions: grouping, enrichment inputs, plan races and reports."""
import csv
import json
import os
import time
from pathlib import Path
from urllib.request import Request, urlopen

from playwright.sync_api import sync_playwright

ROOT = Path(__file__).resolve().parents[1]
WORK = Path(os.environ.get("PLANT_GENERAL_WORK", ROOT/"validation"/"general-workbench"))
HOST = os.environ.get("PLANT_TEST_URL", "http://127.0.0.1:8895")
OUT = Path(os.environ.get("PLANT_TEST_OUT", WORK/"researcher-browser"))
OUT.mkdir(parents=True, exist_ok=True)
RESULT = json.loads((WORK/"results.json").read_text(encoding="utf-8"))


def api(path, payload=None, timeout=120):
    data = None if payload is None else json.dumps(payload).encode()
    request = Request(HOST+path, data=data, headers={"Content-Type":"application/json"})
    with urlopen(request, timeout=timeout) as response:
        return json.load(response)


def wait_job(job_id):
    deadline = time.time()+180
    while time.time() < deadline:
        job = api("/api/jobs/"+job_id)
        if job["state"] in ("succeeded", "failed", "cancelled", "interrupted"):
            return job
        time.sleep(1)
    raise TimeoutError(job_id)


def open_tool(page, action):
    page.evaluate(f"openTool({action!r})")
    page.locator("#workSettings").wait_for()


def main():
    project = RESULT["project"]
    markers = RESULT["jobs"]["markers"]["id"]
    analysis = RESULT["jobs"]["analysis"]["id"]
    checks = {"page_errors":[]}
    with sync_playwright() as pw:
        browser = pw.chromium.launch(channel="msedge", headless=True)
        page = browser.new_page(viewport={"width":1440, "height":950})
        page.on("pageerror", lambda error: checks["page_errors"].append(str(error)))
        page.goto(f"{HOST}/?project={project}&tool=pseudobulk")
        page.locator("#serverDot.ready").wait_for()
        page.locator("#workSettings").wait_for()
        assert page.locator('[data-param="groupby"]').input_value() == "cell_type"
        checks["sample_models_default_cell_type"] = True
        open_tool(page, "markers")
        page.locator('[data-param="groupby"]').fill("custom_obs")
        open_tool(page, "communication")
        assert page.locator('[data-param="groupby"]').input_value() == "cell_type"
        open_tool(page, "markers")
        assert page.locator('[data-param="groupby"]').input_value() == "leiden"
        checks["groupby_does_not_leak_between_tools"] = True

        open_tool(page, "enrichment")
        page.locator("#stageMode").select_option("parent")
        values = page.locator("#componentParent option").evaluate_all("opts => opts.map(o => o.value)")
        assert markers in values and analysis not in values, values
        assert all(value in ("", markers) for value in values), values
        page.locator('[data-param="enrichment_source"]').select_option("pseudobulk")
        page.locator("#stageMode").wait_for()
        assert page.locator("#stageMode").input_value() == "file"
        assert page.locator("#componentParent").count() == 0
        checks["enrichment_parents_follow_source"] = True

        submitted = []
        page.on("request", lambda request: submitted.append(request.url) if request.method == "POST" and request.url.endswith("/api/tool-jobs") else None)
        open_tool(page, "markers")
        page.locator("#stageMode").select_option("parent")
        page.locator("#componentParent").select_option(markers)
        page.wait_for_timeout(750)
        page.wait_for_function("pendingSource() === null", timeout=15000)
        message = page.evaluate("""async () => {
          const pending = startJob('markers').catch(error => error.message);
          const input = q('[data-param="marker_top_n"]');
          input.value = '11';
          input.dispatchEvent(new Event('input', {bubbles:true}));
          return await pending;
        }""")
        assert "预检期间输入或参数已更改" in message, message
        assert not submitted, submitted
        checks["changed_plan_snapshot_is_not_submitted"] = True

        page.goto(f"{HOST}/report?project={project}")
        page.locator("#serverDot.ready").wait_for()
        page.locator('[data-act="report-select-none"]').click()
        page.locator(f'[data-report-job="{markers}"]').check()
        page.locator('#reportForm button[type="submit"]').click()
        page.locator(".report-ready").wait_for(timeout=120000)
        assert markers in page.locator(".report-ready").inner_text()
        page.locator('[data-act="report-select-none"]').click()
        assert page.locator(".report-ready").count() == 0
        checks["report_selection_invalidates_previous_download"] = True

        page.goto(f"{HOST}/jobs?project={project}")
        page.locator("#serverDot.ready").wait_for()
        page.evaluate("S.jobs.push({id:'active-sim',state:'running',action:'markers',progress:0});renderRuns()")
        assert "active-sim" in page.locator("body").inner_text()
        assert page.locator('a[href*="/api/project-export"]').count() == 0
        page.evaluate("S.jobs=S.jobs.filter(j=>j.id!=='active-sim');renderRuns()")
        assert page.locator('a[href*="/api/project-export"]').count() == 1
        checks["active_jobs_block_export_with_recovery"] = True
        failed = RESULT["jobs"]["trajectory_negative"]["id"]
        page.locator(f'[data-act="task-io"][data-id="{failed}"]').click()
        body = page.locator(".task-io-body")
        body.wait_for()
        page.locator('.task-io-body a[href*="run.log"]').wait_for()
        text = body.inner_text()
        assert "不属于声明的根群" in text and "SHA-256" in text, text
        checks["failed_job_diagnostic_log_and_input_fingerprints"] = True
        page.screenshot(path=str(OUT/"researcher-workflow.png"), full_page=True)
        browser.close()
    assert not checks["page_errors"], checks

    source = WORK/"inputs"/"double-ids.h5ad"
    cells = WORK/"workspace"/"projects"/project/"runs"/analysis/"results"/"cells.tsv"
    with cells.open(encoding="utf-8", newline="") as stream:
        root_cell = next(csv.DictReader(stream, delimiter="\t"))["cell_id"]
    new_project = api("/api/projects", {"name":"Researcher workflow · root cell only", "path":""})["id"]
    spec = {"project":new_project, "action":"trajectory", "external_h5ad":str(source), "libraries":[],
            "reference":"none", "params":{"groupby":"leiden", "root_cell":root_cell, "n_dcs":4}}
    plan = api("/api/tool-plan", spec)
    assert plan["ready"], plan
    job = wait_job(api("/api/tool-jobs", spec)["id"])
    assert job["state"] == "succeeded", job
    summary = json.loads((WORK/"workspace"/"projects"/new_project/"runs"/job["id"]/"results"/"summary.json").read_text(encoding="utf-8"))
    methods = summary.get("methods", summary)
    assert methods["root_cell"] == root_cell and methods["root_method"] == "root_cell", methods
    checks["root_cell_only_job"] = job["id"]
    checks["root_cell_only_project"] = new_project
    (OUT/"acceptance.json").write_text(json.dumps(checks, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(checks, ensure_ascii=False))


if __name__ == "__main__":
    main()
