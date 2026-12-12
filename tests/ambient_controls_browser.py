"""Browser submission and real-R receipts for EmptyDrops and SoupX controls."""
import json
import os
import time
from pathlib import Path
from urllib.request import Request, urlopen

from playwright.sync_api import sync_playwright

ROOT = Path(__file__).resolve().parents[1]
WORK = Path(os.environ.get("PLANT_AMBIENT_GUI_WORK", ROOT/"validation"/"ambient-controls-gui"))
HOST = os.environ.get("PLANT_TEST_URL", "http://127.0.0.1:8900")
FIXTURE = Path(os.environ.get("PLANT_AMBIENT_FIXTURE", WORK/"inputs"))
OUT = WORK/"browser"
OUT.mkdir(parents=True, exist_ok=True)


def api(path, payload=None, timeout=120):
    data = None if payload is None else json.dumps(payload).encode()
    request = Request(HOST+path, data=data, headers={"Content-Type":"application/json"})
    with urlopen(request, timeout=timeout) as response:
        return json.load(response)


def wait_job(job_id):
    deadline = time.time()+300
    while time.time() < deadline:
        job = api("/api/jobs/"+job_id)
        if job["state"] in ("succeeded", "failed", "cancelled", "interrupted"):
            return job
        time.sleep(1)
    raise TimeoutError(job_id)


def strict_receipt(path):
    def reject(value):
        raise ValueError(f"非标准 JSON 数值 {value}: {path}")
    return json.loads(path.read_text(encoding="utf-8"), parse_constant=reject)


def ensure_fixture():
    expected = [FIXTURE/relative for relative in
                ("raw/matrix.mtx.gz", "filtered/matrix.mtx.gz", "clusters/provisional_groups.tsv")]
    if all(path.is_file() for path in expected):
        return
    import sys
    sys.path.insert(0, str(ROOT))
    import numpy as np
    from scipy import sparse
    from backend import upstream

    rng = np.random.default_rng(42)
    n, g, ambient_n = 180, 160, 420
    ambient = np.full(g, 0.3)
    ambient[:12] = 8
    ambient /= ambient.sum()
    profiles = []
    for group in np.arange(n) % 6:
        weight = np.ones(g)*0.12
        start = (group*20) % (g-18)
        weight[start:start+18] = 12
        probability = .94*weight/weight.sum()+.06*ambient
        profiles.append(rng.multinomial(int(rng.integers(500, 1000)), probability))
    background = [rng.multinomial(int(rng.integers(6, 70)), ambient) for _ in range(ambient_n)]
    matrix = sparse.csc_matrix(np.asarray(profiles+background).T)
    tags = [f"bc{x}" for x in range(n+ambient_n)]
    genes = [(f"G{i}", f"G{i}", "Gene Expression") for i in range(g)]
    FIXTURE.mkdir(parents=True, exist_ok=True)
    upstream._write_mex(FIXTURE/"raw", matrix, genes, tags)
    upstream._write_mex(FIXTURE/"filtered", matrix[:, :n], genes, tags[:n])
    (FIXTURE/"clusters").mkdir(parents=True, exist_ok=True)
    (FIXTURE/"clusters"/"provisional_groups.tsv").write_text(
        "barcode\tcluster\n"+"".join(f"bc{i}\tG{i%6}\n" for i in range(n)), encoding="utf-8")


def main():
    ensure_fixture()
    project = api("/api/projects", {"name":"Ambient controls · real browser", "path":""})["id"]
    jobs = {}
    page_errors = []
    with sync_playwright() as pw:
        browser = pw.chromium.launch(channel="msedge", headless=True)
        page = browser.new_page(viewport={"width":1440, "height":950})
        page.on("pageerror", lambda error: page_errors.append(str(error)))
        page.goto(f"{HOST}/?project={project}&tool=call")
        page.locator("#serverDot.ready").wait_for()
        page.locator('[data-param="retain"]').wait_for()
        page.evaluate("""raw => {
          S.draft.libraries=[{id:'synthetic',capture_id:'synthetic',kind:'raw',path:raw,
            sample:'synthetic',modality:'scRNA'}];
          S.draft.bindings={};openTool('call');
        }""", str(FIXTURE/"raw"))
        retain = page.locator('[data-param="retain"]')
        assert retain.input_value() == "auto"
        retain.fill("Inf")
        retain.dispatch_event("input")
        page.locator('[data-param="lower"]').fill("80")
        page.locator('[data-param="lower"]').dispatch_event("input")
        page.locator('[data-param="niters"]').fill("1000")
        page.locator('[data-param="niters"]').dispatch_event("input")
        with page.expect_response(lambda response: response.request.method == "POST" and response.url.endswith("/api/tool-jobs")) as pending:
            page.locator('[data-act="job-call"]').click()
        jobs["call"] = pending.value.json()["id"]

        page.evaluate("""fixture => {
          S.draft.libraries=[{id:'synthetic',capture_id:'synthetic',kind:'raw',path:fixture+'/raw',
            filtered_path:fixture+'/filtered',clusters_tsv:fixture+'/clusters/provisional_groups.tsv',
            sample:'synthetic',modality:'scRNA'}];
          S.draft.bindings={};S.draft.params={};openTool('ambient');
        }""", str(FIXTURE))
        page.locator('[data-param="soup_range"]').wait_for()
        page.locator('[data-param="soup_range"]').fill("0,80")
        page.locator('[data-param="soup_range"]').dispatch_event("input")
        page.locator('[data-param="rho"]').fill("0.2")
        page.locator('[data-param="rho"]').dispatch_event("input")
        seed = page.locator('[data-param="seed"]')
        if seed.count():
            seed.fill("7")
            seed.dispatch_event("input")
        with page.expect_response(lambda response: response.request.method == "POST" and response.url.endswith("/api/tool-jobs")) as pending:
            page.locator('[data-act="job-ambient"]').click()
        jobs["ambient"] = pending.value.json()["id"]
        page.screenshot(path=str(OUT/"ambient-controls.png"), full_page=True)

        page.evaluate("""fixture => {
          S.draft.libraries=[{id:'synthetic',capture_id:'synthetic',kind:'raw',path:fixture+'/raw',
            filtered_path:fixture+'/filtered',clusters_tsv:fixture+'/clusters/provisional_groups.tsv',
            sample:'synthetic',modality:'scRNA'}];
          S.draft.bindings={};S.draft.params={};
          S.draft.joint={source:'matrix',goal:'quality',parent:''};openTool('joint');
        }""", str(FIXTURE))
        page.locator('#workSettings details').evaluate_all("els => els.forEach(el => el.open = true)")
        page.locator('[data-param="cell_calling"]').wait_for()
        for key, value in {"cell_calling":"emptydrops", "ambient_mode":"soupx", "doublet_mode":"off"}.items():
            page.locator(f'[data-param="{key}"]').select_option(value)
        for key, value in {"lower":"80", "niters":"1000", "retain":"Inf", "rho":"0.2",
                           "soup_range":"0,80", "seed":"7", "min_counts":"1", "min_genes":"1"}.items():
            field = page.locator(f'[data-param="{key}"]')
            field.fill(value)
            field.dispatch_event("input")
        page.locator('[data-act="joint-preview"]').click()
        page.locator('[data-act="joint-submit"]').wait_for()
        page.locator('#jointReview details').evaluate_all("els => els.forEach(el => el.open = true)")
        review = page.locator("#jointReview").inner_text()
        assert "1000" in review and "Inf" in review and "0,80" in review and "0.2" in review, review
        page.screenshot(path=str(OUT/"joint-controls.png"), full_page=True)
        with page.expect_response(lambda response: response.request.method == "POST" and response.url.endswith("/api/jobs")) as pending:
            page.locator('[data-act="joint-submit"]').click()
        jobs["joint"] = pending.value.json()["id"]
        browser.close()
    assert not page_errors, page_errors

    terminal = {name:wait_job(job_id) for name, job_id in jobs.items()}
    assert all(job["state"] == "succeeded" for job in terminal.values()), terminal
    run_root = WORK/"workspace"/"projects"/project/"runs"
    call = strict_receipt(run_root/jobs["call"]/"results"/"capture-001"/"receipt.json")
    ambient = strict_receipt(run_root/jobs["ambient"]/"results"/"capture-001"/"receipt.json")
    joint = strict_receipt(run_root/jobs["joint"]/"results"/"receipt.json")
    joint_call = next(row for row in joint["upstream"] if row["component"] == "call")
    joint_ambient = next(row for row in joint["upstream"] if row["component"] == "ambient")
    assert call["params"]["retain"] == "Inf" and call["estimates"]["retain"] == "Inf"
    assert call["params"]["niters"] == 1000
    assert ambient["rho_mode"] == "manual" and ambient["rho"] == 0.2
    assert ambient["soup_range"] == [0.0, 80.0] and ambient["background_droplets"] >= 10
    assert ambient["seed"] == 7
    assert joint_call["params"]["niters"] == 1000 and joint_call["params"]["retain"] == "Inf"
    assert joint_ambient["rho"] == 0.2 and joint_ambient["soup_range"] == [0.0, 80.0]
    assert joint_ambient["seed"] == 7
    assert (run_root/jobs["joint"]/"results"/"qc.h5ad").is_file()
    checks = {"project":project, "jobs":terminal, "page_errors":page_errors,
              "call":{"kept":call["kept"], "retain":call["params"]["retain"], "estimates":call["estimates"]},
              "ambient":{"rho":ambient["rho"], "rho_mode":ambient["rho_mode"], "seed":ambient["seed"],
                         "soup_range":ambient["soup_range"], "background_droplets":ambient["background_droplets"],
                         "raw_total":ambient["raw_total"], "corrected_total":ambient["corrected_total"]},
              "joint":{"retain":joint_call["params"]["retain"], "niters":joint_call["params"]["niters"],
                       "rho":joint_ambient["rho"], "soup_range":joint_ambient["soup_range"],
                       "seed":joint_ambient["seed"], "qc_h5ad":True}}
    (WORK/"results.json").write_text(json.dumps(checks, ensure_ascii=False, indent=2, allow_nan=False), encoding="utf-8")
    print(json.dumps(checks, ensure_ascii=False))


if __name__ == "__main__":
    main()
