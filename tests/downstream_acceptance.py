"""Accept completed downstream tools through the real browser and task receipts."""
import json
import os
from pathlib import Path
from urllib.request import urlopen

from playwright.sync_api import sync_playwright

ROOT = Path(__file__).resolve().parents[1]
HOST = os.environ.get("PLANT_TEST_URL", "http://127.0.0.1:8876")
PROJECT = os.environ["PLANT_TEST_PROJECT"]
OUT = Path(os.environ.get("PLANT_TEST_OUT", ROOT/"validation"/"downstream"))
OUT.mkdir(parents=True, exist_ok=True)
ACTIONS = ["markers", "annotate", "score_genes", "pseudobulk", "abundance", "enrichment", "trajectory", "communication"]


def get(path):
    with urlopen(HOST+path, timeout=60) as response:
        return json.load(response)


def main():
    jobs = get(f"/api/jobs?project={PROJECT}")["jobs"]
    latest = {}
    for action in ACTIONS:
        latest[action] = next(job for job in jobs if job["action"] == action and job["state"] == "succeeded")
    errors = []
    checks = {"jobs": {action: latest[action]["id"] for action in ACTIONS}}
    with sync_playwright() as pw:
        browser = pw.chromium.launch(channel="msedge", headless=True)
        page = browser.new_page(viewport={"width":1440,"height":950})
        page.on("pageerror", lambda error: errors.append(str(error)))
        page.goto(f"{HOST}/?project={PROJECT}")
        page.locator("#serverDot.ready").wait_for()
        assert page.locator(".flow-tile").count() == 7
        flows = {"identity": ["markers", "annotate", "score_genes"],
                 "comparison": ["pseudobulk", "abundance", "enrichment"],
                 "dynamics": ["trajectory", "communication"]}
        for flow, actions in flows.items():
            page.locator(f'#workflowNav [data-flow="{flow}"]').click()
            for action in actions:
                page.locator(f'#workflowNav [data-tool="{action}"]').click()
                page.locator('[data-act="job-'+action+'"]').wait_for()
                checks[action+"_form"] = True
        for action, filename in (("markers","markers.tsv"),("annotate","annotation_review.tsv"),
                                 ("pseudobulk","differential_expression.tsv"),("abundance","differential_abundance.tsv"),
                                 ("enrichment","enrichment.tsv"),("trajectory","trajectory.tsv"),
                                 ("communication","communication.tsv")):
            job = latest[action]["id"]
            page.goto(f"{HOST}/jobs?project={PROJECT}&job={job}")
            page.locator(f'[data-act="task-io"][data-id="{job}"]').click()
            page.locator("#dialogTitle").filter(has_text="任务输入与输出").wait_for()
            link = page.locator(f'#dialogBody a[download][href*="{filename}"]')
            link.first.wait_for()
            assert link.count() >= 1, (action, filename)
            page.locator('[data-act="close"]').click()
        page.goto(f"{HOST}/plots?project={PROJECT}&job={latest['trajectory']['id']}&figure=trajectory")
        page.locator("#plotImage").wait_for()
        page.wait_for_function("document.querySelector('#plotImage')?.naturalWidth > 0")
        page.screenshot(path=str(OUT/"trajectory.png"))
        page.goto(f"{HOST}/files?project={PROJECT}")
        page.locator('a[download][href*="/api/project-export"]').wait_for()
        page.set_viewport_size({"width":390,"height":844})
        assert page.evaluate("document.documentElement.scrollWidth <= innerWidth")
        page.screenshot(path=str(OUT/"mobile-files.png"), full_page=True)
        browser.close()
    checks["page_errors"] = errors
    assert not errors, errors
    (OUT/"acceptance.json").write_text(json.dumps(checks, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(checks, ensure_ascii=False))


if __name__ == "__main__":
    main()
