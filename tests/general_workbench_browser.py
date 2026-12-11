"""GUI and offline acceptance for the general workbench report."""
import json
import os
from pathlib import Path
from urllib.parse import quote
from urllib.request import urlopen

from playwright.sync_api import sync_playwright

ROOT = Path(__file__).resolve().parents[1]
WORK = Path(os.environ.get("PLANT_GENERAL_WORK", ROOT/"validation"/"general-workbench"))
HOST = os.environ.get("PLANT_TEST_URL", "http://127.0.0.1:8895")
OUT = Path(os.environ.get("PLANT_TEST_OUT", WORK/"browser"))
OUT.mkdir(parents=True, exist_ok=True)
RESULT = json.loads((WORK/"results.json").read_text(encoding="utf-8"))


def main():
    project = RESULT["project"]
    jobs = [RESULT["jobs"][key]["id"] for key in ("analysis", "score_genes", "markers", "communication")]
    checks = {"jobs":jobs, "page_errors":[]}
    with sync_playwright() as pw:
        browser = pw.chromium.launch(channel="msedge", headless=True)
        page = browser.new_page(viewport={"width":1440, "height":950})
        page.on("pageerror", lambda error: checks["page_errors"].append(str(error)))
        page.goto(f"{HOST}/report?project={project}")
        page.locator("#serverDot.ready").wait_for()
        page.locator('[data-act="report-select-none"]').click()
        for job_id in jobs:
            page.locator(f'[data-report-job="{job_id}"]').check()
        page.locator('#reportForm button[type="submit"]').click()
        page.locator(".report-ready").wait_for(timeout=120000)
        report_path = page.locator(".report-ready .mono").inner_text()
        image = page.locator("#reportPreview iframe").content_frame.locator("img").first
        image.wait_for(timeout=60000)
        assert image.evaluate("img => img.naturalWidth > 0")
        page.set_viewport_size({"width":390, "height":844})
        assert page.evaluate("document.documentElement.scrollWidth <= innerWidth")
        checks["mobile_no_horizontal_overflow"] = True
        page.screenshot(path=str(OUT/"gui-mobile.png"), full_page=True)
        checks["report"] = report_path
        browser.close()
    assert not checks["page_errors"], checks
    external = []
    source = OUT/"offline.html"
    with urlopen(f"{HOST}/api/file?project={project}&path={quote(report_path)}&download=1", timeout=120) as response:
        source.write_bytes(response.read())
    with sync_playwright() as pw:
        browser = pw.chromium.launch(channel="msedge", headless=True)
        page = browser.new_page()
        page.route("http**", lambda route: (external.append(route.request.url), route.abort()))
        page.goto(source.resolve().as_uri())
        image = page.locator("img").first
        image.wait_for(timeout=30000)
        assert image.evaluate("img => img.naturalWidth > 0")
        browser.close()
    assert not external, external
    checks["offline_external_requests"] = external
    (OUT/"acceptance.json").write_text(json.dumps(checks, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(checks, ensure_ascii=False))


if __name__ == "__main__":
    main()
