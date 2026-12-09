"""Browser and offline acceptance for the plant-bench v3 scientific reports."""
import json
import os
from pathlib import Path
from urllib.parse import quote
from urllib.request import urlopen

from playwright.sync_api import sync_playwright

ROOT = Path(__file__).resolve().parents[1]
HOST = os.environ.get("PLANT_TEST_URL", "http://127.0.0.1:8897")
RICE = os.environ["PLANT_TEST_RICE"]
MAIZE = os.environ["PLANT_TEST_MAIZE"]
OUT = Path(os.environ.get("PLANT_TEST_OUT", ROOT/"validation"/"plant-bench-v3"/"browser"))
OUT.mkdir(parents=True, exist_ok=True)
RESULT = json.loads((ROOT/"validation"/"plant-bench-v3"/"results.json").read_text(encoding="utf-8"))


def download(project, path, destination):
    with urlopen(f"{HOST}/api/file?project={project}&path={quote(path)}&download=1", timeout=120) as response:
        destination.write_bytes(response.read())


def main():
    rice = RESULT["jobs"]["rice"]
    job_ids = [rice[key]["id"] for key in ("analysis", "marker_job", "annotation_job", "pseudobulk_job", "abundance_job")]
    checks = {"jobs":job_ids, "page_errors":[]}
    errors = checks["page_errors"]
    with sync_playwright() as pw:
        browser = pw.chromium.launch(channel="msedge", headless=True)
        page = browser.new_page(viewport={"width":1440, "height":950})
        page.on("pageerror", lambda error: errors.append(str(error)))
        page.goto(f"{HOST}/report?project={RICE}")
        page.locator("#serverDot.ready").wait_for()
        page.locator("#reportTitle").fill("plant-bench v3 · 水稻材料比较")
        page.locator('[data-act="report-select-none"]').click()
        for job_id in job_ids:
            page.locator(f'[data-report-job="{job_id}"]').check()
        page.locator('#reportForm button[type="submit"]').click()
        page.locator(".report-ready").wait_for(timeout=120000)
        path = page.locator(".report-ready .mono").inner_text()
        frame = page.locator("#reportPreview iframe")
        frame.wait_for()
        image = frame.content_frame.locator("img").first
        image.wait_for(timeout=60000)
        assert image.evaluate("img => img.naturalWidth > 0")
        page.set_viewport_size({"width":390, "height":844})
        checks["mobile_no_horizontal_overflow"] = page.evaluate("document.documentElement.scrollWidth <= innerWidth")
        page.screenshot(path=str(OUT/"rice-gui-mobile.png"), full_page=True)
        checks["rice_report"] = path
        browser.close()
    for role, project in (("rice", RICE), ("maize", MAIZE)):
        source = OUT/(role+".html")
        if role == "rice":
            source_report = checks["rice_report"]
        else:
            source_report = RESULT["scientific_report"]["maize"]["path"]
        download(project, source_report, source)
        with sync_playwright() as pw:
            browser = pw.chromium.launch(channel="msedge", headless=True)
            page = browser.new_page()
            external = []
            page.route("http**", lambda route: (external.append(route.request.url), route.abort()))
            page.goto(source.resolve().as_uri())
            image = page.locator("img").first
            image.wait_for(timeout=30000)
            assert image.evaluate("img => img.naturalWidth > 0")
            assert not external, external
            page.screenshot(path=str(OUT/(role+"-offline.png")), full_page=False)
            browser.close()
        checks[role+"_offline_external_requests"] = external
    assert not errors, errors
    (OUT/"acceptance.json").write_text(json.dumps(checks, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(checks, ensure_ascii=False))


if __name__ == "__main__":
    main()
