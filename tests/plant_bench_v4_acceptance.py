"""Browser and offline acceptance for the plant-bench v4 scientific reports."""
import json
import os
from pathlib import Path
from urllib.parse import quote
from urllib.request import urlopen

from playwright.sync_api import sync_playwright

ROOT = Path(__file__).resolve().parents[1]
HOST = os.environ.get("PLANT_TEST_URL", "http://127.0.0.1:8897")
OUT = Path(os.environ.get("PLANT_TEST_OUT", ROOT/"validation"/"plant-bench-v4"/"browser"))
OUT.mkdir(parents=True, exist_ok=True)
RESULT = json.loads((ROOT/"validation"/"plant-bench-v4"/"results.json").read_text(encoding="utf-8"))


def download(project, path, destination):
    with urlopen(f"{HOST}/api/file?project={project}&path={quote(path)}&download=1", timeout=120) as response:
        destination.write_bytes(response.read())


def check_offline(role, project, report_path):
    source = OUT/(role+".html")
    download(project, report_path, source)
    external = []
    with sync_playwright() as pw:
        browser = pw.chromium.launch(channel="msedge", headless=True)
        page = browser.new_page()
        page.route("http**", lambda route: (external.append(route.request.url), route.abort()))
        page.goto(source.resolve().as_uri())
        image = page.locator("img").first
        image.wait_for(timeout=30000)
        assert image.evaluate("img => img.naturalWidth > 0")
        page.screenshot(path=str(OUT/(role+"-offline.png")), full_page=False)
        browser.close()
    assert not external, external
    return external


def main():
    soy = RESULT["jobs"]["soy"]
    denyer = RESULT["jobs"]["denyer"]
    project = denyer["harmony_project"]
    job_ids = [denyer["harmony"]["id"], denyer["marker_job"]["id"]]
    checks = {"jobs":job_ids, "page_errors":[]}
    errors = checks["page_errors"]
    with sync_playwright() as pw:
        browser = pw.chromium.launch(channel="msedge", headless=True)
        page = browser.new_page(viewport={"width":1440, "height":950})
        page.on("pageerror", lambda error: errors.append(str(error)))
        page.goto(f"{HOST}/report?project={project}")
        page.locator("#serverDot.ready").wait_for()
        page.locator("#reportTitle").fill("plant-bench v4 · Denyer 浏览器多选报告")
        page.locator('[data-act="report-select-none"]').click()
        for job_id in job_ids:
            page.locator(f'[data-report-job="{job_id}"]').check()
        page.locator('#reportForm button[type="submit"]').click()
        page.locator(".report-ready").wait_for(timeout=120000)
        report_path = page.locator(".report-ready .mono").inner_text()
        frame = page.locator("#reportPreview iframe")
        frame.wait_for()
        image = frame.content_frame.locator("img").first
        image.wait_for(timeout=60000)
        assert image.evaluate("img => img.naturalWidth > 0")
        page.set_viewport_size({"width":390, "height":844})
        checks["mobile_no_horizontal_overflow"] = page.evaluate("document.documentElement.scrollWidth <= innerWidth")
        page.screenshot(path=str(OUT/"denyer-gui-mobile.png"), full_page=True)
        checks["denyer_report"] = report_path
        browser.close()
    assert checks["mobile_no_horizontal_overflow"], checks
    assert not errors, errors
    checks["soy_offline_external_requests"] = check_offline(
        "soy", soy["project"], RESULT["scientific_report"]["soy"]["path"])
    checks["denyer_offline_external_requests"] = check_offline("denyer", project, report_path)
    (OUT/"acceptance.json").write_text(json.dumps(checks, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(checks, ensure_ascii=False))


if __name__ == "__main__":
    main()
