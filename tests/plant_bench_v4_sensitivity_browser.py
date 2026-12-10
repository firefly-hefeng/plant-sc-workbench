"""GUI and offline acceptance for the soybean sensitivity reports."""
import json
import os
from pathlib import Path
from urllib.parse import quote
from urllib.request import urlopen

from playwright.sync_api import sync_playwright

ROOT = Path(__file__).resolve().parents[1]
HOST = os.environ.get("PLANT_TEST_URL", "http://127.0.0.1:8899")
OUT = Path(os.environ.get("PLANT_TEST_OUT", ROOT/"validation"/"plant-bench-v4-sensitivity"/"browser"))
OUT.mkdir(parents=True, exist_ok=True)
RESULT = json.loads((ROOT/"validation"/"plant-bench-v4-sensitivity"/"results.json").read_text(encoding="utf-8"))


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
        page.screenshot(path=str(OUT/(role+"-offline.png")))
        browser.close()
    assert not external, external
    return external


def main():
    candidate = RESULT["jobs"]["candidate"]
    project = candidate["project"]
    jobs = [candidate["analysis"], candidate["marker_job"], *candidate["recluster_jobs"].values()]
    checks = {"jobs":[row["id"] for row in jobs], "page_errors":[]}
    with sync_playwright() as pw:
        browser = pw.chromium.launch(channel="msedge", headless=True)
        page = browser.new_page(viewport={"width":1440, "height":950})
        page.on("pageerror", lambda error: checks["page_errors"].append(str(error)))
        page.goto(f"{HOST}/report?project={project}")
        page.locator("#serverDot.ready").wait_for()
        page.locator("#reportTitle").fill("plant-bench v4 敏感性 · 候选 GUI 报告")
        page.locator('[data-act="report-select-none"]').click()
        for row in jobs:
            page.locator(f'[data-report-job="{row["id"]}"]').check()
        page.locator('#reportForm button[type="submit"]').click()
        page.locator(".report-ready").wait_for(timeout=120000)
        report_path = page.locator(".report-ready .mono").inner_text()
        frame = page.locator("#reportPreview iframe")
        image = frame.content_frame.locator("img").first
        image.wait_for(timeout=60000)
        assert image.evaluate("img => img.naturalWidth > 0")
        page.set_viewport_size({"width":390, "height":844})
        assert page.evaluate("document.documentElement.scrollWidth <= innerWidth")
        checks["mobile_no_horizontal_overflow"] = True
        page.screenshot(path=str(OUT/"candidate-gui-mobile.png"), full_page=True)
        checks["candidate_report"] = report_path
        browser.close()
    assert not checks["page_errors"], checks
    checks["baseline_offline_external_requests"] = check_offline(
        "baseline", RESULT["jobs"]["baseline"]["project"], RESULT["jobs"]["baseline"]["report"]["path"])
    checks["candidate_offline_external_requests"] = check_offline("candidate", project, report_path)
    (OUT/"acceptance.json").write_text(json.dumps(checks, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(checks, ensure_ascii=False))


if __name__ == "__main__":
    main()
