"""Accept scientific report generation through the real GUI and offline HTML."""
import hashlib
import json
import os
from pathlib import Path
from urllib.parse import quote
from urllib.request import urlopen
from zipfile import ZipFile

from playwright.sync_api import sync_playwright

ROOT = Path(__file__).resolve().parents[1]
HOST = os.environ.get("PLANT_TEST_URL", "http://127.0.0.1:8899")
PROJECT = os.environ["PLANT_TEST_PROJECT"]
OUT = Path(os.environ.get("PLANT_TEST_OUT", ROOT/"validation"/"scientific-report"))
OUT.mkdir(parents=True, exist_ok=True)


def get(path):
    with urlopen(HOST+path, timeout=120) as response:
        return json.load(response)


def main():
    jobs = get(f"/api/jobs?project={PROJECT}")["jobs"]
    preferred = ["analysis", "markers", "pseudobulk", "enrichment"]
    selected = [next(job for job in jobs if job["action"] == action and job["state"] == "succeeded") for action in preferred]
    checks = {"jobs": [job["id"] for job in selected]}
    errors = []
    with sync_playwright() as pw:
        browser = pw.chromium.launch(channel="msedge", headless=True)
        page = browser.new_page(viewport={"width":1440, "height":950})
        page.on("pageerror", lambda error: errors.append(str(error)))
        page.goto(f"{HOST}/report?project={PROJECT}")
        page.locator("#serverDot.ready").wait_for()
        page.locator("#reportTitle").fill("科研报告 · 浏览器验收")
        page.locator("#reportNote").fill("核对真实图表、方法、来源与离线交付。")
        page.locator('[data-act="report-select-none"]').click()
        for job in selected:
            page.locator(f'[data-report-job="{job["id"]}"]').check()
        page.locator('#reportForm button[type="submit"]').click()
        page.locator(".report-ready").wait_for(timeout=120000)
        checks["path"] = page.locator(".report-ready .mono").inner_text()
        frame = page.locator("#reportPreview iframe")
        frame.wait_for()
        image = frame.content_frame.locator("img").first
        image.wait_for(timeout=60000)
        assert image.evaluate("img => img.naturalWidth > 0")
        checks["offline_figures"] = frame.content_frame.locator("img").count() > 0
        checks["methods"] = frame.content_frame.locator("#methods").count() == 1
        page.set_viewport_size({"width":390, "height":844})
        checks["mobile_no_horizontal_overflow"] = page.evaluate("document.documentElement.scrollWidth <= innerWidth")
        page.screenshot(path=str(OUT/"report-gui-mobile.png"), full_page=True)
        checks["page_errors"] = errors
        assert not errors, errors
        browser.close()
    report_path = OUT/"report.html"
    report_path.write_bytes(urlopen(f"{HOST}/api/file?project={PROJECT}&path={quote(checks['path'])}&download=1", timeout=120).read())
    html = report_path.read_text(encoding="utf-8")
    assert "data:image/png;base64," in html and "<script" not in html
    manifest_path = checks["path"].rsplit("/", 1)[0]+"/manifest.json"
    manifest = json.loads(urlopen(f"{HOST}/api/file?project={PROJECT}&path={quote(manifest_path)}&download=1", timeout=120).read())
    checks["manifest_schema"] = manifest["schema"]
    checks["report_sha256"] = hashlib.sha256(report_path.read_bytes()).hexdigest() == manifest["report"]["sha256"]
    with sync_playwright() as pw:
        browser = pw.chromium.launch(channel="msedge", headless=True)
        offline = browser.new_page()
        external = []
        offline.route("http**", lambda route: (external.append(route.request.url), route.abort()))
        offline.goto(report_path.resolve().as_uri())
        image = offline.locator("img").first
        image.wait_for(timeout=30000)
        assert image.evaluate("img => img.naturalWidth > 0")
        checks["offline_external_requests"] = external
        assert not external, external
        browser.close()
    archive_path = OUT/"complete-project.zip"
    archive_path.write_bytes(urlopen(f"{HOST}/api/project-export?project={PROJECT}", timeout=300).read())
    with ZipFile(archive_path) as archive:
        assert checks["path"] in archive.namelist()
        assert manifest_path in archive.namelist()
        manifest_zip = json.loads(archive.read("WORKBENCH-EXPORT-MANIFEST.json"))
        checks["archive_hash_mismatches"] = [row["path"] for row in manifest_zip["files"]
                                            if hashlib.sha256(archive.read(row["path"])).hexdigest() != row["sha256"]]
        assert not checks["archive_hash_mismatches"]
    (OUT/"acceptance.json").write_text(json.dumps(checks, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(checks, ensure_ascii=False))


if __name__ == "__main__":
    main()
