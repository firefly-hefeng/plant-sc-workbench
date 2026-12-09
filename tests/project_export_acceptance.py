"""Browser and HTTP acceptance for a completed project's complete archive."""
import hashlib
import json
import os
from pathlib import Path
from urllib.request import urlopen
from zipfile import ZipFile

from playwright.sync_api import sync_playwright

ROOT = Path(__file__).resolve().parents[1]
HOST = os.environ.get("PLANT_TEST_URL", "http://127.0.0.1:8876")
PROJECT = os.environ["PLANT_TEST_PROJECT"]
JOB = os.environ["PLANT_TEST_JOB"]
REPORT = os.environ.get("PLANT_TEST_REPORT")
OUT = Path(os.environ.get("PLANT_TEST_OUT", ROOT/"validation"/"project-export"))
OUT.mkdir(parents=True, exist_ok=True)


def main():
    errors = []
    checks = {}
    with sync_playwright() as pw:
        browser = pw.chromium.launch(channel="msedge", headless=True)
        page = browser.new_page(viewport={"width":1440,"height":950})
        page.on("pageerror", lambda error: errors.append(str(error)))
        page.goto(f"{HOST}/files?project={PROJECT}")
        link = page.locator('a[download][href*="/api/project-export"]')
        link.wait_for()
        checks["file_manager_export"] = link.inner_text()
        page.goto(f"{HOST}/jobs?project={PROJECT}&job={JOB}")
        page.locator(f'[data-act="task-io"][data-id="{JOB}"]').click()
        page.locator("#dialogTitle").filter(has_text="任务输入与输出").wait_for()
        page.locator("#dialogBody").get_by_text("任务输入", exact=True).wait_for()
        checks["task_io_has_inputs"] = True
        checks["task_io_has_outputs"] = page.locator("#dialogBody").get_by_text("任务输出与完整文件清单", exact=True).count() == 1
        page.locator('[data-act="close"]').click()
        page.goto(f"{HOST}/files?project={PROJECT}")
        page.locator('a[download][href*="/api/project-export"]').wait_for()
        page.set_viewport_size({"width":390,"height":844})
        page.locator("#menuBtn").wait_for(state="visible")
        checks["mobile_no_horizontal_overflow"] = page.evaluate("document.documentElement.scrollWidth <= innerWidth")
        page.screenshot(path=str(OUT/"mobile-files.png"), full_page=True)
        browser.close()
    archive_path = OUT/"complete-project.zip"
    with urlopen(f"{HOST}/api/project-export?project={PROJECT}", timeout=180) as response:
        checks["http_content_type"] = response.headers.get_content_type()
        archive_path.write_bytes(response.read())
    with ZipFile(archive_path) as archive:
        manifest = json.loads(archive.read("WORKBENCH-EXPORT-MANIFEST.json"))
        mismatch = [row["path"] for row in manifest["files"]
                    if hashlib.sha256(archive.read(row["path"])).hexdigest() != row["sha256"]]
        checks.update(zip_entries=len(archive.namelist()), manifest_files=len(manifest["files"]),
                      hash_mismatches=mismatch,
                      has_result=f"runs/{JOB}/results/receipt.json" in archive.namelist(),
                      has_methods="WORKBENCH-EXPORT-METHODS.md" in archive.namelist(),
                      has_report=REPORT in archive.namelist() if REPORT else True)
    checks["page_errors"] = errors
    assert not errors, errors
    assert checks["mobile_no_horizontal_overflow"], checks
    assert checks["http_content_type"] == "application/zip", checks
    assert checks["has_result"] and checks["has_methods"] and checks["has_report"] and not mismatch, checks
    (OUT/"acceptance.json").write_text(json.dumps(checks, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(checks, ensure_ascii=False))


if __name__ == "__main__":
    main()
