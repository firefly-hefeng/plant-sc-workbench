"""Acceptance for the optional low-depth snRNA QC preset."""
import json
import os
from pathlib import Path

from playwright.sync_api import sync_playwright

ROOT = Path(__file__).resolve().parents[1]
HOST = os.environ.get("PLANT_TEST_URL", "http://127.0.0.1:8899")
PROJECT = os.environ.get("PLANT_TEST_PROJECT", "176e5a1499394965")
OUT = Path(os.environ.get("PLANT_TEST_OUT", ROOT/"validation"/"plant-bench-v4-sensitivity"/"preset"))
OUT.mkdir(parents=True, exist_ok=True)


def main():
    errors = []
    with sync_playwright() as pw:
        browser = pw.chromium.launch(channel="msedge", headless=True)
        page = browser.new_page(viewport={"width":1440, "height":950})
        page.on("pageerror", lambda error: errors.append(str(error)))
        page.goto(f"{HOST}/?tool=joint&project={PROJECT}")
        page.locator("#serverDot.ready").wait_for()
        button = page.locator('[data-act="joint-low-depth"]')
        button.wait_for()
        button.click()
        values = {key:page.locator(f'[data-param="{key}"]').input_value() for key in ("min_counts", "min_genes")}
        assert values == {"min_counts":"500", "min_genes":"200"}, values
        page.set_viewport_size({"width":390, "height":844})
        assert page.evaluate("document.documentElement.scrollWidth <= innerWidth")
        page.screenshot(path=str(OUT/"low-depth-preset-mobile.png"), full_page=True)
        browser.close()
    assert not errors, errors
    checks = {"values":values, "mobile_no_horizontal_overflow":True, "page_errors":errors}
    (OUT/"acceptance.json").write_text(json.dumps(checks, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(checks, ensure_ascii=False))


if __name__ == "__main__":
    main()
