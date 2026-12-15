"""README screenshots of a running page (http://localhost:8000/) with a paired demo set.

    python scripts/screenshots.py docs/screenshots demo.fasta [chromium binary]
"""
import sys, time
from playwright.sync_api import sync_playwright
out = sys.argv[1]; demo = open(sys.argv[2]).read()
CH = sys.argv[3] if len(sys.argv) > 3 else "chromium"  # path to a Chromium binary
with sync_playwright() as p:
    b = p.chromium.launch(executable_path=CH, args=["--use-angle=swiftshader", "--enable-unsafe-swiftshader"])
    pg = b.new_page(viewport={"width": 1440, "height": 900}, device_scale_factor=2, color_scheme="light")
    errs = []; pg.on("pageerror", lambda e: errs.append(str(e)))
    pg.goto("http://localhost:8000/"); pg.wait_for_selector("#app-version:not(:empty)", timeout=20000)
    if pg.locator("#credits-dialog[open]").count(): pg.click("#credits-ok")  # first-visit licence notice
    pg.fill("textarea", demo); pg.click("#run")
    pg.wait_for_selector("#batch-table tbody tr", timeout=30000); time.sleep(2)
    rows = pg.locator("#batch-table tbody tr")
    rows.nth(0).click(); time.sleep(0.8)
    for k in "rr":  # mAb1, mAb2 reviewed
        pg.keyboard.press(k); time.sleep(0.8)
    pg.keyboard.press("f"); time.sleep(0.8)  # mAb3 flagged
    rows.nth(0).click(); time.sleep(1.5)
    pg.screenshot(path=f"{out}/overview.png")
    for name, shot in [("Alignment", "alignment"), ("Curation", "curation"), ("Mutations", "mutations")]:
        pg.locator(".secnav a", has_text=name).first.click(); time.sleep(1.5)
        pg.screenshot(path=f"{out}/{shot}.png")
    print("errors:", errs, "version:", pg.text_content("#app-version"))
    b.close()
