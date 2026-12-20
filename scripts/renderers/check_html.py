"""Optional browser smoke test. Requires Python Playwright with Chromium installed."""
from pathlib import Path
from playwright.sync_api import sync_playwright

html = Path(__file__).resolve().parents[2] / "results/renderers/nullclines.html"
with sync_playwright() as pw:
    browser = pw.chromium.launch(args=["--enable-unsafe-swiftshader"])
    page = browser.new_page(viewport={"width": 1250, "height": 860})
    page.context.set_offline(True)
    errors = []
    page.on("pageerror", lambda e: errors.append(str(e)))
    page.goto(html.as_uri())
    for d in [2, 3]:
        plot = page.locator(f"#p{d}")
        page.wait_for_function(f"document.querySelector('#p{d}').dataset.ready === 'yes'")
        assert plot.evaluate("p=>p.data.length") == (7 if d == 2 else 6)
        if d == 3:
            assert plot.evaluate("p=>p.data[0].i.length") > 0
            assert plot.locator("canvas").count() > 0
        page.locator(f"#opacity{d}").fill("50")
        page.wait_for_function(f"document.querySelector('#p{d}').data[0].opacity === 0.5")
        print(d, "D layers and opacity passed")
    assert not errors, errors
    print("JS heap bytes", page.evaluate("performance.memory.usedJSHeapSize"))
    browser.close()
