"""Smoke-test the offline cobweb controls with Playwright and Chromium."""
from pathlib import Path
from playwright.sync_api import sync_playwright

html = Path(__file__).resolve().parents[2] / "results/cobweb/coupled.html"
with sync_playwright() as pw:
    browser = pw.chromium.launch(args=["--enable-unsafe-swiftshader"])
    page = browser.new_page(viewport={"width": 1160, "height": 850})
    page.context.set_offline(True)
    errors = []
    page.on("pageerror", lambda e: errors.append(str(e)))
    page.goto(html.as_uri())
    page.wait_for_function("document.querySelector('#plot').dataset.ready==='yes'")
    chart = page.locator("#plot")
    assert chart.locator("canvas").count() > 0
    assert chart.evaluate("p=>p.data[4].x.length") == 6
    page.evaluate("""Plotly.relayout(document.querySelector('#plot'),
        {'scene.camera.eye': {x: 1.1, y: 1.3, z: .7}})""")
    page.locator("#step").fill("512")
    page.locator("#history").check()
    page.wait_for_function("document.querySelector('#plot').data[5].y.length===2561")
    page.locator("#opacity").fill("42")
    page.wait_for_function("document.querySelector('#plot').data[0].opacity===.42")
    assert chart.evaluate("p=>p.layout.scene.camera.eye.y") == 1.3
    assert not errors, errors
    print("Offline cobweb controls passed")
    browser.close()
