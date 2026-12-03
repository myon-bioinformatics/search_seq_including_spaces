"""Observe real Plotly panels in BrowserTestKit's existing browser environment.

This is application-specific evidence, not a new browser launcher or renderer.
Run after structure_benchmark.py, using BrowserTestKit tools on PYTHONPATH.
"""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import os
from time import perf_counter

# Hook before the documented PSWB inline initializers. Return the original
# newPlot promise unchanged; attach an observer, not a second render.
INIT = r"""
(() => {
    const observations = window.__ssisPlotly = {};
    let plotly;
    Object.defineProperty(window, 'Plotly', {
        configurable: true,
        get: () => plotly,
        set(value) {
            plotly = value;
            if (!value || typeof value.newPlot !== 'function') return;
            const original = value.newPlot;
            value.newPlot = function(target, ...args) {
                const id = typeof target === 'string' ? target : target.id;
                const start = performance.now();
                const pending = original.call(this, target, ...args);
                Promise.resolve(pending).then(() => {
                    observations[id] = {new_plot_ms: performance.now() - start};
                    requestAnimationFrame(() => requestAnimationFrame(() => {
                        observations[id].two_frames_ms = performance.now() - start;
                    }));
                }, error => {
                    observations[id] = {error: String(error)};
                });
                return pending;
            };
        }
    });
})();
"""
PANELS = {'structure': 'figure.json', 'coordinate-preview': 'preview-figure.json'}
TRACE_KEYS = ('type', 'mode', 'ids', 'x', 'y', 'z', 'customdata', 'meta')


def validate_traces(expected, observed):
    """Compare actual Plotly input data, not a screenshot hash alone."""
    if len(expected) != len(observed):
        raise ValueError('browser trace count mismatch')
    for index, (want, got) in enumerate(zip(expected, observed)):
        for key in TRACE_KEYS:
            if key in want and got.get(key) != want[key]:
                raise ValueError(f'browser trace {index} {key} mismatch')


def capture(directory):
    from playwright.sync_api import sync_playwright
    from btk import find_browser, write_capture_evidence_cli
    from pysaiyanweboo import PLOTLY_JS_URL, verify_plotly_js
    root = Path(directory).resolve()
    receipt = json.loads((root/'benchmark.json').read_text(encoding='utf-8'))
    html = root/'structure.html'
    captures = root/'browser'
    captures.mkdir(exist_ok=False)
    screenshots = ['original.png', 'preview.png']
    sha = os.environ['GITHUB_SHA']
    run_id = os.environ['GITHUB_RUN_ID']
    attempt = os.environ['GITHUB_RUN_ATTEMPT']
    result = dict(schema='ssis-structure-browser/1', stage='launch',
                  sha=sha, run_id=run_id, run_attempt=attempt,
                  source_sha256=receipt['source_sha256'],
                  benchmark_sha256=sha256((root/'benchmark.json').read_bytes()).hexdigest(),
                  html_sha256=sha256(html.read_bytes()).hexdigest(),
                  figure_sha256={panel: sha256((root/name).read_bytes()).hexdigest()
                                 for panel,name in PANELS.items()},
                  errors=[], panel_timings_ms={}, browser_render_seconds=None)
    flags = ['--use-gl=angle', '--use-angle=swiftshader', '--enable-unsafe-swiftshader']
    result['launch_args'] = flags
    stage = 'failed'
    try:
        with sync_playwright() as pw:
            found = find_browser('chromium', pw.chromium.executable_path)
            if found['source'] == 'missing':
                raise RuntimeError('BrowserTestKit found no installed Chromium')
            options = dict(headless=True, args=flags, timeout=20000)
            if found['path']:
                options['executable_path'] = found['path']
            result['browser_source'] = found['source']
            started = perf_counter()
            browser = pw.chromium.launch(**options)
            result['launch_seconds'] = perf_counter() - started
            result['browser_version'] = browser.version
            try:
                context = browser.new_context(viewport={'width':1280,'height':900},
                                              accept_downloads=False)
                page = context.new_page()
                page.set_default_timeout(30000)
                responses = []
                page.on('response', lambda response: responses.append(response)
                        if response.url == PLOTLY_JS_URL else None)
                page.on('pageerror', lambda error: result['errors'].append(str(error)[:500]))
                page.add_init_script(INIT)
                result['stage'] = 'navigate'
                started = perf_counter()
                page.goto(html.as_uri(), wait_until='load', timeout=45000)
                page.wait_for_function("""() => ['structure','coordinate-preview'].every(id =>
                    window.__ssisPlotly?.[id]?.error ||
                    Number.isFinite(window.__ssisPlotly?.[id]?.two_frames_ms))""", timeout=45000)
                result['navigation_to_panels_seconds'] = perf_counter() - started
                timing = page.evaluate('window.__ssisPlotly')
                result['panel_timings_ms'] = timing
                if result['errors'] or any('error' in item for item in timing.values()):
                    raise ValueError('Plotly page or promise failed')
                if len(responses) != 1 or responses[0].status != 200:
                    raise ValueError('expected a single successful Plotly CDN response')
                bundle = verify_plotly_js(responses[0].body())
                result['plotly'] = dict(version=page.evaluate('window.Plotly.version'),
                    url=PLOTLY_JS_URL, sha256=sha256(bundle).hexdigest(), bytes=len(bundle))
                result['stage'] = 'assert'
                for panel, filename in PANELS.items():
                    expected = json.loads((root/filename).read_text(encoding='utf-8'))['data']
                    target = page.locator('#'+panel)
                    observed = target.evaluate("""el => el.data.map(t => Object.fromEntries(
                        ['type','mode','ids','x','y','z','customdata','meta'].filter(k => k in t)
                        .map(k => [k, ArrayBuffer.isView(t[k]) ? Array.from(t[k]) : t[k]])))""")
                    validate_traces(expected, observed)
                    if not all(t['type'] == 'scatter3d' for t in expected):
                        raise ValueError('expected 3D molecular traces')
                    # Original starts with guides only. Reuse the existing menu's
                    # all-atoms visibility contract before the comparison capture.
                    if panel == 'structure':
                        visible = target.evaluate("""async el => {
                            const button = el.layout.updatemenus[0].buttons
                                .find(b => b.label === 'All atoms + guides');
                            await Plotly.restyle(el, ...button.args);
                            return el.data.filter(t => t.mode === 'markers')
                                .every(t => t.visible === true);
                        }""")
                        if not visible:
                            raise ValueError('all-atoms view did not activate')
                    target.scroll_into_view_if_needed()
                    if not target.evaluate("""el => [...el.querySelectorAll('canvas')].some(c =>
                        c.width > 0 && c.height > 0 &&
                        c.getBoundingClientRect().width > 0 &&
                        c.getBoundingClientRect().height > 0)"""):
                        raise ValueError('no sized browser canvas for '+panel)
                    page.evaluate('() => new Promise(r => requestAnimationFrame(() => requestAnimationFrame(r)))')
                    result['stage'] = 'capture'
                    target.screenshot(path=captures/screenshots[list(PANELS).index(panel)], timeout=30000)
                if result['errors']:
                    raise ValueError('page errors during capture')
                # Keep per-panel promise times; total wall time includes navigation/CDN.
                result['browser_render_seconds'] = {
                    key: timing[key]['new_plot_ms']/1000 for key in PANELS}
            finally:
                browser.close()
        result['stage'] = 'seal'
        stage = 'complete'
    except Exception as error:
        result['error'] = f'{type(error).__name__}: {error}'[:1000]
        raise
    finally:
        # Reuse the BTK receipt/PNG checker, including SHA and current run identity.
        sealed = write_capture_evidence_cli([str(captures),'--project','chromium-desktop',
            '--captures',','.join(screenshots),'--sha',sha,'--run-id',run_id,
            '--run-attempt',attempt,'--stage',stage])
        result['capture_status'] = stage if sealed == 0 else 'failed'
        if stage == 'complete' and sealed == 0:
            result['stage'] = 'complete'
        elif stage == 'complete':
            result['stage'] = 'seal-failed'
        (captures/'browser.json').write_text(json.dumps(result,ensure_ascii=False,
            allow_nan=False,indent=2)+'\n',encoding='utf-8')
        print(json.dumps(result,ensure_ascii=False,allow_nan=False))
        if stage == 'complete' and sealed:
            raise ValueError('BrowserTestKit rejected capture receipt')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directory',type=Path)
    capture(parser.parse_args().directory)
