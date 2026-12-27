"""Opens the infrared spectrum in the panel about a molecule, presses its dips and rows and looks at what lights up in 3D, steps through
the bands on the card, and saves the chart. On a desktop with a mouse, on a phone with a finger, and on the phone turned on its side.
tools/check_live.py does the same on the published page.

    python tools/e2e_ir.py [folder]     with a folder: keeps pictures there
"""
import sys
import time
import xml.etree.ElementTree as ET
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / 'tools'))
from browser import Browser  # noqa: E402
from e2e_groups import GLOW, LIT  # noqa: E402
from e2e_layout import READABLE, WRONG  # noqa: E402
from e2e_mirror import PANEL_UP, first_visit  # noqa: E402
from e2e_skeletal import CATCH  # noqa: E402

SIZES = [((1440, 900), False), ((390, 844), True), ((844, 390), True)]
ROWS = '[...document.querySelectorAll("#ir .bands b")].map((b) => +b.textContent)'
SAYS = 'document.querySelector("#card p b").textContent'
# the chart stands whole in its place, its letters can be read and none lies on another
CHART = '''((root) => { const s = document.querySelector(root + ' .ir svg'), r = s.getBoundingClientRect(), c = document.querySelector(root).getBoundingClientRect();
  if (r.left < c.left || r.right > c.right || r.width < 200) return 'does not fit: ' + [r.left, r.right, c.left, c.right];
  const size = 11 * r.height / s.viewBox.baseVal.height; if (size < 10 || size > 13) return 'letters of ' + size;
  const t = [...s.querySelectorAll('text')].map((e) => [e.textContent, e.getBoundingClientRect()]);
  for (const [n, a] of t) { if (a.left < r.left - 1 || a.right > r.right + 1 || a.top < r.top - 1 || a.bottom > r.bottom + 1) return 'outside: ' + n;
    for (const [m, b] of t) if (a !== b && a.left < b.right && a.right > b.left && a.top < b.bottom && a.bottom > b.top) return n + ' on ' + m; }
  return ''; })'''
CONTRAST = '''((root) => { const lum = (c) => { const [r, g, b] = c.match(/[\\d.]+/g).slice(0, 3).map((x) => (x /= 255) <= 0.03928 ? x / 12.92 : ((x + 0.055) / 1.055) ** 2.4); return 0.2126 * r + 0.7152 * g + 0.0722 * b; };
  const g = lum(getComputedStyle(document.querySelector(root + ' .ir')).backgroundColor), all = [...document.querySelectorAll(root + ' .ir text')].map((t) => getComputedStyle(t).fill).concat(getComputedStyle(document.querySelector(root + ' .curve')).stroke);
  return Math.min(...all.map((c) => { const l = lum(c); return (Math.max(l, g) + 0.05) / (Math.min(l, g) + 0.05); })); })'''


def use(p, press, check, shot):
    p.js(CATCH)
    settle = lambda: (p.js('new Promise((done) => setTimeout(done, 60))'), p.wait('vesper.idle()', timeout=30))
    card = lambda: not p.js('document.querySelector("#card").hidden')
    dark = ['', 0]

    def example(title):
        press('#menu')
        p.wait(PANEL_UP)
        press('#sheet [data-act=examples]')
        p.wait('!!document.querySelector(".tile[data-s]")', timeout=20)
        p.js(f'[...document.querySelectorAll(".tile")].find((t) => t.querySelector("b").textContent === {title!r}).click()')
        settle()

    def about():
        press('#formula')
        p.wait(PANEL_UP)
        p.js('document.querySelector("#ir").scrollIntoView({ block: "start" })')

    def press_in(selector):
        p.js(f'document.querySelector({selector!r}).scrollIntoView({{ block: "center" }})')
        press(selector)

    def row(at):
        k = p.js(ROWS).index(at)
        press_in(f'#ir .bands button:nth-child({k + 1})')
        settle()

    def dip(root, at):
        """Presses the chart itself, at a wavenumber."""
        p.js(f'document.querySelector("{root} .ir svg").scrollIntoView({{ block: "center" }})')
        x = p.js(f'(async () => {{ const {{ layIr }} = await import("./src/ir.js"), s = document.querySelector("{root} .ir svg"), r = s.getBoundingClientRect(), v = s.viewBox.baseVal; return [r.left + layIr([], {{ width: v.width, height: v.height }}).x({at}) * r.width / v.width, r.top + r.height * 0.4]; }})()')
        press(*x)
        settle()

    for name, want in (('Acetone', [2960, 1715, 1455, 1365]), ('Acetonitrile', [2960, 2250, 1455, 1378]), ('Benzene', [3040, 1495, 674]), ('Ethanol', [3340, 2960, 1455, 1378, 1050]),
                       ('Aspirin', [3040, 3000, 2960, 1765, 1690, 1600, 1495, 1455, 1365, 1280, 1200, 930, 750])):
        example(name)
        about()
        check(f'{name}: its bands', p.js(ROWS), want)
        if name != 'Aspirin':
            press('#sheet-close')
    check('the chart stands whole in the panel', p.js(CHART + '("#sheet-body")'), '')
    check('and nothing there is wider than the panel', p.js('document.querySelector("#sheet-body").scrollWidth <= document.querySelector("#sheet-body").clientWidth'))
    shot('panel')
    check('to begin with nothing is lit', p.js(LIT), dark)

    row(1765)
    shot('ester')
    check('a row lights up the C=O of the ester, and the panel makes way', [p.js('document.querySelector("#sheet").hidden'), p.js(LIT), p.js(SAYS)], [True, ['6 8', 1], '1765 cm⁻¹: C=O stretch'])
    check('it can be seen', p.js(GLOW), lambda n: n > 80)
    check('nothing covers the molecule', p.js(WRONG), [])
    check('the whole card can be read', [p.js(READABLE), p.js(CHART + '("#card")')], ['', ''])
    dip('#card', 750)
    check('a dip in the chart on the card: the H of the ring', [p.js(LIT), p.js(SAYS)], [['1 1 1 1 6 6 6 6', 4], '750 cm⁻¹: =C–H bend'])
    shot('ring-h')
    press_in('#card [data-act=band-next]')
    settle()
    check('the next after the last is the first', [p.js(SAYS), p.js('document.activeElement.dataset.act')], ['3040 cm⁻¹: =C–H stretch', 'band-next'])
    press_in('#card [data-act=band-back]')
    press_in('#card [data-act=band-back]')
    settle()
    check('and back again', [p.js(SAYS), p.js('document.activeElement.dataset.act')], ['930 cm⁻¹: O–H bend', 'band-back'])
    # every band, one after the other: the card always fits
    wrong = []
    for _ in range(13):
        p.js('document.querySelector("#card [data-act=band-next]").click()')
        settle()
        wrong += [f'{p.js(SAYS)}: {w}' for w in (p.js(WRONG), p.js(READABLE)) if w]
    check('with any of its bands nothing covers anything else', wrong, [])
    about()
    check('in the panel the lit one is marked', p.js('[...document.querySelectorAll("#ir [aria-pressed=true][data-key] b")].map((b) => b.textContent)'), ['930'])
    dip('#sheet-body', 1600)
    check('a dip in the chart of the panel: the ring', [p.js(LIT), p.js(SAYS)], [['6 6 6 6 6 6', 6], '1600 cm⁻¹: C=C stretch'])
    dip('#card', 1600)
    check('pressed again it goes out, and the chart stays', [p.js(LIT), card()], [dark, True])
    press_in('#card [data-act=groups-close]')
    settle()
    check('Close puts the card away', [card(), p.js('document.activeElement.id')], [False, 'formula'])

    for theme in ('dark', 'light'):
        press('#look')
        p.wait(PANEL_UP)
        p.js(f'document.querySelector("#sheet [data-act=theme][data-value={theme}]").click()')
        press('#sheet-close')
        about()
        check(f'{theme}: the chart can be read', p.js(CONTRAST + '("#sheet-body")'), lambda c: c >= 4.5)
        row(1690)
        shot(theme)
        check(f'{theme}: on the card too', p.js(CONTRAST + '("#card")'), lambda c: c >= 4.5)
        p.key('Escape')
        settle()
        check(f'{theme}: Esc puts it out', [p.js(LIT), card()], [dark, False])

    # an edit, undo behind the panel and another molecule put it out
    about()
    row(1690)
    p.js('{ const v = vesper, m = v.state.mol; v.build.transmute(m, m.atoms.find((a) => a.el === 1), 9); v.open(m.clone(), ""); }')
    settle()
    check('an edit puts it out', [p.js(LIT), card()], [dark, False])
    press('#undo')
    settle()

    example('Ethanol')
    about()
    press_in('#ir [data-value=dilute]')
    check('in a dilute solution the O–H is free', [p.js(ROWS)[0], p.js('document.activeElement.dataset.value'), p.js('document.querySelector("#ir .bands small").textContent')], [3620, 'dilute', 'alcohol, free · medium, sharp'])
    press_in('#ir [data-act=ir-svg]')
    press_in('#ir [data-value=pure]')
    press_in('#ir [data-act=ir-svg]')
    p.wait('files.length === 2', timeout=5)
    files = p.js('files.splice(0)')
    check('Save IR SVG: a file each time', [f[:2] for f in files], [['Ethanol IR.svg', 'image/svg+xml']] * 2)
    tag = '{http://www.w3.org/2000/svg}'
    roots = [ET.fromstring(f[2]) for f in files]
    check('with a title, on white, with no colour of the page', [[r.find(tag + 'title').text, r.find(tag + 'rect').get('fill'), 'var(' in f[2]] for r, f in zip(roots, files)],
          [['Ethanol: estimated infrared spectrum, dilute solution', '#ffffff', False], ['Ethanol: estimated infrared spectrum', '#ffffff', False]])
    check('and every band listed', [t.text for t in roots[1].iter(tag + 'text') if t.get('class') == 'row'],
          lambda v: len(v) == 5 and v[0] == '3340  O–H stretch, alcohol (strong, broad)' and v[1].startswith('2960, 2925, 2860  C–H stretch'))
    check('a browser shows it as a picture', p.js('''new Promise((done) => { const i = new Image(); i.onload = () => done(i.width > 900 && i.height > 400); i.onerror = () => done('broken');
        i.src = 'data:image/svg+xml,' + encodeURIComponent(TEXT); })'''.replace('TEXT', repr(files[1][2]))))
    if shot('ethanol') is not None:
        Path(shot('ethanol')).with_suffix('.svg').write_text(files[1][2], encoding='utf-8')
    row(3340)
    check('the O–H of ethanol', [p.js(LIT), p.js(SAYS)], [['1 8', 1], '3340 cm⁻¹: O–H stretch'])
    press('#tools [data-tool=inspect]')
    settle()
    check('another tool puts it out', [p.js(LIT), card()], [dark, False])
    press('#tools [data-tool=build]')
    # dilute is still chosen, but acetone has no O–H: it is not called dilute
    about()
    press_in('#ir [data-value=dilute]')
    press('#sheet-close')
    example('Acetone')
    about()
    press_in('#ir [data-act=ir-svg]')
    p.wait('files.length === 1', timeout=5)
    check('a molecule with one spectrum is not called dilute', [p.js('document.querySelectorAll("#ir [data-value]").length'), 'dilute' in p.js('files.splice(0)')[0][2]], [0, False])
    row(1715)
    check('nor on the card', p.js('document.querySelector("#card h3").textContent'), 'Infrared spectrum')
    example('Ethanol')
    about()
    press_in('#ir [data-value=pure]')
    press('#sheet-close')
    # the shape alone changes what the H of a C=C do: half a turn of it, with the panel opened before and after
    example('(Z)-2-Butene')
    about()
    check('(Z)-2-butene', p.js(ROWS), [3080, 2960, 1650, 1455, 1378, 700])
    row(700)
    p.js('''{ const v = vesper, m = v.state.mol; v.setTool?.('twist'); const b = m.bonds.find((b) => b.order === 2), far = new Set([b.b]);
        for (const x of far) for (const c of x.bonds) for (const y of [c.a, c.b]) if (y !== b.a) far.add(y);
        const u = b.b.p.map((x, k) => x - b.a.p[k]), l = Math.hypot(...u), n = u.map((x) => x / l);
        for (const a of far) { const w = a.p.map((x, k) => x - b.a.p[k]), t = w.reduce((s, x, k) => s + x * n[k], 0); a.p = w.map((x, k) => b.a.p[k] + 2 * t * n[k] - x); } v.redraw(); }''')
    settle()
    about()
    check('turned to E by its shape alone', p.js(ROWS), [3080, 2960, 1455, 1378, 965])
    row(965)
    check('and its band lights up', p.js(SAYS), '965 cm⁻¹: =C–H bend')
    example('Sulfur hexafluoride')
    about()
    check('a molecule without a band is answered in words', p.js('[document.querySelector("#ir").textContent, document.querySelectorAll("#ir button, #ir svg").length]'), lambda v: 'nothing on the bonds' in v[0] and v[1] == 0)
    press('#sheet-close')
    example('Methane')


def run(size, touch, visit=first_visit, shots=None):
    lines, bad = [f'--- infrared spectrum, {size[0]} x {size[1]}'], []

    def check(what, got, want=True):
        good = got == want if not callable(want) else want(got)
        lines.append(('ok    ' if good else 'FAIL  ') + what + ('' if good else f'   got {got!r}'))
        if not good:
            bad.append(f'{size[0]} x {size[1]}, {what}')

    def shot(name):
        if not shots:
            return None
        path = shots / f'{size[0]}-{name}.png'
        p.screenshot(path)
        return path

    try:
        with Browser(root=ROOT, size=size, touch=touch) as b:
            p = b.page
            visit(p)
            use(p, p.tap if touch else p.click, check, shot)
            if touch:      # the phone is turned with the card up
                p.js('document.querySelector("#formula").click()')
                turn = lambda w, h: (p.call('Emulation.setDeviceMetricsOverride', width=w, height=h, deviceScaleFactor=1, mobile=True), time.sleep(0.3), p.wait('vesper.idle()'))
                turn(size[1], size[0])
                check('the phone turned with the panel up: the chart fits', p.js(CHART + '("#sheet-body")'), '')
                turn(*size)
                p.js('document.querySelector("#sheet-close").click()')
                p.js('document.querySelector("#formula").click(); document.querySelector("#ir [data-key]").dispatchEvent(new MouseEvent("click", { bubbles: true })); 0')
                time.sleep(0.2)
                turn(size[1], size[0])
                check('the phone turned: the focus stays on the card', p.js('document.activeElement.dataset.act'), 'band-next')
                shot('turned')
                check('the phone turned: the chart fits its new place', [p.js(CHART + '("#card")'), p.js(WRONG), p.js(READABLE)], ['', [], ''])
            check('no errors in the console', [e for e in p.errors() if 'goatcounter' not in e and not (e.startswith('network:') and '(Script)' in e)], [])
    except Exception as e:      # the other sizes are still told of
        check('it runs to the end', f'{type(e).__name__}: {e}', '')
    return lines, bad


def run_all(**more):
    failed = []
    with ThreadPoolExecutor(3) as pool:
        for lines, bad in pool.map(lambda s: run(*s, **more), SIZES):
            print('\n'.join(lines), flush=True)
            failed += bad
    return failed


def main():
    shots = Path(sys.argv[1]) if len(sys.argv) > 1 else None
    failed = run_all(shots=shots)
    print(f'{len(failed)} failed' if failed else 'all passed')
    sys.exit(1 if failed else 0)


if __name__ == '__main__':
    sys.stdout.reconfigure(encoding='utf-8')
    main()
