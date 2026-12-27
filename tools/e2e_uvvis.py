"""Opens the UV–Vis spectrum in the panel about a molecule, presses its bands and rows and looks at what lights up in 3D, steps through
the bands on the card, looks at the colour, and saves the chart. On a desktop with a mouse, on a phone with a finger, on the phone turned on its side, and on two small phones.
tools/check_live.py does the same on the published page.

    python tools/e2e_uvvis.py [folder]     with a folder: keeps pictures there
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

SIZES = [((1440, 900), False), ((390, 844), True), ((844, 390), True), ((360, 640), True), ((320, 568), True)]
ROWS = '[...document.querySelectorAll("#uv .bands b")].map((b) => +b.textContent)'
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


# an all-trans CH₃–(CH=CH)11–CH₃, flat: no example is a long polyene
POLYENE = '''(async () => { const { Molecule } = await import('./src/molecule.js'), m = new Molecule(), c = [];
  for (let k = 0; k < 24; k++) c.push(m.addAtom(6, [k * 1.23, k % 2 ? 0.35 : -0.35, 0]));
  for (let k = 0; k < 23; k++) m.addBond(c[k], c[k + 1], k % 2 ? 2 : 1);
  c.forEach((a, k) => { const y = k % 2 ? 1 : -1, x = k ? 0 : -1; for (const d of k && k < 23 ? [[0, y * 1.09, 0]] : [[x * 0.5, y * 0.9, 0.4], [x * 0.5, y * 0.9, -0.4], [k ? 1 : -1, -y * 0.3, 0]]) m.addBond(a, m.addAtom(1, a.p.map((v, n) => v + d[n]))); });
  vesper.open(m, 'Long polyene'); })()'''


def use(p, press, check, shot):
    p.js(CATCH)
    settle = lambda: (p.js('new Promise((done) => setTimeout(done, 60))'), p.wait('vesper.idle()', timeout=30))
    card = lambda: not p.js('document.querySelector("#card").hidden')
    hue = lambda root: p.js(f'document.querySelector("{root} .hue")?.textContent')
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
        p.js('document.querySelector("#uv").scrollIntoView({ block: "start" })')

    def press_in(selector):
        p.js(f'document.querySelector({selector!r}).scrollIntoView({{ block: "center" }})')
        press(selector)

    def row(at):
        k = p.js(ROWS).index(at)
        press_in(f'#uv .bands button:nth-child({k + 1})')
        settle()

    def peak(root, at):
        """Presses the chart itself, at a wavelength."""
        p.js(f'document.querySelector("{root} .ir svg").scrollIntoView({{ block: "center" }})')
        x = p.js(f'(async () => {{ const {{ layUv }} = await import("./src/uvvis.js"), s = document.querySelector("{root} .ir svg"), r = s.getBoundingClientRect(), v = s.viewBox.baseVal; return [r.left + layUv([], {{ width: v.width, height: v.height }}).x({at}) * r.width / v.width, r.top + r.height * 0.4]; }})()')
        press(*x)
        settle()

    for name in ('Methane', 'Water', 'Ethanol'):
        example(name)
        about()
        check(f'{name}: no band, and why', p.js('[document.querySelector("#uv").textContent, document.querySelectorAll("#uv button, #uv svg").length]'), lambda v: 'No chromophore that absorbs above 200 nm' in v[0] and v[1] == 0)
        press('#sheet-close')
    for name, want in (('Acetone', [279]), ('Benzene', [204, 254]), ('Aniline', [230, 280]), ('Naphthalene', [221, 275, 312]), ('Caffeine', [205, 273]), ('Vanillin', [282, 316, 328])):
        example(name)
        about()
        check(f'{name}: its bands and colour', [p.js(ROWS), hue('#uv')], [want, 'Colourless (UV only)'])
        if name != 'Vanillin':
            press('#sheet-close')
    check('it stands below the mass spectrum', p.js('document.querySelector("#ms").compareDocumentPosition(document.querySelector("#uv"))'), 4)
    check('the chart stands whole in the panel', p.js(CHART + '("#uv")'), '')
    check('and nothing there is wider than the panel', p.js('document.querySelector("#sheet-body").scrollWidth <= document.querySelector("#sheet-body").clientWidth'))
    check('it is called estimated', p.js('document.querySelector("#uv").textContent'), lambda t: 'Estimated colour' in t and 'Estimated: λmax' in t)
    shot('panel')
    check('to begin with nothing is lit', p.js(LIT), dark)

    row(282)
    shot('ring')
    check('a row lights up the ring with what is on it, and the panel makes way', [p.js('document.querySelector("#sheet").hidden'), p.js(SAYS)], [True, '282 nm: π→π*'])
    check('ring, C=O and both O', p.js(LIT), lambda v: v[0].split().count('6') >= 7 and v[0].split().count('8') >= 2 and v[1] >= 8)
    check('it can be seen', p.js(GLOW), lambda n: n > 80)
    check('nothing covers the molecule', p.js(WRONG), [])
    check('the whole card can be read', [p.js(READABLE), p.js(CHART + '("#card")')], ['', ''])
    peak('#card', 330)
    check('a band in the chart on the card: the lone pairs of C=O', [p.js(LIT), p.js(SAYS)], [['6 8', 1], '328 nm: n→π*'])
    press_in('#card [data-act=uv-next]')
    settle()
    check('the next after the last is the first', [p.js(SAYS), p.js('document.activeElement.dataset.act')], ['282 nm: π→π*', 'uv-next'])
    press_in('#card [data-act=uv-back]')
    press_in('#card [data-act=uv-back]')
    settle()
    check('and back again', [p.js(SAYS), p.js('document.activeElement.dataset.act')], ['316 nm: π→π*', 'uv-back'])
    wrong = []
    for _ in range(3):
        p.js('document.querySelector("#card [data-act=uv-next]").click()')
        settle()
        wrong += [f'{p.js(SAYS)}: {w}' for w in (p.js(WRONG), p.js(READABLE)) if w]
    check('with any of its bands nothing covers anything else', wrong, [])
    about()
    check('in the panel the lit one is marked', p.js('[...document.querySelectorAll("#uv [aria-pressed=true][data-key] b")].map((b) => b.textContent)'), ['316'])
    peak('#uv', 275)
    check('a band in the chart of the panel', p.js(SAYS), '282 nm: π→π*')
    peak('#card', 275)
    check('pressed again it goes out, and the chart stays with the colour', [p.js(LIT), card(), hue('#card')], [dark, True, 'Colourless (UV only)'])
    press_in('#card [data-act=groups-close]')
    settle()
    check('Close puts the card away', [card(), p.js('document.activeElement.id')], [False, 'formula'])

    for theme in ('dark', 'light'):
        press('#look')
        p.wait(PANEL_UP)
        p.js(f'document.querySelector("#sheet [data-act=theme][data-value={theme}]").click()')
        press('#sheet-close')
        about()
        check(f'{theme}: the chart can be read', p.js(CONTRAST + '("#uv")'), lambda c: c >= 4.5)
        row(328)
        shot(theme)
        check(f'{theme}: on the card too', p.js(CONTRAST + '("#card")'), lambda c: c >= 4.5)
        p.key('Escape')
        settle()
        check(f'{theme}: Esc puts it out', [p.js(LIT), card()], [dark, False])

    about()
    row(328)
    p.js('{ const v = vesper, m = v.state.mol; v.build.transmute(m, m.atoms.find((a) => a.el === 1), 9); v.open(m.clone(), ""); }')
    settle()
    check('an edit puts it out', [p.js(LIT), card()], [dark, False])
    press('#undo')
    settle()

    # a molecule with a colour
    p.js(POLYENE)
    settle()
    about()
    check('a long polyene is coloured', [p.js(ROWS), hue('#uv')], lambda v: v[0] == [446] and v[1] in ('Yellow', 'Orange'))
    check('its swatch has a colour', p.js('getComputedStyle(document.querySelector("#uv .hue i")).backgroundColor'), lambda c: c not in ('rgb(255, 255, 255)', 'rgba(0, 0, 0, 0)'))
    press_in('#uv [data-act=uv-svg]')
    p.wait('files.length === 1', timeout=5)
    f = p.js('files.splice(0)')[0]
    check('Save UV–Vis SVG: a file', f[:2], ['Long polyene UV-Vis.svg', 'image/svg+xml'])
    tag = '{http://www.w3.org/2000/svg}'
    r = ET.fromstring(f[2])
    texts = [t.text for t in r.iter(tag + 'text')]
    check('with a title, on white, with no colour of the page', [r.find(tag + 'title').text, r.find(tag + 'rect').get('fill'), 'var(' in f[2]], ['Long polyene: estimated UV–Vis spectrum', '#ffffff', False])
    check('with λmax, the band and the colour in words', [t for t in texts if t], lambda v: '446' in v and any(t.startswith('Estimated colour: ') for t in v) and any(t.startswith('446 nm') for t in v))
    check('and the rainbow', len([g for g in r.iter(tag + 'g') if g.get('class') == 'rainbow'][0]), lambda n: n > 10)
    check('a browser shows it as a picture', p.js('''new Promise((done) => { const i = new Image(); i.onload = () => done(i.width > 900 && i.height > 400); i.onerror = () => done('broken');
        i.src = 'data:image/svg+xml,' + encodeURIComponent(TEXT); })'''.replace('TEXT', repr(f[2]))))
    if shot('polyene-panel') is not None:
        Path(shot('polyene-panel')).with_suffix('.svg').write_text(f[2], encoding='utf-8')
    row(446)
    check('the whole chain lights up', [p.js(LIT), p.js(SAYS)], [[' '.join(['6'] * 22), 21], '446 nm: π→π*'])
    check('and the rule adds up on the card', p.js('document.querySelector("#card").textContent'), lambda t: '114 + 10' in t and '= 446 nm' in t)
    check('nothing covers anything else', [p.js(WRONG), p.js(READABLE)], [[], ''])
    shot('polyene')
    press('#tools [data-tool=inspect]')
    settle()
    check('another tool puts it out', [p.js(LIT), card()], [dark, False])
    press('#tools [data-tool=build]')
    example('Acetone')


def run(size, touch, visit=first_visit, shots=None):
    lines, bad = [f'--- UV–Vis spectrum, {size[0]} x {size[1]}'], []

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
                check('the phone turned with the panel up: the chart fits', p.js(CHART + '("#uv")'), '')
                turn(*size)
                p.js('document.querySelector("#sheet-close").click()')
                p.js('document.querySelector("#formula").click(); document.querySelector("#uv [data-key]").dispatchEvent(new MouseEvent("click", { bubbles: true })); 0')
                time.sleep(0.2)
                turn(size[1], size[0])
                check('the phone turned: the focus stays on the card', p.js('document.activeElement.dataset.act'), 'uv-next')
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
