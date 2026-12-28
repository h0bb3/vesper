"""Opens Stereochemistry in the panel about a molecule, presses its stereocentres and double bonds, looks at how the molecule turns
(priority 4 behind the centre, 1 to 2 to 3 clockwise for R) and in which colours its groups light up, steps through them on the card,
and saves the figure. On a desktop with a mouse, on a phone with a finger, on the phone turned on its side, and on two small phones.
tools/check_live.py does the same on the published page.

    python tools/e2e_stereo.py [folder]     with a folder: keeps pictures there
"""
import sys
import time
import xml.etree.ElementTree as ET
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / 'tools'))
from browser import Browser  # noqa: E402
from e2e_groups import LIT  # noqa: E402
from e2e_layout import FREE, READABLE, WRONG, first_visit  # noqa: E402
from e2e_mirror import PANEL_UP  # noqa: E402
from e2e_skeletal import CATCH  # noqa: E402

SIZES = [((1440, 900), False), ((390, 844), True), ((844, 390), True), ((360, 640), True), ((320, 568), True)]
SAYS = 'document.querySelector("#card p b")?.textContent'
ROWS = '[...document.querySelectorAll("#stereo .bands button")].map((b) => b.querySelector("b").textContent + " " + [...b.querySelectorAll(".ranked")].map((r) => r.textContent).join(" "))'
# the priorities as they stand on the screen: each group's first atom, from the centre, in angstrom (x to the right, y up, z towards the eye)
SEEN = '''((middle) => { const v = vesper, { right, up, back } = v.camera.axes(), m = v.state.mol, c = m.atoms[middle].p;
  return v.scene.ranks.map(({ atom, text }) => { const d = atom.p.map((x, k) => x - c[k]), dot = (a) => +a.reduce((s, x, k) => s + x * d[k], 0).toFixed(2); return [text, dot(right), dot(up), dot(back)]; }); })'''
# pixels in the light of each priority. Read in the frame that draws them: they are not kept
TONES = '''new Promise((done) => { vesper.redraw(); requestAnimationFrame(() => {
  const gl = document.querySelector("#gl"), c = document.createElement("canvas"); c.width = gl.width; c.height = gl.height;
  const x = c.getContext("2d"); x.drawImage(gl, 0, 0); const d = x.getImageData(0, 0, c.width, c.height).data, n = [0, 0, 0];
  for (let i = 0; i < d.length; i += 4) { const [r, g, b] = d.subarray(i, i + 3);
    if (r > g * 1.6 && b > g * 1.15 && r > 120) n[0]++; else if (r > b * 1.7 && r > g * 1.15 && g > b * 1.1 && r > 110) n[1]++; else if (b > r * 1.7 && g > r * 1.2 && b > 110) n[2]++; }
  done(n); }); })'''
# the figure stands whole in its place and its letters can be read
FIGURE = '''((root) => { const s = document.querySelector(root + ' .cip svg'), r = s.getBoundingClientRect(), c = document.querySelector(root).getBoundingClientRect();
  if (r.left < c.left || r.right > c.right || r.width < 100) return 'does not fit: ' + [r.left, r.right, c.left, c.right];
  const size = 12.5 * r.height / s.viewBox.baseVal.height; if (size < 9.5 || size > 14) return 'numbers of ' + size;
  for (const e of s.querySelectorAll('text, circle')) { const b = e.getBoundingClientRect(); if (b.left < r.left - 1 || b.right > r.right + 1 || b.top < r.top - 1.5 || b.bottom > r.bottom + 1.5) return 'outside: ' + e.textContent; }
  return ''; })'''
CONTRAST = '''((root) => { const lum = (c) => { const [r, g, b] = c.match(/[\\d.]+/g).slice(0, 3).map((x) => (x /= 255) <= 0.03928 ? x / 12.92 : ((x + 0.055) / 1.055) ** 2.4); return 0.2126 * r + 0.7152 * g + 0.0722 * b; };
  const ratio = (a, b) => (Math.max(lum(a), lum(b)) + 0.05) / (Math.min(lum(a), lum(b)) + 0.05), ground = getComputedStyle(document.querySelector(root + ' .cip')).backgroundColor;
  return Math.min(...[...document.querySelectorAll(root + ' .cip text')].map((t) => ratio(getComputedStyle(t).fill, t.classList.contains('rank') ? getComputedStyle(t.previousElementSibling).fill : ground)),
    ...[...document.querySelectorAll(root + ' .rank:not(text)')].map((e) => ratio(getComputedStyle(e).color, getComputedStyle(e).backgroundColor))); })'''
# butenedioic acid, flat: E is fumaric acid, Z maleic acid
ACID = '''((cis) => { const M = vesper.state.mol.constructor, m = new M(), a = m.addAtom(6, [-0.67, 0, 0]), b = m.addAtom(6, [0.67, 0, 0]), y2 = cis ? 1 : -1; m.addBond(a, b, 2);
  for (const [from, x, y] of [[a, -1.45, 1.25], [b, 1.45, 1.25 * y2]]) { const s = Math.sign(x), t = Math.sign(y), c = m.addAtom(6, [x, y, 0]); m.addBond(from, c); m.addBond(c, m.addAtom(8, [x + s * 1.2, y, 0]), 2);
    const o = m.addAtom(8, [x - s * 0.5, y + t * 1.25, 0]); m.addBond(c, o); m.addBond(o, m.addAtom(1, [x + s * 0.2, y + t * 1.9, 0])); m.addBond(from, m.addAtom(1, [Math.sign(x) * 1.2, -t * 0.95, 0])); }
  vesper.open(m, cis ? 'Maleic acid' : 'Fumaric acid'); })'''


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
        p.js('document.querySelector("#stereo")?.scrollIntoView({ block: "start" })')

    def press_in(selector):
        p.js(f'document.querySelector({selector!r}).scrollIntoView({{ block: "center" }})')
        press(selector)

    def row(k=1):
        press_in(f'#stereo .bands button:nth-child({k})')
        settle()

    def seen():
        return {t: (x, y, z) for t, x, y, z in p.js(SEEN + '(vesper.state.mol.atoms.findIndex((a) => a.i === +vesper.state.groups.on.slice(1)))')}

    def textbook(label):
        """1 up, 4 straight behind, 2 to the right for R and to the left for S."""
        s, way = seen(), 1 if label == 'R' else -1
        return abs(s['1'][0]) < 0.05 and s['1'][1] > 0.5 and s['2'][0] * way > 0.5 and s['3'][0] * way < -0.5 and s['4'][2] < -0.9 and abs(s['4'][0]) + abs(s['4'][1]) < 0.05

    example('L-Alanine')
    about()
    check('it stands above the acids and bases', p.js('document.querySelector("#stereo").compareDocumentPosition(document.querySelector("#acid"))'), 4)
    check('L-alanine is chiral, with one S centre and its four groups in order', [p.js('document.querySelector("#stereo dd").firstChild.textContent'), p.js(ROWS)], ['Chiral', ['S 1NH₂ 2COOH 3CH₃ 4H']])
    check('and it is said what decides each step', p.js('document.querySelector("#stereo .bands small").textContent'),
          lambda t: '1 before 2: N before C, atomic number 7 > 6' in t and '2 before 3: C(O, O, O) before C(H, H, H) in sphere 2' in t)
    check('the figure stands whole in the panel', p.js(FIGURE + '("#stereo")'), '')
    check('and nothing there is wider than the panel', p.js('document.querySelector("#sheet-body").scrollWidth <= document.querySelector("#sheet-body").clientWidth'))
    shot('panel')
    check('to begin with nothing is lit', p.js(LIT), dark)
    row()
    shot('alanine')
    check('the row lights up all four groups and their bonds, and the panel makes way', [p.js('document.querySelector("#sheet").hidden'), p.js(LIT), p.js(SAYS)],
          [True, ['1 1 1 1 1 1 1 6 6 6 7 8 8', 12], 'S: 1 → 2 → 3 runs anticlockwise'])
    check('the molecule turns: 4 behind, 1 up, 2 and 3 anticlockwise', textbook('S'), True)
    check('each group has the colour of its priority', p.js(TONES), lambda n: min(n) > 40)
    check('nothing covers the molecule, and there is room for it', [p.js(WRONG), p.js(FREE) > 130], [[], True])
    check('the whole card can be read', [p.js(READABLE), p.js(FIGURE + '("#card")')], ['', ''])
    p.js('vesper.camera.rotate(150, 60); vesper.redraw()')
    settle()
    check('turned by hand it no longer stands so', textbook('S'), False)
    press_in('#card [data-act=stereo-look]')
    settle()
    check('Turn to view brings it back', [textbook('S'), p.js(LIT)[1]], [True, 12])
    press_in('#card [data-act=stereo-svg]')
    p.wait('files.length === 1', timeout=5)
    f = p.js('files.splice(0)')[0]
    check('Save SVG: a file', [f[0].startswith('L-Alanine S-'), f[0].endswith('.svg'), f[1]], [True, True, 'image/svg+xml'])
    tag = '{http://www.w3.org/2000/svg}'
    r = ET.fromstring(f[2])
    check('with a title, on white, with no colour of the page', [r.find(tag + 'title').text, r.find(tag + 'rect').get('fill'), 'var(' in f[2]], ['L-Alanine: stereocentre S, NH₂ > COOH > CH₃ > H', '#ffffff', False])
    check('and the reasons in words', ' '.join(''.join(t.itertext()) for t in r.iter(tag + 'text')), lambda t: 'anticlockwise' in t and 'C(O, O, O) before C(H, H, H) in sphere 2' in t)
    check('a browser shows it as a picture', p.js('''new Promise((done) => { const i = new Image(); i.onload = () => done(i.width === 600 && i.height > 300); i.onerror = () => done('broken');
        i.src = 'data:image/svg+xml,' + encodeURIComponent(TEXT); })'''.replace('TEXT', repr(f[2]))))
    if shot('file') is not None:
        Path(shot('file')).with_suffix('.svg').write_text(f[2], encoding='utf-8')

    # with the hydrogens on carbon hidden, the one with priority 4 is still there
    p.js('vesper.settings.hydrogens = false; vesper.redraw()')
    settle()
    check('a hidden hydrogen with a priority is drawn', p.js('vesper.scene.atoms.filter(({ atom }) => atom.el === 1 && atom.bonds[0] && [atom.bonds[0].a, atom.bonds[0].b].some((x) => x.el === 6)).length'), 1)
    p.js('vesper.settings.hydrogens = true; vesper.redraw()')
    press_in('#card [data-act=groups-close]')
    settle()
    check('Close puts the card away', [card(), p.js(LIT), p.js('vesper.scene.ranks.length'), p.js('document.activeElement.id')], [False, dark, 0, 'formula'])

    example('(S)-Ibuprofen')
    about()
    check('ibuprofen: one S centre, the acid before the ring', p.js(ROWS), lambda v: len(v) == 1 and v[0].startswith('S 1COOH 2') and v[0].endswith('3CH₃ 4H'))
    row()
    shot('ibuprofen')
    check('ibuprofen turns too, in sight', [textbook('S'), p.js(WRONG), p.js(READABLE)], [True, [], ''])

    example('meso-Tartaric acid')
    about()
    check('meso-tartaric acid is called meso', [p.js('document.querySelector("#stereo dd").firstChild.textContent'), sorted(v[0] for v in p.js(ROWS))], ['Meso', ['R', 'S']])
    row()
    first = p.js(SAYS)[0]
    check('the first of its centres', [textbook(first), p.js('document.querySelector("#card output").textContent')], [True, '1 of 2'])
    press_in('#card [data-act=stereo-next]')
    settle()
    second = p.js(SAYS)[0]
    check('the next one has the other hand, and the molecule turns to it', [sorted([first, second]), textbook(second), p.js('document.activeElement.dataset.act')], [['R', 'S'], True, 'stereo-next'])
    press_in('#card [data-act=stereo-next]')
    settle()
    check('and round to the first again', p.js(SAYS)[0], first)
    about()
    check('in the panel the lit row is marked', p.js('[...document.querySelectorAll("#stereo [aria-pressed=true]")].length'), 1)
    press('#sheet-close')
    p.key('Escape')
    settle()
    check('Esc puts it out', [p.js(LIT), card()], [dark, False])

    for name, label, side in (('Fumaric acid', 'E', -1), ('Maleic acid', 'Z', 1)):
        p.js(f'{ACID}({str(label == "Z").lower()})')
        settle()
        about()
        check(f'{name}: {label}, achiral', [p.js(ROWS), p.js('document.querySelector("#stereo dd").firstChild.textContent')], [[f'{label} 1COOH 2H 1COOH 2H'], 'Achiral'])
        row()
        shot(label)
        p.js('vesper.settings.hydrogens = false; vesper.redraw()')
        settle()
        check(f'{name}: every number stands at an atom that is drawn, with hydrogens on carbon hidden', p.js('vesper.scene.ranks.map((r) => vesper.scene.atoms.some((t) => t.atom === r.atom))'), [True] * 4)
        p.js('vesper.settings.hydrogens = true; vesper.redraw()')
        check(f'{name}: the two COOH light up with the double bond', p.js(LIT), ['1 1 6 6 6 6 8 8 8 8', 9])
        got = p.js('''(() => { const v = vesper, at = v.scene.ranks.filter((r) => r.text === "1").map((r) => v.camera.project(r.atom.p)), b = v.state.mol.bonds.find((x) => x.order === 2 && x.a.el === 6 && x.b.el === 6), [s, t] = [b.a, b.b].map((x) => v.camera.project(x.p));
            return [Math.abs(s.y - t.y) < 3, (s.y - at[0].y) * (t.y - at[1].y) > 0 ? 1 : -1, Math.abs(at[0].x - at[1].x) > 20]; })()''')
        check(f'{name}: seen from the front, on {"the same side" if side > 0 else "opposite sides"}', got, [True, side, True])
        check(f'{name}: nothing covers anything else', [p.js(WRONG), p.js(READABLE), p.js(FIGURE + '("#card")')], [[], '', ''])
    p.js('{ const v = vesper, m = v.state.mol; v.build.transmute(m, m.atoms.find((a) => a.el === 1), 9); v.open(m.clone(), ""); }')
    settle()
    check('an edit puts it out', [p.js(LIT), card()], [dark, False])

    # P with =O and –O⁻: labelled, but no true centre, and that is said at every size
    p.js('''(() => { const M = vesper.state.mol.constructor, m = new M(), a = (el, p, q) => m.addAtom(el, p, q), P = a(15, [0, 0, 0]), o = [[0, 1.5, 0.5], [1.3, -0.7, 0.5], [-1.3, -0.7, 0.5], [0, 0, -1.5]].map((x, k) => a(8, x, k === 3 ? -1 : 0));
      o.forEach((x, k) => m.addBond(P, x, k === 2 ? 2 : 1)); const c = [a(6, [0, 2.8, 1]), a(6, [2.5, -1.4, 1]), a(6, [3.7, -0.6, 1.4])]; m.addBond(o[0], c[0]); m.addBond(o[1], c[1]); m.addBond(c[1], c[2]); vesper.open(m, 'Phosphate'); })()''')
    settle()
    about()
    row()
    check('a phosphate is said to be no true stereocentre, where it can be read', p.js('[...document.querySelectorAll("#card p")].filter((e) => getComputedStyle(e).display !== "none").map((e) => e.textContent).join(" ")'), lambda t: 'Not a true stereocentre' in t)
    check('and the card still fits', [p.js(WRONG), p.js(READABLE)], [[], ''])
    press('#card [data-act=groups-close]')
    settle()

    # a sulfoxide drawn S⁺–O⁻ and settled lies flat: that is said, though there is nothing to press
    p.js('''(() => { const M = vesper.state.mol.constructor, m = new M(), S = m.addAtom(16, [0, 0, 0], 1), a = [0, 1, 2, 3, 4, 5].map((k) => m.addAtom(6, [3.2 + 1.4 * Math.cos(Math.PI + k * Math.PI / 3), 1.4 * Math.sin(k * Math.PI / 3), 0]));
      m.addBond(S, m.addAtom(8, [-0.6, 1.2, 0], -1)); m.addBond(S, m.addAtom(6, [-0.6, -1.4, 0])); m.addBond(S, a[0]); a.forEach((x, k) => m.addBond(x, a[(k + 1) % 6], k % 2 ? 1 : 2)); vesper.open(m, 'Sulfoxide'); })()''')
    settle()
    about()
    check('a flattened sulfoxide cannot be told, and why', p.js('document.querySelector("#stereo dd")?.textContent'), lambda t: (t or '').startswith('Cannot be told') and 'S=O' in t)
    press('#sheet-close')

    example('Water')
    about()
    check('water has no such part', p.js('!!document.querySelector("#stereo")'), False)
    press('#sheet-close')

    example('Cholesterol')
    about()
    check('cholesterol: eight centres, chiral', [p.js('document.querySelector("#stereo dd").firstChild.textContent'), len(p.js(ROWS))], ['Chiral', 8])
    row()
    wrong = []
    for k in range(8):
        says = p.js(SAYS)
        wrong += [f'{k + 1}: {w}' for w in (p.js(WRONG), p.js(READABLE), p.js(FIGURE + '("#card")'), '' if textbook(says[0]) else 'not as in a textbook') if w]
        if k == 3:
            shot('cholesterol')
        p.js('document.querySelector("#card [data-act=stereo-next]").click()')
        settle()
    check('each of them turns as it should and covers nothing', wrong, [])
    press('#tools [data-tool=inspect]')
    settle()
    check('another tool puts it out', [p.js(LIT), card()], [dark, False])
    press('#tools [data-tool=build]')

    example('L-Alanine')
    for theme in ('dark', 'light'):
        press('#look')
        p.wait(PANEL_UP)
        p.js(f'document.querySelector("#sheet [data-act=theme][data-value={theme}]").click()')
        press('#sheet-close')
        about()
        check(f'{theme}: figure and numbers can be read in the panel', p.js(CONTRAST + '("#stereo")'), lambda c: c >= 4.5)
        row()
        shot(theme)
        check(f'{theme}: the groups have their colours', p.js(TONES), lambda n: min(n) > 40)
        p.key('Escape')
        settle()


def run(size, touch, visit=first_visit, shots=None):
    lines, bad = [f'--- Stereochemistry, {size[0]} x {size[1]}'], []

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
                p.js('document.querySelector("#formula").click(); document.querySelector("#stereo .bands button").dispatchEvent(new MouseEvent("click", { bubbles: true })); 0')
                time.sleep(0.2)
                p.call('Emulation.setDeviceMetricsOverride', width=size[1], height=size[0], deviceScaleFactor=1, mobile=True)
                time.sleep(0.3)
                p.wait('vesper.idle()')
                shot('turned')
                check('the phone turned: the figure fits its new place', [p.js(FIGURE + '("#card")'), p.js(WRONG), p.js(READABLE)], ['', [], ''])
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
