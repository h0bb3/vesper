"""Opens Ring conformations in the panel about a molecule, presses its rings, looks at how the axial and equatorial groups light up in two
colours, flips rings (with Undo), checks that R and S stay, steps through the rings on the card and saves the drawing. On a desktop with a
mouse, on a phone with a finger, on the phone turned on its side, and on two small phones. tools/check_live.py does the same on the published page.

    python tools/e2e_rings.py [folder]     with a folder: keeps pictures there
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
from e2e_stereo import SIZES, TONES  # noqa: E402

PLACES = '''((root) => [...document.querySelectorAll(root + " .place")].map((e) => { let t = ""; for (let n = e.nextSibling; n && n.nodeName !== "BR"; n = n.nextSibling) t += n.textContent; return e.textContent + ":" + t; }))'''
MARKS = 'vesper.scene.ranks.map((r) => r.text).sort().join(" ")'
HANDS = '[...vesper.stereoLabels(vesper.state.mol)].map(([a, m]) => (a.el ? a.i : a.a.i + "-" + a.b.i) + m).join(" ")'
SHAPE = 'JSON.stringify(vesper.state.mol.atoms.map((a) => a.p.map((x) => +x.toFixed(2))))'
# the drawing stands whole in its place and its letters can be read
FIGURE = '''((root) => { const s = document.querySelector(root + ' .chair svg'), r = s.getBoundingClientRect(), c = document.querySelector(root).getBoundingClientRect();
  if (r.left < c.left || r.right > c.right || r.width < 90) return 'does not fit: ' + [r.left, r.right, c.left, c.right];
  const size = 12 * r.height / s.viewBox.baseVal.height; if (size < 8.5 || size > 14) return 'letters of ' + size;
  for (const e of s.querySelectorAll('text')) { const b = e.getBoundingClientRect(); if (b.left < r.left - 1.5 || b.right > r.right + 1.5 || b.top < r.top - 3 || b.bottom > r.bottom + 3) return 'outside: ' + e.textContent; }
  return ''; })'''
BUTTONS = '''(() => { const c = document.querySelector('#card').getBoundingClientRect();
  for (const b of document.querySelectorAll('#card .row .btn')) { const r = b.getBoundingClientRect(); if (r.top < c.top || r.bottom > c.bottom + 0.5 || r.left < c.left || r.right > c.right || !b.contains(document.elementFromPoint(r.left + r.width / 2, r.bottom - 3))) return b.textContent; }
  return ''; })()'''
# lower phones on their side, looked at with the longest cards
LOW = [(740, 360), (667, 375), (568, 320)]
CONTRAST = '''((root) => { const lum = (c) => { const [r, g, b] = c.match(/[\\d.]+/g).slice(0, 3).map((x) => (x /= 255) <= 0.03928 ? x / 12.92 : ((x + 0.055) / 1.055) ** 2.4); return 0.2126 * r + 0.7152 * g + 0.0722 * b; };
  const ratio = (a, b) => (Math.max(lum(a), lum(b)) + 0.05) / (Math.min(lum(a), lum(b)) + 0.05), ground = getComputedStyle(document.querySelector(root + ' .chair')).backgroundColor;
  return Math.min(...[...document.querySelectorAll(root + ' .chair text')].map((t) => ratio(getComputedStyle(t).fill, ground))); })'''


def use(p, press, check, shot):
    p.js(CATCH)
    settle = lambda: (p.js('new Promise((done) => setTimeout(done, 60))'), p.wait('vesper.idle()', timeout=30))
    title = lambda: p.js('document.querySelector("#card h3")?.textContent')
    card = lambda: not p.js('document.querySelector("#card").hidden')
    steps = lambda: p.js('[vesper.state.at, vesper.state.history.length]')

    def example(name):
        press('#menu')
        p.wait(PANEL_UP)
        press('#sheet [data-act=examples]')
        p.wait('!!document.querySelector(".tile[data-s]")', timeout=20)
        p.js(f'[...document.querySelectorAll(".tile")].find((t) => t.querySelector("b").textContent === {name!r}).click()')
        settle()

    def about():
        press('#formula')
        p.wait(PANEL_UP)
        p.js('document.querySelector("#rings")?.scrollIntoView({ block: "start" })')

    def press_in(selector):
        p.js(f'document.querySelector({selector!r}).scrollIntoView({{ block: "center" }})')
        press(selector)
        settle()

    def fits(what):
        p.js('document.querySelector("#card").scrollTop = 0')
        check(f'{what}: the buttons are seen whole without scrolling', p.js(BUTTONS), '')
        check(f'{what}: nothing covers anything else, and all can be read', [p.js(WRONG), p.js(READABLE), p.js(FIGURE + '("#card")')], [[], '', ''])

    example('Cyclohexane')
    about()
    check('it stands above the acids and bases', p.js('document.querySelector("#rings").compareDocumentPosition(document.querySelector("#acid"))'), 4)
    check('cyclohexane: a chair, six of each', [p.js('document.querySelector("#rings .bands span").firstChild.textContent'), p.js(PLACES + '("#rings .bands")')], ['Chair', ['Axial: 6 × H', 'Equatorial: 6 × H']])
    check('the drawing stands whole in the panel', [p.js(FIGURE + '("#rings")'), p.js('document.querySelector("#sheet-body").scrollWidth <= document.querySelector("#sheet-body").clientWidth')], ['', True])
    shot('panel')
    press_in('#rings .bands button')
    shot('cyclohexane')
    check('the row lights up the twelve hydrogens, and the panel makes way', [p.js('document.querySelector("#sheet").hidden'), p.js(LIT), title()], [True, [' '.join(['1'] * 12), 12], 'Chair'])
    check('in two colours', p.js(TONES), lambda n: n[0] > 40 and n[2] > 40)
    check('there is room for the molecule', p.js(FREE) > 130)
    fits('cyclohexane')

    example('trans-1,2-Dimethylcyclohexane')
    about()
    press_in('#rings .bands button')
    hands, shape, at = p.js(HANDS), p.js(SHAPE), steps()
    check('both methyls equatorial, and said so in 3D', [p.js(PLACES + '("#card")'), p.js(MARKS)], [['Axial: 6 × H', 'Equatorial: 2 × CH₃, 4 × H'], 'eq eq'])
    press_in('#card [data-act=ring-flip]')
    shot('flipped')
    check('Flip ring: both axial, and the card tells it', [title(), p.js(PLACES + '("#card")'), p.js(MARKS)], ['Chair', ['Axial: 2 × CH₃, 4 × H', 'Equatorial: 6 × H'], 'ax ax'])
    check('the hands are kept, the shape is another, in one step', [p.js(HANDS), p.js(SHAPE) != shape, steps()], [hands, True, [at[0] + 1, at[1] + 1]])
    check('it keeps its name, and the focus is on the button', [p.js('vesper.state.name'), p.js('document.activeElement.dataset.act')], ['trans-1,2-Dimethylcyclohexane', 'ring-flip'])
    fits('the flipped ring')
    press('#undo')
    settle()
    check('Undo brings the ring back and puts the card away', [p.js(SHAPE) == shape, card()], [True, False])
    press('#redo')
    settle()
    about()
    check('Redo flips it again', p.js(PLACES + '("#rings .bands")'), ['Axial: 2 × CH₃, 4 × H', 'Equatorial: 6 × H'])
    press_in('#rings [data-act=ring-flip]')
    check('Flip ring in the panel flips too, and shows the card', [p.js('document.querySelector("#sheet").hidden'), p.js(MARKS), p.js(HANDS)], [True, 'eq eq', hands])

    example('Menthol')
    about()
    check('menthol: all three groups equatorial, by the A-values the lower chair', p.js('document.querySelector("#rings").textContent'), lambda t: 'CH(CH₃)₂' in t and 'This chair is lower by about 20.2 kJ/mol' in t)
    press_in('#rings .bands button')
    hands = p.js(HANDS)
    press_in('#card [data-act=ring-flip]')
    shot('menthol')
    check('flipped they are axial', [p.js(MARKS), p.js(HANDS)], ['ax ax ax', hands])
    check('and the other chair is the lower one', p.js('document.querySelector("#card").textContent'), lambda t: 'The other chair is lower by about 20.2 kJ/mol' in t)
    fits('menthol')
    p.js('vesper.camera.rotate(150, 60); vesper.redraw()')
    turned = p.js('JSON.stringify(vesper.camera.q)')
    press_in('#card [data-act=ring-look]')
    check('Turn to view turns it back', p.js('JSON.stringify(vesper.camera.q)') != turned)
    p.js('vesper.settings.hydrogens = false; vesper.redraw()')
    settle()
    check('hidden hydrogens of the ring and its groups are drawn while it is lit', p.js('vesper.scene.atoms.filter(({ atom }) => atom.el === 1).length'), lambda n: n >= 9)
    p.js('vesper.settings.hydrogens = true; vesper.redraw()')
    press_in('#card [data-act=ring-svg]')
    p.wait('files.length === 1', timeout=5)
    f = p.js('files.splice(0)')[0]
    check('Save chair SVG: a file', [f[0], f[1]], ['Menthol chair.svg', 'image/svg+xml'])
    tag = '{http://www.w3.org/2000/svg}'
    r = ET.fromstring(f[2])
    check('with a title, on white, with no colour of the page', [r.find(tag + 'title').text.startswith('Menthol: chair ring, axial: CH(CH₃)₂'), r.find(tag + 'rect').get('fill'), 'var(' in f[2]], [True, '#ffffff', False])
    check('a browser shows it as a picture', p.js('''new Promise((done) => { const i = new Image(); i.onload = () => done(i.width === 600 && i.height > 300); i.onerror = () => done('broken');
        i.src = 'data:image/svg+xml,' + encodeURIComponent(TEXT); })'''.replace('TEXT', repr(f[2]))))
    p.key('Escape')
    settle()
    check('Esc puts it out', [p.js(LIT), card(), p.js('vesper.scene.ranks.length')], [['', 0], False, 0])

    example('β-D-Glucose')
    about()
    check('glucose: every group equatorial', p.js(PLACES + '("#rings .bands")'), ['Axial: 5 × H', 'Equatorial: CH₂OH, 4 × OH'])
    press_in('#rings .bands button')
    shot('glucose')
    fits('glucose')

    example('Cholesterol')
    about()
    check('cholesterol has three such rings', p.js('document.querySelectorAll("#rings .bands button").length'), 3)
    press_in('#rings .bands button')
    check('a trans-fused ring cannot flip, and it is said why', [p.js('document.querySelector("#card [data-act=ring-flip]").disabled'), p.js('document.querySelector("#card").textContent')], lambda v: v[0] and 'trans-fused' in v[1])
    for k in range(3):
        fits(f'cholesterol, ring {k + 1}')
        check(f'ring {k + 1} of 3', p.js('document.querySelector("#card output").textContent'), f'{k + 1} of 3')
        if k == 1:
            shot('cholesterol')
        press_in('#card [data-act=ring-next]')
    check('and round to the first again', [p.js('document.querySelector("#card output").textContent'), p.js('document.activeElement.dataset.act')], ['1 of 3', 'ring-next'])
    about()
    press_in('#rings .bands button:nth-child(2)')
    about()
    # behind the panel, whose drawing is still that of ring 2
    p.js("for (const shiftKey of [false, true]) document.body.dispatchEvent(new KeyboardEvent('keydown', { key: 'z', ctrlKey: true, shiftKey, bubbles: true }))")
    check('the panel stays with ring 2 after undo and redo', p.js('document.querySelector("#rings [data-act=ring-svg]").dataset.key') == p.js('document.querySelector("#rings .bands button:nth-child(2)").dataset.key'))
    check('Flip and Save are no switches', p.js('document.querySelectorAll("#rings > .row [aria-pressed]").length'), 0)
    p.js('document.querySelector("#rings [data-act=ring-svg]").click()')
    p.wait('files.length === 1', timeout=5)
    check('and saves that one', p.js('files.splice(0)')[0][0], 'Cholesterol half-chair 2.svg')
    press_in('#rings .bands button:nth-child(2)')
    press('#tools [data-tool=inspect]')
    settle()
    check('another tool puts it out', [p.js(LIT), card()], [['', 0], False])
    press('#tools [data-tool=build]')

    example('Benzene')
    about()
    check('benzene has no such part', p.js('!!document.querySelector("#rings")'), False)
    press('#sheet-close')

    example('trans-1,2-Dimethylcyclohexane')
    for theme in ('dark', 'light'):
        press('#look')
        p.wait(PANEL_UP)
        p.js(f'document.querySelector("#sheet [data-act=theme][data-value={theme}]").click()')
        press('#sheet-close')
        about()
        check(f'{theme}: the letters can be read', p.js(CONTRAST + '("#rings")'), lambda c: c >= 4.5)
        press_in('#rings .bands button')
        shot(theme)
        check(f'{theme}: the groups have their colours', p.js(TONES), lambda n: n[0] > 40 and n[2] > 40)
        p.key('Escape')
        settle()


def run(size, touch, visit=first_visit, shots=None):
    lines, bad = [f'--- Ring conformations, {size[0]} x {size[1]}'], []

    def check(what, got, want=True):
        good = got == want if not callable(want) else want(got)
        lines.append(('ok    ' if good else 'FAIL  ') + what + ('' if good else f'   got {got!r}'))
        if not good:
            bad.append(f'{size[0]} x {size[1]}, {what}')

    def shot(name):
        if shots:
            p.screenshot(shots / f'{size[0]}-{name}.png')

    try:
        with Browser(root=ROOT, size=size, touch=touch) as b:
            p = b.page
            visit(p)
            use(p, p.tap if touch else p.click, check, shot)
            for low in LOW if size == (844, 390) else []:
                p.call('Emulation.setDeviceMetricsOverride', width=low[0], height=low[1], deviceScaleFactor=1, mobile=True)
                p.call('Emulation.setSafeAreaInsetsOverride', insets={'bottom': 21})      # the bar of the system
                for name in ('Menthol', 'β-D-Glucose', '(R)-Limonene', 'Cholesterol'):
                    p.js(f'import(new URL("src/library.js", location.href)).then((l) => {{ const e = l.EXAMPLES.flatMap((s) => s.items).find((x) => x.name === {name!r}); vesper.open(vesper.state.mol.constructor.fromJSON(e.data), e.name, {{ relax: true }}); }})')
                    time.sleep(0.2)
                    p.wait('vesper.idle()', timeout=30)
                    p.js('document.querySelector("#formula").click(); document.querySelector("#rings .bands button").click()')
                    for k in range(3 if name == 'Cholesterol' else 1):
                        time.sleep(0.1)
                        p.wait('vesper.idle()', timeout=30)
                        shot(f'low{low[0]}-{name[-5:]}{k}')
                        check(f'{low[0]} x {low[1]}, {name}, ring {k + 1}: the buttons are seen without scrolling, and all can be read', [p.js(BUTTONS), p.js(READABLE), p.js(FIGURE + '("#card")'), p.js(WRONG)], ['', '', '', []])
                        check(f'{low[0]} x {low[1]}, {name}, ring {k + 1}: the buttons do not cover the drawing', p.js('document.querySelector("#card .row").getBoundingClientRect().top - document.querySelector("#card .chair svg").getBoundingClientRect().bottom'), lambda d: d >= 0)
                        if name == 'Cholesterol':
                            p.js('document.querySelector("#card [data-act=ring-next]").click()')
            p.key('Escape')
            if size == (844, 390):
                p.call('Emulation.setSafeAreaInsetsOverride', insets={})
            if touch:      # the phone is turned with the card up
                p.js('document.querySelector("#formula").click(); document.querySelector("#rings .bands button").click()')
                time.sleep(0.2)
                p.call('Emulation.setDeviceMetricsOverride', width=size[1], height=size[0], deviceScaleFactor=1, mobile=True)
                time.sleep(0.3)
                p.wait('vesper.idle()')
                shot('turned')
                check('the phone turned: the drawing fits its new place', [p.js(FIGURE + '("#card")'), p.js(WRONG), p.js(READABLE)], ['', [], ''])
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
