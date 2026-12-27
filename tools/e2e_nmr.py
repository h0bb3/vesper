"""Opens the NMR spectra in the panel about a molecule, presses signals and rows and looks at which atoms light up in 3D, steps through
the signals on the card, changes between ¹H and ¹³C, and saves the chart. On a desktop with a mouse, on a phone with a finger, and on
the phone turned on its side. tools/check_live.py does the same on the published page.

    python tools/e2e_nmr.py [folder]     with a folder: keeps pictures there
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
from e2e_ir import CHART, CONTRAST, SIZES  # noqa: E402
from e2e_layout import READABLE, WRONG  # noqa: E402
from e2e_mirror import PANEL_UP, first_visit  # noqa: E402
from e2e_skeletal import CATCH  # noqa: E402

ROWS = '[...document.querySelectorAll("#nmr .bands button")].map((b) => b.querySelector("b").textContent + " " + b.querySelector("span").firstChild.data)'
SAYS = 'document.querySelector("#card p b").textContent'
WIDE = 'document.querySelector("#sheet-body").scrollWidth <= document.querySelector("#sheet-body").clientWidth && document.documentElement.scrollWidth <= innerWidth'


def use(p, press, check, shot):
    p.js(CATCH)
    settle = lambda: (p.js('new Promise((done) => setTimeout(done, 60))'), p.wait('vesper.idle()', timeout=30))
    card = lambda: not p.js('document.querySelector("#card").hidden')
    dark = ['', 0]

    def example(title):
        p.js(f'import("./src/library.js").then((l) => {{ const e = l.EXAMPLES.flatMap((s) => s.items).find((x) => x.name === {title!r}), v = vesper; if (e.data) v.open(v.state.mol.constructor.fromJSON(e.data), e.name); else v.open(v.build.fromCentre(...e.build), e.name); }})')
        settle()

    def about():
        press('#formula')
        p.wait(PANEL_UP)

    def press_in(selector):
        p.js(f'document.querySelector({selector!r}).scrollIntoView({{ block: "center" }})')
        press(selector)

    def nucleus(which):
        press_in(f'#nmr [data-value={which}]')

    def row(k):
        press_in(f'#nmr .bands button:nth-child({k + 1})')
        settle()

    def signal(root, n, at):
        """Presses the chart itself, at a shift."""
        p.js(f'document.querySelector("{root} .ir svg").scrollIntoView({{ block: "center" }})')
        x = p.js(f'(async () => {{ const {{ layNmr }} = await import("./src/nmr.js"), s = document.querySelector("{root} .ir svg"), r = s.getBoundingClientRect(), v = s.viewBox.baseVal; return [r.left + layNmr([], "{n}", {{ width: v.width, height: v.height }}).x({at}) * r.width / v.width, r.top + r.height * 0.6]; }})()')
        press(*x)
        settle()

    for name, h, c in (('Benzene', ['7.3 6H, s'], ['129 CH, 6 equivalent']), ('Acetone', ['2.1 6H, s'], ['207 C', '30 CH₃, 2 equivalent']),
                       ('Acetic acid', ['11.5 1H, broad s', '2.1 3H, s'], ['177 C', '21 CH₃']), ('Ethanol', ['3.6 2H, q', '2.5 1H, broad s', '1.3 3H, t'], ['58 CH₂', '17 CH₃']),
                       ('Aspirin', ['11.5 1H, broad s', '8.2 1H, d', '7.6 1H, t', '7.3 1H, t', '7.2 1H, d', '2.0 3H, s'], ['171 C', '171 C', '153 C', '134 CH', '131 CH', '125 CH', '124 C', '121 CH', '20 CH₃'])):
        example(name)
        about()
        got = [p.js(ROWS)]
        nucleus('C')
        got.append(p.js(ROWS))
        check(f'{name}: its signals', got, [h, c])
        check(f'{name}: the ¹³C chart stands whole, and nothing is too wide', [p.js(CHART + '("#nmr")'), p.js(WIDE)], ['', True])
        if name == 'Aspirin':
            shot('panel-13C')
        nucleus('H')
        check(f'{name}: the ¹H chart too, and the focus stays on the choice', [p.js(CHART + '("#nmr")'), p.js(WIDE), p.js('document.activeElement.dataset.value')], ['', True, 'H'])
        if name != 'Aspirin':
            press('#sheet-close')
    p.js('document.querySelector("#nmr").previousElementSibling.scrollIntoView({ block: "start" })')
    shot('panel-1H')
    check('it stands under a heading of its own, and says that it is estimated', p.js('[document.querySelector("#nmr").previousElementSibling.textContent, /Estimated/.test(document.querySelector("#nmr").textContent)]'), ['NMR spectrum', True])
    check('to begin with nothing is lit', p.js(LIT), dark)

    row(5)
    shot('methyl')
    check('a row lights up the three H, and the panel makes way', [p.js('document.querySelector("#sheet").hidden'), p.js(LIT), p.js(SAYS)], [True, ['1 1 1', 0], 'δ 2.0 ppm: 3H, s'])
    check('they are those of the methyl group', p.js('(() => { const m = vesper.state.mol, on = m.atoms.filter((a) => vesper.scene.lit.has(a)), c = new Set(on.map((h) => { const b = h.bonds[0]; return b.a === h ? b.b : b.a; })); return [c.size, [...c][0].bonds.length]; })()'), [1, 4])
    check('it can be seen', p.js(GLOW), lambda n: n > 80)
    check('nothing covers the molecule', p.js(WRONG), [])
    check('the whole card can be read', [p.js(READABLE), p.js(CHART + '("#card")')], ['', ''])
    signal('#card', 'H', 11.5)
    check('a signal in the chart on the card: the H of the acid', [p.js(LIT), p.js(SAYS)], [['1', 0], 'δ 11.5 ppm: 1H, broad s'])
    press_in('#card [data-act=signal-back]')
    settle()
    check('the one before the first is the last', [p.js(SAYS), p.js('document.activeElement.dataset.act')], ['δ 2.0 ppm: 3H, s', 'signal-back'])
    press_in('#card [data-act=signal-next]')
    press_in('#card [data-act=signal-next]')
    settle()
    check('and on', [p.js(SAYS), p.js('document.activeElement.dataset.act')], ['δ 8.2 ppm: 1H, d', 'signal-next'])
    wrong = []
    for _ in range(6):
        p.js('document.querySelector("#card [data-act=signal-next]").click()')
        settle()
        wrong += [f'{p.js(SAYS)}: {w}' for w in (p.js(WRONG), p.js(READABLE)) if w]
    check('with any of its signals nothing covers anything else', wrong, [])
    about()
    check('in the panel the lit one is marked', p.js('[...document.querySelectorAll("#nmr button[data-key][aria-pressed=true] b")].map((b) => b.textContent)'), ['8.2'])
    nucleus('C')
    check('the other nucleus puts it out', p.js('[vesper.state.groups.on, document.querySelectorAll("#nmr button[data-key][aria-pressed=true]").length]'), [None, 0])
    signal('#nmr', 'C', 20)
    shot('carbon')
    check('a ¹³C signal in the panel: the methyl carbon', [p.js(LIT), p.js(SAYS), p.js('document.querySelector("#card h3").textContent')], [['6', 0], 'δ 20 ppm: CH₃', '¹³C NMR'])
    signal('#card', 'C', 20)
    check('pressed again it goes out, and the chart stays', [p.js(LIT), card()], [dark, True])
    press_in('#card [data-act=groups-close]')
    settle()
    check('Close puts the card away', [card(), p.js('document.activeElement.id')], [False, 'formula'])

    for theme in ('dark', 'light'):
        p.js(f'document.querySelector("#look").click(); document.querySelector("#sheet [data-act=theme][data-value={theme}]").click(); document.querySelector("#sheet-close").click()')
        about()
        nucleus('H')
        check(f'{theme}: the chart can be read', p.js(CONTRAST + '("#nmr")'), lambda c: c >= 4.5)
        row(1)
        shot(theme)
        check(f'{theme}: on the card too', p.js(CONTRAST + '("#card")'), lambda c: c >= 4.5)
        p.key('Escape')
        settle()
        check(f'{theme}: Esc puts it out', [p.js(LIT), card()], [dark, False])

    # with the H on carbon hidden, their carbon is lit instead
    p.js('document.querySelector("#look").click(); document.querySelector("#sheet [data-act=hydrogens]").click(); document.querySelector("#sheet-close").click()')
    about()
    row(5)
    check('with H on carbon hidden the light can still be seen', [p.js(LIT)[0], p.js(GLOW)], lambda v: v[0] == '1 1 1 6' and v[1] > 80)
    signal('#card', 'H', 11.5)
    check('but the H on O can be seen itself', p.js(LIT), ['1', 0])
    p.js('document.querySelector("#look").click(); document.querySelector("#sheet [data-act=hydrogens]").click(); document.querySelector("#sheet-close").click()')
    settle()

    p.js('{ const v = vesper, m = v.state.mol; v.build.transmute(m, m.atoms.find((a) => a.el === 1), 9); v.open(m.clone(), ""); }')
    settle()
    check('an edit puts it out', [p.js(LIT), card()], [dark, False])

    example('Ethanol')
    about()
    press_in('#nmr [data-act=nmr-svg]')
    nucleus('C')
    press_in('#nmr [data-act=nmr-svg]')
    p.wait('files.length === 2', timeout=5)
    files = p.js('files.splice(0)')
    check('Save NMR SVG: a file of each', [f[:2] for f in files], [['Ethanol 1H NMR.svg', 'image/svg+xml'], ['Ethanol 13C NMR.svg', 'image/svg+xml']])
    tag = '{http://www.w3.org/2000/svg}'
    roots = [ET.fromstring(f[2]) for f in files]
    check('with a title, on white, with no colour of the page', [[r.find(tag + 'title').text, r.find(tag + 'rect').get('fill'), 'var(' in f[2]] for r, f in zip(roots, files)],
          [['Ethanol: estimated ¹H NMR spectrum', '#ffffff', False], ['Ethanol: estimated ¹³C NMR spectrum', '#ffffff', False]])
    check('and every signal listed', [[t.text for t in r.iter(tag + 'text') if t.get('class') == 'row'] for r in roots],
          [['3.6  2H, q (J about 7 Hz), CH₂ on O', '2.5  1H, broad s, O–H of an alcohol', '1.3  3H, t (J about 7 Hz), CH₃, one carbon from O'], ['58  CH₂ on O', '17  CH₃, one carbon from O']])
    check('a browser shows it as a picture', p.js('''new Promise((done) => { const i = new Image(); i.onload = () => done(i.width > 900 && i.height > 400); i.onerror = () => done('broken');
        i.src = 'data:image/svg+xml,' + encodeURIComponent(TEXT); })'''.replace('TEXT', repr(files[0][2]))))
    if shot('ethanol') is not None:
        for f in files:
            Path(shot('ethanol')).with_name(f[0]).write_text(f[2], encoding='utf-8')
    nucleus('H')
    row(2)
    check('the methyl group of ethanol: three H, a triplet', [p.js(LIT), p.js(SAYS), 'Triplet' in p.js('document.querySelector("#card").textContent')], [['1 1 1', 0], 'δ 1.3 ppm: 3H, t', True])
    press('#tools [data-tool=inspect]')
    settle()
    check('another tool puts it out', [p.js(LIT), card()], [dark, False])
    press('#tools [data-tool=build]')
    example('Carbon dioxide')
    about()
    got = p.js('[document.querySelector("#nmr .note").textContent, document.querySelectorAll("#nmr svg").length]')
    nucleus('C')
    check('without H there are words, and ¹³C can still be chosen', [got, p.js(ROWS)], [['There is no hydrogen in this molecule, so it has no ¹H spectrum.', 0], ['125 C']])
    nucleus('H')
    press('#sheet-close')
    # the longest lists: as many rows as signals, and none wider than the panel
    example('Cholesterol')
    about()
    check('cholesterol: its rows fit', [p.js('document.querySelectorAll("#nmr .bands button").length'), p.js(WIDE), p.js(CHART + '("#nmr")')], [24, True, ''])
    press('#sheet-close')


def run(size, touch, visit=first_visit, shots=None):
    lines, bad = [f'--- NMR spectra, {size[0]} x {size[1]}'], []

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
                p.js('document.querySelector("#formula").click(); document.querySelector("#nmr button[data-key]").click(); 0')
                time.sleep(0.2)
                p.call('Emulation.setDeviceMetricsOverride', width=size[1], height=size[0], deviceScaleFactor=1, mobile=True)
                time.sleep(0.3)
                p.wait('vesper.idle()')
                check('the phone turned: the chart fits its new place, and the focus stays', [p.js(CHART + '("#card")'), p.js(READABLE), p.js('document.activeElement.dataset.act')], ['', '', 'signal-next'])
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
