"""Opens the mass spectrum in the panel about a molecule, presses lines and rows and looks at which atoms light up in 3D and which fade,
steps through the peaks on the card, enlarges the isotopes, and saves the chart. On a desktop with a mouse, on a phone with a finger, and
on the phone turned on its side. tools/check_live.py does the same on the published page.

    python tools/e2e_ms.py [folder]     with a folder: keeps pictures there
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

ROWS = '[...document.querySelectorAll("#ms .bands button")].map((b) => b.querySelector("b").textContent + " " + b.querySelector("span").firstChild.data)'
SAYS = 'document.querySelector("#card p b").textContent'
WIDE = 'document.querySelector("#sheet-body").scrollWidth <= document.querySelector("#sheet-body").clientWidth && document.documentElement.scrollWidth <= innerWidth'
FAINT = 'vesper.state.mol.atoms.filter((a) => vesper.scene.dim.has(a)).map((a) => a.el).sort((a, b) => a - b).join(" ")'
VIEW = 'document.querySelector("#ms [data-act=ms-view][aria-pressed=true]").dataset.value'
# benzene with one H changed: the examples have no aryl halide
HALIDE = '{ const v = vesper, e = v.state.mol; v.build.transmute(e, e.atoms.find((a) => a.el === 1), %d); v.open(e.clone(), %r); }'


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

    def view(which):
        press_in(f'#ms [data-act=ms-view][data-value={which}]')

    def row(key):
        press_in(f'#ms .bands [data-key="{key}"]')
        settle()

    def line(root, which, mz):
        """Presses the chart itself, at a line."""
        p.js(f'document.querySelector("{root} .ir svg").scrollIntoView({{ block: "center" }})')
        x = p.js(f'(async () => {{ const {{ layMs, massSpectrum }} = await import("./src/ms.js"), s = document.querySelector("{root} .ir svg"), r = s.getBoundingClientRect(), v = s.viewBox.baseVal, lay = layMs(massSpectrum(vesper.state.mol).peaks, "{which}", {{ width: v.width, height: v.height }}); return [r.left + lay.x({mz}) * r.width / v.width, r.top + r.height * 0.6]; }})()')
        press(*x)
        settle()

    for name, rows in (('Benzene', ['78 M⁺•', '79 M+1', '80 M+2', '77 C₆H₅⁺', '52 C₄H₄⁺•']), ('Ethanol', ['46 M⁺•', '47 M+1', '48 M+2', '45 C₂H₅O⁺', '31 CH₃O⁺']),
                       ('Chloroform', ['118 M⁺•', '119 M+1', '120 M+2', '121 M+3', '122 M+4', '123 M+5', '124 M+6', '83 CHCl₂⁺', '47 CCl⁺']),
                       ('Caffeine', ['194 M⁺•', '195 M+1', '196 M+2', '109 C₅H₇N₃⁺•']), ('Aspirin', ['180 M⁺•', '181 M+1', '182 M+2', '138 C₇H₆O₃⁺•', '120 C₇H₄O₂⁺•', '92 C₆H₄O⁺•', '43 C₂H₃O⁺'])):
        example(name)
        about()
        check(f'{name}: its peaks', p.js(ROWS), lambda got: [r for r in got if r in rows] == rows)
        for which in ('ion', 'all'):
            view(which)
            check(f'{name}, {which}: the chart stands whole, nothing is too wide, and the focus stays on the choice', [p.js(CHART + '("#ms")'), p.js(WIDE), p.js('document.activeElement.dataset.value')], ['', True, which])
        if name == 'Chloroform':
            view('ion')
            p.js('document.querySelector("#ms").previousElementSibling.scrollIntoView({ block: "start" })')
            shot('chloroform')
            view('all')
        if name != 'Aspirin':
            press('#sheet-close')
    p.js('document.querySelector("#ms").previousElementSibling.scrollIntoView({ block: "start" })')
    shot('panel')
    check('it stands under a heading of its own, and says what is estimated', p.js('[document.querySelector("#ms").previousElementSibling.textContent, /Estimated: which fragments/.test(document.querySelector("#ms").textContent)]'), ['Mass spectrum', True])
    check('with the masses and the nitrogen rule', p.js('[...document.querySelectorAll("#ms dd")].map((d) => d.textContent)'), ['180.0423', '180', 'M is even (180), so there is no N or an even number: here none.'])
    check('to begin with nothing is lit', p.js(LIT), dark)

    row('FC₇H₆O₃')
    shot('fragment')
    check('a row lights up what is kept, and the panel makes way', [p.js('document.querySelector("#sheet").hidden'), p.js(LIT), p.js(SAYS)], [True, ['1 1 1 1 1 1 6 6 6 6 6 6 6 8 8 8', 15], 'm/z 138: C₇H₆O₃⁺•'])
    check('and what has left fades', p.js(FAINT), '1 1 6 6 8')
    check('it can be seen', p.js(GLOW), lambda n: n > 80)
    check('nothing covers the molecule', p.js(WRONG), [])
    check('the whole card can be read', [p.js(READABLE), p.js(CHART + '("#card")')], ['', ''])
    line('#card', 'all', 43)
    check('a line in the chart on the card: the acetyl', [p.js(LIT)[0], p.js(SAYS)], ['1 1 1 6 6 8', 'm/z 43: C₂H₃O⁺'])
    line('#card', 'all', 180)
    check('the molecular ion: every atom, and none faint', [p.js(LIT), p.js(FAINT), p.js(SAYS)], [['1 1 1 1 1 1 1 1 6 6 6 6 6 6 6 6 6 8 8 8 8', 21], '', 'm/z 180: M⁺•'])
    press_in('#card [data-act=peak-next]')
    settle()
    check('on to M+1: any of the carbons can be ¹³C', [p.js(LIT), p.js(SAYS), p.js('document.activeElement.dataset.act')], [['6 6 6 6 6 6 6 6 6', 0], 'm/z 181: M+1', 'peak-next'])
    check('and the isotopes are enlarged', [p.js('document.querySelectorAll("#card .ir .band").length'), p.js(CHART + '("#card")')], [3, ''])
    shot('isotope')
    press_in('#card [data-act=peak-back]')
    press_in('#card [data-act=peak-back]')
    settle()
    check('the one before the first is the last', p.js('document.querySelector("#card .step output").textContent'), lambda t: len(set(t.split(' of '))) == 1)
    wrong, n = [], p.js('import("./src/ms.js").then((m) => m.massSpectrum(vesper.state.mol).peaks.length)')
    for _ in range(n):
        p.js('document.querySelector("#card [data-act=peak-next]").click()')
        settle()
        wrong += [f'{p.js(SAYS)}: {w}' for w in (p.js(WRONG), p.js(READABLE), p.js(CHART + '("#card")')) if w]
    check('with any of its peaks nothing covers anything else', wrong, [])
    press_in('#card [data-act=peak-next]')
    press_in('#card [data-act=peak-next]')
    settle()
    about()
    check('in the panel the lit one is marked, in the same view', [p.js('[...document.querySelectorAll("#ms button[data-key][aria-pressed=true] b")].map((b) => b.textContent)'), p.js(VIEW)], [['181'], 'ion'])
    view('all')
    line('#ms', 'all', 120)
    check('a line in the panel', [p.js(SAYS), p.js(FAINT)], ['m/z 120: C₇H₄O₂⁺•', '1 1 1 1 6 6 8 8'])
    line('#card', 'all', 120)
    check('pressed again it goes out, nothing is faint, and the chart stays', [p.js(LIT), p.js(FAINT), card()], [dark, '', True])
    press_in('#card [data-act=groups-close]')
    settle()
    check('Close puts the card away', [card(), p.js('document.activeElement.id')], [False, 'formula'])

    for theme in ('dark', 'light'):
        p.js(f'document.querySelector("#look").click(); document.querySelector("#sheet [data-act=theme][data-value={theme}]").click(); document.querySelector("#sheet-close").click()')
        about()
        check(f'{theme}: the chart can be read', p.js(CONTRAST + '("#ms")'), lambda c: c >= 4.5)
        row('FC₂H₃O')
        shot(theme)
        check(f'{theme}: on the card too', p.js(CONTRAST + '("#card")'), lambda c: c >= 4.5)
        p.key('Escape')
        settle()
        check(f'{theme}: Esc puts it out', [p.js(LIT), p.js(FAINT), card()], [dark, '', False])

    # with the H on carbon hidden, one that has left is still shown
    p.js('document.querySelector("#look").click(); document.querySelector("#sheet [data-act=hydrogens]").click(); document.querySelector("#sheet-close").click()')
    example('Toluene')
    about()
    row('FC₇H₇')
    check('with H on carbon hidden the one that leaves toluene is shown', [p.js('vesper.scene.atoms.filter((a) => a.atom.el === 1).length'), p.js(FAINT)], [1, '1'])
    p.js('document.querySelector("#look").click(); document.querySelector("#sheet [data-act=hydrogens]").click(); document.querySelector("#sheet-close").click()')
    settle()
    p.js('{ const v = vesper, m = v.state.mol; v.build.transmute(m, m.atoms.find((a) => a.el === 1), 9); v.open(m.clone(), ""); }')
    settle()
    check('an edit puts it out', [p.js(LIT), p.js(FAINT), card()], [dark, '', False])

    # the two halogens everyone looks for
    for el, name, m, second, share in ((17, 'Chlorobenzene', 112, 114, '32 % of M'), (35, 'Bromobenzene', 156, 158, '97 % of M')):
        example('Benzene')
        p.js(HALIDE % (el, name))
        settle()
        about()
        got = p.js('(() => { const b = document.querySelector("#ms .bands [data-key=\'M+2\']"); return [b.querySelector("b").textContent, b.querySelector("small").textContent.replace(/\\u00a0/g, " ")]; })()')
        check(f'{name}: M+2', [got[0], share in got[1]], [str(second), True])
        row('M+2')
        shot(name)
        check(f'{name}: the halogen is lit, in the enlarged pattern', [p.js(LIT), p.js(SAYS), p.js('[...document.querySelectorAll("#card .ir .band")].length < 6')], [[str(el), 0], f'm/z {second}: M+2', True])
        line('#card', 'ion', m)
        check(f'{name}: and M beside it', p.js(SAYS), f'm/z {m}: M⁺•')
        p.key('Escape')
        settle()

    example('Ethanol')
    about()
    press_in('#ms [data-act=ms-svg]')
    p.wait('files.length === 1', timeout=5)
    f = p.js('files.splice(0)')[0]
    check('Save MS SVG: a file', f[:2], ['Ethanol MS.svg', 'image/svg+xml'])
    tag = '{http://www.w3.org/2000/svg}'
    root = ET.fromstring(f[2])
    check('with a title, on white, with no colour of the page', [root.find(tag + 'title').text, root.find(tag + 'rect').get('fill'), 'var(' in f[2]], ['Ethanol: estimated mass spectrum (EI)', '#ffffff', False])
    rows = [t.text for t in root.iter(tag + 'text') if t.get('class') == 'row']
    check('and every peak listed', [len(rows) == p.js(ROWS + '.length'), rows[0], [r for r in rows if r.startswith('31 ')]], lambda v: v[0] and v[1].startswith('46  M⁺•') and v[2][0].startswith('31  CH₃O⁺, 100 %, loses CH₃• (methyl): α-cleavage'))
    check('a browser shows it as a picture', p.js('''new Promise((done) => { const i = new Image(); i.onload = () => done(i.width > 900 && i.height > 400); i.onerror = () => done('broken');
        i.src = 'data:image/svg+xml,' + encodeURIComponent(TEXT); })'''.replace('TEXT', repr(f[2]))))
    if shot('ethanol') is not None:
        Path(shot('ethanol')).with_name(f[0]).write_text(f[2], encoding='utf-8')
    row('FCH₃O')
    check('the α-cleavage of ethanol: CH₂OH stays, CH₃ leaves', [p.js(LIT), p.js(FAINT), 'α-cleavage' in p.js('document.querySelector("#card").textContent')], [['1 1 1 6 8', 4], '1 1 1 6', True])
    about()
    view('ion')
    settle()
    check('Isotopes of M puts out a fragment, which is not in that chart', [p.js(LIT), p.js(FAINT)], [dark, ''])
    row('FCH₃O')
    press('#tools [data-tool=inspect]')
    settle()
    check('another tool puts it out', [p.js(LIT), p.js(FAINT), card()], [dark, '', False])
    press('#tools [data-tool=build]')
    example('Water dimer')
    about()
    check('several molecules: words, and no chart', p.js('[/several molecules/.test(document.querySelector("#ms").textContent), document.querySelectorAll("#ms svg").length]'), [True, 0])
    press('#sheet-close')
    example('Sulfate')
    about()
    check('an ion: its isotopes only, at half its mass', [p.js(ROWS), p.js('document.querySelectorAll("#ms .seg").length'), p.js(CHART + '("#ms")')], [['48 M', '48.5 M+1', '49 M+2'], 0, ''])
    press('#sheet-close')
    example('Cholesterol')
    about()
    check('cholesterol: its rows and its chart fit', [p.js(WIDE), p.js(CHART + '("#ms")')], [True, ''])
    press('#sheet-close')


def run(size, touch, visit=first_visit, shots=None):
    lines, bad = [f'--- mass spectrum, {size[0]} x {size[1]}'], []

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
                p.js('document.querySelector("#formula").click(); document.querySelector("#ms button[data-key]").click(); 0')
                time.sleep(0.2)
                p.call('Emulation.setDeviceMetricsOverride', width=size[1], height=size[0], deviceScaleFactor=1, mobile=True)
                time.sleep(0.3)
                p.wait('vesper.idle()')
                check('the phone turned: the chart fits its new place, and the focus stays', [p.js(CHART + '("#card")'), p.js(READABLE), p.js('document.activeElement.dataset.act')], ['', '', 'peak-next'])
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
