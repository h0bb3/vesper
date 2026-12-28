"""Opens the drug-likeness profile in the panel about a molecule, presses its tiles and the axes of the radar and looks at what
lights up in 3D, steps through the marks on the card, reads Lipinski and Veber, and saves the radar. On a desktop with a mouse,
on a phone with a finger, on the phone turned on its side, and on two small phones. tools/check_live.py does the same on the published page.

    python tools/e2e_druglike.py [folder]     with a folder: keeps pictures there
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
# first_visit names a relay, so Connect stands with the other side buttons as it does on the site: the card is tall here, and met them at 320 px
from e2e_layout import READABLE, WRONG, first_visit  # noqa: E402
from e2e_mirror import PANEL_UP  # noqa: E402
from e2e_skeletal import CATCH  # noqa: E402
from e2e_uvvis import CHART, CONTRAST  # noqa: E402

SIZES = [((1440, 900), False), ((390, 844), True), ((844, 390), True), ((360, 640), True), ((320, 568), True)]
TILES = '[...document.querySelectorAll("#drug .bands button")].map((b) => b.querySelector("span").firstChild.textContent)'
FACTS = '[...document.querySelectorAll("#drug .facts dt")].map((d) => d.textContent)'
SAYS = 'document.querySelector("#card p b").textContent'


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
        p.js('document.querySelector("#drug").scrollIntoView({ block: "start" })')

    def press_in(selector):
        p.js(f'document.querySelector({selector!r}).scrollIntoView({{ block: "center" }})')
        press(selector)

    def tile(name):
        k = p.js(TILES).index(name)
        press_in(f'#drug .bands button:nth-child({k + 1})')
        settle()

    example('Aspirin')
    about()
    check('it stands below the UV–Vis spectrum', p.js('document.querySelector("#uv").compareDocumentPosition(document.querySelector("#drug"))'), 4)
    check('the rules are listed, with the estimated two marked as such', p.js(FACTS), ['Molar mass', 'LogP estimated', 'H-bond donors', 'H-bond acceptors', 'Polar surface estimated', 'Rotatable bonds', 'Fraction Csp³', 'Rules'])
    check('aspirin keeps every limit', p.js('document.querySelector("#drug").textContent'),
          lambda t: '180.2 g/mol' in t and '63.6 Å²' in t and 'Lipinski: no violation' in t and 'Veber: both rules met' in t and 'over the limit' not in t)
    check('and it is called estimated', p.js('document.querySelector("#drug").textContent'), lambda t: 'Estimated: LogP by the atom contributions' in t)
    check('the tiles', p.js(TILES), ['Polar surface', 'Rotatable bonds', 'H-bond donors', 'H-bond acceptors'])
    check('the radar stands whole in the panel', p.js(CHART + '("#drug")'), '')
    check('and nothing there is wider than the panel', p.js('document.querySelector("#sheet-body").scrollWidth <= document.querySelector("#sheet-body").clientWidth'))
    shot('panel')
    check('to begin with nothing is lit', p.js(LIT), dark)

    tile('Polar surface')
    shot('tpsa')
    check('the tile lights up the four oxygens, and the panel makes way', [p.js('document.querySelector("#sheet").hidden'), p.js(LIT), p.js(SAYS)], [True, ['8 8 8 8', 0], 'Polar surface'])
    check('it can be seen', p.js(GLOW), lambda n: n > 80)
    check('nothing covers the molecule', p.js(WRONG), [])
    check('the whole card can be read', [p.js(READABLE), p.js(CHART + '("#card")')], ['', ''])
    press_in('#card [data-act=drug-next]')
    settle()
    check('the next mark: the bonds that turn', [p.js(SAYS), p.js(LIT), p.js('document.activeElement.dataset.act')], ['Rotatable bonds', ['6 6 6 6 8', 3], 'drug-next'])
    press_in('#card [data-act=drug-back]')
    press_in('#card [data-act=drug-back]')
    settle()
    check('and back past the first to the last', [p.js(SAYS), p.js('document.activeElement.dataset.act')], ['H-bond acceptors', 'drug-back'])
    wrong = []
    for _ in range(3):
        p.js('document.querySelector("#card [data-act=drug-next]").click()')
        settle()
        wrong += [f'{p.js(SAYS)}: {w}' for w in (p.js(WRONG), p.js(READABLE)) if w]
    check('with any of its marks nothing covers anything else', wrong, [])

    # the axes of the radar on the card, and in the panel
    axis = '(() => { const g = [...document.querySelectorAll("ROOT .ir svg g[data-act=drug]")].find((e) => e.querySelector("title").textContent.startsWith(NAME)); g.scrollIntoView({ block: "center" }); const r = g.getBoundingClientRect(); return [r.left + r.width / 2, r.top + r.height / 2]; })()'
    press(*p.js(axis.replace('ROOT', '#card').replace('NAME', '"Flexibility"')))
    settle()
    check('an axis of the radar on the card lights its atoms', [p.js(SAYS), p.js(LIT)], ['Rotatable bonds', ['6 6 6 6 8', 3]])
    check('an axis without atoms to light cannot be tapped', p.js('[...document.querySelectorAll("#card .ir svg g")].map((g) => g.dataset.act || "").filter(Boolean).length'), 3)
    about()
    check('in the panel the lit tile is marked', p.js('[...document.querySelectorAll("#drug [aria-pressed=true][data-key]")].map((b) => b.dataset.key)'), ['rot'])
    press(*p.js(axis.replace('ROOT', '#drug').replace('NAME', '"Polarity"')))
    settle()
    check('an axis in the panel too', p.js(SAYS), 'Polar surface')
    press_in('#card [data-act=groups-close]')
    settle()
    check('Close puts the card away', [card(), p.js(LIT), p.js('document.activeElement.id')], [False, dark, 'formula'])

    for theme in ('dark', 'light'):
        press('#look')
        p.wait(PANEL_UP)
        p.js(f'document.querySelector("#sheet [data-act=theme][data-value={theme}]").click()')
        press('#sheet-close')
        about()
        check(f'{theme}: the radar can be read', p.js(CONTRAST + '("#drug")'), lambda c: c >= 4.5)
        tile('H-bond donors')
        shot(theme)
        check(f'{theme}: the donors light up', p.js(LIT), lambda v: v[0] == '1 8' and v[1] == 1)
        p.key('Escape')
        settle()
        check(f'{theme}: Esc puts it out', [p.js(LIT), card()], [dark, False])

    about()
    tile('Rotatable bonds')
    p.js('{ const v = vesper, m = v.state.mol; v.build.transmute(m, m.atoms.find((a) => a.el === 1), 9); v.open(m.clone(), ""); }')
    settle()
    check('an edit puts it out', [p.js(LIT), card()], [dark, False])
    press('#undo')
    settle()

    # a molecule that is over a limit, and one that is several
    example('Cholesterol')
    about()
    check('cholesterol is too fatty: one violation, and which', p.js('document.querySelector("#drug").textContent'),
          lambda t: 'over the limit' in t and '1 Lipinski violation' in t and '(over: logp)' in t)
    check('its saturation and lipophilicity stand out of the zone', p.js('[...document.querySelectorAll("#drug .ir svg text")].filter((t) => getComputedStyle(t).fill !== getComputedStyle(document.querySelector("#drug .ir svg text")).fill).map((t) => t.textContent)'),
          lambda v: 'Lipophilicity' in v)
    press_in('#drug [data-act=drug-svg]')
    p.wait('files.length === 1', timeout=5)
    f = p.js('files.splice(0)')[0]
    check('Save profile SVG: a file', f[:2], ['Cholesterol drug-likeness.svg', 'image/svg+xml'])
    tag = '{http://www.w3.org/2000/svg}'
    r = ET.fromstring(f[2])
    texts = [t.text for t in r.iter(tag + 'text') if t.text]
    check('with a title, on white, with no colour of the page', [r.find(tag + 'title').text, r.find(tag + 'rect').get('fill'), 'var(' in f[2]],
          ['Cholesterol: estimated drug-likeness profile', '#ffffff', False])
    check('with the six axes and every rule in words', texts,
          lambda v: all(a in v for a in ('Size', 'Lipophilicity', 'Polarity', 'Saturation', 'Flexibility', 'H-bonding'))
          and any(t.startswith("Lipinski's Rule of 5: 1 violation") for t in v) and any(t.startswith('LogP: 7.39') and 'over the limit' in t for t in v))
    check('a browser shows it as a picture', p.js('''new Promise((done) => { const i = new Image(); i.onload = () => done(i.width > 900 && i.height > 400); i.onerror = () => done('broken');
        i.src = 'data:image/svg+xml,' + encodeURIComponent(TEXT); })'''.replace('TEXT', repr(f[2]))))
    if shot('cholesterol-panel') is not None:
        Path(shot('cholesterol-panel')).with_suffix('.svg').write_text(f[2], encoding='utf-8')
    press('#sheet-close')

    example('Water dimer')
    about()
    check('several molecules have no profile, but the reason', p.js('[document.querySelector("#drug").textContent, document.querySelectorAll("#drug button, #drug svg").length]'),
          lambda v: 'several molecules or ions' in v[0] and v[1] == 0)
    press('#sheet-close')
    example('Caffeine')
    about()
    check('caffeine: no violation, and the ring with a C=O is owned up to', p.js('document.querySelector("#drug").textContent'),
          lambda t: 'Lipinski: no violation' in t and 'ring with a C=O in it' in t)
    tile('H-bond acceptors')
    check('its acceptors light up', p.js(LIT), lambda v: v[0] in ('7 8 8', '7 7 8 8') and v[1] == 0)
    press('#card [data-act=groups-close]')
    settle()
    about()
    press(*p.js(axis.replace('ROOT', '#drug').replace('NAME', '"H-bonding"')))
    settle()
    check('with no donor, the H-bonding axis lights the acceptors instead', p.js(SAYS), 'H-bond acceptors')
    press('#card [data-act=groups-close]')
    settle()
    shot('caffeine')
    press('#tools [data-tool=inspect]')
    settle()
    check('another tool puts it out', [p.js(LIT), card()], [dark, False])
    press('#tools [data-tool=build]')

    # the longest explanations of all: they made the card meet the side buttons at 320 px
    example('Penicillin G')
    about()
    wrong = []
    for name in p.js(TILES):
        tile(name)
        wrong += [f'{name}: {w}' for w in (p.js(WRONG), p.js(READABLE)) if w]
        about()
    check('penicillin G: no mark of it covers anything, however long its words', wrong, [])
    check('its amide C–N is left out of the bonds that turn, and said to be', p.js('document.querySelector("#drug").textContent'),
          lambda t: 'amide C–N' in t and 'Rotatable bonds' in t)
    press('#sheet-close')


def run(size, touch, visit=first_visit, shots=None):
    lines, bad = [f'--- Drug-likeness, {size[0]} x {size[1]}'], []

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
                check('the phone turned with the panel up: the radar fits', p.js(CHART + '("#drug")'), '')
                turn(*size)
                p.js('document.querySelector("#sheet-close").click()')
                p.js('document.querySelector("#formula").click(); document.querySelector("#drug [data-key]").dispatchEvent(new MouseEvent("click", { bubbles: true })); 0')
                time.sleep(0.2)
                turn(size[1], size[0])
                check('the phone turned: the focus stays on the card', p.js('document.activeElement.dataset.act'), 'drug-next')
                shot('turned')
                check('the phone turned: the radar fits its new place', [p.js(CHART + '("#card")'), p.js(WRONG), p.js(READABLE)], ['', [], ''])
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
