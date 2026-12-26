"""Opens the panel about a molecule, presses its functional groups and looks at what lights up in 3D, and at what puts it out again.
On a desktop with a mouse, on a phone with a finger, and on the phone turned on its side.
tools/check_live.py does the same on the published page.

    python tools/e2e_groups.py [folder]     with a folder: keeps pictures there
"""
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / 'tools'))
from browser import Browser  # noqa: E402
from e2e_layout import READABLE, WRONG  # noqa: E402
from e2e_mirror import PANEL_UP, first_visit  # noqa: E402

SIZES = [((1440, 900), False), ((390, 844), True), ((844, 390), True)]
CHIPS = '[...document.querySelectorAll("%s [data-group]")].map((b) => b.textContent.trim())'
# the elements of the atoms that are drawn as lit, and how many bonds are
LIT = '''(() => { const { lit } = vesper.scene, m = vesper.state.mol;
  return [m.atoms.filter((a) => lit.has(a)).map((a) => a.el).sort((a, b) => a - b).join(" "), m.bonds.filter((b) => lit.has(b)).length]; })()'''
# pixels in the colour of the light (--accent). Read in the frame that draws them: they are not kept
GLOW = '''new Promise((done) => { vesper.redraw(); requestAnimationFrame(() => {
  const gl = document.querySelector("#gl"), c = document.createElement("canvas"); c.width = gl.width; c.height = gl.height;
  const x = c.getContext("2d"); x.drawImage(gl, 0, 0); const d = x.getImageData(0, 0, c.width, c.height).data;
  let n = 0; for (let i = 0; i < d.length; i += 4) if (d[i + 2] > 120 && d[i + 2] > d[i] * 1.5 && d[i + 2] > d[i + 1] * 1.6) n++;
  done(n); }); })'''


def use(p, press, check, shot):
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
        return p.js(CHIPS % '#groups') or p.js('document.querySelector("#groups").textContent')

    def light(name):
        about()
        press(f'#sheet [data-group="{name}"]')
        settle()

    for name, want in (('Methane', 'none'), ('Ethanol', ['Alcohol']), ('Benzene', ['Aromatic ring']), ('Chloroform', ['Halide ×3']),
                       ('Paracetamol', ['Amide', 'Phenol', 'Aromatic ring']), ('Aspirin', ['Carboxylic acid', 'Ester', 'Aromatic ring'])):
        example(name)
        check(f'{name}: the panel tells its groups', about(), want)
        if name != 'Aspirin':
            press('#sheet-close')
    shot('about')
    check('to begin with nothing is lit', [p.js(LIT), p.js(GLOW)], lambda g: g[0] == dark and g[1] < 30)

    press('#sheet [data-group="Carboxylic acid"]')
    settle()
    shot('acid')
    check('the panel makes way for the molecule, and the groups stand on the card', [p.js('document.querySelector("#sheet").hidden'), p.js(CHIPS % '#card')], [True, ['Carboxylic acid', 'Ester', 'Aromatic ring']])
    check('the acid is lit: C, O, O, H and their bonds', p.js(LIT), ['1 6 8 8', 3])
    check('and it can be seen', p.js(GLOW), lambda n: n > 150)
    check('nothing covers the molecule', p.js(WRONG), [])
    check('the whole card can be read', p.js(READABLE), '')
    check('the focus is on the pressed group', p.js('[document.activeElement.dataset.group, document.activeElement.getAttribute("aria-pressed")]'), ['Carboxylic acid', 'true'])
    press('#card [data-group="Ester"]')
    settle()
    shot('ester')
    check('another group takes its place', p.js(LIT), ['6 8 8', 2])
    press('#card [data-group="Aromatic ring"]')
    settle()
    shot('ring')
    check('and the ring', p.js(LIT), ['6 6 6 6 6 6', 6])
    press('#card [data-group="Aromatic ring"]')
    settle()
    check('pressed again it goes out', [p.js(LIT), card(), p.js(GLOW)], lambda g: g[:2] == [dark, True] and g[2] < 30)
    press('#card [data-group="Ester"]')
    settle()
    check('in the panel the lit one is marked', [about(), p.js('document.querySelector("#groups [aria-pressed=true]").dataset.group')][1], 'Ester')
    press('#sheet-close')
    press('#tools [data-tool=build]')
    p.js('vesper.camera.rotate(120, 50); vesper.redraw()')
    settle()
    check('it stays lit while the molecule is turned, and when its tool is pressed again', p.js(LIT), ['6 8 8', 2])
    press('#card [data-act=groups-close]')
    settle()
    check('Close on the card puts it out', [p.js(LIT), card(), p.js('document.activeElement.id')], [dark, False, 'formula'])

    light('Ester')
    p.key('Escape')
    settle()
    check('and so does Esc', [p.js(LIT), card()], [dark, False])
    light('Ester')
    p.js('{ const v = vesper, m = v.state.mol; v.build.transmute(m, m.atoms.find((a) => a.el === 1), 9); v.open(m.clone(), ""); }')
    settle()
    check('an edit puts it out', [p.js(LIT), card()], [dark, False])
    light('Ester')
    about()
    p.key('z', 2)
    check('undo behind the open panel puts out its button too', [p.js(LIT), p.js('document.querySelectorAll("#groups [aria-pressed=true]").length')], [dark, 0])
    p.key('y', 2)
    press('#sheet-close')
    settle()
    light('Halide')
    check('the new fluorine is found', p.js(LIT), ['6 9', 1])
    press('#undo')
    settle()
    check('undo puts it out', [p.js(LIT), card()], [dark, False])
    light('Ester')
    example('Ethanol')
    check('another molecule puts it out', [p.js(LIT), card()], [dark, False])
    light('Alcohol')
    check('the OH of ethanol', p.js(LIT), ['1 8', 1])
    # by hand: the bond between the carbons becomes double
    press(*p.js('''(() => { const v = vesper, m = v.state.mol, b = m.bonds.find((b) => b.a.el + b.b.el === 12);
        for (let t = 0.3; t < 0.75; t += 0.02) { const s = v.camera.project(b.a.p.map((x, k) => x + (b.b.p[k] - x) * t)), hit = v.pick(v.camera, v.scene, s.x, s.y, 2); if (hit && hit.bond === b) return [s.x, s.y]; } })()'''))
    settle()
    check('a tap that builds puts it out', [p.js(LIT), card()], [dark, False])
    check('and the OH is an enol now', about(), ['Enol', 'Alkene'])
    press('#sheet [data-group="Enol"]')
    settle()
    press('#tools [data-tool=inspect]')
    settle()
    check('another tool puts it out', [p.js(LIT), card()], [dark, False])
    press('#tools [data-tool=build]')
    p.js('vesper.settings.style = "fill"')
    example('Aspirin')
    light('Carboxylic acid')
    shot('acid-fill')
    check('space-filling atoms are lit too', p.js(GLOW), lambda n: n > 100)
    p.js('vesper.settings.style = "ball"')
    example('Methane')


def run(size, touch, visit=first_visit, shots=None):
    lines, bad = [f'--- functional groups, {size[0]} x {size[1]}'], []

    def check(what, got, want=True):
        good = got == want if not callable(want) else want(got)
        lines.append(('ok    ' if good else 'FAIL  ') + what + ('' if good else f'   got {got!r}'))
        if not good:
            bad.append(f'{size[0]} x {size[1]}, {what}')

    try:
        with Browser(root=ROOT, size=size, touch=touch) as b:
            p = b.page
            visit(p)
            use(p, p.tap if touch else p.click, check, lambda name: shots and p.screenshot(shots / f'{size[0]}-{name}.png'))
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
