"""Turns on the hydrogen bonds and looks at the dashes, in light and dark and in the three styles, while the molecule is dragged apart,
twisted, edited and undone, and reads what Measure and the panel about the molecule say. On a desktop with a mouse and on a phone with a
finger. tools/check_live.py does the same on the published page.

    python tools/e2e_hbonds.py [folder]     with a folder: keeps pictures there
"""
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / 'tools'))
from browser import Browser  # noqa: E402
from e2e_layout import WRONG, first_visit  # noqa: E402
from e2e_mirror import PANEL_UP, SIZES  # noqa: E402

# how blue the bluest spot is around the middle of each hydrogen bond: the least of them. Read in the frame that draws them: they are not kept.
# The bonds are those of the geometry, so that the same places can be read with the dashes off
BLUE = '''import("./src/chem.js").then(({ hydrogenBonds }) => new Promise((done) => { vesper.redraw(); requestAnimationFrame(() => {
  const v = vesper, gl = document.querySelector("#gl"), k = gl.width / innerWidth, cv = document.createElement("canvas"); cv.width = cv.height = 21; const x = cv.getContext("2d", { willReadFrequently: true });
  done(Math.min(...hydrogenBonds(v.state.mol).map(({ h, a }) => { const s = v.camera.project(h.p.map((q, i) => (q + a.p[i]) / 2));
    x.drawImage(gl, s.x * k - 10, s.y * k - 10, 21, 21, 0, 0, 21, 21); const d = x.getImageData(0, 0, 21, 21).data; let most = -255;
    for (let i = 0; i < d.length; i += 4) most = Math.max(most, d[i + 2] - d[i]); return most; }))); }); }))'''


def use(p, press, check, shot):
    rest = lambda: (p.js('new Promise((done) => setTimeout(done, 60))'), p.wait('vesper.idle()', timeout=30))
    bonds = lambda: p.js('vesper.scene.hbonds.length')
    card = lambda: p.js('document.querySelector("#card").hidden ? "" : document.querySelector("#card").textContent')

    def example(title):
        press('#menu')
        p.wait(PANEL_UP)
        press('#sheet [data-act=examples]')
        p.wait('!!document.querySelector(".tile[data-s]")', timeout=20)
        p.js(f'[...document.querySelectorAll(".tile")].find((t) => t.querySelector("b").textContent === {title!r}).click()')
        rest()

    def look(*what, name=''):
        """Presses these in How it is drawn: whether the switch is on then, and what it says."""
        press('#look')
        p.wait(PANEL_UP)
        for w in what:
            p.js(f'document.querySelector("#sheet {w}").scrollIntoView({{ block: "center" }})')
            press(f'#sheet {w}')
        got = p.js('(() => { const b = document.querySelector("#sheet [data-act=hbonds]"); return [b.getAttribute("aria-checked"), b.textContent.includes("This shape has none")]; })()')
        if name:
            shot(name)
        press('#sheet-close')
        rest()
        return got

    def about(name=''):
        press('#formula')
        p.wait(PANEL_UP)
        p.js('document.querySelector("#hbonds").scrollIntoView({ block: "center" })')
        said = p.js('document.querySelector("#hbonds").textContent')
        if name:
            shot(name)
        press('#sheet-close')
        return said.split('. Donors')[0]

    def atom(which):
        """Where an atom is in sight."""
        return p.js('''(() => { const v = vesper, b = v.scene.hbonds[0], a = WHICH, c = v.camera.project(a.p);
          for (const [x, y] of [[0, 0], [5, 0], [-5, 0], [0, 5], [0, -5]]) { const hit = v.pick(v.camera, v.scene, c.x + x, c.y + y, 1); if (hit && hit.atom === a) return [c.x + x, c.y + y]; } })()'''.replace('WHICH', which))

    press('[data-act=welcome-done]')
    check('to begin with they are off', [p.js('vesper.settings.hbonds'), look()], [False, ['false', False]])
    check('switched on, methane is said to have none', look('[data-act=hbonds]', name='look'), ['true', True])
    check('and the panel about methane agrees', about(), '0 donors, 0 acceptorsNo hydrogen bond in this shape')
    example('Benzene')
    check('nor has benzene any', [bonds(), about()], [0, '0 donors, 0 acceptorsNo hydrogen bond in this shape'])

    for theme in ('light', 'dark'):
        look(f'[data-value={theme}]')
        for name, count in (('Water dimer', 1), ('Acetic acid dimer', 2), ('Salicylic acid', 1)):
            example(name)
            for style in ('fill', 'stick', 'ball'):
                p.js(f'vesper.settings.style = "{style}"')
                with_them = p.js(BLUE)
                shot(f'{theme}-{name.split()[0].lower()}-{style}')
                p.js('vesper.settings.hbonds = false')
                without = p.js(BLUE)
                p.js('vesper.settings.hbonds = true; vesper.redraw()')
                rest()
                check(f'{theme}, {name}, {style}: {count} drawn, and seen', [bonds(), with_them, without], lambda g: g[0] == count and g[1] > 70 and g[1] > g[2] + 30)
            check(f'{theme}, {name}: nothing covers anything else', p.js(WRONG), [])
    look('[data-value=light]')
    example('Guanine–cytosine pair')
    shot('pair')
    check('guanine and cytosine have three', [bonds(), about('about')], [3, '5 donors, 5 acceptors3 hydrogen bonds in this shape'])

    # Measure names it beside the distance
    example('Salicylic acid')
    check('one within a molecule', about(), '2 donors, 3 acceptors1 hydrogen bond in this shape')
    press('#tools [data-tool=inspect]')
    rest()
    press(*atom('b.h'))
    rest()
    press(*atom('b.a'))
    rest()
    shot('measure')
    check('Measure says that it is a hydrogen bond', card(), lambda t: 'Å' in t and t.endswith('H···O hydrogen bond'))
    press(*atom('b.h'))
    rest()
    press(*atom('b.d'))
    rest()
    check('and that another distance is not', card(), lambda t: t.endswith('distance'))

    # a tap on the dashes measures them, also where space-filling atoms lie in front
    for name in ('Water dimer', 'Salicylic acid'):
        example(name)
        for style in ('fill', 'stick', 'ball'):
            p.js(f'vesper.settings.style = "{style}"; vesper.state.selected = []; vesper.redraw()')
            rest()
            for t in (0.5, 0.9, 0.1) if style == 'fill' else (0.5,):      # else an atom at its end goes first
                press('#tools [data-tool=build]')
                press('#tools [data-tool=inspect]')
                rest()
                press(*p.js(f'(() => {{ const d = vesper.scene.dashed[0], s = vesper.camera.project(d.from.map((x, i) => x + (d.to[i] - x) * {t})); return [s.x, s.y]; }})()'))
                rest()
                check(f'{name}, {style}: a tap on the dashes at {t} measures the bond', card(), lambda c: c.endswith('H···O hydrogen bond'))

    # it follows a twist
    p.js('vesper.setTool("twist")')
    rest()
    press(*p.js('''(() => { const v = vesper, d = v.scene.hbonds[0].d, b = d.bonds.find((x) => x.a.el === 6 || x.b.el === 6);
      for (const t of [0.5, 0.4, 0.6]) { const s = v.camera.project(b.a.p.map((x, i) => x + (b.b.p[i] - x) * t)), hit = v.pick(v.camera, v.scene, s.x, s.y, 2); if (hit && hit.bond === b) return [s.x, s.y]; } })()'''))
    p.wait('vesper.state.twist && vesper.state.twist.scan.done && vesper.idle()', timeout=40)
    here = p.js('document.querySelector("#card .big").textContent')
    r = p.rect('#curve')
    near_zero = abs(float(here.split('°')[0])) < 90
    press(r[0] + r[2] * (0.98 if near_zero else 0.5), r[1] + 40)
    rest()
    check('turned away, the OH has let go', bonds(), 0)
    press(r[0] + r[2] * (0.5 if near_zero else 0.98), r[1] + 40)
    rest()
    check('and turned back it holds again', bonds(), 1)
    p.js('vesper.setTool("build")')

    # it follows a drag, an edit and undo
    example('Water dimer')
    p.js('vesper.setTool("move")')
    rest()
    x, y = atom('b.a')
    p.js(f'''(() => {{ const c = document.querySelector("#gl"), s = vesper.camera.project(vesper.scene.hbonds[0].h.p), l = Math.hypot({x} - s.x, {y} - s.y), k = 1.5 * s.scale;
        window.to = [{x} + ({x} - s.x) / l * k, {y} + ({y} - s.y) / l * k]; window.held = (type, x, y) => c.dispatchEvent(new PointerEvent(type, {{ pointerId: 1, pointerType: "mouse", clientX: x, clientY: y, bubbles: true }}));
        window.capture = c.setPointerCapture; c.setPointerCapture = () => {{}}; held("pointerdown", {x}, {y}); held("pointermove", {x} + 8, {y}); held("pointermove", ...to); }})()''')
    p.wait('vesper.scene.hbonds.length === 0', timeout=10)
    check('pulled apart, the dashes go while the finger is still down', bonds(), 0)
    p.js('held("pointerup", ...to); delete document.querySelector("#gl").setPointerCapture; 0')
    rest()
    press('#undo')
    rest()
    check('undo brings them back', bonds(), 1)
    p.js('vesper.setTool("build")')
    rest()
    press('#strip [data-el="6"]')
    press(*atom('b.d'))
    rest()
    check('methane gives none to water', [p.js('vesper.formulaText(vesper.state.mol)'), bonds()], ['CH₆O', 0])
    press('#undo')
    rest()
    check('and undo again', bonds(), 1)

    p.goto(p.js('location.href'))
    p.wait('window.vesper && vesper.ready && vesper.idle()')
    check('the choice is kept', [p.js('vesper.settings.hbonds'), bonds()], [True, 1])
    check('and goes off again', [look('[data-act=hbonds]'), bonds()], [['false', False], 0])


def run(size, touch, visit=first_visit, shots=None):
    lines, bad = [f'--- hydrogen bonds, {size[0]} x {size[1]}'], []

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
    with ThreadPoolExecutor(2) as pool:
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
