"""Turns on the electrostatic surface and looks at it: red and blue in the right places, in light and dark and in the three styles, with
the atoms still seen through it, while the molecule is twisted, moved, edited, undone and opened again. On a desktop with a mouse, on a
phone with a finger, and on a phone on its side. tools/check_live.py does the same on the published page.

    python tools/e2e_surface.py [folder]     with a folder: keeps pictures there
"""
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / 'tools'))
from browser import Browser  # noqa: E402
from e2e_layout import WRONG, press_bond  # noqa: E402
from e2e_mirror import PANEL_UP  # noqa: E402
from e2e_layout import first_visit  # noqa: E402      with Connect among the buttons

SIZES = [((1440, 900), False), ((390, 844), True), ((375, 667), True), ((844, 390), True)]
# the colours that WebGL draws on the surface straight out from the atoms that `which` picks, away from the middle of the molecule: how
# much more red than blue on average. Read in the frame that draws them: they are not kept
TINT = '''new Promise((done) => { vesper.redraw(); requestAnimationFrame(() => {
  const v = vesper, gl = document.querySelector("#gl"), k = gl.width / innerWidth, m = v.state.mol, c = v.camera.project(m.centroid());
  const cv = document.createElement("canvas"); cv.width = gl.width; cv.height = gl.height; const x = cv.getContext("2d"); x.drawImage(gl, 0, 0);
  done(m.atoms.filter(WHICH).map((a) => { const s = v.camera.project(a.p), l = Math.hypot(s.x - c.x, s.y - c.y) || 1, far = 1.1 * s.scale;
    const d = x.getImageData((s.x + (s.x - c.x) / l * far) * k, (s.y + (s.y - c.y) / l * far) * k, 1, 1).data; return d[0] - d[2]; })); }); })'''
# how many corners of the surface are outside the free part of the screen, or under the buttons at the side
OUTSIDE = '''(() => { const v = vesper, d = v.scene.skin.data, i = v.camera.inset, b = document.querySelector("#side").getBoundingClientRect(); let n = 0;
  for (let j = 0; j < d.length; j += 7) { const s = v.camera.project([d[j], d[j + 1], d[j + 2]]); if (s.x < i.left || s.x > innerWidth - i.right || s.y < i.top || s.y > innerHeight - i.bottom || (s.x > b.left && s.y < b.bottom)) n++; } return n; })()'''
# what is drawn in the middle of each atom that nothing hides: [element, red, green, blue]
MIDDLES = '''new Promise((done) => { vesper.redraw(); requestAnimationFrame(() => { const v = vesper, gl = document.querySelector("#gl"), k = gl.width / innerWidth;
  const cv = document.createElement("canvas"); cv.width = gl.width; cv.height = gl.height; const x = cv.getContext("2d"); x.drawImage(gl, 0, 0);
  done(v.state.mol.atoms.filter((a) => { const s = v.camera.project(a.p), h = v.pick(v.camera, v.scene, s.x, s.y, 1); return h && h.atom === a; })
    .map((a) => { const s = v.camera.project(a.p); return [a.el, ...x.getImageData(s.x * k, s.y * k, 1, 1).data.slice(0, 3)]; })); }); })'''
# does the surface lie where the atoms are now? The least and the most distance from its corners to the nearest atom's van der Waals ball
FITS = '''Promise.all([import("./src/periodic.js")]).then(([{ EL }]) => { const v = vesper, d = v.scene.skin.data; let lo = 9, hi = -9;
  for (let j = 0; j < d.length; j += 7) { const gap = Math.min(...v.state.mol.atoms.map((a) => Math.hypot(d[j] - a.p[0], d[j + 1] - a.p[1], d[j + 2] - a.p[2]) - EL[a.el].vdw)); lo = Math.min(lo, gap); hi = Math.max(hi, gap); }
  return lo > 0.1 && hi < 1; })'''


def use(p, press, check, shot):
    tint = lambda which: p.js(TINT.replace('WHICH', which))
    rest = lambda: (p.js('new Promise((done) => setTimeout(done, 60))'), p.wait('vesper.idle()', timeout=30))
    corners = lambda: p.js('vesper.scene.skin && vesper.scene.skin.data.length / 7')

    def example(title):
        p.js('''import("./src/library.js").then((l) => { const e = l.EXAMPLES.flatMap((s) => s.items).find((x) => x.name === TITLE), v = vesper;
            v.open(e.data ? v.state.mol.constructor.fromJSON(e.data) : v.build.fromCentre(...e.build), e.name); })'''.replace('TITLE', repr(title)))
        rest()

    def look(*what, name=''):
        press('#look')
        p.wait(PANEL_UP)
        for w in what:
            p.js(f'document.querySelector("#sheet {w}").scrollIntoView({{ block: "center" }})')
            press(f'#sheet {w}')
        on = p.js('document.querySelector("#sheet [data-act=surface]").getAttribute("aria-checked")')
        if name:
            shot(name)
        press('#sheet-close')
        rest()
        return on

    press('[data-act=welcome-done]')
    example('Water')
    check('to begin with there is no surface and no scale', [corners(), p.js('document.querySelector("#scale").hidden')], [None, True])
    bare = tint('(a) => a.el === 8')[0]
    check('the switch goes on', look('[data-act=surface]', name='look'), 'true')
    check('the scale of its colours is there', p.js('document.querySelector("#scale").checkVisibility()'))
    for theme in ('light', 'dark'):
        look(f'[data-value={theme}]')
        for name, red, blue in (('Water', '(a) => a.el === 8', '(a) => a.el === 1'), ('Benzene', None, None), ('Methane', None, None),
                                ('Aspirin', '(a) => a.el === 8 && a.bonds.length === 1', None)):
            example(name)
            shot(f'{theme}-{name.lower()}')
            check(f'{theme}, {name}: the whole surface is on the free part of the screen', p.js(OUTSIDE), 0)
            check(f'{theme}, {name}: nothing covers anything else', p.js(WRONG), [])
            if red:
                check(f'{theme}, {name}: red at the oxygen', max(tint(red)), lambda x: x > 40 and x > bare + 20)
            if blue:
                check(f'{theme}, {name}: blue at the hydrogens', min(tint(blue)), lambda x: x < -20)
    look('[data-value=light]')

    # the atoms inside are seen through it, though it changes their colour: an oxygen is still red, and a carbon darker than a hydrogen
    example('Aspirin')
    for style in ('stick', 'fill', 'ball'):
        look(f'[data-value={style}]')
        shot(style)
        check(f'{style}: the surface is around the atoms', [p.js(FITS), p.js(OUTSIDE)], [True, 0])
        with_it = p.js(MIDDLES)
        p.js('vesper.settings.surface = false')
        without = p.js(MIDDLES)
        p.js('vesper.settings.surface = true')
        of = lambda el: [c[1:] for c in with_it if c[0] == el]
        mean = lambda list_: sum(sum(c) for c in list_) / 3 / max(1, len(list_))
        check(f'{style}: the atoms are seen through it', [min(c[0] - c[2] for c in of(8)), mean(of(1)) - mean(of(6))], lambda g: g[0] > 40 and g[1] > 25)
        check(f'{style}: and it is seen in front of them', sum(abs(a - b) for c, d in zip(with_it, without) for a, b in zip(c, d)) / len(with_it), lambda x: x > 40)

    # it follows what happens to the molecule
    example('Butane')
    p.js('vesper.setTool("twist")')
    rest()
    was = p.js('Array.from(vesper.scene.skin.data.slice(0, 30))')
    press_bond(p, press, 6)
    p.wait('vesper.state.twist && vesper.state.twist.scan.done && vesper.idle()', timeout=40)
    r = p.rect('#curve')
    press(r[0] + r[2] * 0.55, r[1] + 40)
    rest()
    shot('twist')
    check('it follows a twist', [p.js(FITS), p.js('Array.from(vesper.scene.skin.data.slice(0, 30))') != was], [True, True])
    check('with the card up nothing covers anything else', p.js(WRONG), [])
    p.js('vesper.setTool("build")')
    example('Methane')
    before = corners()
    press('#strip [data-el="8"]')
    press(*p.js('''(() => { const v = vesper; for (const a of v.state.mol.atoms.filter((a) => a.el === 1)) { const s = v.camera.project(a.p), h = v.pick(v.camera, v.scene, s.x, s.y, 2); if (h && h.atom === a) return [s.x, s.y]; } })()'''))
    rest()
    check('it follows an edit, and is fine again at rest', [p.js('vesper.formulaText(vesper.state.mol)') == 'CH₄O' and p.js(FITS), corners() > before, p.js('Math.min(...vesper.scene.skin.data.filter((x, i) => i % 7 === 6))')], lambda g: g[0] and g[1] and g[2] < -0.5)
    press('#undo')
    rest()
    check('and undo', [p.js('vesper.formulaText(vesper.state.mol)'), p.js(FITS)], ['CH₄', True])
    p.js('vesper.setTool("move")')
    rest()
    x, y = p.js('(() => { const v = vesper, a = v.state.mol.atoms.find((a) => a.el === 1), s = v.camera.project(a.p); return [s.x, s.y]; })()')
    p.js(f'''(() => {{ const c = document.querySelector("#gl"), at = (type, x, y) => c.dispatchEvent(new PointerEvent(type, {{ pointerId: 1, pointerType: "mouse", clientX: x, clientY: y, bubbles: true }}));
        c.setPointerCapture = () => {{}}; at("pointerdown", {x}, {y}); at("pointermove", {x} + 30, {y} + 20); at("pointermove", {x} + 60, {y} + 40); }})()''')
    p.js('new Promise((done) => setTimeout(done, 300))')
    check('it follows an atom that is dragged', p.js(FITS))
    p.js(f'document.querySelector("#gl").dispatchEvent(new PointerEvent("pointerup", {{ pointerId: 1, pointerType: "mouse", clientX: {x} + 60, clientY: {y} + 40, bubbles: true }}))')
    rest()
    check('and lies right when all is at rest', p.js(FITS))
    p.js('vesper.setTool("build")')

    example('Water')
    p.goto(p.js('location.href'))
    p.wait('window.vesper && vesper.ready && vesper.idle()')
    check('the choice is kept', [p.js('vesper.settings.surface'), corners() > 0, p.js('document.querySelector("#scale").hidden')], [True, True, False])
    check('and goes off again', [look('[data-act=surface]'), corners(), p.js('document.querySelector("#scale").hidden')], ['false', None, True])


def run(size, touch, visit=first_visit, shots=None):
    lines, bad = [f'--- surface, {size[0]} x {size[1]}'], []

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
    with ThreadPoolExecutor(4) as pool:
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
