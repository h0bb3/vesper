"""Turns on Polarity and dipole and looks at the arrow and the δ+ and δ− on polar and nonpolar molecules, while they are turned, twisted,
mirrored and edited, and reads what the panel about the molecule says. On a desktop with a mouse and on a phone with a finger.
tools/check_live.py does the same on the published page.

    python tools/e2e_polarity.py [folder]     with a folder: keeps pictures there
"""
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / 'tools'))
from browser import Browser  # noqa: E402
from e2e_mirror import PANEL_UP, SIZES, first_visit  # noqa: E402

# how many pixels WebGL drew in the green of the arrow (--dipole). Read in the frame that draws them: they are not kept
GREEN = '''new Promise((done) => { vesper.redraw(); requestAnimationFrame(() => {
  const gl = document.querySelector("#gl"), c = document.createElement("canvas"); c.width = gl.width; c.height = gl.height;
  const x = c.getContext("2d"); x.drawImage(gl, 0, 0); const d = x.getImageData(0, 0, c.width, c.height).data;
  let n = 0; for (let i = 0; i < d.length; i += 4) if (d[i + 1] > 60 && d[i + 1] > d[i] * 1.8 && d[i + 2] > d[i] * 1.6 && d[i + 2] < d[i + 1] * 1.1) n++;
  done(n); }); })'''
# how much of the arrow's head shows: greenish pixels, also through an atom, around the middle of the head
HEAD = '''new Promise((done) => { vesper.redraw(); requestAnimationFrame(() => {
  const v = vesper, gl = document.querySelector("#gl"), k = gl.width / innerWidth, d = v.scene.dipole, s = v.camera.project(d.to.map((x, i) => x - 0.3 * d.dir[i]));
  const c = document.createElement("canvas"); c.width = c.height = 16; const x = c.getContext("2d"); x.drawImage(gl, s.x * k - 8, s.y * k - 8, 16, 16, 0, 0, 16, 16);
  const p = x.getImageData(0, 0, 16, 16).data; let n = 0; for (let i = 0; i < p.length; i += 4) if (p[i + 2] > p[i] * 1.25 && p[i + 2] > 40) n++;
  done(n); }); })'''
# the marks as "O δ−", in order; and those that lie outside the screen or on an atom's middle
MARKS = 'vesper.scene.marks.map((m) => m.atom.el + m.text).sort().join(" ")'
STRAY = '''vesper.scene.marks.filter((m) => m.x < 0 || m.y < 0 || m.x > innerWidth || m.y > innerHeight
  || vesper.state.mol.atoms.some((a) => { const s = vesper.camera.project(a.p); return Math.hypot(s.x - m.x, s.y - m.y) < 8; })).length'''


def use(p, press, check, shot):
    dir_ = lambda: p.js('vesper.scene.dipole && vesper.scene.dipole.dir')
    dot = lambda a, b: sum(x * y for x, y in zip(a, b))

    def example(title):
        press('#menu')
        p.wait(PANEL_UP)
        press('#sheet [data-act=examples]')
        p.wait('!!document.querySelector(".tile[data-s]")', timeout=20)
        p.js(f'[...document.querySelectorAll(".tile")].find((t) => t.querySelector("b").textContent === {title!r}).click()')
        p.wait('vesper.idle()')

    def switch():
        press('#look')
        p.wait(PANEL_UP)
        press('#sheet [data-act=polarity]')
        on = p.js('document.querySelector("#sheet [data-act=polarity]").getAttribute("aria-checked")')
        shot('look')
        press('#sheet-close')
        p.wait('vesper.idle()')
        return on

    def about():
        press('#formula')
        p.wait(PANEL_UP)
        said = p.js('document.querySelector("#polarity").firstChild.textContent')
        shot('about')
        press('#sheet-close')
        return said

    example('Water')
    check('to begin with there is no arrow and no δ', [dir_(), p.js(MARKS), p.js(GREEN)], [None, '', 0])
    check('the switch goes on', switch(), 'true')
    for name, marks, polar in (('Water', '1δ+ 1δ+ 8δ−', True), ('Ammonia', '1δ+ 1δ+ 1δ+ 7δ−', True),
                               ('Carbon dioxide', '6δ+ 8δ− 8δ−', False), ('Methane', '', False)):
        example(name)
        shot(name.lower().replace(' ', '-'))
        check(f'{name}: δ+ and δ− on its atoms', [p.js(MARKS), p.js(STRAY)], [marks, 0])
        check(f'{name}: {"an arrow that can be seen" if polar else "no arrow"}', [bool(dir_()), p.js(GREEN)], lambda g: g[0] == polar and (g[1] > 250 if polar else g[1] == 0))
        check(f'{name}: the panel says so', about(), 'Polar' if polar else 'Nonpolar (symmetric)')
    example('Ammonium')
    check('an ion has no arrow, and the panel says it is one', [dir_(), about()], [None, 'Charged ion'])

    example('Ammonia')
    # on both ends of the arrow: on the screen and not under the bars
    ends = p.js('(() => { const v = vesper, d = v.scene.dipole, i = v.camera.inset; return [d.from, d.to].every((q) => { const s = v.camera.project(q); return s.x > 0 && s.x < innerWidth - i.right && s.y > i.top && s.y < innerHeight - i.bottom; }); })()')
    check('the whole arrow is on the free part of the screen', ends)
    check('it is not seen from its end', p.js('(() => { const v = vesper, b = v.camera.axes().back, d = v.scene.dipole.dir; return Math.abs(b[0] * d[0] + b[1] * d[1] + b[2] * d[2]); })()'), lambda x: x < 0.52)
    p.js('vesper.camera.rotate(120, 50); vesper.redraw()')
    p.wait('vesper.idle()')
    check('turned, the marks follow', [p.js(MARKS).count('δ'), p.js(STRAY)], lambda g: g[0] >= 3 and g[1] == 0)

    p.js('vesper.settings.style = "fill"')
    example('Chloroform')
    shot('chloroform-fill')
    check('space-filling atoms do not hide the head of the arrow', p.js(HEAD), lambda n: n > 25)
    p.js('vesper.settings.style = "ball"')

    example('L-Alanine')
    was, right = dir_(), p.js('vesper.camera.axes().right')
    press('#menu')
    p.wait(PANEL_UP)
    p.js('document.querySelector("#sheet [data-act=mirror]").scrollIntoView({ block: "center" })')
    press('#sheet [data-act=mirror]')
    p.wait('vesper.idle()')
    want = [w - 2 * dot(was, right) * r for w, r in zip(was, right)]
    check('the mirror image has the mirrored arrow', dot(want, dir_()), lambda x: x > 0.9999)
    press('#undo')
    p.wait('vesper.idle()')
    check('undo brings the arrow back', dot(was, dir_()), lambda x: x > 0.9999)

    # methane becomes chloromethane, and a bond of ethanol is turned
    example('Methane')
    p.js('{ const m = vesper.state.mol; vesper.build.transmute(m, m.atoms[1], 17); document.querySelector("#tidy").click(); }')
    p.wait('vesper.idle()')
    towards = p.js('(() => { const m = vesper.state.mol, c = m.atoms.find((a) => a.el === 6).p, x = m.atoms.find((a) => a.el === 17).p, l = Math.hypot(...x.map((v, k) => v - c[k])); return x.map((v, k) => (v - c[k]) / l); })()')
    check('chlorine in place of a hydrogen gives methane an arrow, towards the chlorine', dot(towards, dir_() or [0, 0, 0]), lambda x: x > 0.99)
    example('Ethanol')
    was = dir_()
    p.js('vesper.setTool("twist")')
    p.js('new Promise((done) => setTimeout(done, 60))')      # the bars change, and the molecule moves
    p.wait('vesper.idle()')
    press(*p.js('''(() => { const v = vesper, m = v.state.mol, b = m.bonds.find((b) => b.a.el + b.b.el === 14);
        for (let t = 0.3; t < 0.75; t += 0.02) { const s = v.camera.project(b.a.p.map((x, k) => x + (b.b.p[k] - x) * t)), hit = v.pick(v.camera, v.scene, s.x, s.y, 2); if (hit && hit.bond === b) return [s.x, s.y]; } })()'''))
    p.wait('vesper.state.twist && vesper.state.twist.scan.done && vesper.idle()', timeout=20)
    r = p.rect('#curve')
    (p.tap if press == p.tap else p.click)(r[0] + r[2] * 0.6, r[1] + 40)
    p.wait('vesper.idle()')
    shot('twist')
    check('the arrow turns with a bond that is twisted', dot(was, dir_()), lambda x: x < 0.98)
    p.js('vesper.setTool("build")')

    example('Water')
    p.goto(p.js('location.href'))
    p.wait('window.vesper && vesper.ready && vesper.idle()')
    check('the choice is kept', [p.js('vesper.settings.polarity'), bool(dir_())], [True, True])
    check('and goes off again', [switch(), dir_(), p.js(MARKS), p.js(GREEN)], ['false', None, '', 0])


def run(size, touch, visit=first_visit, shots=None):
    lines, bad = [f'--- polarity, {size[0]} x {size[1]}'], []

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
    except Exception as e:      # the other size is still told of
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
