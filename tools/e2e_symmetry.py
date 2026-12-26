"""Switches on the symmetry of a molecule, opens the panel about it, presses its axes and planes and looks at what is drawn in 3D.
On a desktop with a mouse, on a phone with a finger, and on the phone turned on its side.
tools/check_live.py does the same on the published page.

    python tools/e2e_symmetry.py [folder]     with a folder: keeps pictures there
"""
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / 'tools'))
from browser import Browser  # noqa: E402
from e2e_groups import SIZES  # noqa: E402
from e2e_layout import READABLE, WRONG  # noqa: E402
from e2e_mirror import PANEL_UP, first_visit  # noqa: E402

CHIPS = '[...document.querySelectorAll("%s [data-element]")].map((b) => b.textContent.trim()).join(" ")'
# what is drawn: how many axes, planes and centres
DRAWN = '(() => { const s = vesper.scene.symmetry; return s ? [s.axes.length, s.planes.length, s.centre ? 1 : 0] : [0, 0, 0]; })()'
# what of the axes and planes is not on the free part of the screen, and symbols that lie on each other
OUT = '''(() => { const { camera, scene } = vesper, i = camera.inset, wrong = [];
  for (const p of scene.symmetry.points) { const s = camera.project(p); if (s.x < i.left - 1 || s.x > innerWidth - i.right + 1 || s.y < i.top - 1 || s.y > innerHeight - i.bottom + 1) wrong.push([Math.round(s.x), Math.round(s.y)]); }
  scene.signs.forEach((a, k) => { for (const b of scene.signs.slice(k + 1)) if (Math.hypot(a.x - b.x, a.y - b.y) < 20) wrong.push(a.text + " on " + b.text); });
  return wrong; })()'''
SIGNS = '[...new Set(vesper.scene.signs.map((s) => s.text))].sort().join(" ")'
# how many pixels have the orange of the axes and the blue of the planes
PAINTED = '''new Promise((done) => { vesper.redraw(); requestAnimationFrame(() => {
  const gl = document.querySelector("#gl"), c = document.createElement("canvas"); c.width = gl.width; c.height = gl.height;
  const x = c.getContext("2d"); x.drawImage(gl, 0, 0); const d = x.getImageData(0, 0, c.width, c.height).data;
  let axes = 0, planes = 0; for (let i = 0; i < d.length; i += 4) { if (d[i] > 90 && d[i] > d[i + 1] * 1.25 && d[i + 1] > d[i + 2] * 1.5) axes++; if (d[i + 2] > 90 && d[i + 2] > d[i] * 1.12 && d[i + 1] > d[i] * 1.05) planes++; }
  done([axes, planes]); }); })'''


def use(p, press, check, shot):
    settle = lambda: (p.js('new Promise((done) => setTimeout(done, 60))'), p.wait('vesper.idle()', timeout=30))
    card = lambda: p.js('document.querySelector("#card").hidden ? "" : document.querySelector("#card").textContent.replace(/\\s+/g, " ").trim()')
    none = [0, 0, 0]

    def example(title):
        press('#menu')
        p.wait(PANEL_UP)
        press('#sheet [data-act=examples]')
        p.wait('!!document.querySelector(".tile[data-s]")', timeout=20)
        p.js(f'[...document.querySelectorAll(".tile")].find((t) => t.querySelector("b").textContent === {title!r}).click()')
        settle()

    def switch(name=''):
        """Presses Symmetry in How it is drawn: what the switch and its text say then."""
        press('#look')
        p.wait(PANEL_UP)
        p.js('document.querySelector("#sheet [data-act=symmetry]").scrollIntoView({ block: "center" })')
        press('#sheet [data-act=symmetry]')
        got = p.js('(() => { const b = document.querySelector("#sheet [data-act=symmetry]"); return [b.getAttribute("aria-checked"), (/This shape.*/.exec(b.textContent) || [""])[0]]; })()')
        if name:
            shot(name)
        press('#sheet-close')
        settle()
        return got

    def about():
        """Opens the panel: the point group, and the chips."""
        press('#formula')
        p.wait(PANEL_UP)
        p.js('document.querySelector("#symmetry").scrollIntoView({ block: "center" })')
        return [p.js('(() => { const d = document.querySelector("#symmetry"); return [...d.childNodes].slice(0, 2).map((n) => n.nodeName === "SMALL" ? "" : n.textContent).join(""); })()'), p.js(CHIPS % '#symmetry')]

    def light(key):
        about()
        press(f'#symmetry [data-element="{key}"]')
        settle()

    press('[data-act=welcome-done]')
    settle()
    plain = p.js(PAINTED)
    check('to begin with it is off', [p.js('vesper.settings.symmetry'), p.js(DRAWN)], [False, none])
    check('switched on, it names the point group', switch('look'), ['true', 'This shape is Td'])
    check('methane has 7 axes and 6 planes', p.js(DRAWN), [7, 6, 0])
    for name, group, chips, drawn in (('Water', 'C2v', 'C2 σv ×2', [1, 2, 0]), ('Ammonia', 'C3v', 'C3 σv ×3', [1, 3, 0]), ('Methane', 'Td', 'C3 ×4 C2 ×3 σd ×6 S4 ×3', [7, 6, 0]),
                                      ('Benzene', 'D6h', 'C6 C2 ×6 σh σv ×3 σd ×3 i S6', [7, 7, 1]), ('Carbon dioxide', 'D∞h', 'C∞ C2 ×∞ σh σv ×∞ i', [3, 3, 1]),
                                      ('Sulfur hexafluoride', 'Oh', 'C4 ×3 C3 ×4 C2 ×6 σh ×3 σd ×6 i S4 ×3 S6 ×4', [13, 9, 1]), ('Butane', 'C2h', 'C2 σh i', [1, 1, 1]), ('L-Alanine', 'C1', '', none)):
        example(name)
        shot(name.split()[0])
        check(f'{name}: axes, planes and centre are drawn', p.js(DRAWN), drawn)
        if drawn != none:
            check(f'{name}: they are on the free part of the screen, and no symbol lies on another', p.js(OUT), [])
            check(f'{name}: they can be seen', p.js(PAINTED), lambda n: n[0] > plain[0] + 30 and n[1] > plain[1] + 200)
        check(f'{name}: nothing covers the molecule', p.js(WRONG), [])
        check(f'{name}: the panel tells its point group and its elements', about(), [group, chips])
        if name == 'Benzene':
            shot('about')
        press('#sheet-close')
    check('without any the switch says so', [switch(), switch()], [['false', ''], ['true', 'This shape has none']])

    example('Ethane')
    p.js('''(() => { const v = vesper, m = v.state.mol, [a, b] = m.atoms.filter((x) => x.el === 6), d = b.p.map((x, k) => x - a.p[k]), l = Math.hypot(...d), u = d.map((x) => x / l);
      for (const h of b.bonds.map((x) => (x.a === b ? x.b : x.a))) if (h !== a) { const q = h.p.map((x, k) => x - b.p[k]), t = Math.PI / 3, c = Math.cos(t), s = Math.sin(t), e = q[0] * u[0] + q[1] * u[1] + q[2] * u[2];
        const w = [u[1] * q[2] - u[2] * q[1], u[2] * q[0] - u[0] * q[2], u[0] * q[1] - u[1] * q[0]]; h.p = q.map((x, k) => b.p[k] + x * c + w[k] * s + u[k] * e * (1 - c)); } v.redraw(); })()''')
    settle()
    check('eclipsed ethane is D3h', [p.js(DRAWN), about()[0]], [[4, 4, 0], 'D3h'])
    press('#sheet-close')
    switch()
    check('switched off, all of it goes', [p.js(DRAWN), p.js(PAINTED)[0]], lambda g: g[0] == none and g[1] < plain[0] + 60)

    # one kind at a time, from the panel, with the switch off
    example('Benzene')
    light('σv')
    shot('one-kind')
    check('a pressed kind is drawn alone, and the panel makes way', [p.js(DRAWN), p.js(SIGNS), p.js('document.querySelector("#sheet").hidden')], [[0, 3, 0], 'σv', True])
    check('the card tells what it is', card(), lambda t: t.startswith('Symmetry: D6h') and 'σv mirror plane, along the main axis: each side is the mirror image of the other' in t and 'All 3' in t)
    check('nothing covers the molecule', p.js(WRONG), [])
    check('the planes are on the free part of the screen', p.js(OUT), [])
    check('the whole card can be read', p.js(READABLE), '')
    check('the focus is on the pressed kind', p.js('[document.activeElement.dataset.element, document.activeElement.getAttribute("aria-pressed")]'), ['σv', 'true'])
    seen = []
    for _ in range(3):
        press('#card [data-act=element-next]')
        settle()
        seen.append(p.js('''[vesper.scene.symmetry.planes.map((q) => q.dir.map((x) => x.toFixed(2)).join()).join(";"), (() => { const b = vesper.camera.axes().back, d = vesper.scene.symmetry.planes[0].dir; return Math.abs(b[0] * d[0] + b[1] * d[1] + b[2] * d[2]) > 0.35; })()]'''))
        if len(seen) == 1:
            shot('one')
    check('then one at a time, each another, and none from its edge', [len({s[0] for s in seen}), all(s[1] for s in seen), all(';' not in s[0] for s in seen), '3 of 3' in card()], [3, True, True, True])
    press('#card [data-act=element-next]')
    settle()
    check('and all again', [p.js(DRAWN), 'All 3' in card()], [[0, 3, 0], True])
    press('#card [data-act=element-back]')
    settle()
    check('and back to the last', [p.js(DRAWN), '3 of 3' in card()], [[0, 1, 0], True])
    press('#card [data-element=C2]')
    press('#card [data-act=element-next]')
    settle()
    first = 'vesper.scene.symmetry.axes[0].kind.items.findIndex((x) => { const a = vesper.scene.symmetry.axes[0], d = a.to.map((v, k) => v - a.from[k]), l = Math.hypot(...d); return Math.abs(x.dir.reduce((s, v, k) => s + v * d[k] / l, 0)) > 0.999; })'
    line = '(() => { const a = vesper.scene.symmetry.axes[0]; return a.to.map((v, k) => v - a.from[k]); })()'
    was = [p.js(first), p.js(line)]
    press('#tidy')
    settle()
    now = [p.js(first), p.js(line)]
    check('the one that is lit stays the same when the shape settles anew', [was[0], now[0], max(abs(a - b) for a, b in zip(was[1], now[1])) < 0.05, '1 of 6' in card()], [0, 0, True, True])
    for key, drawn in (('C6', [1, 0, 0]), ('i', [0, 0, 1]), ('S6', [1, 0, 0])):
        press(f'#card [data-element="{key}"]')
        settle()
        shot(key)
        check(f'{key} takes its place', [p.js(DRAWN), p.js(SIGNS)], [drawn, key])
    press('#card [data-element=S6]')
    settle()
    check('pressed again it goes out', [p.js(DRAWN), 'Tap one to see it' in card()], [none, True])
    press('#card [data-element=C2]')
    settle()
    check('in the panel the lit one is marked', [about()[0], p.js('document.querySelector("#symmetry [aria-pressed=true]").dataset.element')], ['D6h', 'C2'])
    press('#symmetry [data-element=C6]')
    settle()
    press('#card [data-act=groups-close]')
    settle()
    check('Close on the card puts it out', [p.js(DRAWN), card(), p.js('document.activeElement.id')], [none, '', 'formula'])
    light('C6')
    p.key('Escape')
    settle()
    check('and so does Esc', [p.js(DRAWN), card()], [none, ''])
    light('C6')
    example('Water')
    check('and another molecule', [p.js(DRAWN), card()], [none, ''])
    example('Benzene')
    light('C6')
    press('#tools [data-tool=inspect]')
    settle()
    check('and another tool', [p.js(DRAWN), card()], [none, ''])
    press('#tools [data-tool=build]')
    about()
    press('#sheet [data-group="Aromatic ring"]')
    settle()
    light('C6')
    check('groups and symmetry are lit one at a time', [p.js(DRAWN), p.js('vesper.scene.lit.size'), card()[:8]], [[1, 0, 0], 0, 'Symmetry'])
    # a shape that loses what is lit while the card is up
    p.js('{ const v = vesper; v.state.mol.atoms.find((a) => a.el === 1).p[2] += 0.6; v.redraw(); }')
    settle()
    check('what the shape has lost is not drawn', p.js(DRAWN), none)
    press('#tidy')
    settle()
    check('and is there again when it has settled', [p.js(DRAWN), card()[:13]], [[1, 0, 0], 'Symmetry: D6h'])
    press('#card [data-act=groups-close]')
    light('C6')
    check('the switch shows all, also when one was lit', [switch()[0], p.js(DRAWN), card()], ['true', [7, 7, 1], ''])
    example('Chlorine trifluoride')
    p.js('vesper.settings.polarity = true; vesper.redraw()')
    settle()
    check('δ+ and δ− keep clear of the symbols', p.js('Math.min(...vesper.scene.marks.flatMap((m) => vesper.scene.signs.map((s) => Math.hypot(m.x - s.x, m.y - s.y))))'), lambda d: d > 12)
    p.js('vesper.settings.polarity = false')
    example('Sulfur hexafluoride')
    press('#look')
    p.wait(PANEL_UP)
    p.js('document.querySelector("#sheet [data-act=style][data-value=fill]").scrollIntoView({ block: "center" })')
    press('#sheet [data-act=style][data-value=fill]')
    press('#sheet-close')
    settle()
    check('space-filling atoms push the planes out, and the view makes room', p.js(OUT), [])
    example('Benzene')
    shot('fill')
    check('space-filling: the elements reach out past the atoms', [p.js(DRAWN), p.js(OUT)], [[7, 7, 1], []])
    p.js('vesper.settings.style = "ball"')
    switch()
    example('Methane')


def run(size, touch, visit=first_visit, shots=None):
    lines, bad = [f'--- symmetry, {size[0]} x {size[1]}'], []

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
