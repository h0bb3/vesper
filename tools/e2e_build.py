"""Uses the page the way a person with a phone would: taps and drags of a finger on the molecule,
and checks what became of it.

    python tools/e2e_build.py [--shots]     --shots keeps pictures of the stages in .scratch/e2e
"""
import json
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / 'tools'))
from browser import Browser  # noqa: E402

sys.stdout.reconfigure(encoding='utf-8')
SHOTS = '--shots' in sys.argv
failures = []


def check(what, got, want=True):
    good = got == want if not callable(want) else want(got)
    print(('ok    ' if good else 'FAIL  ') + what + ('' if good else f'   got {got!r}'))
    if not good:
        failures.append(what)


class Phone:
    def __init__(self, page):
        self.p = page

    def js(self, code):
        return self.p.js(code)

    def formula(self):
        return self.js('vesper.formulaText(vesper.state.mol)')

    def settle(self):
        """Waits until the molecule has stopped moving."""
        self.p.wait('vesper.idle()', timeout=30)
        time.sleep(0.05)

    def at(self, expr):
        """Screen position of an atom, given as a JavaScript expression in terms of m (the molecule)."""
        s = self.js(f'(() => {{ const m = vesper.state.mol; const s = vesper.camera.project(({expr}).p); return [s.x, s.y]; }})()')
        return s[0], s[1]

    def between(self, a, b):
        (x0, y0), (x1, y1) = self.at(a), self.at(b)
        return (x0 + x1) / 2, (y0 + y1) / 2

    def clear_spot(self, expr):
        """An atom chosen by a filter over m.atoms that nothing else covers on screen: its index.
        When every such atom is hidden behind another, the view is turned a little and it looks again."""
        for turn in range(8):
            i = self.js(f'''(() => {{ const m = vesper.state.mol, v = vesper;
                for (const a of m.atoms.filter({expr})) {{
                  const s = v.camera.project(a.p), hit = v.pick(v.camera, v.scene, s.x, s.y, 2);
                  if (hit && hit.atom === a) return a.i;
                }}
                return -1; }})()''')
            if i >= 0:
                return i
            self.p.swipe(30, 110, 100, 150, steps=6)
            time.sleep(0.4)
        raise AssertionError(f'no atom in sight for: {expr}')

    def tool(self, name):
        self.p.tap(f'#tools [data-tool={name}]')

    def element(self, z):
        self.p.tap(f'#strip [data-el="{z}"]')

    def shot(self, name):
        if SHOTS:
            self.settle()
            self.p.screenshot(ROOT / '.scratch' / 'e2e' / f'{name}.png')


def main():
    with Browser(root=ROOT, size=(390, 844), scale=2, touch=True) as b:
        p = b.page
        ph = Phone(p)
        p.goto('index.html')
        p.js('localStorage.clear()')
        p.goto('index.html')
        p.wait('window.vesper && vesper.ready')
        check('starts with methane and a welcome', [ph.formula(), ph.js('vesper.state.welcome')], ['CH₄', True])
        p.tap('[data-act=welcome-done]')
        check('the welcome goes away', ph.js('document.querySelector("#card").hidden'))
        ph.settle()                                     # the view moves when the card goes
        ph.shot('01-methane')

        # tap a hydrogen: it becomes carbon
        h = ph.clear_spot('a => a.el === 1')
        p.tap(*ph.at(f'm.atoms[{h}]'))
        ph.settle()
        check('tapping a hydrogen grows a carbon', ph.formula(), 'C₂H₆')
        check('the new C-C bond is 1.53 A', ph.js('(() => { const m = vesper.state.mol, c = m.atoms.filter(a => a.el === 6); return Math.hypot(...c[0].p.map((x, i) => x - c[1].p[i])); })()'), lambda d: abs(d - 1.53) < 0.02)
        ph.shot('02-ethane')

        # tap the bond between the carbons: double, triple, single again
        cc = lambda: ph.between('m.atoms.filter(a => a.el === 6)[0]', 'm.atoms.filter(a => a.el === 6)[1]')
        p.tap(*cc()); ph.settle()
        check('tapping the bond makes it double', ph.formula(), 'C₂H₄')
        ph.shot('03-ethene')
        p.tap(*cc()); ph.settle()
        check('again: triple', ph.formula(), 'C₂H₂')
        p.tap(*cc()); ph.settle()
        check('again: single', ph.formula(), 'C₂H₆')

        # pick oxygen, tap a hydrogen
        ph.element(8)
        h = ph.clear_spot('a => a.el === 1')
        p.tap(*ph.at(f'm.atoms[{h}]')); ph.settle()
        check('oxygen on a hydrogen: ethanol', ph.formula(), 'C₂H₆O')
        ph.shot('04-ethanol')

        # undo and redo
        p.tap('#undo'); ph.settle()
        check('undo', ph.formula(), 'C₂H₆')
        p.tap('#redo'); ph.settle()
        check('redo', ph.formula(), 'C₂H₆O')

        # drag from a carbon outwards: a new atom of the picked element
        ph.element(7)
        c = ph.clear_spot('a => a.el === 6')
        x, y = ph.at(f'm.atoms[{c}]')
        p.swipe(x, y, x + 10, y - 150); ph.settle()
        check('dragging out of a carbon adds a nitrogen', ph.formula(), 'C₂H₇NO')

        # erase the nitrogen
        ph.tool('erase')
        n = ph.clear_spot('a => a.el === 7')
        p.tap(*ph.at(f'm.atoms[{n}]')); ph.settle()
        check('erasing it gives the hydrogen back', ph.formula(), 'C₂H₆O')
        h = ph.clear_spot('a => a.el === 1')
        p.tap(*ph.at(f'm.atoms[{h}]')); ph.settle()
        check('a hydrogen cannot be erased, and the page says why', [ph.formula(), 'Hydrogens look after themselves' in ph.js('document.querySelector("#toast").textContent')], ['C₂H₆O', True])

        # the camera: one finger turns, two fingers zoom
        q0 = ph.js('vesper.camera.q')
        p.swipe(60, 250, 200, 300)
        check('a finger on the background turns the view', ph.js('vesper.camera.q') != q0)
        check('and changes nothing else', ph.formula(), 'C₂H₆O')
        d0 = ph.js('vesper.camera.dist')
        p.pinch(195, 300, 80, 200)
        check('spreading two fingers zooms in', ph.js('vesper.camera.dist') < d0 * 0.6)
        p.tap('#fit'); ph.settle()

        # measure
        ph.tool('inspect')
        o = ph.clear_spot('a => a.el === 8')
        p.tap(*ph.at(f'm.atoms[{o}]'))
        card = ph.js('document.querySelector("#card").textContent')
        check('one atom: its shape and hybridisation', all(s in card for s in ('Oxygen', 'bent', 'AX₂E₂', 'sp³', '2 lone pairs')), True)
        ph.shot('05-measure')
        p.tap('[data-act=charge-down]'); ph.settle()
        check('a charge of -1 on the oxygen: ethoxide', ph.formula(), 'C₂H₅O⁻')
        p.tap('[data-act=charge-up]'); ph.settle()
        check('and back', ph.formula(), 'C₂H₆O')
        c = ph.clear_spot('a => a.el === 6')
        p.tap(*ph.at(f'm.atoms[{c}]'))
        card = ph.js('document.querySelector("#card").textContent')
        check('two atoms: a distance', 'Å' in card, True)

        # twist: ethane-like rotation about C-C
        ph.tool('twist')
        p.tap(*cc())
        p.wait('vesper.state.twist && vesper.state.twist.scan.done', timeout=30)
        span = ph.js('(() => { const e = vesper.state.twist.scan.points.map(p => p.e); return Math.max(...e) - Math.min(...e); })()')
        check('the twist scan of ethanol has a barrier of 10 to 20 kJ/mol', span, lambda v: 9 < v < 22)
        ph.shot('06-twist')
        before = ph.js('(() => { const t = vesper.state.twist; return [t.i, t.j, t.k, t.l].map(a => a.p); })()')
        r = p.rect('#curve')
        p.swipe(r[0] + r[2] * 0.3, r[1] + 40, r[0] + r[2] * 0.72, r[1] + 40)
        ph.settle()
        check('dragging along the curve turns the bond', ph.js('(() => { const t = vesper.state.twist; return JSON.stringify([t.i, t.j, t.k, t.l].map(a => a.p)); })()') != json.dumps(before, separators=(',', ':')))
        check('nothing was added or lost', ph.formula(), 'C₂H₆O')

        # move: pull an atom, it comes with its molecule and settles
        ph.tool('move')
        c = ph.clear_spot('a => a.el === 1')
        x, y = ph.at(f'm.atoms[{c}]')
        p.swipe(x, y, x + 60, y - 40, steps=20); ph.settle()
        check('after a pull, bond lengths are back to normal', ph.js('(() => { const m = vesper.state.mol; return Math.max(...m.bonds.map(b => Math.hypot(...b.a.p.map((x, i) => x - b.b.p[i])))); })()'), lambda d: d < 1.6)

        # a ring: grow a chain of six, then drag one end onto the other
        p.tap('#menu'); p.tap('[data-act=new]')
        check('start again empties the table', ph.js('vesper.state.mol.atoms.length'), 0)
        ph.element(6)
        p.tap(195, 300); ph.settle()
        check('a tap on the empty table puts down methane', ph.formula(), 'CH₄')
        ph.js('(() => { const m = vesper.state.mol, B = vesper.build; let c = m.atoms[0]; for (let i = 0; i < 5; i++) c = B.grow(m, c, 6).atom; B.settle(m); vesper.open(m.clone(), ""); })()')
        ph.settle()
        check('hexane', ph.formula(), 'C₆H₁₄')
        ends = 'm.atoms.filter(a => a.el === 6 && a.bonds.filter(b => (b.a === a ? b.b : b.a).el === 6).length === 1)'
        (x0, y0), (x1, y1) = ph.at(ends + '[0]'), ph.at(ends + '[1]')
        p.swipe(x0, y0, x1, y1, steps=16); ph.settle()
        check('dragging one end onto the other closes the ring', [ph.formula(), ph.js('vesper.perceive(vesper.state.mol).rings.length')], ['C₆H₁₂', 1])
        ph.shot('07-cyclohexane')

        # groups: phenyl on cyclohexane
        p.tap('#strip [data-act=groups]')
        p.wait('!!document.querySelector(".tile[data-i]")')
        p.tap('.tile[data-i="0"]')
        h = ph.clear_spot('a => a.el === 1')
        p.tap(*ph.at(f'm.atoms[{h}]')); ph.settle()
        check('a phenyl group in place of a hydrogen', ph.formula(), 'C₁₂H₁₆')
        ph.shot('08-phenyl')

        # examples, drawing styles, link
        p.tap('#menu'); p.tap('[data-act=examples]')
        p.wait('!!document.querySelector(".tile[data-s]")')
        p.js('[...document.querySelectorAll(".tile")].find(t => t.textContent.startsWith("Sulfur tetrafluoride")).click()')
        ph.settle()
        check('an example opens, with its name', [ph.formula(), ph.js('document.querySelector("#formula-text").textContent')], ['F₄S', 'Sulfur tetrafluoride'])
        p.tap('#look'); p.tap('[data-act=pairs]'); p.tap('#sheet-close')
        check('lone pairs are drawn: one on sulfur, three on each fluorine', ph.js('vesper.scene.pairs.length'), 13)
        ph.shot('09-sf4-pairs')
        link = ph.js('vesper.pack(vesper.state.mol)')
        p.goto('index.html#m=' + link)
        p.wait('window.vesper && vesper.ready')
        check('a link opens the same molecule', ph.formula(), 'F₄S')
        p.goto('index.html')
        p.wait('window.vesper && vesper.ready')
        check('the page comes back with what was on the table', ph.formula(), 'F₄S')

        errors = [e for e in p.errors() if 'goatcounter' not in e]
        check('no errors in the console', errors, [])
    print(f'{len(failures)} failed' if failures else 'all passed')
    sys.exit(1 if failures else 0)


if __name__ == '__main__':
    main()
