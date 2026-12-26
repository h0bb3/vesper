"""Turns molecules into their mirror images from the menu and from the panel about the molecule, and takes it back: a chiral
one, a meso one and one without stereocentres. On a desktop with a mouse and on a phone with a finger.
tools/check_live.py does the same on the published page.

    python tools/e2e_mirror.py [folder]     with a folder: keeps pictures there
"""
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / 'tools'))
from browser import Browser  # noqa: E402

SIZES = [((1440, 900), False), ((390, 844), True)]
PANEL_UP = '!document.querySelector("#sheet").hidden && !document.querySelector("#sheet").getAnimations().length'
# how far the atoms are from the mirror image, seen on the screen, of where they were (window.was); in angstrom
OFF = '''(() => { const v = vesper, right = v.camera.axes().right, c = [0, 1, 2].map((k) => was.reduce((s, p) => s + p[k], 0) / was.length);
  return Math.max(...v.state.mol.atoms.map((a, i) => { const t = right.reduce((s, r, k) => s + r * (was[i][k] - c[k]), 0); return Math.hypot(...a.p.map((x, k) => x - (was[i][k] - 2 * t * right[k]))); })); })()'''


def first_visit(p):
    p.goto('index.html')
    p.js('localStorage.clear()')
    p.goto('index.html')
    p.wait('window.vesper && vesper.ready')


def use(p, press, check, shot):
    marks = lambda: p.js('[...vesper.stereoLabels(vesper.state.mol)].filter(([a]) => a.el).map(([a, m]) => a.i + m).join(" ")')
    shape = lambda: p.js('JSON.stringify(vesper.state.mol)')
    name = lambda: p.js('document.querySelector("#formula-text").textContent')
    said = lambda: p.js('document.querySelector("#toast.on")?.textContent || ""')
    view = lambda: p.js('JSON.stringify(vesper.camera.state())')
    swap = lambda text: text.translate(str.maketrans('RS', 'SR'))

    def example(title):
        press('#menu')
        p.wait(PANEL_UP)
        press('#sheet [data-act=examples]')
        p.wait('!!document.querySelector(".tile[data-s]")', timeout=20)
        p.js(f'[...document.querySelectorAll(".tile")].find((t) => t.querySelector("b").textContent === {title!r}).click()')
        p.wait('vesper.idle()')
        p.js('window.was = vesper.state.mol.atoms.map((a) => a.p.slice()); 0')

    def mirror():
        press('#menu')
        p.wait(PANEL_UP)
        p.js('document.querySelector("#sheet [data-act=mirror]").scrollIntoView({ block: "center" })')
        shot('menu')
        press('#sheet [data-act=mirror]')
        p.wait('vesper.idle()')

    def undo():
        press('#undo')
        p.wait('vesper.idle()')

    example('L-Alanine')
    before, seen, centres = shape(), view(), marks()
    shot('alanine')
    mirror()
    check('the mirror image of L-alanine has the other hand', [len(centres) > 0, marks()], [True, swap(centres)])
    check('no atom or bond is lost or turned into another', p.js('vesper.toSmiles(vesper.state.mol).replace(/@+/, "")'), p.js(f'(() => {{ const d = {before}; return vesper.toSmiles(vesper.state.mol.constructor.fromJSON(d)).replace(/@+/, ""); }})()'))
    check('every atom is where the mirror puts it', p.js(OFF) < 0.001)
    check('it is no longer called L-Alanine', name(), 'C₃H₇NO₂')
    check('the page says what happened', said(), 'Mirror image: 1 stereocentre swapped R ↔ S')
    check('the view has not moved', view(), seen)
    shot('mirrored')
    undo()
    check('undo brings back the same molecule, exactly', [shape(), name(), marks()], [before, 'L-Alanine', centres])
    press('#redo')
    p.wait('vesper.idle()')
    check('redo mirrors it again', marks(), swap(centres))
    undo()

    press('#formula')
    p.wait(PANEL_UP)
    shot('about')
    press('#sheet [data-act=mirror]')
    p.wait('vesper.idle()')
    check('the panel about the molecule does the same', [marks(), p.js('document.querySelector("#sheet").hidden')], [swap(centres), True])
    undo()

    example('meso-Tartaric acid')
    centres = marks()
    mirror()
    check('in meso-tartaric acid both centres swap', [len(centres.split()), marks()], [2, swap(centres)])
    check('and it keeps its name, for it is the same molecule', [name(), said()], ['meso-Tartaric acid', '2 stereocentres swapped R ↔ S, yet it is the same molecule: achiral'])
    shot('meso')

    example('Caffeine')
    before = shape()
    mirror()
    check('caffeine is achiral, and the page says so', [name(), said()], ['Caffeine', 'Achiral: the mirror image is the same molecule'])
    undo()
    check('undo brings its atoms back too', shape(), before)
    press('#formula')
    p.wait(PANEL_UP)
    check('without stereocentres the panel does not offer it', p.js('!!document.querySelector("#sheet [data-act=mirror]")'), False)
    press('#sheet-close')

    # while it still settles
    p.js('vesper.state.mol.atoms[0].p[0] += 0.4; document.querySelector("#tidy").click(); 0')
    p.js('document.querySelector("#menu").click(); document.querySelector("#sheet [data-act=mirror]").click()')
    check('a molecule that still settles goes on settling', p.js('!!vesper.state.relax'))
    p.wait('vesper.idle()')
    check('and is whole', p.js('Math.max(...vesper.state.mol.bonds.map((b) => Math.hypot(...b.a.p.map((x, k) => x - b.b.p[k]))))'), lambda d: d < 1.6)


def run(size, touch, visit=first_visit, shots=None):
    lines, bad = [f'--- mirror images, {size[0]} x {size[1]}'], []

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
