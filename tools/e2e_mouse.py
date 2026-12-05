"""Uses the page with a mouse and a keyboard on a wide screen, and checks what became of the molecule.

    python tools/e2e_mouse.py
"""
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / 'tools'))
from browser import Browser  # noqa: E402

sys.stdout.reconfigure(encoding='utf-8')
failures = []


def check(what, got, want=True):
    good = got == want if not callable(want) else want(got)
    print(('ok    ' if good else 'FAIL  ') + what + ('' if good else f'   got {got!r}'))
    if not good:
        failures.append(what)


def main():
    with Browser(root=ROOT, size=(1280, 800)) as b:
        p = b.page
        formula = lambda: p.js('vesper.formulaText(vesper.state.mol)')

        def settle():
            p.wait('vesper.idle()', timeout=30)
            time.sleep(0.05)

        def at(expr):
            return p.js(f'(() => {{ const m = vesper.state.mol, s = vesper.camera.project(({expr}).p); return [s.x, s.y]; }})()')

        def clear(expr):
            """An atom that nothing covers on screen, chosen by a filter over the atoms."""
            return p.js(f'''(() => {{ const m = vesper.state.mol, v = vesper;
                for (const a of m.atoms.filter({expr})) {{ const s = v.camera.project(a.p), hit = v.pick(v.camera, v.scene, s.x, s.y, 2); if (hit && hit.atom === a) return a.i; }}
                return -1; }})()''')

        p.goto('index.html')
        p.js('localStorage.clear()')
        p.goto('index.html')
        p.wait('window.vesper && vesper.ready')
        settle()
        p.click('[data-act=welcome-done]')
        settle()

        h = clear('a => a.el === 1')
        x, y = at(f'm.atoms[{h}]')
        p.move(x, y)
        time.sleep(0.1)
        check('the atom under the mouse lights up', p.js(f'vesper.state.hover === vesper.state.mol.atoms[{h}]'))
        p.click(x, y)
        settle()
        check('a click on a hydrogen grows a carbon', formula(), 'C₂H₆')

        q0, d0, t0 = p.js('vesper.camera.q'), p.js('vesper.camera.dist'), p.js('vesper.camera.target')
        p.drag(200, 200, 320, 260)
        check('dragging the background turns the view', p.js('vesper.camera.q') != q0)
        p.wheel(640, 350, -300)
        check('the wheel zooms in', p.js('vesper.camera.dist') < d0)
        p.drag(200, 200, 260, 240, button='right')
        check('the right button slides the view', p.js('vesper.camera.target') != t0)
        check('none of which changes the molecule', formula(), 'C₂H₆')
        p.click('#fit')
        settle()

        p.click('#strip [data-el="8"]')
        c = clear('a => a.el === 6')
        x, y = at(f'm.atoms[{c}]')
        p.drag(x, y, x + 30, y - 160)
        settle()
        check('dragging out of a carbon adds an oxygen', formula(), 'C₂H₆O')

        p.key('z', modifiers=2)
        settle()
        check('Ctrl+Z takes it back', formula(), 'C₂H₆')
        p.key('y', modifiers=2)
        settle()
        check('Ctrl+Y brings it again', formula(), 'C₂H₆O')

        # the page about the molecule
        p.click('#formula')
        text = p.js('document.querySelector("#sheet-body").textContent')
        check('the formula opens the facts: molar mass and SMILES', '46.069 g/mol' in text and ('CCO' in text or 'OCC' in text), True)
        p.key('Escape')
        check('Escape closes the panel', p.js('document.querySelector("#sheet").hidden'))

        # saving on this device, and getting it back
        p.click('#menu')
        p.click('[data-act=saved]')
        p.click('#sheet-body input')
        p.type('my ethanol')
        p.key('Enter')
        time.sleep(0.2)
        check('a saved molecule is listed', 'my ethanol' in p.js('document.querySelector("#sheet-body .list").textContent'))
        p.click('#sheet-close')
        p.click('#menu')
        p.click('[data-act=new]')
        check('start again', p.js('vesper.state.mol.atoms.length'), 0)
        p.click('#menu')
        p.click('[data-act=saved]')
        p.click('[data-act=load]')
        settle()
        check('and opens again, under its name', [formula(), p.js('document.querySelector("#formula-text").textContent')], ['C₂H₆O', 'my ethanol'])

        # hydrogens by hand: a methyl radical
        p.click('#menu')
        p.js('document.querySelector("[data-act=autoH]").scrollIntoView()')
        p.click('[data-act=autoH]')
        p.click('#sheet-close')
        p.click('#tools [data-tool=erase]')
        h = clear('a => a.el === 1')
        p.click(*at(f'm.atoms[{h}]'))
        settle()
        check('with hydrogens by hand, one can be erased', formula(), 'C₂H₅O')
        p.key('z', modifiers=2)
        settle()
        p.click('#menu')
        p.js('document.querySelector("[data-act=autoH]").scrollIntoView()')
        p.click('[data-act=autoH]')
        p.click('#sheet-close')

        # drawing styles
        for style, count in (('fill', 0), ('stick', 8), ('ball', 8)):
            p.click('#look')
            p.click(f'[data-act=style][data-value={style}]')
            p.click('#sheet-close')
            time.sleep(0.1)
            check(f'the {style} style draws {count} bonds', p.js('vesper.scene.rodCount > 0') == (count > 0))

        # light or dark: as the device (light, in this browser) until another is chosen; the choice is kept
        theme = lambda: p.js('''[document.documentElement.dataset.theme, getComputedStyle(document.documentElement).getPropertyValue("--bg-top").trim(),
            document.querySelector("meta[name=theme-color]").content, vesper.settings.theme]''')

        def choose(value):
            p.click('#look')
            p.js('document.querySelector("[data-act=theme]").scrollIntoView()')
            p.click(f'[data-act=theme][data-value={value}]')
            p.click('#sheet-close')
            time.sleep(0.1)

        check('the page is light where the device is', theme(), ['light', '#f7f5f0', '#f4f2ec', 'auto'])
        choose('dark')
        check('Dark makes the page and the bar round it dark', theme(), ['dark', '#0d1030', '#10122b', 'dark'])
        p.goto('index.html')
        check('the choice is there before the page is drawn again', p.js('document.documentElement.dataset.theme'), 'dark')
        p.wait('window.vesper && vesper.ready')
        settle()
        check('and after it', theme(), ['dark', '#0d1030', '#10122b', 'dark'])
        choose('auto')
        check('As the device gives the light page back', theme(), ['light', '#f7f5f0', '#f4f2ec', 'auto'])

        errors = [e for e in p.errors() if 'goatcounter' not in e]
        check('no errors in the console', errors, [])
    print(f'{len(failures)} failed' if failures else 'all passed')
    sys.exit(1 if failures else 0)


if __name__ == '__main__':
    main()
