"""Opens acids and bases in the panel about a molecule, sets the pH with the slider, the buttons and the chart, puts the form into 3D and takes
it back, and lights up the groups. On a desktop with a mouse, on a phone with a finger, and on the phone turned on its side.
tools/check_live.py does the same on the published page.

    python tools/e2e_acidbase.py [folder]     with a folder: keeps pictures there
"""
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / 'tools'))
from browser import Browser  # noqa: E402
from e2e_groups import GLOW, LIT  # noqa: E402
from e2e_ir import CHART, CONTRAST  # noqa: E402
from e2e_layout import READABLE, WRONG  # noqa: E402
from e2e_mirror import PANEL_UP, first_visit  # noqa: E402

SIZES = [((1440, 900), False), ((390, 844), True), ((844, 390), True)]
ROWS = '[...document.querySelectorAll("#acid .bands button")].map((b) => [b.querySelector("b").innerText, b.querySelector("small").textContent])'
CHARGES = 'vesper.state.mol.atoms.map((a) => a.q).filter(Boolean).sort((p, q) => p - q)'
NAME = 'document.querySelector("#formula-text").textContent'
FORMULA = 'vesper.formulaText(vesper.state.mol)'


def use(p, press, check, shot):
    settle = lambda: (p.js('new Promise((done) => setTimeout(done, 60))'), p.wait('vesper.idle()', timeout=30))
    card = lambda: not p.js('document.querySelector("#card").hidden')
    says = lambda root: p.js(f'document.querySelector("{root} p[data-part]").innerText')
    ph = lambda root: p.js(f'+document.querySelector("{root} .ph-slide").value')
    apply = lambda root: p.js(f'(() => {{ const b = document.querySelector("{root} [data-act=ph-apply]"); return [b.textContent, b.disabled]; }})()')
    # the thumb of the slider stands under the line in the chart, and the chart fits
    lines_up = '''((root) => { const s = document.querySelector(root + ' .ph-slide'), r = s.getBoundingClientRect(), n = document.querySelector(root + ' .now').getBoundingClientRect();
      return Math.abs(r.left + 11 + (r.width - 22) * s.value / 14 - (n.left + n.right) / 2) < 1.5; })'''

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
        p.js('document.querySelector("#acid").scrollIntoView({ block: "start" })')

    def press_in(selector):
        p.js(f'document.querySelector({selector!r}).scrollIntoView({{ block: "center" }})')
        press(selector)

    def slide(root, to):
        """Presses the slider where a pH is."""
        p.js(f'document.querySelector("{root} .ph-slide").scrollIntoView({{ block: "center" }})')
        press(*p.js(f'(() => {{ const r = document.querySelector("{root} .ph-slide").getBoundingClientRect(); return [r.left + 11 + (r.width - 22) * {to} / 14, r.top + r.height / 2]; }})()'))

    for name, want in (('Methane', 'No common acid or base here'), ('Benzene', 'No common acid or base here'), ('Water', 'pH is measured in water')):
        example(name)
        about()
        check(f'{name}: words, and nothing to press', p.js('[document.querySelector("#acid").textContent, document.querySelectorAll("#acid button, #acid svg, #acid input").length]'), lambda v: v[0].startswith(want) and v[1] == 0)
        press('#sheet-close')
    for name, rows in (('Aspirin', [['3.5', 'at pH 7.4: over 99.9 % –COO⁻']]), ('Methylamine', [['10.6', 'at pH 7.4: over 99.9 % –NH₃⁺']]), ('Phosphate', [['2.1\n7.2\n12.3', 'at pH 7.4: 61 % HPO₄²⁻']]),
                       ('Glycine', [['2.3', 'at pH 7.4: over 99.9 % –COO⁻'], ['9.6', 'at pH 7.4: 99.4 % –NH₃⁺']])):
        example(name)
        about()
        check(f'{name}: its groups', p.js(ROWS), rows)
        if name != 'Glycine':
            press('#sheet-close')
    shot('panel')
    check('glycine at 7.4', [says('#acid'), ph('#acid'), apply('#acid')], ['pH 7.4: zwitterion, net charge 0', 7.4, ['Apply pH 7.4 to 3D', False]])
    check('the chart stands whole in the panel', [p.js(CHART + '("#acid")'), p.js(lines_up + '("#acid")')], ['', True])
    check('and nothing there is wider than the panel', p.js('document.querySelector("#sheet-body").scrollWidth <= document.querySelector("#sheet-body").clientWidth'))
    press_in('#acid [data-act=ph-set][data-value="2"]')
    check('the button for pH 2', [says('#acid'), ph('#acid'), p.js(ROWS)[0][1]], ['pH 2: net charge +1', 2, 'at pH 2: 67 % –COOH'])
    p.js('window.thumb = document.querySelector("#acid .ph-slide"); 1')
    slide('#acid', 12)
    check('the slider pressed at 12', [says('#acid'), ph('#acid'), p.js('thumb.isConnected')], ['pH 12: net charge −1', 12, True])
    p.js('thumb.focus()')      # a finger does not give it the focus
    p.key('ArrowLeft')
    check('and moved with an arrow key', [ph('#acid'), says('#acid')[:7], p.js('thumb.getAttribute("aria-valuetext")')], [11.9, 'pH 11.9', 'pH 11.9'])
    press_in('#acid [data-value=forms]')
    check('the share of each form', [p.js('document.querySelectorAll("#acid .curve").length'), p.js(CHART + '("#acid")'), p.js('document.activeElement.dataset.value')], [3, '', 'forms'])
    shot('forms')
    press_in('#acid [data-value=net]')
    p.js('document.querySelector("#acid svg").scrollIntoView({ block: "center" })')
    press(*p.js('(() => { const r = document.querySelector("#acid [data-act=ph-at]").getBoundingClientRect(); return [r.left + r.width * 7.4 / 14, r.top + r.height / 2]; })()'))
    check('the chart pressed at 7.4', ph('#acid'), lambda v: abs(v - 7.4) <= 0.1)
    press_in('#acid [data-act=ph-set][data-value="7.4"]')
    check('nothing has changed in 3D so far', [p.js(FORMULA), p.js(CHARGES), p.js(NAME)], ['C₂H₅NO₂', [], 'Glycine'])

    press_in('#acid [data-act=ph-apply]')
    settle()
    check('Apply: a zwitterion in 3D, and the panel makes way', [p.js('document.querySelector("#sheet").hidden'), p.js(CHARGES), p.js(NAME), p.js('vesper.state.mol.atoms.map((a) => [a.el, a.q, a.bonds.length].join()).filter((t) => /,-?1,/.test(t)).sort()')],
          [True, [-1, 1], 'Glycine, pH 7.4', ['7,1,4', '8,-1,1']])
    check('the N of it has become a tetrahedron', p.js('''(() => { const m = vesper.state.mol, n = m.atoms.find((a) => a.el === 7), u = n.bonds.map((b) => { const x = b.a === n ? b.b : b.a, d = x.p.map((v, k) => v - n.p[k]), l = Math.hypot(...d); return d.map((v) => v / l); });
        const all = u.flatMap((a, i) => u.slice(i + 1).map((b) => Math.acos(a[0] * b[0] + a[1] * b[1] + a[2] * b[2]) * 180 / Math.PI)); return [Math.min(...all), Math.max(...all)]; })()'''), lambda v: v[0] > 104 and v[1] < 115)
    check('the card says so, and the button is done', [says('#card'), apply('#card'), ph('#card')], ['pH 7.4: zwitterion, net charge 0', ['This form is in 3D', True], 7.4])
    check('nothing covers the molecule', p.js(WRONG), [])
    check('the whole card can be read', [p.js(READABLE), p.js(CHART + '("#card")'), p.js(lines_up + '("#card")')], ['', '', True])
    shot('zwitterion')
    press_in('#card [data-site]:nth-child(2)')
    settle()
    check('a group on the card lights up', [p.js(LIT), says('#card').split('\n')[1]], [['1 1 1 7', 3], 'Amine, pKa about 9.6: 99.4 % –NH₃⁺'])
    check('it can be seen', p.js(GLOW), lambda n: n > 80)
    check('and the card still fits', [p.js(WRONG), p.js(READABLE)], [[], ''])
    shot('lit')
    slide('#card', 12)
    check('the slider on the card', [says('#card').split('\n')[0], apply('#card'), p.js(CHARGES)], ['pH 12: net charge −1', ['Apply pH 12 to 3D', False], [-1, 1]])
    press_in('#card [data-act=ph-apply]')
    settle()
    check('at 12 the N gives off its H⁺, and stays lit', [p.js(CHARGES), p.js(NAME), p.js(LIT), p.js('document.activeElement.className')], [[-1], 'Glycine, pH 12', ['1 1 7', 2], 'ph-slide'])
    p.js('document.querySelector("#card").scrollTop = 0')
    check('the buttons are in sight without scrolling', p.js('(() => { const c = document.querySelector("#card").getBoundingClientRect(); return [...document.querySelectorAll("#card .ph-row .btn")].every((b) => { const r = b.getBoundingClientRect(); return r.bottom <= c.bottom && r.top >= c.top; }); })()'))
    press_in('#card [data-act=ph-set][data-value="2"]')
    press_in('#card [data-act=ph-apply]')
    settle()
    check('and at 2 a cation', [p.js(CHARGES), p.js(NAME)], [[1], 'Glycine, pH 2'])
    for charges, name in (([-1], 'Glycine, pH 12'), ([-1, 1], 'Glycine, pH 7.4'), ([], 'Glycine')):
        press('#undo')
        settle()
        check(f'Undo: {name}', [p.js(CHARGES), p.js(NAME), card()], [charges, name, False])
    press('#redo')
    settle()
    check('Redo: the zwitterion again', [p.js(CHARGES), p.js(NAME)], [[-1, 1], 'Glycine, pH 7.4'])

    # another molecule comes up behind the open panel, and the slider is moved there
    about()
    p.js('document.querySelector("#acid .ph-slide").focus()')
    p.key('z', modifiers=2)
    settle()
    p.key('ArrowRight')
    check('after Ctrl+Z behind the panel the slider is about what is there now', [ph('#acid'), apply('#acid'), p.js('document.activeElement.className'), p.js('document.querySelector("#sheet-title").textContent')], [2.1, ['Apply pH 2.1 to 3D', False], 'ph-slide', 'Glycine'])
    p.key('y', modifiers=2)
    settle()
    for _ in range(3):
        p.key('ArrowRight')
    check('and after Ctrl+Y again, with its button in step', [ph('#acid'), apply('#acid')[0], p.js('document.querySelector("#sheet-title").textContent')], [2.4, 'This form is in 3D', 'Glycine, pH 7.4'])
    press_in('#acid [data-act=ph-set][data-value="2"]')
    press('#sheet-close')
    about()
    check('in the panel it is the form of that pH only', [apply('#acid')[1], ph('#acid')], [False, 2])
    press_in('#acid .bands button')
    settle()
    check('a row lights up the acid', [p.js(LIT), p.js('document.activeElement.dataset.act')], [['6 8 8', 2], 'site'])
    p.js('document.querySelector("#card .ph-slide").focus()')
    p.key('Escape')
    settle()
    check('Esc puts the card away, also from the slider', [card(), p.js(LIT)[0]], [False, ''])
    for theme in ('dark', 'light'):
        press('#look')
        p.wait(PANEL_UP)
        p.js(f'document.querySelector("#sheet [data-act=theme][data-value={theme}]").click()')
        press('#sheet-close')
        about()
        check(f'{theme}: the chart can be read', p.js(CONTRAST + '("#acid")'), lambda c: c >= 4.5)
        press_in('#acid [data-value=forms]')
        check(f'{theme}: with each form too', p.js(CONTRAST + '("#acid")'), lambda c: c >= 4)
        shot(theme)
        press_in('#acid [data-value=net]')
        press('#sheet-close')

    # a dock full of groups: four on the card, and one that a pH leaves as it is
    example('Dopamine')
    about()
    press_in('#acid [data-act=ph-set][data-value="7.4"]')
    press_in('#acid [data-act=ph-apply]')
    settle()
    check('dopamine at 7.4 is a cation', [p.js(CHARGES), p.js(WRONG), p.js(READABLE)], [[1], [], ''])
    shot('dopamine')
    p.js('{ const v = vesper, m = v.state.mol; v.build.transmute(m, m.atoms.find((a) => a.el === 1), 9); v.open(m.clone(), ""); }')
    settle()
    check('an edit puts the card away', card(), False)
    example('Methane')


def run(size, touch, visit=first_visit, shots=None):
    lines, bad = [f'--- acids and bases, {size[0]} x {size[1]}'], []

    def check(what, got, want=True):
        good = got == want if not callable(want) else want(got)
        lines.append(('ok    ' if good else 'FAIL  ') + what + ('' if good else f'   got {got!r}'))
        if not good:
            bad.append(f'{size[0]} x {size[1]}, {what}')

    def shot(name):
        if shots:
            p.screenshot(shots / f'{size[0]}-{name}.png')

    try:
        with Browser(root=ROOT, size=size, touch=touch) as b:
            p = b.page
            visit(p)
            use(p, p.tap if touch else p.click, check, shot)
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
