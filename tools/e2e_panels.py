"""Uses the panels with the keyboard: where the focus goes, the search field over the examples, and the
choice between the molecules of a file, also of the one that My molecules saves. On a wide screen with
a mouse, and on a phone.

    python tools/e2e_panels.py [folder for screenshots]
"""
import json
import sys
import tempfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / 'tools'))
from browser import Browser  # noqa: E402

sys.stdout.reconfigure(encoding='utf-8')
failures = []
SHIFT = 8


def check(what, got, want=True):
    good = got == want if not callable(want) else want(got)
    print(('ok    ' if good else 'FAIL  ') + what + ('' if good else f'   got {got!r}'))
    if not good:
        failures.append(what)


def run(shots, size, touch):
    print(f'--- {size[0]} x {size[1]}' + (', touch' if touch else ''))
    with Browser(root=ROOT, size=size, touch=touch) as b:
        p = b.page
        # the control with the focus: its id, or what it does, or its element
        focus = lambda: p.js('(() => { const a = document.activeElement; return a.id || a.dataset.act || a.name || a.dataset.el || a.tagName; })()')
        inside = lambda: p.js('document.querySelector("#sheet").contains(document.activeElement)')
        closed = lambda: p.js('document.querySelector("#sheet").hidden')
        on = lambda sel: p.js(f'document.querySelector({sel!r}).focus()')
        shown = lambda: p.js('[...document.querySelectorAll(".tile")].filter((t) => t.getClientRects().length).map((t) => t.querySelector("b").textContent)')
        heads = lambda: p.js('[...document.querySelectorAll("#sheet h3")].filter((t) => t.getClientRects().length).length')

        def shot(name):
            if shots:
                time.sleep(0.4)
                p.screenshot(shots / f'{size[0]}-{name}.png')

        def round_trip(what):
            """Tab all the way round and one step more, then Shift+Tab as far."""
            n = p.js('[...document.querySelectorAll("#sheet button, #sheet a[href], #sheet input")].filter((c) => !c.disabled && c.getClientRects().length).length')
            p.js('window.been = new Set()')
            stayed = True
            for shift in (0, SHIFT):
                for _ in range(n + 1):
                    p.key('Tab', modifiers=shift)
                    stayed = stayed and inside()
                    p.js('void been.add(document.activeElement)')
            check(f'{what}: Tab and Shift+Tab stay in the panel and reach all of its {n} controls', [stayed, p.js('been.size')], [True, n])

        def examples():
            p.key('Enter')
            p.wait('!!document.querySelector(".tile[data-s]")')

        p.goto('index.html')
        p.js('localStorage.clear()')
        p.goto('index.html')
        p.wait('window.vesper && vesper.ready && vesper.idle()')

        # the menu
        on('#menu')
        p.key('Enter')
        check('Menu takes the focus into the panel', focus(), 'sheet-body')
        p.key('Tab')
        check('Tab goes to its first line', focus(), 'new')
        shot('menu')
        p.key('Tab', modifiers=SHIFT)
        check('Shift+Tab to Close', focus(), 'sheet-close')
        round_trip('Menu')
        p.key('Escape')
        check('Escape closes it and Menu has the focus again', [closed(), focus()], [True, 'menu'])

        # Menu, Examples, Escape
        p.key('Enter')
        on('#sheet [data-act=examples]')
        examples()
        check('Examples takes the focus: to the field where there is a mouse, not on a phone', focus(), 'sheet-body' if touch else 'q')
        round_trip('Examples')
        p.key('Escape')
        check('Escape gives it back to Menu', [closed(), focus()], [True, 'menu'])

        # See examples on the welcome card, which goes away
        on('#card [data-act=examples]')
        examples()
        check('it opens at the top, wherever it was left', p.js('document.querySelector("#sheet-body").scrollTop'), 0)
        check('no name is wider than its tile', p.js('[...document.querySelectorAll(".tile")].filter((t) => t.scrollWidth > t.clientWidth).map((t) => t.textContent)'), [])
        shot('examples')
        p.key('Tab')
        check('See examples: Tab stays in the panel', inside())
        on('#sheet input')
        p.key('Escape')
        check('Escape works in the field, and the focus goes to Menu when the card is gone', [closed(), focus()], [True, 'menu'])

        # finding one
        p.key('Enter')
        on('#sheet [data-act=examples]')
        examples()
        check('all 85 are there', [len(shown()), heads()], [85, 6])
        height = p.rect('#sheet')
        on('#sheet input')
        p.type('CAFF')
        check('"caff" finds Caffeine', [shown(), heads()], [['Caffeine'], 1])
        check('the panel keeps its place and height', p.rect('#sheet'), height)
        shot('caff')
        for _ in range(4):
            p.key('Backspace')
        check('an empty field shows all groups again', [len(shown()), heads(), p.js('document.querySelector("#filter-status").textContent')], [85, 6, ''])
        p.type('butanol 2')
        check('words in any order', shown(), ['(R)-2-Butanol', '(S)-2-Butanol'])
        p.key('Enter')
        check('Enter goes on to the first of several', [closed(), focus()], [False, 'open'])
        p.js('document.querySelector("#sheet input").value = ""')
        on('#sheet input')
        p.type('serotonin')
        check('one that is not there is said so', [shown(), p.js('document.querySelector("#filter-status").textContent')], [[], 'No example has that name.'])
        shot('none')
        p.key('Tab')
        p.key('Enter')
        check('and PubChem is offered, with the name filled in', p.js('document.querySelector("#sheet input").value'), 'serotonin')
        p.key('Escape')
        p.key('Enter')
        on('#sheet [data-act=examples]')
        examples()
        p.js('document.querySelector("#sheet-body").scrollTop = 1500')
        check('the field stays in reach further down', p.js('(() => { const r = document.querySelector("#sheet input").getBoundingClientRect(); return document.elementFromPoint(r.left + 40, r.top + 20).name; })()'), 'q')
        shot('scrolled')
        on('#sheet input')
        p.type('caff')
        p.key('Enter')
        p.wait('vesper.idle()')
        check('Enter opens the only one left', [closed(), p.js('document.querySelector("#formula-text").textContent'), focus()], [True, 'Caffeine', 'menu'])

        # opened with the mouse or a finger while the focus is somewhere else
        press = p.tap if touch else p.click
        on('#formula')
        press('#menu')
        press('#sheet [data-act=examples]')
        p.wait('!!document.querySelector(".tile[data-s]")')
        p.key('Escape')
        check('Menu pressed with the ' + ('finger' if touch else 'mouse') + ' gets the focus back, not what had it before', focus(), 'menu')

        # panels that draw themselves again
        on('#look')
        p.key('Enter')
        on('#sheet [data-act=pairs]')
        p.key('Enter')
        check('a switch keeps the focus when it is turned', [focus(), p.js('vesper.settings.pairs')], ['pairs', True])
        p.key('Escape')
        check('How it is drawn gets it back', focus(), 'look')
        for act in ('table', 'groups'):
            on(f'#strip [data-act={act}]')
            p.key('Enter')
            p.wait('!document.querySelector("#sheet").hidden')
            p.key('Tab')
            p.key('Enter')
            check(f'a choice under {act} gives it back to its button, which is a new one', [closed(), focus()], [True, act])
        on('#menu')
        p.key('Enter')
        on('#sheet [data-act=saved]')
        p.key('Enter')
        for name in ('one', 'two'):
            p.js('document.querySelector("#sheet input").value = ""')
            on('#sheet input')
            p.type(name)
            p.key('Enter')
        check('saving keeps the focus in the panel', focus(), 'sheet-body')
        on('#sheet [data-act=drop]')
        p.key('Enter')
        check('after Delete it is on the next one', [focus(), p.js('document.querySelectorAll("#sheet [data-act=drop]").length')], ['drop', 1])
        p.key('Enter')
        check('and in the panel after the last', inside())
        p.key('Escape')
        check('My molecules gives it back to Menu', focus(), 'menu')

        # a file with several molecules
        def choose(name, text):
            p.js('''((name, text) => { const d = new DataTransfer(), f = document.querySelector('#file');
                d.items.add(new File([text], name)); f.files = d.files; f.dispatchEvent(new Event('change')); })(%s, %s)''' % (json.dumps(name), json.dumps(text)))

        def mol_of(name):
            return p.js('''Promise.all(['library', 'molecule', 'formats'].map((f) => import(`./src/${f}.js`))).then(([l, m, f]) => {
                const x = l.EXAMPLES.flatMap((s) => s.items).find((i) => i.name === %s);
                return f.writeMol(x.build ? vesper.build.fromCentre(...x.build) : m.Molecule.fromJSON(x.data), x.name); })''' % json.dumps(name))

        rows = lambda: p.js('[...document.querySelectorAll("#sheet .item")].map((r) => r.querySelector("span").innerText.split("\\n").concat(r.disabled))')
        status = lambda: p.js('document.querySelector("#filter-status").textContent')
        table = lambda: [p.js('vesper.formulaText(vesper.state.mol)'), p.js('vesper.state.mol.atoms.length'), p.js('document.querySelector("#formula-text").textContent')]
        caffeine, water = mol_of('Caffeine'), mol_of('Water')
        before = table()
        on('#menu')
        choose('two.sdf', caffeine + '$$$$\n' + water + '$$$$\n')
        p.wait('!document.querySelector("#sheet").hidden')
        check('a file with two lists both', [rows(), status()], [[['Caffeine', '1 · C₈H₁₀N₄O₂', False], ['Water', '2 · H₂O', False]], 'two.sdf holds 2 molecules.'])
        check('and opens neither yet', table(), before)
        shot('file-two')
        round_trip('Choose a molecule')
        press('#sheet [data-i="1"]')
        p.wait('vesper.idle()')
        check('Water gives water', [closed(), *table(), focus()], [True, 'H₂O', 3, 'Water', 'menu'])
        choose('one.mol', caffeine)
        p.wait('vesper.state.mol.atoms.length === 24 && vesper.idle()')
        check('a file with one opens at once', [closed(), *table()], [True, 'C₈H₁₀N₄O₂', 24, 'Caffeine'])
        drawn = '\n\n\n  2  1  0  0  0  0  0  0  0  0999 V2000\n    0.0000    0.0000    0.0000 C   0  0\n    1.3000    0.7500    0.0000 O   0  0\n  1  2  1  0\nM  END\n'
        long = 'N-' + 'methylethylpropyl' * 6
        choose('mixed.sdf', '$$$$\n'.join([drawn, water.replace('V2000', 'V3000').replace('Water', '<b>V3'), water.replace('Water', long)]))
        p.wait('!document.querySelector("#sheet").hidden')
        check('a drawing is listed with its hydrogens, and one that cannot be read with the reason', rows(),
              [['Molecule 1', '1 · CH₄O', False], ['<b>V3', '2 · This is a V3000 file: save it as V2000, the usual MOL format', True], [long, '3 · H₂O', False]])
        check('a long name stays inside', p.js('(() => { const s = document.querySelector("#sheet-body"); return s.scrollWidth <= s.clientWidth; })()'))
        shot('file-mixed')
        press('#sheet [data-i="0"]')
        p.wait('vesper.idle()')
        check('one without a name is called after the file', table(), ['CH₄O', 6, 'mixed 1'])
        choose('many.sdf', '$$$$\n'.join(water.replace('Water', f'Water {n}') for n in range(1001, 3001)))
        p.wait('!document.querySelector("#sheet").hidden')
        check('of two thousand the first hundred are shown', [len(rows()), status()], [100, 'many.sdf holds 2000 molecules. The first 100 are shown: search for the others.'])
        shot('file-many')
        on('#sheet input')
        p.type('2990')
        check('and the others are found', [rows(), status()], [[['Water 2990', '1990 · H₂O', False]], '1 of 2000 molecules.'])
        p.key('Enter')
        p.wait('vesper.idle()')
        check('Enter opens the only one left', [closed(), *table()], [True, 'H₂O', 3, 'Water 2990'])

        choose('batch.sdf', '$$$$\n'.join([water.replace('Water', 'Batch 150')] * 150))
        p.wait('!document.querySelector("#sheet").hidden')
        on('#sheet input')
        p.type('150')
        check('a number comes before the names that contain it', rows()[0], ['Batch 150', '150 · H₂O', False])
        p.key('Escape')
        choose('a' * 95 + '.sdf', '$$$$\n'.join([water.replace('V2000', 'V3000')] * 99 + [water, caffeine]))
        p.wait('!document.querySelector("#sheet").hidden')
        check('a long file name stays inside', p.js('(() => { const s = document.querySelector("#sheet-body"); return s.scrollWidth <= s.clientWidth; })()'))
        on('#sheet input')
        p.key('Enter')
        check('Enter does not choose while there are more than the rows show', [closed(), p.js('document.activeElement.dataset.i')], [False, '99'])
        p.key('Escape')

        # My molecules as one file, opened where nothing is saved
        def panel():
            on('#menu')
            p.key('Enter')
            on('#sheet [data-act=saved]')
            p.key('Enter')

        p.js('localStorage.removeItem("vesper.saved")')
        panel()
        check('with nothing saved there is no file to save', p.js('!document.querySelector("#sheet [data-act=sdf]")'))
        p.key('Escape')
        for name in ('Methane', 'Water'):
            choose(name + '.mol', mol_of(name))
            p.wait(f'vesper.state.name === "{name}" && vesper.idle()')
            panel()
            on('#sheet input')
            p.key('Enter')
            p.key('Escape')
        panel()
        shot('saved')
        with tempfile.TemporaryDirectory() as folder:
            p.call('Browser.setDownloadBehavior', behavior='allow', downloadPath=folder)
            press('#sheet [data-act=sdf]')
            file, end = Path(folder) / 'My molecules.sdf', time.time() + 10
            while not (file.exists() and file.read_bytes().endswith(b'$$$$\n')) and time.time() < end:
                time.sleep(0.1)
            sdf = file.read_bytes().decode()
        check('the panel stays open', closed(), False)
        p.js('localStorage.clear()')
        p.goto('index.html')
        p.wait('window.vesper && vesper.ready && vesper.idle()')
        for i, found in enumerate(([True, 'H₂O', 3, 'Water'], [True, 'CH₄', 5, 'Methane'])):
            choose('My molecules.sdf', sdf)
            p.wait('!document.querySelector("#sheet").hidden')
            check('both are in the file', rows(), [['Water', '1 · H₂O', False], ['Methane', '2 · CH₄', False]])
            press(f'#sheet [data-i="{i}"]')
            p.wait('vesper.idle()')
            check(f'{found[3]} opens from it', [closed(), *table()], found)
        p.js('localStorage.setItem("vesper.saved", JSON.stringify([{ name: "Broken", formula: "C", data: "AQ" }]))')
        panel()
        press('#sheet [data-act=sdf]')
        check('one that cannot be read is named', p.js('document.querySelector("#sdf-status").textContent'), 'Too large or damaged, so not in the file: Broken')
        check('where it can be seen', p.js('(() => { const e = document.querySelector("#sdf-status"), r = e.getBoundingClientRect(); return e.contains(document.elementFromPoint(r.left + 5, r.top + 5)); })()'))
        shot('saved-broken')
        p.key('Escape')

        errors = [e for e in p.errors() if 'goatcounter' not in e]
        check('no errors in the console', errors, [])


def main():
    shots = Path(sys.argv[1]) if len(sys.argv) > 1 else None
    if shots:
        shots.mkdir(parents=True, exist_ok=True)
    run(shots, (1440, 900), False)
    run(shots, (390, 844), True)
    print(f'{len(failures)} failed' if failures else 'all passed')
    sys.exit(1 if failures else 0)


if __name__ == '__main__':
    main()
