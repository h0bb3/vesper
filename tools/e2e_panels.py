"""Uses the panels with the keyboard: where the focus goes, the search field over the examples, Find a
molecule (this script answers for PubChem), and the
choice between the molecules of a file, also of the one that My molecules saves, and the search there. On a wide screen with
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


def drawing(atoms, bonds):
    """The text of a flat MOL file. atoms: (element, x, y); bonds: (from, to, order, 1 for a wedge and 6 for a hash)."""
    return '\n'.join(['', '', '', f'{len(atoms):3}{len(bonds):3}  0  0  0  0  0  0  0  0999 V2000',
                      *(f'{x:10.4f}{y:10.4f}    0.0000 {el:3} 0  0' for el, x, y in atoms), *('%3d%3d%3d%3d' % b for b in bonds), 'M  END', ''])


SALT = drawing([('Na', 0, 0), ('Cl', 3, 0)], [])
# bicyclobutane with one fluorine up and one down: no molecule can have both, so one R or S has to give
TWISTED = drawing([('C', 0, .6), ('C', 0, -.6), ('C', -1, 0), ('C', 1, 0), ('F', 0, 1.8), ('F', 0, -1.8)],
                  [(1, 2, 1, 0), (1, 3, 1, 0), (2, 3, 1, 0), (1, 4, 1, 0), (2, 4, 1, 0), (1, 5, 1, 1), (2, 6, 1, 6)])

# PubChem as this script plays it. answers: [part of the address, or of what is sent, text]: the first that fits is the
# answer, and none is a 404. While `held` is an array the answers wait in it.
PUBCHEM = """((answers) => {
  const real = window.fetch;
  window.asked = []; window.held = null;
  window.fetch = async (url, options) => {
    if (!String(url).includes('pubchem')) return real(url, options);
    const what = decodeURIComponent(String(url).split('/compound/')[1] + ' ' + (options?.body || ''));
    window.asked.push(what);
    if (window.held) await new Promise((go) => window.held.push(go));
    const found = answers.find(([part]) => what.includes(part));
    return new Response(found ? found[1] : '', { status: found ? 200 : 404 });
  };
})(%s)"""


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
        p.wait('document.querySelector("#sheet").getAnimations().every((a) => a.playState === "finished")')      # it slides in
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

        # Find a molecule
        def titles(*pairs):
            return json.dumps({'PropertyTable': {'Properties': [{'CID': cid, 'Title': name} for cid, name in pairs]}})

        water = p.js("""Promise.all(['library', 'molecule', 'formats'].map((f) => import(`./src/${f}.js`))).then(([l, m, f]) => {
            const x = l.EXAMPLES.flatMap((s) => s.items).find((i) => i.name === 'Water');
            return f.writeMol(x.build ? vesper.build.fromCentre(...x.build) : m.Molecule.fromJSON(x.data), 'Water'); })""")
        p.js(PUBCHEM % json.dumps([
            ['name/salt/property', titles((1, 'Sodium Chloride'))], ['cid/1/SDF ', SALT],
            ['name/water/property', titles((2, 'Water'))], ['cid/2/SDF?record_type=3d', water],
            ['smiles/SDF smiles=[Na+].[Cl-]', SALT], ['smiles/property/Title,IUPACName/JSON smiles=[Na+].[Cl-]', titles((1, 'Sodium Chloride'))],
            ['smiles/SDF smiles=twisted', TWISTED],
            ['fastformula/H2O/', json.dumps({'IdentifierList': {'CID': [2, 3]}})], ['cid/2,3/property', titles((2, 'Water'), (3, 'Another'))]]))
        said = lambda: p.js('document.querySelector("#find-status").textContent')
        toast = lambda: p.js('document.querySelector("#toast").textContent')
        way = lambda: p.js('[...document.querySelectorAll("#sheet [aria-pressed=true]")].map((b) => b.dataset.value + (b.matches(".on") ? "" : " not marked")).join()')
        hint = lambda: p.js('document.querySelector("#sheet input").placeholder')
        table = lambda: [p.js('vesper.formulaText(vesper.state.mol)'), p.js('vesper.state.name')]

        def find():
            on('#menu')
            p.key('Enter')
            on('#sheet [data-act=find]')
            p.key('Enter')
            p.wait('document.activeElement.name === "q"')

        def choose_way(value):
            on(f'#sheet [data-value={value}]')
            p.key('Enter')

        find()
        check('Find a molecule asks for a name, with the focus in the field', [way(), hint(), focus()], ['name', 'caffeine', 'q'])
        round_trip('Find a molecule')
        shot('find-name')
        on('#sheet input')
        p.key('Enter')
        check('an empty field is not sent', [said(), p.js('asked.length')], ['Type a name first', 0])
        p.type('nothing')
        p.key('Enter')
        p.wait('/nothing called/.test(document.querySelector("#find-status").textContent)')
        check('a name that is not there is said so, and the panel stays', [said(), closed(), focus()], ['PubChem has nothing called "nothing"', False, 'q'])
        choose_way('smiles')
        check('SMILES: what is typed stays, the message goes, and the field has the focus',
              [way(), hint(), said(), p.js('document.querySelector("#sheet input").value'), focus()], ['smiles', 'CC(=O)Oc1ccccc1C(=O)O', '', 'nothing', 'q'])
        shot('find-smiles')
        press = p.tap if touch else p.click
        press('#sheet [data-value=formula]')
        check('Formula, with the ' + ('finger' if touch else 'mouse'), [way(), hint(), focus()], ['formula', 'C2H6O or SO4 2-', 'q'])
        shot('find-formula')
        p.key('Enter')
        p.wait('/is not a formula/.test(document.querySelector("#find-status").textContent)')
        choose_way('smiles')
        p.js('document.querySelector("#sheet input").value = "C".repeat(300)')
        p.key('Enter')
        p.wait('/cannot read/.test(document.querySelector("#find-status").textContent)')
        check('a long SMILES in the message stays inside', p.js('(() => { const s = document.querySelector("#sheet-body"); return s.scrollWidth <= s.clientWidth; })()'))
        p.key('Escape')
        check('Escape gives the focus back to Menu', [closed(), focus()], [True, 'menu'])

        for value, text, want in (('name', 'salt', ['ClNa', 'Sodium Chloride']), ('name', ' water ', ['H₂O', 'Water']),
                                  ('smiles', '[Na+].[Cl-]', ['ClNa', 'Sodium Chloride']), ('formula', 'H2O', ['H₂O', 'Water'])):
            find()
            if value != 'name':
                choose_way(value)
            p.type(text)
            p.key('Enter')
            p.wait('document.querySelector("#sheet").hidden && vesper.idle()')
            check(f'the {value} {text.strip()} opens', [table(), focus()], [want, 'menu'])
        p.js('document.querySelector("#toast").textContent = ""')
        find()
        choose_way('smiles')
        p.type('twisted')
        p.key('Enter')
        p.wait('document.querySelector("#sheet").hidden && vesper.idle()')
        check('an R or S that could not be kept is told, and a molecule without a name has none', [toast(), table()[1]],
              ['Not every R and S of the drawing could be kept: check them', ''])

        # answers that nobody waits for any more
        before = table()
        find()
        p.type('water')
        p.js('window.held = []')
        p.key('Enter')
        p.wait('held.length === 1')
        p.key('Escape')
        p.js('{ const go = held; window.held = null; go.forEach((f) => f()); }')
        time.sleep(0.5)
        check('an answer after the panel is closed opens nothing', [closed(), table()], [True, before])
        find()
        p.type('salt')
        p.js('window.held = []')
        p.key('Enter')
        p.wait('held.length === 1')
        p.js('document.querySelector("#sheet input").value = "water"; window.first = held; window.held = null')
        p.key('Enter')
        p.wait('document.querySelector("#sheet").hidden && vesper.idle()')
        p.js('first.forEach((f) => f())')
        time.sleep(0.5)
        check('of two questions the last one counts', table(), ['H₂O', 'Water'])
        find()
        p.type('salt')
        p.js('window.held = []')
        p.key('Enter')
        p.wait('held.length === 1')
        p.type('y')
        p.js('{ const go = held; window.held = null; go.forEach((f) => f()); }')
        time.sleep(0.5)
        check('nor does an answer come over what is being typed', [closed(), said(), p.js('document.querySelector("#sheet input").value'), table()], [False, '', 'salty', ['H₂O', 'Water']])
        p.key('Escape')

        # on a first visit, without a tap on the welcome card
        p.js('localStorage.clear()')
        p.goto('index.html')
        p.wait('window.vesper && vesper.ready && vesper.idle()')
        welcome = lambda: p.js('document.querySelector("#card").textContent.includes("This is methane")')
        check('the first visit is welcomed', welcome())
        p.js(PUBCHEM % json.dumps([['name/water/property', titles((2, 'Water'))], ['cid/2/SDF?record_type=3d', water]]))
        find()
        p.type('water')
        p.key('Enter')
        p.wait('document.querySelector("#sheet").hidden && vesper.idle()')
        check('what is found is not called methane', [table(), welcome()], [['H₂O', 'Water'], False])

        # opened with the mouse or a finger while the focus is somewhere else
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

        rows = lambda: p.js('[...document.querySelectorAll("#records .item")].map((r) => r.querySelector("span").innerText.split("\\n").concat(r.disabled))')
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
        check('with nothing saved there is no file to save', p.js('!document.querySelector("#sheet [data-act=sdf]").offsetWidth'))
        check('and nothing to search', p.js('!document.querySelector("#saved-filter input").offsetWidth'))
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

        # the whole file at once
        said = lambda: p.js('document.querySelector("#keep-status").textContent')
        saved = lambda: p.js('JSON.parse(localStorage.getItem("vesper.saved") || "[]").map((s) => [s.name, s.formula])')

        def save_all(name, text):
            choose(name, text)
            p.wait('!document.querySelector("#sheet").hidden')
            press('#sheet [data-act=keep]')
            p.wait('/saved/i.test(document.querySelector("#keep-status").textContent)', timeout=60)

        before = table()
        p.js('localStorage.removeItem("vesper.saved")')
        save_all('My molecules.sdf', sdf)
        check('Save all puts both in My molecules', [said(), saved()], ['Saved 2 molecules to My molecules.', [['Water', 'H₂O'], ['Methane', 'CH₄']]])
        check('and leaves the panel open and the table as it was', [closed(), table()], [False, before])
        shot('keep')
        p.key('Escape')
        for i, found in enumerate(([True, 'H₂O', 3, 'Water'], [True, 'CH₄', 5, 'Methane'])):
            panel()
            press(f'#sheet [data-act=load][data-i="{i}"]')
            p.wait('vesper.idle()')
            check(f'{found[3]} opens from My molecules', [closed(), *table()], found)
        angle = lambda: p.js("""(() => { const m = vesper.state.mol, c = m.atoms.find((a) => a.el === 6), [u, v] = c.bonds.slice(0, 2).map((b) => {
            const n = b.a === c ? b.b : b.a; return n.p.map((x, k) => x - c.p[k]); });
            return Math.acos(u.reduce((s, x, k) => s + x * v[k], 0) / Math.hypot(...u) / Math.hypot(...v)) * 180 / Math.PI; })()""")
        check('with its shape', angle(), lambda a: abs(a - 109.5) < 1)
        save_all('My molecules.sdf', sdf)
        check('the same file again changes nothing', [said(), len(saved())], ['Saved 2 molecules to My molecules.', 2])
        p.key('Escape')
        # an own "mixed 1", a "Water" that is something else, and a file with a drawing, a V3000 record and a name twice
        p.js("""(() => { const l = JSON.parse(localStorage.getItem('vesper.saved')), [w, m] = l;
            localStorage.setItem('vesper.saved', JSON.stringify([{ ...m, name: 'Water' }, m, { ...w, name: 'mixed 1' }])); })()""")
        save_all('mixed.sdf', '$$$$\n'.join([drawn, water.replace('V2000', 'V3000'), water, water]))
        check('what is saved, replaced and not read is told', said(), 'Saved 3 molecules to My molecules. 1 replaced another with the same name. 1 could not be read.')
        check('a name of its own making replaces nothing', saved(), [['mixed 1 (2)', 'CH₄O'], ['Water', 'H₂O'], ['Water (2)', 'H₂O'], ['Methane', 'CH₄'], ['mixed 1', 'H₂O']])
        shot('keep-mixed')
        p.key('Escape')
        panel()
        press('#sheet [data-act=load][data-i="0"]')
        p.wait('vesper.idle()')
        check('the drawing has its hydrogens and has settled', [table(), angle()], lambda g: g[0] == ['CH₄O', 6, 'mixed 1 (2)'] and 105 < g[1] < 114)
        p.js("""(() => { const m = JSON.parse(localStorage.getItem('vesper.saved')).find((s) => s.name === 'Methane');
            localStorage.setItem('vesper.saved', JSON.stringify([...Array(198).keys()].map((i) => ({ ...m, name: 'mine ' + i })))); })()""")
        save_all('many.sdf', '$$$$\n'.join(water.replace('Water', f'Water {n}') for n in range(1, 2001)))
        check('a full list loses nothing', [said(), saved()[:3], len(saved()), saved()[-1]],
              ['Saved 2 molecules to My molecules. 1998 did not fit: My molecules holds 200.', [['Water 1', 'H₂O'], ['Water 2', 'H₂O'], ['mine 0', 'CH₄']], 200, ['mine 197', 'CH₄']])
        shot('keep-full')
        p.key('Escape')
        p.js("""(() => { window.setItem = Storage.prototype.setItem; Storage.prototype.setItem = () => { throw new Error('full'); }; })()""")
        save_all('My molecules.sdf', sdf.replace('Water', 'mine 0').replace('Methane', 'mine 1'))
        check('a browser without room is told', said(), 'Nothing was saved: this browser has no room for it.')
        p.js('Storage.prototype.setItem = window.setItem')
        p.key('Escape')
        # names of its own making keep clear of those the file gives, and only what is new takes room
        p.js('localStorage.removeItem("vesper.saved")')
        bare = water.replace('Water', '')
        itself = drawn.replace('  1  2  1  0', '  1  1  1  0')
        save_all('mix.sdf', '$$$$\n'.join([water, water, water.replace('Water', 'Water (2)'), bare, water.replace('Water', 'mix 4'), '\n' + itself[1:]]))
        check('a name the file gives goes to the one that has it', [said(), [n for n, _ in saved()]],
              ['Saved 5 molecules to My molecules. 1 could not be read.', ['Water', 'Water (3)', 'Water (2)', 'mix 4 (2)', 'mix 4']])
        p.key('Escape')
        p.js("""(() => { const l = JSON.parse(localStorage.getItem('vesper.saved')), w = l[0];
            localStorage.setItem('vesper.saved', JSON.stringify([{ ...w, name: 'mix 1' }, ...[...Array(198).keys()].map((i) => ({ ...w, name: 'mine ' + i }))])); })()""")
        save_all('mix.sdf', '$$$$\n'.join([bare, water, water.replace('Water', 'late'), water.replace('V2000', 'V3000')]))
        check('the last place is used, and what cannot be read is not said to lack room', [said(), len(saved())],
              ['Saved 2 molecules to My molecules. 1 could not be read. 1 did not fit: My molecules holds 200.', 200])
        p.key('Escape')
        # My molecules is open when the saving ends: its rows move
        p.js("""(() => { const w = JSON.parse(localStorage.getItem('vesper.saved'))[0];
            localStorage.setItem('vesper.saved', JSON.stringify(['A', 'B', 'C'].map((name) => ({ ...w, name })))); })()""")

        def meanwhile(act, then=''):
            """Starts a long saving, closes the panel and opens another, all before the saving can end."""
            choose('drawings.sdf', '$$$$\n'.join([drawn] * 60))
            p.wait('!document.querySelector("#sheet").hidden')
            p.js(f"""for (const s of ['#sheet [data-act=keep]', '#sheet-close', '#menu', '#sheet [data-act={act}]']) document.querySelector(s).click(); {then}""")

        meanwhile('saved', 'document.querySelector("#sheet input").value = "typed"; document.querySelector("#sheet [aria-label=\'Delete C\']").focus()')
        p.wait('/^Saved/.test(document.querySelector("#sdf-status").textContent)', timeout=60)
        check('My molecules shows what has come, and the focus is on no row', [p.js('document.querySelectorAll("#saved [data-act=drop]").length'), focus(), p.js('document.querySelector("#sheet input").value')], [63, 'sheet-body', 'typed'])
        p.js("""(() => { const l = JSON.parse(localStorage.getItem('vesper.saved')); localStorage.setItem('vesper.saved', JSON.stringify([{ ...l[0], name: 'new' }, ...l])); })()""")
        p.js('document.querySelector("#sheet [aria-label=\'Delete C\']").click()')
        check('Delete C deletes C, whatever has moved', [n for n, _ in saved() if len(n) < 4], ['new', 'A', 'B'])
        p.key('Escape')
        p.js('localStorage.removeItem("vesper.saved"); document.querySelector("#toast").textContent = ""')
        meanwhile('help')
        p.wait('JSON.parse(localStorage.getItem("vesper.saved") || "[]").length === 60', timeout=60)
        check('under another panel the toast waits', p.js('document.querySelector("#toast").textContent'), '')
        p.key('Escape')
        check('until that is closed', p.js('document.querySelector("#toast").textContent'), 'Saved 60 molecules to My molecules.')
        p.js('document.querySelector("#toast").textContent = ""')
        # closed while it works: it goes on, and a toast tells
        p.js('localStorage.removeItem("vesper.saved")')
        choose('drawings.sdf', '$$$$\n'.join([drawn] * 60))
        p.wait('!document.querySelector("#sheet").hidden')
        p.js('document.querySelector("#sheet [data-act=keep]").click(); document.querySelector("#sheet-close").click()')
        p.wait('/^Saved/.test(document.querySelector("#toast").textContent)', timeout=60)
        check('it goes on when the panel is closed', [closed(), p.js('document.querySelector("#toast").textContent'), len(saved())], [True, 'Saved 60 molecules to My molecules.', 60])

        # My molecules is searched by name and formula
        names = lambda: p.js('[...document.querySelectorAll("#saved [data-act=load] span")].map((s) => s.firstChild.data)')
        height = lambda: p.js('document.querySelector("#sheet").offsetHeight')

        def search(text):
            p.js('document.querySelector("#saved-filter input").value = ""')
            on('#saved-filter input')
            if text:
                p.type(text)
            else:
                p.js('document.querySelector("#saved-filter input").dispatchEvent(new Event("input"))')

        def fill(more=0):
            """Five with their own names, of two shapes, and more to scroll among."""
            choose('two.sdf', sdf)
            p.wait('!document.querySelector("#sheet").hidden')
            p.js('localStorage.removeItem("vesper.saved")')
            press('#sheet [data-act=keep]')
            p.wait('/^Saved/.test(document.querySelector("#keep-status").textContent)')
            p.key('Escape')
            p.js("""((more) => { const [w, m] = JSON.parse(localStorage.getItem('vesper.saved'));
                localStorage.setItem('vesper.saved', JSON.stringify([w, m, { ...m, name: 'Marsh gas' }, { ...w, name: 'Ice, cold' }, { ...m, name: 'Ammonium', formula: 'NH₄⁺' },
                  ...[...Array(more).keys()].map((i) => ({ ...m, name: 'more ' + i }))])); })(%d)""" % more)

        fill()
        panel()
        check('My molecules does not open with the focus in a field', focus(), 'sheet-body')
        check('the search field is there, and all rows', [p.js('document.querySelector("#saved-filter input").offsetWidth > 100'), len(names())], [True, 5])
        round_trip('My molecules')
        before = height()
        for text, want in (('ICE', ['Ice, cold']), ('h2o', ['Water', 'Ice, cold']), ('H₂O', ['Water', 'Ice, cold']), ('nh4+', ['Ammonium']), ('gas ch4', ['Marsh gas']), ('', ['Water', 'Methane', 'Marsh gas', 'Ice, cold', 'Ammonium'])):
            search(text)
            check(f'"{text}" finds what has it in its name or formula', names(), want)
            check('and the panel keeps its height', height(), before)
        search('zzz')
        check('nothing found is told', [names(), status()], [[], 'No saved molecule has that name or formula.'])
        p.key('Enter')
        check('Enter then does nothing', [closed(), focus()], [False, 'q'])
        shot('saved-none')
        # all are saved to the file, also while the list is filtered
        search('ice')
        shot('saved-filter')
        p.js('window.blobs = []; window.makeUrl = URL.createObjectURL; URL.createObjectURL = (b) => { blobs.push(b); return makeUrl.call(URL, b); }')
        press('#sheet [data-act=sdf]')
        check('the file holds all of them', p.js('blobs[0].text().then((t) => t.split("$$$$").length - 1)'), 5)
        p.js('URL.createObjectURL = makeUrl')
        # saving and deleting while it is filtered
        search('h2o')
        p.js('document.querySelector("#sheet input").value = "Mine"')
        press('#sheet form .btn.main')
        check('saving leaves the filter, and the focus in the panel', [p.js('document.querySelector("#saved-filter input").value'), focus(), len(saved())], ['h2o', 'sheet-body', 6])
        search('ch4')
        check('the rows are the fitting ones', names(), lambda n: [x for x in n if x != 'Mine'] == ['Methane', 'Marsh gas'])
        search('gas')
        on('#saved [data-act=drop]')
        p.key('Enter')
        check('Delete takes the one that is shown', [sorted(n for n, _ in saved()), names(), p.js('document.querySelector("#saved-filter input").value')], [['Ammonium', 'Ice, cold', 'Methane', 'Mine', 'Water'], [], 'gas'])
        check('and the focus goes to the panel, not to a field', focus(), 'sheet-body')
        search('water')
        p.key('Enter')
        p.wait('vesper.idle()')
        check('Enter opens the only one left', [closed(), *table()], [True, 'H₂O', 3, 'Water'])
        panel()
        search('ice')
        press('#saved [data-act=load]')
        p.wait('vesper.idle()')
        check('a tap opens the one that is shown', [closed(), *table()], [True, 'H₂O', 3, 'Ice, cold'])
        panel()
        check('the next time the panel has all rows and its own height', [len(names()), p.js('document.querySelector("#sheet").style.height')], [5, ''])
        search('h2o')
        p.key('Enter')
        check('with several left Enter goes to the first', [closed(), focus()], [False, 'load'])
        p.js('for (let b; (b = document.querySelector("#saved [data-act=drop]"));) b.click()')
        search('')
        p.js('for (let b; (b = document.querySelector("#saved [data-act=drop]"));) b.click()')
        check('with all gone the field goes too', [len(saved()), p.js('document.querySelector("#saved-filter input").offsetWidth')], [0, 0])
        p.key('Escape')
        # a long list: the field stays in reach, and the list starts again under it
        fill(150)
        panel()
        p.js('document.querySelector("#sheet-body").scrollTop = 4000')
        search('more')
        check('the field stands over the first row', p.js("""(() => { const f = document.querySelector('#saved-filter').getBoundingClientRect(), b = document.querySelector('#sheet-body').getBoundingClientRect(),
            r = document.querySelector('#saved .item').getBoundingClientRect(); return [f.top - b.top < 6, r.top >= f.bottom, r.top - f.bottom < 60]; })()"""), [True, True, True])
        shot('saved-long')
        # back up through the rows with the keyboard: none may have the focus under the field
        p.js('document.querySelectorAll("#saved [data-act=drop]")[40].focus()')
        under = []
        for _ in range(30):
            p.key('Tab', modifiers=SHIFT)
            under.append(p.js('document.activeElement.getBoundingClientRect().top - document.querySelector("#saved-filter").getBoundingClientRect().bottom'))
        check('Shift+Tab stops at nothing that is hidden under the field', min(under), lambda v: v >= 0)
        # another tab empties the list while one types
        on('#saved-filter input')
        p.js('localStorage.removeItem("vesper.saved")')
        p.type('x')
        check('when the field goes the focus stays in the panel', focus(), 'sheet-body')
        p.key('Escape')

        p.js('localStorage.setItem("vesper.saved", JSON.stringify([{ name: "Broken", formula: "C", data: "AQ" }]))')
        panel()
        press('#sheet [data-act=sdf]')
        check('one that cannot be read is named', p.js('document.querySelector("#sdf-status").textContent'), 'Too large or damaged, so not in the file: Broken')
        check('where it can be seen', p.js('(() => { const e = document.querySelector("#sdf-status"), r = e.getBoundingClientRect(); return e.contains(document.elementFromPoint(r.left + 5, r.top + 5)); })()'))
        shot('saved-broken')
        press('#saved [data-act=drop]')
        check('and no longer when it is deleted', p.js('document.querySelector("#sdf-status").textContent'), '')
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
