"""Drops files on the page, as from a folder on the desktop: a MOL file, an SDF file with several molecules, and what cannot
be opened. In light and dark, on a desktop and on phones held both ways.
tools/check_live.py does the same on the published page.

    python tools/e2e_drop.py [folder]     with a folder: keeps pictures there
"""
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / 'tools'))
from browser import Browser  # noqa: E402

WATER = '''Water


  3  2  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 O   0  0
    0.9572    0.0000    0.0000 H   0  0
   -0.2400    0.9266    0.0100 H   0  0
  1  2  1  0
  1  3  1  0
M  END
'''
METHANOL = '\n\n\n  2  1  0  0  0  0  0  0  0  0999 V2000\n    0.0000    0.0000    0.0000 C   0  0\n    1.3000    0.7500    0.0000 O   0  0\n  1  2  1  0\nM  END\n'
FILES = {'water.mol': WATER, 'methanol.mol': METHANOL, 'two.sdf': f'{WATER}$$$$\n{METHANOL}$$$$\n', 'notes.txt': 'Buy milk\n'}

# (size, dark)
LOOKS = [((1440, 900), False), ((1440, 900), True), ((390, 844), False), ((390, 844), True), ((844, 390), False), ((844, 390), True)]

PANEL_UP = '!document.querySelector("#sheet").hidden && !document.querySelector("#sheet").getAnimations().length'


def first_visit(p):
    p.goto('index.html')
    p.js('localStorage.clear()')
    p.goto('index.html')
    p.wait('window.vesper && vesper.ready')


def use(p, check, folder, shot):
    """Chrome itself does the dragging. A file that the page does not take it opens in a new tab in front of Vesper."""
    w, h = p.js('[innerWidth, innerHeight]')

    def drag(kind, *names, x=w // 2, y=h // 2):
        p.call('Input.dispatchDragEvent', type=kind, x=x, y=y,
               data={'items': [], 'files': [str(folder / n) for n in names], 'dragOperationsMask': 1})

    def hold(*names):
        drag('dragEnter', *names)
        drag('dragOver', *names)

    def drop(*names):
        hold(*names)
        drag('drop', *names)

    shown = lambda: p.js('!document.querySelector("#drop").hidden')
    closed = lambda: p.js('document.querySelector("#sheet").hidden')
    table = lambda: [p.js('vesper.formulaText(vesper.state.mol)'), p.js('vesper.state.name')]
    said = lambda: p.js('document.querySelector("#toast.on")?.textContent || ""')

    def quiet():
        p.js('document.querySelector("#toast").classList.remove("on")')

    p.wait('vesper.idle()')
    check('nothing is shown before', shown(), False)
    hold('water.mol')
    check('a file held over the page is told where it goes', p.js('document.querySelector("#drop:not([hidden])")?.innerText.trim()'), 'Drop a MOL or SDF file to open it')
    check('in sight, and in the way of nothing', p.js('''(() => { const d = document.querySelector('#drop'), r = d.querySelector('p').getBoundingClientRect();
        return r.left >= 0 && r.right <= innerWidth && r.top >= 0 && r.bottom <= innerHeight && !d.contains(document.elementFromPoint(r.left + r.width / 2, r.top + r.height / 2)); })()'''))
    shot('held')
    for x, y in ((30, 30), (w - 30, 90), (w // 2, h - 30)):
        drag('dragOver', 'water.mol', x=x, y=y)
        check(f'it stays over what is at {x}, {y}', shown())
    drag('dragOver', 'water.mol', x=w + 100, y=h + 100)      # out of the window: Chrome tells the page nothing of a dragCancel
    p.wait('document.querySelector("#drop").hidden', timeout=1)
    check('it goes when the file is taken away', shown(), False)
    hold('water.mol')
    p.key('Escape')
    check('and with Escape', shown(), False)
    hold('water.mol')
    p.js('window.dispatchEvent(new Event("blur"))')
    check('and when the window is left', shown(), False)
    hold('water.mol')
    time.sleep(2)
    check('and when nothing more is heard of the file', shown(), False)
    check('nothing has opened', table(), ['CH₄', ''])

    drop('water.mol')
    p.wait('vesper.state.name === "Water" && vesper.idle()')
    check('a MOL file opens', [table(), shown(), closed()], [['H₂O', 'Water'], False, True])
    drop('two.sdf')
    p.wait(PANEL_UP)
    check('an SDF file with two lets one choose', [p.js('document.querySelector("#filter-status").textContent'), p.js('document.querySelectorAll("#records .item").length'), shown()],
          ['two.sdf holds 2 molecules.', 2, False])
    check('and opens neither yet', table(), ['H₂O', 'Water'])
    shot('two')
    x, y = p.js('(() => { const r = document.querySelector("#sheet").getBoundingClientRect(); return [r.left + r.width / 2, r.top + r.height / 2]; })()')
    check('the panel is there', p.js(f'!!document.elementFromPoint({x}, {y}).closest("#sheet")'))
    drag('dragEnter', 'methanol.mol', x=x, y=y)
    drag('dragOver', 'methanol.mol', x=x, y=y)
    check('it is told over a panel too', shown())
    shot('held-over-panel')
    drag('drop', 'methanol.mol', x=x, y=y)
    p.wait('vesper.state.name === "methanol" && vesper.idle()')
    check('a file dropped on a panel closes it and opens', [table(), closed()], [['CH₄O', 'methanol'], True])
    drop('two.sdf')
    p.wait('!document.querySelector("#sheet").hidden')
    p.js('document.querySelector("#records [data-i=\\"0\\"]").click()')
    p.wait('vesper.state.name === "Water" && vesper.idle()')
    check('the one chosen opens', [table(), closed()], [['H₂O', 'Water'], True])

    quiet()
    drop('notes.txt')
    p.wait('!!document.querySelector("#toast.on")')
    check('another file is refused with the reason', [said(), table()], ['This does not look like a MOL or SDF file', ['H₂O', 'Water']])
    quiet()
    p.js('document.querySelector("#menu").click()')
    drop('notes.txt')
    p.wait('!!document.querySelector("#toast.on")')
    check('also over a panel, which would hide the words', [said(), closed()], ['This does not look like a MOL or SDF file', True])
    quiet()
    drop('water.mol', 'two.sdf')
    check('two files at once are refused', [said(), table(), shown()], ['Drop one file at a time', ['H₂O', 'Water'], False])
    drop('methanol.mol')
    p.wait('vesper.state.name === "methanol" && vesper.idle()')
    check('the words go when a file opens', said(), '')

    # what is slow does not take over from what the user has chosen since
    p.js('Blob.prototype.readNow = Blob.prototype.text; Blob.prototype.text = function () { return new Promise((go) => { window.go = () => go(this.readNow()); }); }')
    drop('water.mol')
    p.wait('!!window.go')
    p.js('document.querySelector("#menu").click(); go()')
    time.sleep(0.3)
    check('a file read slowly leaves a panel opened meanwhile alone', [closed(), table()], [False, ['CH₄O', 'methanol']])
    p.js('Blob.prototype.text = Blob.prototype.readNow')
    p.key('Escape')
    p.js('''(() => { const real = window.fetch; window.fetch = (url, o) => (String(url).includes('pubchem')
        ? new Promise((go) => { window.answer = () => { window.fetch = real; go(new Response('{"PropertyTable":{"Properties":[{"CID":887,"Title":"Methanol"}]}}')); }; }) : real(url, o)); })()''')
    p.js('document.querySelector("#formula").click(); document.querySelector("#sheet [data-act=name]").click()')
    p.wait('!!window.answer')
    drop('water.mol')
    p.wait('vesper.state.name === "Water" && vesper.idle()')
    p.js('answer()')
    time.sleep(0.3)
    check('a name from PubChem does not go to the molecule dropped meanwhile', table(), ['H₂O', 'Water'])
    p.js('document.querySelector("#undo").click()')
    p.wait('vesper.idle()')
    check('Undo takes back what was opened', table(), ['CH₄O', 'methanol'])
    time.sleep(0.5)
    check('the browser opened none of the files itself', [t['url'] for t in p.call('Target.getTargets')['targetInfos'] if t['url'].startswith('file:')], [])
    check('and Vesper is still in front', p.js('document.hidden'), False)


def run(size, dark, folder, visit=first_visit, shots=None):
    """One size in one theme from start to end: (its lines, what failed)."""
    (w, h), kind = size, 'dark' if dark else 'light'
    title = f'{w} x {h}, {kind}'
    lines, bad = [f'--- files dropped, {title}'], []

    def check(what, got, want=True):
        good = got == want
        lines.append(('ok    ' if good else 'FAIL  ') + what + ('' if good else f'   got {got!r}'))
        if not good:
            bad.append(f'{title}, {what}')

    try:
        with Browser(root=ROOT, size=size, dark=dark) as b:
            p = b.page
            visit(p)
            check('the theme is the one of the device', p.js('document.documentElement.dataset.theme'), kind)
            use(p, check, folder, lambda name: shots and p.screenshot(shots / f'{w}x{h}-{kind}-{name}.png'))
            check('no errors in the console', [e for e in p.errors() if 'goatcounter' not in e and not (e.startswith('network:') and '(Script)' in e)], [])
    except Exception as e:      # the other sizes are still told of
        check('it runs to the end', f'{type(e).__name__}: {e}', '')
    return lines, bad


def run_all(**more):
    """Every size and theme, three at the same time (as e2e_layout.py); prints them in order and returns what failed."""
    failed = []
    with tempfile.TemporaryDirectory() as folder, ThreadPoolExecutor(3) as pool:
        for name, text in FILES.items():
            (Path(folder) / name).write_text(text, encoding='utf-8')
        for lines, bad in pool.map(lambda look: run(*look, Path(folder), **more), LOOKS):
            print('\n'.join(lines), flush=True)
            failed += bad
    return failed


def main():
    failed = run_all(shots=Path(sys.argv[1]) if len(sys.argv) > 1 else None)
    print(f'{len(failed)} failed' if failed else 'all passed')
    sys.exit(1 if failed else 0)


if __name__ == '__main__':
    sys.stdout.reconfigure(encoding='utf-8')
    main()
