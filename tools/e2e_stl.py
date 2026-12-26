"""Saves molecules as STL files for a 3D printer from the menu, in the three styles, and reads the files. On a desktop with a mouse, on a phone
with a finger, and on the phone turned on its side. tools/check_live.py does the same on the published page.

    python tools/e2e_stl.py [folder]     with a folder: keeps pictures and the files there
"""
import base64
import struct
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / 'tools'))
from browser import Browser  # noqa: E402
from e2e_mirror import PANEL_UP, first_visit  # noqa: E402

SIZES = [((1440, 900), False), ((390, 844), True), ((844, 390), True)]
# keeps what the page would download, as [name, type, base64]
CATCH = '''window.files = []; { const made = URL.createObjectURL.bind(URL), blobs = new Map();
  URL.createObjectURL = (b) => { const u = made(b); blobs.set(u, b); return u; };
  HTMLAnchorElement.prototype.click = function () { const b = blobs.get(this.href), r = new FileReader(); r.onload = () => files.push([this.download, b.type, r.result.split(',')[1]]); r.readAsDataURL(b); }; } 0'''
ROW = '#sheet [data-act=stl]'


def read(data):
    """A binary STL file: its size in x, y and z, and its lowest point. Raises when it is broken."""
    count = struct.unpack_from('<I', data, 80)[0]
    assert len(data) == 84 + 50 * count and count and not data.startswith(b'solid'), 'not a binary STL'
    places = [v for f in struct.iter_unpack('<12fH', data[84:]) for v in (f[3:6], f[6:9], f[9:12])]
    low, high = ([edge(p[k] for p in places) for k in range(3)] for edge in (min, max))
    return [h - l for l, h in zip(low, high)], low[2]


def use(p, press, check, shot, keep=lambda name, data: None):
    p.js(CATCH)
    said = lambda: p.js('document.querySelector("#toast.on")?.textContent || ""')

    def example(title):
        press('#menu')
        p.wait(PANEL_UP)
        press('#sheet [data-act=examples]')
        p.wait('!!document.querySelector(".tile[data-s]")', timeout=20)
        p.js(f'[...document.querySelectorAll(".tile")].find((t) => t.querySelector("b").textContent === {title!r}).click()')
        p.wait('vesper.idle()', timeout=30)

    def look(selector):
        press('#look')
        p.wait(PANEL_UP)
        p.js(f'document.querySelector("#sheet {selector}").click()')
        press('#sheet-close')

    def save(name, style):
        press('#menu')
        p.wait(PANEL_UP)
        p.js(f'document.querySelector("{ROW}").scrollIntoView({{ block: "center" }})')
        check(f'the menu says it is {style}', p.js(f'document.querySelector("{ROW}").textContent'), lambda t: t.startswith('Save 3D STL') and f'({style})' in t)
        shot(f'menu-{style}')
        press(ROW)
        p.wait('files.length', timeout=10)
        got = p.js('files.splice(0)')
        check(f'one file, {name}, and the menu closes', [[f[:2] for f in got], p.js('document.querySelector("#sheet").hidden')], [[[name, 'model/stl']], True])
        data = base64.b64decode(got[0][2])
        keep(f'{style} {name}', data)
        size, low = read(data)
        check(f'{style}: it stands on the plate', low, 0)
        check(f'{style}: and the page tells its size', said(), lambda t: t.startswith('The model is ' + ' × '.join(str(int(v + 0.5)) for v in size) + ' mm'))
        shot(f'saved-{style}')
        return size

    example('Aspirin')
    sizes = {}
    for value, style in (('ball', 'ball and stick'), ('fill', 'space-filling'), ('stick', 'sticks')):
        look(f'[data-act=style][data-value={value}]')
        sizes[value] = save('Aspirin.stl', style)
        check(f'{style}: one piece', 'loose' in said(), False)
    check('aspirin fits a hand, thicker in each style than in the one before', [80 < sizes['stick'][0] < sizes['ball'][0] < sizes['fill'][0] < 170], [True])
    example('Methane')
    look('[data-act=hydrogens]')
    check('without the hydrogens on carbon methane is one ball', max(save('Methane.stl', 'sticks')), lambda v: v < 5)
    look('[data-act=hydrogens]')
    example('Water dimer')
    save('Water dimer.stl', 'sticks')
    check('two molecules are two pieces, and the page says so', said(), lambda t: t.endswith('in 2 loose pieces'))
    press('#menu')
    p.wait(PANEL_UP)
    p.js('document.querySelector("#sheet [data-act=new]").click()')
    p.wait('vesper.idle()')
    press('#menu')
    p.wait(PANEL_UP)
    check('with nothing on the table there is nothing to save', p.js(f'[vesper.state.mol.atoms.length, document.querySelectorAll("{ROW}").length]'), [0, 0])
    press('#sheet-close')


def run(size, touch, visit=first_visit, shots=None):
    lines, bad = [f'--- 3D STL, {size[0]} x {size[1]}'], []

    def check(what, got, want=True):
        good = got == want if not callable(want) else want(got)
        lines.append(('ok    ' if good else 'FAIL  ') + what + ('' if good else f'   got {got!r}'))
        if not good:
            bad.append(f'{size[0]} x {size[1]}, {what}')

    try:
        with Browser(root=ROOT, size=size, touch=touch) as b:
            p = b.page
            visit(p)
            use(p, p.tap if touch else p.click, check, lambda name: shots and p.screenshot(shots / f'{size[0]}-{name}.png'),
                lambda name, data: shots and size[0] == 1440 and (shots / name).write_bytes(data))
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
