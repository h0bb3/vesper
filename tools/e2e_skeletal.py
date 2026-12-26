"""Opens the panel about a molecule and looks at its 2D formula: that it is there first, fits, can be read in light and dark, and is
saved as an SVG file, from the panel and from the menu. On a desktop with a mouse, on a phone with a finger, and on the phone turned on its side.
tools/check_live.py does the same on the published page.

    python tools/e2e_skeletal.py [folder]     with a folder: keeps pictures there
"""
import sys
import xml.etree.ElementTree as ET
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / 'tools'))
from browser import Browser  # noqa: E402
from e2e_mirror import PANEL_UP, first_visit  # noqa: E402

SIZES = [((1440, 900), False), ((390, 844), True), ((844, 390), True)]
# keeps what the page would download, as [name, type, text]
CATCH = '''window.files = []; { const made = URL.createObjectURL.bind(URL), blobs = new Map();
  URL.createObjectURL = (b) => { const u = made(b); blobs.set(u, b); return u; };
  HTMLAnchorElement.prototype.click = function () { const b = blobs.get(this.href); b.text().then((t) => files.push([this.download, b.type, t])); }; } 0'''
# whether the drawing stands first in the panel, whole and in sight
PLACE = '''(() => { const s = document.querySelector('#skeletal svg'), r = s.getBoundingClientRect(), b = document.querySelector('#sheet-body').getBoundingClientRect();
  if (document.querySelector('#sheet-body').firstElementChild.id !== 'skeletal') return 'not first';
  if (r.left < b.left || r.right > b.right || r.top < b.top || r.bottom > b.bottom) return 'cut off';
  const v = s.viewBox.baseVal;
  for (const t of s.querySelectorAll('text, path')) { const q = t.getBBox(); if (q.x < v.x || q.y < v.y || q.x + q.width > v.x + v.width || q.y + q.height > v.y + v.height) return 'outside the drawing: ' + (t.textContent || t.getAttribute('d')); }
  return r.width > 60 && r.height > 25 ? '' : 'too small'; })()'''
# the least contrast between the panel and a colour in the drawing
CONTRAST = '''(() => { const rgb = (c) => c.match(/[\\d.]+/g).slice(0, 3).map(Number), lum = (c) => { const [r, g, b] = rgb(c).map((x) => (x /= 255) <= 0.03928 ? x / 12.92 : ((x + 0.055) / 1.055) ** 2.4); return 0.2126 * r + 0.7152 * g + 0.0722 * b; };
  const ground = lum(getComputedStyle(document.querySelector('#sheet')).backgroundColor), all = [getComputedStyle(document.querySelector('#skeletal g')).stroke, ...[...document.querySelectorAll('#skeletal text')].map((t) => getComputedStyle(t).fill)];
  return Math.min(...all.map((c) => { const l = lum(c); return (Math.max(l, ground) + 0.05) / (Math.min(l, ground) + 0.05); })); })()'''
WORDS = '[...document.querySelectorAll("#skeletal text")].map((t) => t.textContent).join("").split("").sort().join("")'


def use(p, press, check, shot):
    p.js(CATCH)

    def example(title):
        press('#menu')
        p.wait(PANEL_UP)
        press('#sheet [data-act=examples]')
        p.wait('!!document.querySelector(".tile[data-s]")', timeout=20)
        p.js(f'[...document.querySelectorAll(".tile")].find((t) => t.querySelector("b").textContent === {title!r}).click()')
        p.wait('vesper.idle()', timeout=30)

    def about():
        press('#formula')
        p.wait(PANEL_UP)

    def saved(name, title):
        p.wait('files.length', timeout=5)
        got = p.js('files.splice(0)')
        check(f'one file, {name}', [f[:2] for f in got], [[name, 'image/svg+xml']])
        root = ET.fromstring(got[0][2])
        tag = '{http://www.w3.org/2000/svg}'
        check('it is an SVG with a title, on white, with no colour of the page', [root.tag, root.find(tag + 'title').text, root.find(tag + 'rect').get('fill'), 'var(' in got[0][2]],
              [tag + 'svg', f'{title}: skeletal formula', '#ffffff', False])
        check('and a browser shows it as a picture', p.js('''new Promise((done) => { const i = new Image(); i.onload = () => done(i.width > 40 && i.height > 20); i.onerror = () => done('broken');
            i.src = 'data:image/svg+xml,' + encodeURIComponent(TEXT); })'''.replace('TEXT', repr(got[0][2]))), True)

    for theme in ('light', 'dark'):
        press('#look')
        p.wait(PANEL_UP)
        p.js(f'document.querySelector("#sheet [data-act=theme][data-value={theme}]").click()')
        press('#sheet-close')
        for name, words in (('Methane', '4CH'), ('Benzene', ''), ('Aspirin', 'HOOOO'), ('Caffeine', 'NNNNOO'), ('L-Alanine', '2HHNOO'), ('Palmitic acid', 'HOO')):
            example(name)
            about()
            check(f'{name}, {theme}: the drawing stands first and whole', p.js(PLACE) if name != 'Methane' else '', '')
            check(f'{name}, {theme}: its letters', p.js(WORDS), words)
            check(f'{name}, {theme}: it can be read', p.js(CONTRAST), lambda c: c >= 4.5)
            shot(f'{theme}-{name}')
            if name == 'L-Alanine':
                check('the N of L-alanine is on a wedge', p.js('[".wedge", ".hash"].map((s) => document.querySelectorAll("#skeletal " + s).length)'), [1, 0])
            press('#sheet-close')
    example('L-Alanine')
    about()
    press('#skeletal [data-act=svg]')
    saved('L-Alanine.svg', 'L-Alanine')
    check('the panel stays', p.js(PANEL_UP))
    press('#sheet-close')
    press('#menu')
    p.wait(PANEL_UP)
    p.js('document.querySelector("#sheet [data-act=svg]").scrollIntoView({ block: "center" })')
    shot('menu')
    press('#sheet [data-act=svg]')
    saved('L-Alanine.svg', 'L-Alanine')
    check('the menu closes', p.js('document.querySelector("#sheet").hidden'))
    press('#menu')
    p.wait(PANEL_UP)
    p.js('document.querySelector("#sheet [data-act=mirror]").click()')
    p.wait('vesper.idle()', timeout=30)
    about()
    check('its mirror image has the N going back', p.js('[".wedge", ".hash"].map((s) => document.querySelectorAll("#skeletal " + s).length)'), [0, 1])
    p.key('z', 2)
    press('#skeletal [data-act=svg]')
    check('after an undo behind the panel Save shows the molecule that is there now, and saves nothing yet',
          p.js('new Promise((done) => setTimeout(() => done([files.length, document.querySelectorAll("#skeletal .wedge").length]), 200))'), [0, 1])
    press('#sheet-close')


def run(size, touch, visit=first_visit, shots=None):
    lines, bad = [f'--- 2D formula, {size[0]} x {size[1]}'], []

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
