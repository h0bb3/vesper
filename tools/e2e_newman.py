"""Turns bonds with Twist and looks at the Newman projection on the card: that it stands there whole beside the energy curve, turns
with the curve, with an atom that is dragged and with Lowest, says what the conformer is, can be read in light and dark, and is saved
as an SVG file. On a desktop with a mouse, on a phone with a finger, and on the phone turned on its side.
tools/check_live.py does the same on the published page.

    python tools/e2e_newman.py [folder]     with a folder: keeps pictures there
"""
import sys
import time
import xml.etree.ElementTree as ET
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / 'tools'))
from browser import Browser  # noqa: E402
from e2e_layout import READABLE, WRONG, press_bond  # noqa: E402
from e2e_mirror import PANEL_UP, first_visit  # noqa: E402
from e2e_skeletal import CATCH  # noqa: E402

SIZES = [((1440, 900), False), ((390, 844), True), ((844, 390), True)]
DONE = 'vesper.state.twist && vesper.state.twist.scan.done && vesper.idle()'
ANGLE = 'parseFloat(document.querySelector("#card .big").textContent)'
WORDS = 'document.querySelector("#card p b").textContent'
LABELS = '[...document.querySelectorAll("#newman text")].map((t) => t.textContent).sort().join(" ")'
# degrees clockwise from the marked bond in front to the marked one behind, read from the drawing
DRAWN = '''(() => { const [f, b] = ['.front', '.back'].map((c) => document.querySelector('#newman ' + c + '[stroke]').getAttribute('d').match(/-?[\\d.]+/g).map(Number)).map((p) => Math.atan2(p[2], -p[3]) * 180 / Math.PI);
  return Math.round(((b - f + 540) % 360) - 180); })()'''
PLACE = '''(() => { const s = document.querySelector('#newman svg'), r = s.getBoundingClientRect(), c = document.querySelector('#card').getBoundingClientRect(), k = document.querySelector('#curve').getBoundingClientRect(), v = s.viewBox.baseVal;
  if (r.left < c.left || r.right > c.right || r.top < c.top || r.bottom > c.bottom) return 'cut off';
  if (r.left < k.right && r.right > k.left && r.top < k.bottom && r.bottom > k.top) return 'on the curve';
  for (const t of s.querySelectorAll('text, path, circle')) { const q = t.getBBox(); if (q.x < v.x || q.y < v.y - 2 || q.x + q.width > v.x + v.width || q.y + q.height > v.y + v.height + 2) return 'outside the drawing: ' + t.textContent; }
  const size = 15 * r.height / v.height; return size < 10.5 ? 'small letters: ' + size : k.width < 200 ? 'a narrow curve' : ''; })()'''
CONTRAST = '''(() => { const rgb = (c) => c.match(/[\\d.]+/g).slice(0, 3).map(Number), lum = (c) => { const [r, g, b] = rgb(c).map((x) => (x /= 255) <= 0.03928 ? x / 12.92 : ((x + 0.055) / 1.055) ** 2.4); return 0.2126 * r + 0.7152 * g + 0.0722 * b; };
  const ground = lum(getComputedStyle(document.querySelector('#newman')).backgroundColor), all = [...document.querySelectorAll('#newman text')].map((t) => getComputedStyle(t).fill).concat([...document.querySelectorAll('#newman path, #newman circle')].map((t) => getComputedStyle(t).stroke));
  return Math.min(...all.map((c) => { const l = lum(c); return (Math.max(l, ground) + 0.05) / (Math.min(l, ground) + 0.05); })); })()'''


def use(p, press, check, shot, touch):
    p.js(CATCH)

    def example(title):
        press('#menu')
        p.wait(PANEL_UP)
        press('#sheet [data-act=examples]')
        p.wait('!!document.querySelector(".tile[data-s]")', timeout=20)
        p.js(f'[...document.querySelectorAll(".tile")].find((t) => t.querySelector("b").textContent === {title!r}).click()')
        p.wait('vesper.idle()', timeout=30)

    def twist(other=6):
        press('#tools [data-tool=twist]')
        time.sleep(0.2)
        p.wait('vesper.idle()')
        press_bond(p, press, other)
        p.wait(DONE, timeout=60)

    def spot(angle):
        x, y, w, h = p.rect('#curve')
        return x + 6 + (w - 12) * (angle + 180) / 360, y + h / 2

    def down(x, y):
        if touch:
            p.touch('touchStart', [(x, y)])
        else:
            p.move(x, y)
            p.down()

    def move(x, y):
        if touch:
            p.touch('touchMove', [(x, y)])
        else:
            p.move(x, y, buttons=1)

    def up():
        if touch:
            p.touch('touchEnd')
        else:
            p.up()
        p.wait(DONE, timeout=30)

    def turn(angle):
        p.js('document.querySelector("#curve").scrollIntoView({ block: "nearest" })')
        down(*spot(angle))
        up()
        p.js('document.querySelector("#card").scrollTop = 0')

    example('Ethane')
    twist()
    check('ethane: six H, staggered', [p.js(LABELS), p.js(WORDS)], ['H H H H H H', 'Staggered'])
    check('nothing covers anything else', p.js(WRONG), [])
    check('the whole card can be read', p.js(READABLE), '')
    turn(0)
    check('ethane eclipsed: the back is still seen, a little aside', [p.js(WORDS), abs(p.js(DRAWN))], lambda v: v[0] == 'Eclipsed' and 11 <= v[1] <= 17)
    shot('ethane-eclipsed')

    example('Butane')
    for theme in ('light', 'dark'):
        press('#look')
        p.wait(PANEL_UP)
        p.js(f'document.querySelector("#sheet [data-act=theme][data-value={theme}]").click()')
        press('#sheet-close')
        if theme == 'light':
            # the middle bond: the only one between two CH2
            press('#tools [data-tool=twist]')
            time.sleep(0.2)
            p.wait('vesper.idle()')
            press(*p.js('(() => { const c = vesper.state.mol.atoms.filter((a) => a.el === 6 && a.bonds.filter((b) => (b.a === a ? b.b : b.a).el === 6).length === 2), s = vesper.camera.project(c[0].p.map((x, i) => (x + c[1].p[i]) / 2)); return [s.x, s.y]; })()'))
            p.wait(DONE, timeout=60)
            check('butane: its groups', p.js(LABELS), 'CH3 CH3 H H H H')
            check('it stands beside the curve, whole', p.js(PLACE), '')
        check(f'{theme}: it can be read', p.js(CONTRAST), lambda c: c >= 4.5)
        for angle, words in ((180, 'Anti, staggered'), (65, 'Gauche, staggered'), (0, 'Syn, eclipsed'), (-120, 'Eclipsed')):
            turn(angle)
            check(f'{theme}: butane at {angle}°', [p.js(WORDS), p.js(ANGLE)], lambda v: v[0] == words and abs((v[1] - angle + 180) % 360 - 180) < 8)
            check(f'{theme}: at {angle}° it is whole and nothing covers anything else', [p.js(PLACE), p.js(WRONG)], ['', []])
            shot(f'{theme}-butane-{angle}')

    # it follows the finger, and the curve stays the same element under it
    p.js('window.curve = document.querySelector("#curve"); curve.scrollIntoView({ block: "nearest" }); 0')
    down(*spot(35))
    seen = []
    for angle in (45, 60, 75, 85, 95):
        move(*spot(angle))
        time.sleep(0.05)
        seen.append([angle, p.js(DRAWN), round(p.js(ANGLE))])
    check('it turns while the curve is dragged', seen, lambda v: all(abs(a - d) <= 4 and abs(a - n) <= 2 for a, d, n in v))
    up()
    check('on the same curve', p.js('curve === document.querySelector("#curve")'))
    p.js('document.querySelector("#card [data-act=lowest]").scrollIntoView({ block: "nearest" })')
    press('#card [data-act=lowest]')
    p.wait(DONE, timeout=30)
    check('Lowest turns it to anti, and keeps the focus', [p.js(WORDS), abs(p.js(DRAWN)) >= 178, p.js('document.activeElement.dataset.act')], ['Anti, staggered', True, 'lowest'])

    # an atom that is dragged turns it too
    was = p.js(DRAWN)
    x, y = p.js('''(() => { const v = vesper, t = v.state.twist; for (const a of t.sideK.filter((a) => a !== t.k)) { const s = v.camera.project(a.p), hit = v.pick(v.camera, v.scene, s.x, s.y, 2); if (hit && hit.atom === a) return [s.x, s.y]; } })()''')
    down(x, y)
    for step in range(1, 9):
        move(x + 5 * step, y + 5 * step)
    time.sleep(0.1)
    check('it turns with an atom that is dragged', [was, p.js(DRAWN)], lambda v: abs((v[1] - v[0] + 180) % 360 - 180) > 5)
    up()

    # in 3D the same, from the front atom with the same group up
    turn(65)
    p.js('document.querySelector("#card [data-act=newman]").scrollIntoView({ block: "nearest" })')
    press('#card [data-act=newman]')
    p.wait(DONE)
    seen = p.js('''(() => { const t = vesper.state.twist, a = vesper.camera.axes(), dot = (u, v) => u.reduce((s, x, n) => s + x * v[n], 0), to = (p, q) => q.p.map((x, n) => x - p.p[n]);
        const at = (p, q) => Math.atan2(dot(to(p, q), a.right), dot(to(p, q), a.up)) * 180 / Math.PI; return [at(t.j, t.i), at(t.k, t.l), DRAWN]; })()'''.replace('DRAWN', DRAWN))
    check('Look along shows the same in 3D', seen, lambda v: abs(v[0]) < 1 and abs(v[1] - v[2]) < 2)
    shot('look-along')

    p.js('document.querySelector("#card [data-act=newman-svg]").scrollIntoView({ block: "nearest" })')
    press('#card [data-act=newman-svg]')
    p.wait('files.length', timeout=5)
    got = p.js('files.splice(0)')
    check('one file', [f[:2] for f in got], [['Butane Newman.svg', 'image/svg+xml']])
    root, tag = ET.fromstring(got[0][2]), '{http://www.w3.org/2000/svg}'
    check('an SVG with a title, on white, with no colour of the page', [root.tag, root.find(tag + 'title').text, root.find(tag + 'rect').get('fill'), 'var(' in got[0][2]],
          lambda v: v[0] == tag + 'svg' and v[1].startswith('Butane: Newman projection, 6') and v[1].endswith('° gauche, staggered') and v[2:] == ['#ffffff', False])
    check('and a browser shows it as a picture', p.js('''new Promise((done) => { const i = new Image(); i.onload = () => done(i.width > 90 && i.height > 90); i.onerror = () => done('broken');
        i.src = 'data:image/svg+xml,' + encodeURIComponent(TEXT); })'''.replace('TEXT', repr(got[0][2]))))

    # 1,2-dichloroethane, built by hand from ethane
    example('Ethane')
    p.js('''{ const m = vesper.state.mol; for (const c of m.atoms.filter((a) => a.el === 6)) { const b = c.bonds.find((b) => b.a.el === 1 || b.b.el === 1); vesper.build.transmute(m, b.a.el === 1 ? b.a : b.b, 17); } vesper.open(m.clone(), ''); } 0''')
    p.wait('vesper.idle()')
    twist()
    turn(180)
    check('1,2-dichloroethane: anti', [p.js(LABELS), p.js(WORDS)], ['Cl Cl H H H H', 'Anti, staggered'])
    turn(70)
    check('and gauche', p.js(WORDS), 'Gauche, staggered')
    shot('dichloroethane')

    # long labels, on the smallest room there is
    example('L-Alanine')
    press('#tools [data-tool=twist]')
    time.sleep(0.2)
    p.wait('vesper.idle()')
    press(*p.js('''(() => { const v = vesper, m = v.state.mol, acid = m.atoms.find((a) => a.el === 6 && a.bonds.length === 3), ca = m.atoms.find((a) => a.el === 6 && m.bondBetween(a, acid)), b = m.bonds.find((b) => [b.a, b.b].includes(ca) && ![b.a, b.b].includes(acid) && b.a.el === 6 && b.b.el === 6);
        for (const t of [0.5, 0.4, 0.6, 0.3, 0.7]) { const s = v.camera.project(b.a.p.map((x, i) => x + (b.b.p[i] - x) * t)), hit = v.pick(v.camera, v.scene, s.x, s.y, 2); if (hit && hit.bond === b) return [s.x, s.y]; } })()'''))
    p.wait(DONE, timeout=60)
    check('alanine: its groups', p.js(LABELS), 'COOH H H H H NH2')
    check('it is whole, and nothing covers anything else', [p.js(PLACE), p.js(WRONG), p.js(READABLE)], ['', [], ''])
    shot('alanine')
    p.key('Escape')
    check('Esc puts the card away', p.js('document.querySelector("#card").hidden'))


def run(size, touch, visit=first_visit, shots=None):
    lines, bad = [f'--- Newman projection, {size[0]} x {size[1]}'], []

    def check(what, got, want=True):
        good = got == want if not callable(want) else want(got)
        lines.append(('ok    ' if good else 'FAIL  ') + what + ('' if good else f'   got {got!r}'))
        if not good:
            bad.append(f'{size[0]} x {size[1]}, {what}')

    try:
        with Browser(root=ROOT, size=size, touch=touch) as b:
            p = b.page
            visit(p)
            use(p, p.tap if touch else p.click, check, lambda name: shots and p.screenshot(shots / f'{size[0]}-{name}.png'), touch)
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
