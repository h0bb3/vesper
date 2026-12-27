"""Nothing covers anything else: the top bar, the card, the buttons at the side, the tools and the molecule, on phones
held both ways and on a desktop. From the first visit's welcome through Build, Measure and Twist, and the functional groups.
tools/check_live.py walks the same way through the published page.

    python tools/e2e_layout.py [folder]     with a folder: keeps pictures of the stages there
"""
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / 'tools'))
from browser import Browser  # noqa: E402

# (size, touch, how much of the height is left free for the molecule at least)
SIZES = [((390, 844), True, 240), ((844, 390), True, 200), ((667, 375), True, 190), ((568, 320), True, 140), ((1440, 900), False, 400)]

# What overlaps what, and what of the molecule is not in the free part of the screen. [] when all is well.
WRONG = '''(() => {
  const wrong = [], box = (s) => { const e = document.querySelector(s), r = e.getBoundingClientRect(); return e.checkVisibility() && r.width && r.height ? r : null; };
  const names = ['#formula', '#top .agent', '#menu', '#side', '#card', '#scale', '#strip', '#tools', '#hint'];
  const boxes = names.map((n) => [n, box(n)]).filter(([, r]) => r);
  const meet = (a, b) => Math.min(a.right, b.right) - Math.max(a.left, b.left) > 0.5 && Math.min(a.bottom, b.bottom) - Math.max(a.top, b.top) > 0.5;
  boxes.forEach(([n, a], i) => {
    if (a.left < 0 || a.top < 0 || a.right > innerWidth || a.bottom > innerHeight) wrong.push(n + ' leaves the screen');
    for (const [m, b] of boxes.slice(i + 1)) if (meet(a, b)) wrong.push(n + ' meets ' + m);
  });
  const card = box('#card');
  if (card && card.top < box('#top').bottom - 0.5) wrong.push('#card reaches up into #top');
  for (const a of vesper.state.mol.atoms) {
    const s = vesper.camera.project(a.p);
    for (const [n, b] of boxes) if (s.x > b.left && s.x < b.right && s.y > b.top && s.y < b.bottom) wrong.push('an atom under ' + n);
    if (s.y < box('#top').bottom || s.y > innerHeight || s.x < 0 || s.x > innerWidth) wrong.push('an atom out of sight');
  }
  return wrong;
})()'''
FREE = '(() => { const i = vesper.camera.inset; return Math.round(innerHeight - i.top - i.bottom); })()'
# Every line of the card and every button in it can be brought into view, and is then on top.
READABLE = '''(() => {
  const card = document.querySelector('#card'), c = card.getBoundingClientRect();
  if (card.scrollWidth > card.clientWidth) return 'wider than the card';
  for (const e of card.querySelectorAll('h3, p, button, canvas, .big, #newman')) {
    if (getComputedStyle(e).display === 'none') continue;      // left out on purpose on a small phone
    e.scrollIntoView({ block: 'nearest' });
    const r = e.getBoundingClientRect();
    if (r.top < c.top - 1 || r.bottom > c.bottom + 1) return 'cut off: ' + e.textContent;
    if (!card.contains(document.elementFromPoint(r.left + r.width / 2, r.top + r.height / 2))) return 'covered: ' + e.textContent;
  }
  card.scrollTop = 0;
  return '';
})()'''


def press_bond(p, press, other):
    """Presses a bond in sight from a carbon to an atom of the element `other`."""
    press(*p.js('''(() => { const m = vesper.state.mol, v = vesper, kind = [6, OTHER];
        for (const b of m.bonds.filter((b) => [b.a.el, b.b.el].sort((x, y) => x - y).join() === kind.sort((x, y) => x - y).join())) for (const t of [0.5, 0.4, 0.6]) {
          const s = v.camera.project(b.a.p.map((x, i) => x + (b.b.p[i] - x) * t)), hit = v.pick(v.camera, v.scene, s.x, s.y, 2);
          if (hit && hit.bond === b) return [s.x, s.y];
        } })()'''.replace('OTHER', str(other))))


def walk(p, check, touch, least, shot=lambda name: None):
    """From a first visit (the welcome is up) through the tools. check(what, got, want), as the scripts have it."""
    press = p.tap if touch else p.click

    def settle():
        time.sleep(0.1)
        p.wait('vesper.idle()', timeout=30)

    def look(name, card):
        settle()
        shot(name)
        check(f'{name}: nothing covers anything else', p.js(WRONG), [])
        check(f'{name}: there is room for the molecule', p.js(FREE), lambda v: v >= least)
        if card:
            check(f'{name}: the whole card can be read', p.js(READABLE), '')

    def atom(expr):
        press(*p.js(f'(() => {{ const m = vesper.state.mol, s = vesper.camera.project(({expr}).p); return [s.x, s.y]; }})()'))
        settle()

    check('Connect is there', p.js('[...document.querySelectorAll(".agent")].filter((b) => b.offsetWidth).length'), 1)
    look('welcome', True)
    press('[data-act=welcome-done]')
    settle()
    check('the welcome closes', p.js('document.querySelector("#card").hidden'))
    look('build', False)
    # butane, with its long side across the free part
    p.js('''(() => { const m = vesper.state.mol, B = vesper.build; let c = m.atoms[0]; for (let i = 0; i < 3; i++) c = B.grow(m, c, 6).atom; B.settle(m); vesper.open(m.clone(), ''); })()''')
    look('build, butane', False)
    press('#tools [data-tool=inspect]')
    look('measure', False)
    carbons = 'm.atoms.filter((a) => a.el === 6)'
    front = f'{carbons}.find((a) => {{ const v = vesper, s = v.camera.project(a.p), hit = v.pick(v.camera, v.scene, s.x, s.y, 2); return hit && hit.atom === a; }})'
    atom(front)
    check('an atom is chosen', p.js('vesper.state.selected.length'), 1)
    look('measure, an atom', True)
    press('#tools [data-tool=twist]')
    settle()
    look('twist', False)
    press_bond(p, press, 6)
    p.wait('vesper.state.twist && vesper.state.twist.scan.done', timeout=60)
    look('twist, a bond', True)
    press_bond(p, press, 1)
    time.sleep(0.4)
    shot('twist, a word')
    check('a bond that turns nothing is answered beside the card', p.js('''(() => {
        const t = document.querySelector('#toast'), a = t.getBoundingClientRect(), b = document.querySelector('#card').getBoundingClientRect();
        if (!t.classList.contains('on')) return 'no word';
        if (a.left < 0 || a.right > innerWidth) return 'out of the screen';
        return a.left < b.right && a.right > b.left && a.top < b.bottom && a.bottom > b.top ? 'behind the card' : '';
    })()'''), '')
    press('#tools [data-tool=build]')
    look('build again', False)
    # a molecule with many functional groups, and the card that lists them
    p.js('import("./src/library.js").then((l) => { const e = l.EXAMPLES.flatMap((s) => s.items).find((x) => x.name === "Penicillin G"); vesper.open(vesper.state.mol.constructor.fromJSON(e.data), e.name); })')
    settle()
    press('#formula')
    p.wait('!document.querySelector("#sheet").hidden && !document.querySelector("#sheet").getAnimations().length')
    p.js('document.querySelector("#sheet [data-group=Amide]").scrollIntoView({ block: "center" })')
    press('#sheet [data-group=Amide]')
    look('functional groups', True)
    press('#card [data-act=groups-close]')
    settle()
    press('#undo')      # butane again
    settle()


def first_visit(p):
    p.goto('index.html')
    p.js('localStorage.clear()')
    p.goto('index.html?bridge=ws://localhost:1/Vesper/ws')      # a relay is named, so Connect is there as on the site
    p.wait('window.vesper && vesper.ready')


def run(size, touch, least, shots=None, visit=first_visit):
    """One size from start to end: (its lines, what failed)."""
    lines, bad, (w, h) = [f'--- {size[0]} x {size[1]}'], [], size

    def check(what, got, want=True):
        good = got == want if not callable(want) else want(got)
        lines.append(('ok    ' if good else 'FAIL  ') + what + ('' if good else f'   got {got!r}'))
        if not good:
            bad.append(f'{w} x {h}, {what}')

    try:
        with Browser(root=ROOT, size=size, touch=touch) as b:
            p = b.page
            visit(p)
            walk(p, check, touch, least, lambda name: shots and p.screenshot(shots / f'{w}x{h}-{name.replace(", ", "-").replace(" ", "-")}.png'))
            if size == (844, 390):      # the phone is turned with a card up, and back
                p.tap('#tools [data-tool=twist]')
                time.sleep(0.1)
                p.wait('vesper.idle()')
                press_bond(p, p.tap, 6)
                p.wait('vesper.state.twist && vesper.state.twist.scan.done && vesper.idle()', timeout=60)
                for x, y in ((390, 844), (844, 390)):
                    p.call('Emulation.setDeviceMetricsOverride', width=x, height=y, deviceScaleFactor=1, mobile=True)
                    time.sleep(0.3)
                    p.wait('vesper.idle()')
                    if shots:
                        p.screenshot(shots / f'turned-{x}x{y}.png')
                    check(f'turned to {x} x {y}: the card is still up', p.js('!document.querySelector("#card").hidden'))
                    check(f'turned to {x} x {y}: nothing covers anything else', p.js(WRONG), [])
                    check(f'turned to {x} x {y}: the curve is drawn for its new size', p.js('(() => { const c = document.querySelector("#curve"); return [c.width - c.clientWidth, c.height - c.clientHeight]; })()'), [0, 0])
            check('no errors in the console', [e for e in p.errors() if 'goatcounter' not in e and not (e.startswith('network:') and '(Script)' in e)], [])
    except Exception as e:      # the other sizes are still told of
        check('it runs to the end', f'{type(e).__name__}: {e}', '')
    return lines, bad


def run_all(sizes, **more):
    """Several sizes at the same time; prints them in order and returns what failed."""
    failed = []
    with ThreadPoolExecutor(3) as pool:      # each has a Chrome of its own; more at once and they wait for each other
        for lines, bad in pool.map(lambda s: run(*s, **more), sizes):
            print('\n'.join(lines), flush=True)
            failed += bad
    return failed


def main():
    failed = run_all(SIZES, shots=Path(sys.argv[1]) if len(sys.argv) > 1 else None)
    print(f'{len(failed)} failed' if failed else 'all passed')
    sys.exit(1 if failed else 0)


if __name__ == '__main__':
    sys.stdout.reconfigure(encoding='utf-8')
    main()
