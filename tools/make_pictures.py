"""Makes the pictures of the app that are kept in the repository, from the app itself:
assets/og.png (the card that link previews show) and assets/screens.png (three phone screens, for the README).

    python tools/make_pictures.py
"""
import sys
import time
from pathlib import Path

from PIL import Image

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / 'tools'))
from browser import Browser  # noqa: E402

sys.stdout.reconfigure(encoding='utf-8')
TMP = ROOT / '.scratch' / 'pictures'


def settle(p):
    p.wait('vesper.idle()', timeout=40)
    time.sleep(0.3)


def example(p, name):
    p.js('document.querySelector("#menu").click()')
    p.js('document.querySelector("[data-act=examples]").click()')
    p.wait('!!document.querySelector(".tile[data-s]")')
    p.js(f'[...document.querySelectorAll(".tile")].find(t => t.querySelector("b").textContent === "{name}").click()')
    settle(p)


def start(p):
    p.goto('index.html')
    p.js('localStorage.clear(); localStorage.setItem("vesper.seen", "true")')
    p.goto('index.html')
    p.wait('window.vesper && vesper.ready')
    settle(p)


def spot(p, expr):
    """Where on the screen a point of the molecule is; expr is JavaScript in terms of m, giving [x, y, z]."""
    return p.js(f'(() => {{ const m = vesper.state.mol, s = vesper.camera.project({expr}); return [s.x, s.y]; }})()')


def og():
    with Browser(root=ROOT, size=(1200, 630), scale=1) as b:
        p = b.page
        start(p)
        example(p, 'Caffeine')
        p.js('''(() => {
          const style = document.createElement('style');
          style.textContent = `#top, #side, #dock { visibility: hidden; }
            #og { position: fixed; left: 76px; top: 0; bottom: 0; width: 520px; display: flex; flex-direction: column; justify-content: center; gap: 18px; font-family: "Segoe UI", system-ui, sans-serif; color: #1c1b29; }
            #og .name { display: flex; align-items: center; gap: 18px; font-size: 64px; font-weight: 700; letter-spacing: -.01em; }
            #og .name img { width: 84px; height: 84px; }
            #og .line { font-size: 40px; font-weight: 650; line-height: 1.15; }
            #og .more { font-size: 25px; color: #5d5b70; line-height: 1.4; }`;
          document.head.append(style);
          document.body.insertAdjacentHTML('beforeend', `<div id="og"><div class="name"><img src="assets/vesper.svg" alt="">Vesper</div>
            <div class="line">Build molecules by hand,<br>in 3D.</div>
            <div class="more">A model kit for chemistry students: shapes, lone pairs, R and S, conformers. Free, in the browser, on a phone.</div></div>`);
          vesper.camera.inset = { top: 24, bottom: 24, left: 600, right: 24 };
          document.querySelector('#fit').click();
        })()''')
        settle(p)
        p.js('vesper.camera.dist *= 0.86; vesper.redraw()')
        time.sleep(0.5)
        p.screenshot(ROOT / 'assets' / 'og.png')
    print('assets/og.png')


def screens():
    TMP.mkdir(parents=True, exist_ok=True)
    with Browser(root=ROOT, size=(390, 780), scale=2) as b:
        p = b.page
        start(p)

        # 1: in the middle of building
        example(p, 'Aspirin')
        p.js('document.querySelector(\'#strip [data-el="8"]\').click()')
        time.sleep(0.3)
        p.screenshot(TMP / '1.png')

        # 2: the turn about the middle bond of butane, stopped at gauche
        example(p, 'Butane')
        p.click('#tools [data-tool=twist]')
        mid = '(() => { const c = m.atoms.filter(a => a.el === 6 && a.bonds.filter(b => (b.a === a ? b.b : b.a).el === 6).length === 2); return c[0].p.map((x, i) => (x + c[1].p[i]) / 2); })()'
        p.click(*spot(p, mid))
        p.wait('vesper.state.twist && vesper.state.twist.scan.done', timeout=40)
        settle(p)
        r = p.rect('#curve')
        x = r[0] + 6 + (r[2] - 12) * (65 + 180) / 360
        p.move(x, r[1] + 40)
        p.down()
        p.up()
        settle(p)
        p.move(200, 120)
        time.sleep(0.3)
        p.screenshot(TMP / '2.png')

        # 3: the shape of sulfur tetrafluoride, with its lone pairs
        example(p, 'Sulfur tetrafluoride')
        p.js('document.querySelector("#look").click()')
        p.js('document.querySelector("[data-act=pairs]").click(); document.querySelector("#sheet-close").click()')
        p.click('#tools [data-tool=inspect]')
        p.click(*spot(p, 'm.atoms.find(a => a.el === 16).p'))
        settle(p)
        p.move(200, 90)
        time.sleep(0.3)
        p.screenshot(TMP / '3.png')

    shots = [Image.open(TMP / f'{i}.png').convert('RGB') for i in (1, 2, 3)]
    w, h = 390, 780
    gap, edge = 28, 28
    sheet = Image.new('RGB', (3 * w + 2 * gap + 2 * edge, h + 2 * edge), (255, 255, 255))
    for i, im in enumerate(shots):
        sheet.paste(im.resize((w, h), Image.LANCZOS), (edge + i * (w + gap), edge))
    sheet.save(ROOT / 'assets' / 'screens.png', optimize=True)
    print('assets/screens.png')


if __name__ == '__main__':
    og()
    screens()
