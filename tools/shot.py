"""A picture of the page, for looking at what was built.

    python tools/shot.py out.png [--size 390x844] [--scale 2] [--dark] [--touch] [--js "code to run first"] [--wait 1.5]
"""
import argparse
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / 'tools'))
from browser import Browser  # noqa: E402


sys.stdout.reconfigure(encoding='utf-8')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('out')
    ap.add_argument('--size', default='390x844')
    ap.add_argument('--scale', type=float, default=2)
    ap.add_argument('--dark', action='store_true')
    ap.add_argument('--js', default='')
    ap.add_argument('--wait', type=float, default=1.5)
    ap.add_argument('--page', default='index.html')
    a = ap.parse_args()
    w, h = (int(x) for x in a.size.split('x'))
    with Browser(root=ROOT, size=(w, h), scale=a.scale, dark=a.dark) as b:
        p = b.page
        p.goto(a.page)
        p.wait('window.vesper && vesper.ready', timeout=30)
        if a.js:
            print('js:', p.js(a.js))
        time.sleep(a.wait)
        p.screenshot(a.out)
        for e in p.errors():
            print('page', e)
        print(p.js('vesper.formulaText(vesper.state.mol)'), p.js('JSON.stringify(vesper.camera.inset)'))


if __name__ == '__main__':
    main()
