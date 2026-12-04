"""Draws the app icons (the same picture as assets/vesper.svg) as PNG files, for home screens.

    python tools/make_icons.py
"""
from pathlib import Path

from PIL import Image, ImageDraw

ROOT = Path(__file__).resolve().parent.parent
PURPLE, WHITE, PALE = (90, 72, 214, 255), (255, 255, 255, 255), (207, 200, 255, 255)


def icon(size, corner, inset=0.0):
    """corner: the radius of the square's corners as a share of its side; inset: empty edge for icons that get masked."""
    n = size * 4
    im = Image.new('RGBA', (n, n), (0, 0, 0, 0))
    d = ImageDraw.Draw(im)
    d.rounded_rectangle([0, 0, n - 1, n - 1], radius=corner * n, fill=PURPLE)
    k = n / 64 * (1 - 2 * inset)
    at = lambda x, y: (n * inset + x * k, n * inset + y * k)
    for a, b in (((24, 33.5), (17.5, 40.5)), ((40, 33.5), (46.5, 40.5))):
        d.line([at(*a), at(*b)], fill=WHITE, width=round(4.4 * k))
        for x, y in (a, b):
            cx, cy = at(x, y)
            d.ellipse([cx - 2.2 * k, cy - 2.2 * k, cx + 2.2 * k, cy + 2.2 * k], fill=WHITE)
    for x, y, r, colour in ((32, 26, 11.5, WHITE), (14, 45, 6.6, PALE), (50, 45, 6.6, PALE)):
        cx, cy = at(x, y)
        d.ellipse([cx - r * k, cy - r * k, cx + r * k, cy + r * k], fill=colour)
    return im.resize((size, size), Image.LANCZOS)


def main():
    out = ROOT / 'assets'
    icon(180, 0).save(out / 'icon-180.png')                 # iOS rounds the corners itself
    icon(192, 0.22).save(out / 'icon-192.png')
    icon(512, 0.22).save(out / 'icon-512.png')
    icon(512, 0, inset=0.12).save(out / 'icon-maskable.png')
    print('icons written')


if __name__ == '__main__':
    main()
