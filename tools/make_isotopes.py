"""Writes src/isotopes.js from tools/data/isotopes.txt, NIST's table of the isotopes found in nature.

    python tools/make_isotopes.py
"""
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent


def main():
    of = {}
    for line in (ROOT / 'tools' / 'data' / 'isotopes.txt').read_text(encoding='utf-8').splitlines():
        if line and not line.startswith('#'):
            z, a, mass, share = line.split()
            of.setdefault(int(z), []).append(f'[{a}, {round(float(mass), 6)}, {float(share):g}]')
    body = '\n'.join(f'  {z}: [{", ".join(rows)}],' for z, rows in sorted(of.items()))
    (ROOT / 'src' / 'isotopes.js').write_text(
        '// Written by tools/make_isotopes.py: do not edit.\n'
        '// The isotopes found in nature (NIST), by atomic number: [mass number, mass in u, share]. Elements without any are left out.\n'
        f'export const ISOTOPES = {{\n{body}\n}};\n', encoding='utf-8', newline='\n')
    print(len(of), 'elements')


if __name__ == '__main__':
    main()
