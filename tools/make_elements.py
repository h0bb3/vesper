"""Writes src/elements.js from the two tables in tools/data.

    python tools/make_elements.py

tools/data/pubchem-periodic-table.json   PubChem's periodic table (public domain): names, masses, colours,
                                         electronegativities, van der Waals radii
tools/data/covalent-radii.txt            covalent radii: Cordero 2008, and Pyykko 2009 per bond order
"""
import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / 'tools' / 'data'


def radii():
    """{Z: [Cordero, single, double, triple]}, None where the table has no value."""
    out = {}
    for line in (DATA / 'covalent-radii.txt').read_text(encoding='utf-8').splitlines():
        m = re.match(r'\s*(\d+)\s+(\w+)\s+(.*)', line)
        if not m:
            continue
        cells = [re.sub(r'\(.*?\)', '', x).strip('\\') for x in m.group(3).split()]
        nums = [float(x) if re.fullmatch(r'[\d.]+', x) else None for x in cells]
        out[int(m.group(1))] = (nums + [None] * 4)[:4]
    return out


def main():
    table = json.loads((DATA / 'pubchem-periodic-table.json').read_text(encoding='utf-8'))['Table']
    cols = table['Columns']['Column']
    cov = radii()
    rows = []
    for r in table['Row']:
        c = dict(zip(cols, r['Cell']))
        z = int(c['AtomicNumber'])

        def num(v, nd):
            return round(float(v), nd) if v not in ('', None) else None

        rows.append([
            c['Symbol'], c['Name'], num(c['AtomicWeight'], 4), (c['CPKHexColor'] or 'b0b0b0').lower(),
            num(c['Electronegativity'], 2), round(float(c['AtomicRadius']) / 100, 2) if c['AtomicRadius'] else None,
            *cov.get(z, [None] * 4),
        ])
    body = ',\n'.join('  ' + json.dumps(r, ensure_ascii=False) for r in rows)
    (ROOT / 'src' / 'elements.js').write_text(
        '// Written by tools/make_elements.py: do not edit.\n'
        '// One row per element, in order of atomic number: symbol, name, standard atomic weight, colour,\n'
        '// Pauling electronegativity, van der Waals radius, covalent radius (Cordero 2008), and the\n'
        '// single-, double- and triple-bond covalent radii (Pyykko 2009). Lengths in angstrom; null: not known.\n'
        f'export const TABLE = [\n{body}\n];\n', encoding='utf-8', newline='\n')
    print(len(rows), 'elements')


if __name__ == '__main__':
    main()
