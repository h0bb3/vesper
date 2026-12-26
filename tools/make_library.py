"""Writes src/library.js: the groups that can be attached, and the examples.

    python tools/make_library.py

The 3D structures come from PubChem (public domain), fetched by name and kept in .scratch/pubchem so a
second run asks for nothing. The VSEPR examples are not fetched: the app builds those itself from a
centre and what is bonded to it.
"""
import json
import time
import urllib.parse
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
CACHE = ROOT / '.scratch' / 'pubchem'
SYMBOLS = json.loads('["' + '","'.join(
    'H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh '
    'Pd Ag Cd In Sn Sb Te I Xe'.split()) + '"]')


def fetch(name):
    CACHE.mkdir(parents=True, exist_ok=True)
    file = CACHE / (urllib.parse.quote(name, safe='') + '.sdf')
    if not file.exists():
        url = f'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{urllib.parse.quote(name)}/SDF?record_type=3d'
        with urllib.request.urlopen(url, timeout=60) as r:
            file.write_bytes(r.read())
        time.sleep(0.3)
    return file.read_text(encoding='utf-8')


def parse(text):
    lines = text.replace('\r', '').split('\n')
    at = next(i for i, l in enumerate(lines) if 'V2000' in l)
    na, nb = int(lines[at][:3]), int(lines[at][3:6])
    atoms, bonds = [], []
    for l in lines[at + 1:at + 1 + na]:
        atoms.append([SYMBOLS.index(l[31:34].strip()) + 1, float(l[:10]), float(l[10:20]), float(l[20:30]), 0])
    for l in lines[at + 1 + na:at + 1 + na + nb]:
        bonds.append([int(l[:3]) - 1, int(l[3:6]) - 1, int(l[6:9])])
    for l in lines[at + 1 + na + nb:]:
        if l.startswith('M  CHG'):
            f = [int(x) for x in l[6:].split()]
            for k in range(f[0]):
                atoms[f[1 + 2 * k] - 1][4] = f[2 + 2 * k]
        if l.startswith('M  END'):
            break
    return {'a': [[a[0], round(a[1], 3), round(a[2], 3), round(a[3], 3), a[4]] for a in atoms], 'b': bonds}


def around(m, i):
    return [b[1] if b[0] == i else b[0] for b in m['b'] if i in b[:2]]


def find(m, el, heavy=None, bonded_to=None):
    """The first atom of an element with this many heavy neighbours, bonded to an atom of that element."""
    for i, a in enumerate(m['a']):
        if a[0] != el:
            continue
        nb = around(m, i)
        if heavy is not None and sum(1 for n in nb if m['a'][n][0] != 1) != heavy:
            continue
        if bonded_to is not None and not any(m['a'][n][0] == bonded_to for n in nb):
            continue
        return i
    raise ValueError('no such atom')


def leaving(m, at, el):
    """The neighbour of `at` of this element that sticks out most."""
    n = len(m['a'])
    c = [sum(a[k] for a in m['a']) / n for k in (1, 2, 3)]
    best = [i for i in around(m, at) if m['a'][i][0] == el]
    return max(best, key=lambda i: sum((m['a'][i][k + 1] - c[k]) ** 2 for k in range(3)))


def beside(m1, m2, contacts):
    """Two flat molecules side by side in one plane, held by hydrogen bonds. contacts: (atom of m1, atom of m2)…, the N and O to lie
    2.9 Å apart, in the direction in which m1 holds out its hydrogens."""
    flat = lambda m, i: complex(*m['a'][i][1:3])
    out = [flat(m1, h) - flat(m1, i) for i, _ in contacts for h in around(m1, i) if m1['a'][h][0] == H]
    out = min(out, key=lambda d: abs(d / abs(d) - sum(e / abs(e) for e in out)))
    want = [flat(m1, i) + 2.9 * out / abs(out) for i, _ in contacts]
    best = None
    for side in (1, -1):                                 # m2 as it lies, or turned over
        have = [complex(flat(m2, j).real, side * flat(m2, j).imag) for _, j in contacts]
        w, h = sum(want) / len(want), sum(have) / len(have)
        turn = sum((a - w) * (b - h).conjugate() for a, b in zip(want, have))
        turn /= abs(turn)
        off = sum(abs((b - h) * turn + w - a) for a, b in zip(want, have))
        there = [(complex(x, side * y) - h) * turn + w for _, x, y, _, _ in m2['a']]
        if min(abs(flat(m1, i) - p) for i in range(len(m1['a'])) for p in there) < 1.5:      # two points fit either way: not on top of m1
            off += 100
        if best is None or off < best[0]:
            best = off, side, turn, w, h
    _, side, turn, w, h = best
    moved = []
    for el, x, y, z, q in m2['a']:
        p = (complex(x, side * y) - h) * turn + w
        moved.append([el, round(p.real, 3), round(p.imag, 3), side * z, q])
    n = len(m1['a'])
    return {'a': m1['a'] + moved, 'b': m1['b'] + [[a + n, b + n, order] for a, b, order in m2['b']]}


def pair(name1, name2, contacts):
    """contacts: for each hydrogen bond a way to find its N or O in the one molecule and in the other."""
    m1, m2 = parse(fetch(name1)), parse(fetch(name2))
    return beside(m1, m2, [(a(m1), b(m2)) for a, b in contacts])


def salicylic():
    """PubChem has the OH of the ring turned away from the acid: turned about its C–O bond, half way round, it reaches the C=O."""
    m = parse(fetch('salicylic acid'))
    o = next(i for i, a in enumerate(m['a']) if a[0] == O and any(m['a'][c][0] == C and sum(1 for x in around(m, c) if m['a'][x][0] == O) == 1 for c in around(m, i)))
    h, c = (next(i for i in around(m, o) if m['a'][i][0] == el) for el in (H, C))
    at = lambda i: complex(*m['a'][i][1:3])
    axis = (at(o) - at(c)) / abs(at(o) - at(c))
    p = at(o) + ((at(h) - at(o)) / axis).conjugate() * axis
    m['a'][h] = [H, round(p.real, 3), round(p.imag, 3), 0.0, 0]
    return m


H, C, N, O, P, S = 1, 6, 7, 8, 15, 16


def ring_n(hydrogen):
    """The N in a six-membered ring, with or without H, that the bases of DNA pair with: between two C, one of which has an N or O outside the rings."""
    def look(m):
        for i, a in enumerate(m['a']):
            nb = around(m, i)
            if a[0] != N or sorted(m['a'][n][0] for n in nb) != ([H, C, C] if hydrogen else [C, C]):
                continue
            if any(m['a'][n][0] == C and any(outside(m, x) for x in around(m, n)) for n in nb):
                return i
        raise ValueError('no such atom')
    return look


def outside(m, i):
    return m['a'][i][0] == O or (m['a'][i][0] == N and sum(1 for n in around(m, i) if m['a'][n][0] == H) == 2)


def oxo(n):
    """The O of the C=O that has n nitrogens."""
    return lambda m: next(i for i, a in enumerate(m['a']) if a[0] == O and len(around(m, i)) == 1
                          and sum(1 for x in around(m, around(m, i)[0]) if m['a'][x][0] == N) == n)


amino = lambda m: next(i for i, a in enumerate(m['a']) if a[0] == N and outside(m, i))
hydroxyl = lambda m: next(i for i, a in enumerate(m['a']) if a[0] == O and len(around(m, i)) == 2)
# two water molecules as they were measured in the gas: O and O 2.91 Å apart, the H between them on the line
WATERS = {'a': [[8, 0.0, 0.0, 0.0, 0], [1, 0.957, 0.0, 0.0, 0], [1, -0.24, 0.927, 0.0, 0], [8, 2.91, 0.0, 0.0, 0], [1, 3.229, -0.492, 0.757, 0], [1, 3.229, -0.492, -0.757, 0]],
          'b': [[0, 1, 1], [0, 2, 1], [3, 4, 1], [3, 5, 1]]}
# The 3D structures of PubChem are chosen without hydrogen bonds: here are some that have them. The bases carry a methyl group
# where the sugar sits in DNA, which also puts the hydrogens where they are there.
BONDED = [
    ('Water dimer', 'one hydrogen bond between two molecules', lambda: WATERS),
    ('Acetic acid dimer', 'two hydrogen bonds in a ring', lambda: pair('acetic acid', 'acetic acid', [(hydroxyl, oxo(0)), (oxo(0), hydroxyl)])),
    ('Salicylic acid', 'one within the molecule', salicylic),
    ('Adenine–thymine pair', 'two hydrogen bonds, as in DNA, with CH₃ in place of the sugar', lambda: pair('1-methylthymine', '9-methyladenine', [(oxo(1), amino), (ring_n(True), ring_n(False))])),
    ('Guanine–cytosine pair', 'three hydrogen bonds, as in DNA, with CH₃ in place of the sugar', lambda: pair('9-methylguanine', '1-methylcytosine', [(oxo(1), amino), (ring_n(True), ring_n(False)), (amino, oxo(2))])),
]

# name, how it is written, the molecule it is cut from, the atom that bonds, what leaves
GROUPS = [
    ('Phenyl', 'C₆H₅–', 'benzene', lambda m: find(m, C), H),
    ('Cyclohexyl', 'C₆H₁₁–', 'cyclohexane', lambda m: find(m, C), H),
    ('Cyclopentyl', 'C₅H₉–', 'cyclopentane', lambda m: find(m, C), H),
    ('Cyclopropyl', 'C₃H₅–', 'cyclopropane', lambda m: find(m, C), H),
    ('Isopropyl', '(CH₃)₂CH–', 'propane', lambda m: find(m, C, heavy=2), H),
    ('tert-Butyl', '(CH₃)₃C–', 'isobutane', lambda m: find(m, C, heavy=3), H),
    ('Vinyl', 'CH₂=CH–', 'ethylene', lambda m: find(m, C), H),
    ('Ethynyl', 'HC≡C–', 'acetylene', lambda m: find(m, C), H),
    ('Carboxyl', '–COOH', 'formic acid', lambda m: find(m, C), H),
    ('Aldehyde', '–CHO', 'formaldehyde', lambda m: find(m, C), H),
    ('Acetyl', '–COCH₃', 'acetaldehyde', lambda m: find(m, C, bonded_to=O), H),
    ('Amide', '–CONH₂', 'formamide', lambda m: find(m, C), H),
    ('Methyl ester', '–COOCH₃', 'methyl formate', lambda m: find(m, C, heavy=2), H),
    ('Methoxy', '–OCH₃', 'methanol', lambda m: find(m, O), H),
    ('Nitro', '–NO₂', 'nitromethane', lambda m: find(m, N), C),
    ('Cyano', '–C≡N', 'hydrogen cyanide', lambda m: find(m, C), H),
    ('Trifluoromethyl', '–CF₃', 'fluoroform', lambda m: find(m, C), H),
    ('Sulfonic acid', '–SO₃H', 'methanesulfonic acid', lambda m: find(m, S), C),
    ('Phosphate', '–OPO₃H₂', 'methyl dihydrogen phosphate', lambda m: find(m, O, bonded_to=C), C),
]

# The app builds these from a centre and what is bonded to it (src/builder.js, fromCentre).
SHAPES = [
    ('Beryllium chloride', 'linear, AX₂', ['Be', ['Cl', 'Cl']]),
    ('Carbon dioxide', 'linear, two double bonds', ['C', ['=O', '=O']]),
    ('Boron trifluoride', 'trigonal planar, AX₃', ['B', ['F', 'F', 'F']]),
    ('Sulfur dioxide', 'bent, AX₂E', ['S', ['=O', '=O']]),
    ('Methane', 'tetrahedral, AX₄', ['C', []]),
    ('Ammonia', 'trigonal pyramidal, AX₃E', ['N', []]),
    ('Water', 'bent, AX₂E₂', ['O', []]),
    ('Phosphorus pentachloride', 'trigonal bipyramidal, AX₅', ['P', ['Cl'] * 5]),
    ('Sulfur tetrafluoride', 'seesaw, AX₄E', ['S', ['F'] * 4]),
    ('Chlorine trifluoride', 'T-shaped, AX₃E₂', ['Cl', ['F'] * 3]),
    ('Xenon difluoride', 'linear, AX₂E₃', ['Xe', ['F'] * 2]),
    ('Sulfur hexafluoride', 'octahedral, AX₆', ['S', ['F'] * 6]),
    ('Bromine pentafluoride', 'square pyramidal, AX₅E', ['Br', ['F'] * 5]),
    ('Xenon tetrafluoride', 'square planar, AX₄E₂', ['Xe', ['F'] * 4]),
    ('Iodine heptafluoride', 'pentagonal bipyramidal, AX₇', ['I', ['F'] * 7]),
]
IONS = [
    ('Ammonium', 'NH₄⁺, tetrahedral', ['N+', []]),
    ('Hydronium', 'H₃O⁺, trigonal pyramidal', ['O+', []]),
    ('Nitrate', 'NO₃⁻, trigonal planar', ['N+', ['=O', 'O-', 'O-']]),
    ('Carbonate', 'CO₃²⁻, trigonal planar', ['C', ['=O', 'O-', 'O-']]),
    ('Sulfate', 'SO₄²⁻, tetrahedral', ['S', ['=O', '=O', 'O-', 'O-']]),
    ('Phosphate', 'PO₄³⁻, tetrahedral', ['P', ['=O', 'O-', 'O-', 'O-']]),
    ('Triiodide', 'I₃⁻, linear', ['I-', ['I', 'I']]),
    ('Hexafluorophosphate', 'PF₆⁻, octahedral', ['P-', ['F'] * 6]),
    ('Tetrachloroiodate', 'ICl₄⁻, square planar', ['I-', ['Cl'] * 4]),
]

# title of the set, then (name shown, name asked of PubChem, a few words)
FETCHED = [
    ('Organic basics', [
        ('Ethane', 'ethane', 'staggered: try the Twist tool'),
        ('Butane', 'butane', 'anti and gauche conformers'),
        ('Ethene', 'ethylene', 'flat, sp² carbons'),
        ('Ethyne', 'acetylene', 'straight, sp carbons'),
        ('Cyclohexane', 'cyclohexane', 'the chair'),
        ('Benzene', 'benzene', 'aromatic, flat'),
        ('Toluene', 'toluene', 'methylbenzene'),
        ('Ethanol', 'ethanol', 'an alcohol'),
        ('Diethyl ether', 'diethyl ether', 'an ether'),
        ('Acetone', 'acetone', 'a ketone'),
        ('Acetic acid', 'acetic acid', 'a carboxylic acid'),
        ('Ethyl acetate', 'ethyl acetate', 'an ester'),
        ('Acetamide', 'acetamide', 'an amide: the nitrogen is flat'),
        ('Methylamine', 'methylamine', 'an amine: the nitrogen is a pyramid'),
        ('Acetonitrile', 'acetonitrile', 'a nitrile'),
        ('Phenol', 'phenol', 'an OH on a ring'),
        ('Aniline', 'aniline', 'an amine on a ring'),
        ('Naphthalene', 'naphthalene', 'two fused rings'),
        ('Pyridine', 'pyridine', 'nitrogen in the ring'),
        ('Chloroform', 'chloroform', 'CHCl₃'),
    ]),
    ('Stereochemistry', [
        ('(R)-2-Butanol', '(R)-(-)-2-butanol', 'one stereocentre'),
        ('(S)-2-Butanol', '(S)-(+)-2-butanol', 'its mirror image'),
        ('(Z)-2-Butene', 'cis-2-butene', 'methyl groups on the same side'),
        ('(E)-2-Butene', 'trans-2-butene', 'methyl groups across'),
        ('L-Alanine', 'L-alanine', 'an amino acid, S'),
        ('D-Alanine', 'D-alanine', 'its mirror image, R'),
        ('(R)-Limonene', '(R)-(+)-limonene', 'smells of orange'),
        ('(S)-Limonene', '(S)-(-)-limonene', 'smells of pine'),
        ('(R)-Carvone', '(R)-(-)-carvone', 'spearmint'),
        ('(S)-Carvone', '(S)-(+)-carvone', 'caraway'),
        ('L-Tartaric acid', 'L-tartaric acid', 'two centres, R,R'),
        ('meso-Tartaric acid', 'meso-tartaric acid', 'R,S: its own mirror image'),
        ('cis-1,2-Dimethylcyclohexane', 'cis-1,2-dimethylcyclohexane', 'one axial, one equatorial'),
        ('trans-1,2-Dimethylcyclohexane', 'trans-1,2-dimethylcyclohexane', 'both equatorial'),
        ('(S)-Ibuprofen', 'dexibuprofen', 'the active enantiomer'),
    ]),
    ('Molecules of life', [
        ('Glycine', 'glycine', 'the simplest amino acid'),
        ('L-Phenylalanine', 'L-phenylalanine', 'an aromatic amino acid'),
        ('L-Cysteine', 'L-cysteine', 'R, though it is an L amino acid'),
        ('α-D-Glucose', 'alpha-D-glucopyranose', 'a chair with five stereocentres'),
        ('β-D-Glucose', 'beta-D-glucopyranose', 'every group equatorial'),
        ('Sucrose', 'sucrose', 'table sugar'),
        ('Adenine', 'adenine', 'a base of DNA'),
        ('Thymine', 'thymine', 'a base of DNA'),
        ('Guanine', 'guanine', 'a base of DNA'),
        ('Cytosine', 'cytosine', 'a base of DNA'),
        ('Urea', 'urea', 'flat, two amide nitrogens'),
        ('Citric acid', 'citric acid', 'three carboxyl groups'),
        ('Palmitic acid', 'palmitic acid', 'a fatty acid'),
        ('Cholesterol', 'cholesterol', 'four fused rings, eight stereocentres'),
        ('Dopamine', 'dopamine', 'a neurotransmitter'),
        ('Vitamin C', 'ascorbic acid', 'L-ascorbic acid'),
    ]),
    ('Medicines and everyday things', [
        ('Aspirin', 'aspirin', 'acetylsalicylic acid'),
        ('Paracetamol', 'acetaminophen', 'an amide and a phenol'),
        ('Caffeine', 'caffeine', 'a purine'),
        ('Nicotine', 'nicotine', 'S, two rings'),
        ('Penicillin G', 'penicillin g', 'a strained four-ring amide'),
        ('Vanillin', 'vanillin', 'aldehyde, ether and phenol'),
        ('Menthol', 'menthol', 'three stereocentres, all equatorial'),
        ('Capsaicin', 'capsaicin', 'the heat of chilli'),
        ('Adrenaline', 'epinephrine', 'R'),
        ('(R)-Thalidomide', '(R)-thalidomide', 'the (S) mirror image is the harmful one'),
    ]),
]


def main():
    groups = []
    for name, text, source, attach, leave in GROUPS:
        m = parse(fetch(source))
        at = attach(m)
        groups.append({'name': name, 'text': text, 'at': at, 'leave': leaving(m, at, leave), 'data': m})
    examples = [
        {'title': 'Shapes (VSEPR)', 'items': [{'name': n, 'note': t, 'build': b} for n, t, b in SHAPES]},
        {'title': 'Ions', 'items': [{'name': n, 'note': t, 'build': b} for n, t, b in IONS],
         },
    ]
    for title, items in FETCHED:
        out = []
        for name, query, note in items:
            try:
                out.append({'name': name, 'note': note, 'data': parse(fetch(query))})
            except Exception as e:      # noqa: BLE001
                print(f'  skipped {name} ({query}): {e}')
        examples.append({'title': title, 'items': out})
        if title == 'Stereochemistry':
            examples.append({'title': 'Hydrogen bonds', 'items': [{'name': n, 'note': t, 'data': make()} for n, t, make in BONDED]})
    dump = lambda v: json.dumps(v, ensure_ascii=False, separators=(',', ':'))
    lines = ['// Written by tools/make_library.py: do not edit. 3D structures from PubChem (public domain).',
             '// GROUPS: what can be attached in place of a hydrogen: a small molecule, the atom that makes the new bond (at)',
             '// and the atom that leaves to free it (leave). EXAMPLES: molecules to open; "build" ones are made on the spot.',
             'export const GROUPS = [']
    lines += ['  ' + dump(g) + ',' for g in groups]
    lines += ['];', 'export const EXAMPLES = [']
    for s in examples:
        lines.append('  {title:' + dump(s['title']) + ',items:[')
        lines += ['    ' + dump(i) + ',' for i in s['items']]
        lines.append('  ]},')
    lines += ['];', '']
    (ROOT / 'src' / 'library.js').write_text('\n'.join(lines), encoding='utf-8', newline='\n')
    print(len(groups), 'groups,', sum(len(s['items']) for s in examples), 'examples,',
          (ROOT / 'src' / 'library.js').stat().st_size // 1024, 'KB')


if __name__ == '__main__':
    main()
