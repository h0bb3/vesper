// Files, links and SMILES; R/S and E/Z; and the library of examples and groups, each one through the force field.
import { test, ok, equal, near, note } from './harness.js';
import { Molecule, neighbours } from '../src/molecule.js';
import { perceive, formulaText, missingHydrogens } from '../src/chem.js';
import { ForceField, KJ } from '../src/forcefield.js';
import { place, grow, cycleBond, transmute, attach, fromCentre, fromDrawing, settle, matchDrawing } from '../src/builder.js';
import { fromName } from '../src/pubchem.js';
import { parseMol, records, writeMol, writeSdf, writeXyz, pack, unpack, toSmiles } from '../src/formats.js';
import { stereoLabels, isOwnMirror } from '../src/stereo.js';
import { GROUPS, EXAMPLES } from '../src/library.js';
import { Z } from '../src/periodic.js';
import * as V from '../src/vec.js';

const open = (item) => (item.build ? fromCentre(item.build[0], item.build[1]) : Molecule.fromJSON(item.data));
const example = (name) => {
  for (const set of EXAMPLES) for (const item of set.items) if (item.name === name) return open(item);
  throw new Error(`no example called ${name}`);
};
const labels = (mol) => [...stereoLabels(mol).values()].sort().join('');
const bondList = (mol) => mol.bonds.map((b) => [Math.min(b.a.i, b.b.i), Math.max(b.a.i, b.b.i), b.order].join('-')).sort();
const farthest = (a, b) => Math.max(...a.atoms.map((x, i) => V.dist(x.p, b.atoms[i].p)));
const chain = (symbols) => {
  const m = new Molecule();
  let at = place(m, Z[symbols[0]], [0, 0, 0]).atom;
  for (const s of symbols.slice(1)) at = grow(m, at, Z[s]).atom;
  settle(m);
  return m;
};

await test('a MOL file comes back as the molecule that was written', () => {
  for (const name of ['Caffeine', 'L-Alanine', 'Cholesterol']) {
    const m = example(name), back = parseMol(writeMol(m, name));
    equal(back.name, name, 'the title');
    equal(back.flat, false, 'it has depth');
    equal(formulaText(back.mol), formulaText(m), name);
    equal(bondList(back.mol), bondList(m), 'bonds of ' + name);
    near(farthest(m, back.mol), 0, 0.0006, 'positions of ' + name);
  }
});

await test('an SDF gives each of its molecules, and a MOL file its one', () => {
  const [caffeine, water] = ['Caffeine', 'Water'].map((n) => writeMol(example(n), n));
  for (const end of ['\n', '\r\n', '\r']) {
    const list = records([caffeine + '> <ID>\n1\n\n', water, '\n'].join('$$$$\n').replace(/\n/g, end));
    equal(list.map((r) => r.name), ['Caffeine', 'Water']);
    equal(list.map((r) => formulaText(parseMol(r.text, r.before).mol)), ['C₈H₁₀N₄O₂', 'H₂O']);
  }
  equal(records(water).length, 1, 'without $$$$');
  equal(records(water + '$$$$\n').length, 1, 'with one at the end');
  equal(records('\n').length, 0, 'nothing');
  const odd = water.replace('Water', 'Test V3000').replace('\n\n', '\n$$$$ made by hand\n');
  equal(records(odd).map((r) => r.name), ['Test V3000'], 'a header that looks like something else');
  equal(formulaText(parseMol(odd.replace('V3000', 'V2000')).mol), 'H₂O', 'V2000 in the title');
  // a record that cannot be read leaves the others alone, and the line is the line of the file
  const text = [caffeine, water.replace(/ O  /, ' Qq '), water].join('$$$$\n'), list = records(text);
  const line = text.split('\n').findIndex((l) => / Qq /.test(l)) + 1;
  let said = '';
  try { parseMol(list[1].text, list[1].before); } catch (e) { said = e.message; }
  ok(said.startsWith(`Line ${line} `), said);
  equal(formulaText(parseMol(list[2].text).mol), 'H₂O');
});

await test('the saved molecules go in one SDF, each as it was', () => {
  const methyl = new Molecule(), c = methyl.addAtom(6, [0, 0, 0]);         // a radical, flat in the plane of a drawing
  for (const k of [0, 1, 2]) methyl.addBond(c, methyl.addAtom(1, [1.08 * Math.cos(k * 2.0944), 1.08 * Math.sin(k * 2.0944), 0]));
  const big = new Molecule();
  for (let i = 0; i < 1000; i++) big.addAtom(2, [i % 10, Math.floor(i / 10) % 10, Math.floor(i / 100)]);
  const mols = [['Methane', example('Methane')], ['Water', example('Water')], ['methyl', methyl], ['$$$$', example('Benzene')], ['two\nlines', example('L-Alanine')],
    ['1 V2000', example('Water')], ['2 V3000', example('Water')], ['A  B', example('Water')], ['A B', example('Methane')]];
  const saved = mols.map(([name, m]) => ({ name, data: pack(m) }));
  const { text, left } = writeSdf([...saved.slice(0, 2), { name: 'big', data: pack(big) }, { name: 'broken', data: 'AQ' }, ...saved.slice(2)]);
  equal(left, ['big', 'broken'], 'what does not go in a file is told, and leaves the others alone');
  const list = records(text);
  equal(list.map((r) => r.name), ['Methane', 'Water', 'methyl', '$$$$', 'two lines', '1 V2000', '2 V3000', 'A  B', 'A B']);
  list.forEach((r, i) => {
    const { mol, flat } = parseMol(r.text, r.before), was = unpack(saved[i].data);
    equal(flat, false, `${r.name} is not taken for a drawing`);
    equal([formulaText(mol), bondList(mol)], [formulaText(was), bondList(was)], r.name);
    near(farthest(mol, was), 0, 0.0002, 'positions of ' + r.name);
  });
  equal(writeSdf([]), { text: '', left: [] });
});

await test('charges survive a MOL file, and a file without depth or hydrogens says so', () => {
  const nitrate = fromCentre('N+', ['=O', 'O-', 'O-']);
  const back = parseMol(writeMol(nitrate, 'nitrate')).mol;
  equal(formulaText(back), 'NO₃⁻');
  equal(back.atoms.map((a) => a.q).sort(), [-1, -1, 0, 1], 'the charges, atom by atom');
  const drawn = ['', '  drawn', '', '  3  2  0  0  0  0  0  0  0  0999 V2000',
    '    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0',
    '    1.3000    0.7500    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0',
    '    2.6000    0.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0',
    '  1  2  1  0', '  2  3  1  0', 'M  END'].join('\n');
  const flat = parseMol(drawn);
  equal(flat.flat, true, 'a drawing is flat');
  equal(flat.mol.atoms.length, 3);
  equal(formulaText(flat.mol, missingHydrogens(flat.mol)), 'C₂H₆O', 'the hydrogens it leaves out can be counted');
  fromDrawing(flat.mol, flat.wedges, true);
  equal([formulaText(flat.mol), missingHydrogens(flat.mol)], ['C₂H₆O', 0], 'and are those that are put in');
});

await test('aromatic bonds in a file (type 4) are given single and double in turn', () => {
  const benzene = example('Benzene');
  const lines = writeMol(benzene, 'benzene').split('\n');
  const first = 4 + benzene.atoms.length;
  for (let k = 0; k < benzene.bonds.length; k++) {
    const b = benzene.bonds[k];
    if (b.a.el === 6 && b.b.el === 6) lines[first + k] = lines[first + k].slice(0, 6) + '  4' + lines[first + k].slice(9);
  }
  const back = parseMol(lines.join('\n')).mol;
  equal(formulaText(back), 'C₆H₆');
  equal(back.bonds.filter((b) => b.order === 2).length, 3, 'three double bonds');
  ok(perceive(back).rings[0].aromatic, 'and the ring is aromatic');
});

await test('a drawing becomes the hand its wedges say', () => {
  // alanine with the hydrogens left out: nitrogen above the centre, on a wedge (1) or a hash (6)
  const drawing = (wedge) => ['', '', '', '  6  5  0  0  0  0  0  0  0  0999 V2000',
    ...[['C', 0, 0], ['N', 0, 1], ['C', -0.87, -0.5], ['C', 0.87, -0.5], ['O', 0.87, -1.5], ['O', 1.73, 0]]
      .map(([el, x, y]) => `${x.toFixed(4).padStart(10)}${y.toFixed(4).padStart(10)}    0.0000 ${el}   0  0`),
    `  1  2  1  ${wedge}`, '  1  3  1  0', '  1  4  1  0', '  4  5  2  0', '  4  6  1  0', 'M  END'].join('\n');
  for (const [wedge, label] of [[1, 'R'], [6, 'S']]) {
    const { mol, flat, wedges } = parseMol(drawing(wedge));
    ok(flat, 'the drawing is flat');
    equal(fromDrawing(mol, wedges, true).length, 0, 'centres that could not be had');
    equal([formulaText(mol), labels(mol)], ['C₃H₇NO₂', label], `wedge ${wedge}`);
  }
});

await test('a link holds the molecule to within 0.002 Å', () => {
  for (const name of ['Caffeine', 'Sucrose', 'Sulfate', 'Penicillin G']) {
    const m = example(name), text = pack(m), back = unpack(text);
    ok(/^[\w-]+$/.test(text), 'only letters that are safe in a link');
    equal(formulaText(back), formulaText(m), name);
    equal(bondList(back), bondList(m), 'bonds of ' + name);
    equal(back.atoms.map((a) => a.q), m.atoms.map((a) => a.q), 'charges of ' + name);
    // the link stores positions relative to the middle of the molecule
    const shift = V.sub(m.centroid(), back.centroid());
    near(Math.max(...m.atoms.map((a, i) => V.dist(a.p, V.add(back.atoms[i].p, shift)))), 0, 0.004, 'positions of ' + name);
    equal(labels(back), labels(m), 'stereo of ' + name);
  }
  let threw = false;
  try { unpack('not-a-molecule'); } catch (e) { threw = true; }
  ok(threw, 'nonsense is refused');
});

await test('XYZ: a count, a title, and a line for each atom', () => {
  const lines = writeXyz(example('Water'), 'water').trim().split('\n');
  equal(lines[0].trim(), '3');
  equal(lines[1], 'water');
  equal(lines.slice(2).map((l) => l.trim().split(/\s+/)[0]).sort(), ['H', 'H', 'O']);
});

await test('SMILES of simple molecules', () => {
  equal(toSmiles(chain(['C', 'C', 'O'])), 'CCO');
  equal(toSmiles(example('Water')), 'O');
  equal(toSmiles(example('Carbon dioxide')), 'O=C=O');
  equal(toSmiles(example('Ethyne')), 'C#C');
  equal(toSmiles(example('Ammonium')), '[NH4+]');
  ok(['OC(=O)C', 'CC(=O)O', 'CC(O)=O', 'O=C(O)C', 'O=C(C)O', 'OC(C)=O'].includes(toSmiles(example('Acetic acid'))), toSmiles(example('Acetic acid')));
  const benzene = toSmiles(example('Benzene'));
  ok(/^C1=CC=CC=C1$|^C=1C=CC=CC=1$|^C1C=CC=CC=1$/.test(benzene), benzene);
  note('SMILES: caffeine ' + toSmiles(example('Caffeine')) + ' · L-alanine ' + toSmiles(example('L-Alanine')) + ' · (E)-2-butene ' + toSmiles(example('(E)-2-Butene')));
});

await test('SMILES tells the two hands apart', () => {
  const l = toSmiles(example('L-Alanine')), d = toSmiles(example('D-Alanine'));
  ok(l.includes('@') && d.includes('@'), l + ' ' + d);
  equal(l.replace(/@@/g, '%').replace(/@/g, '@@').replace(/%/g, '@'), d, 'the mirror image has every @ turned round');
  const e = toSmiles(example('(E)-2-Butene')), z = toSmiles(example('(Z)-2-Butene'));
  ok(/[/\\]/.test(e) && /[/\\]/.test(z) && e !== z, e + ' ' + z);
  ok(!toSmiles(example('Butane')).includes('@'), 'nothing to tell in butane');
});

await test('SMILES of a row of double bonds says the same in whatever order they were made', () => {
  // a flat chain of carbons: at a cis bond it bends the same way twice
  const make = (kinds, turned) => {
    const n = 2 * kinds.length + 2, atoms = [], bonds = [], way = [];
    let p = [0, 0, 0], heading = 0, side = 1;
    for (let k = 0; k < n; k++) {
      atoms.push([6, ...p, 0]); way.push(heading);
      p = [p[0] + 1.4 * Math.cos(heading), p[1] + 1.4 * Math.sin(heading), 0];
      if (k && k < n - 1) { const out = (way[k - 1] + way[k]) / 2 + side * Math.PI / 2; bonds.push([k, n + k - 1, 1, out]); }
      // the turn at the atom to come: the other way, but the same at the end of a cis bond
      if (!(k % 2 && kinds[(k - 1) / 2] === 'Z')) side = -side;
      heading -= side * Math.PI / 3;
    }
    for (const b of bonds) { const c = atoms[b[0]]; atoms.push([1, c[1] + Math.cos(b[3]), c[2] + Math.sin(b[3]), 0, 0]); }
    const chain = [...Array(n - 1).keys()].map((k) => [k, k + 1, k % 2 ? 2 : 1]);
    return Molecule.fromJSON({ a: atoms, b: [...turned.map((k) => chain[2 * k + 1]), ...chain.filter((_, k) => k % 2 === 0), ...bonds.map((b) => b.slice(0, 3))] });
  };
  for (const kinds of ['EEE', 'EZE', 'ZEZ', 'ZZE']) for (const turned of [[0, 1, 2], [0, 2, 1], [2, 0, 1], [1, 2, 0]]) {
    const mol = make(kinds, turned), smiles = toSmiles(mol), marks = smiles.match(/[/\\]/g);
    equal(labels(mol), [...kinds].sort().join(''), kinds);
    // along a chain two like strokes round a double bond are E
    const read = [0, 1, 2].map((k) => (marks[k] === marks[k + 1] ? 'E' : 'Z')).join('');
    ok(marks.length === 4 && [kinds, [...kinds].reverse().join('')].includes(read), `${kinds}, made in the order ${turned}: ${smiles}`);
  }
});

await test('SMILES has the hand of the label, also at a centre pressed nearly flat', () => {
  const signs = new Set();
  // S: seen with F away, I to Br to Cl runs anticlockwise. Three of the four lie in a plane with the centre
  const at = [[6, 0, 0, 0, 0], [53, 0, 0, 2, 0], [35, 1.8, 0, 0, 0], [17, -0.9, 1.5, 0, 0], [9, -0.7, -1.2, 0, 0]];
  for (const b of [[1, 2, 3, 4], [1, 3, 2, 4], [4, 3, 2, 1], [2, 4, 1, 3]]) {
    const mol = Molecule.fromJSON({ a: at, b: b.map((k) => [0, k, 1]) }), smiles = toSmiles(mol);
    equal(labels(mol), 'S');
    const order = smiles.match(/I|Br|Cl|F/g).map((x) => ['I', 'Br', 'Cl', 'F'].indexOf(x)), odd = order.reduce((n, x, k) => n + order.slice(k + 1).filter((y) => y < x).length, 0) % 2;
    signs.add((smiles.includes('@@') ? 1 : 0) ^ odd); ok(smiles.includes('@'), smiles);
  }
  equal([...signs], [0], 'I[C@](Br)(Cl)F is S');
  // all four on one side: the label and the SMILES still go by the same four
  const over = Molecule.fromJSON({ a: [at[0], [53, 1.8, 0, 0.01, 0], [35, -0.9, 1.5, 0.01, 0], [17, -0.7, -1.2, 0.01, 0], [9, 0, 0, 1.4, 0]], b: [1, 2, 3, 4].map((k) => [0, k, 1]) });
  equal([labels(over), toSmiles(over).includes('@@')], ['R', true]);
});

await test('SMILES gives a flat centre no hand', () => {
  for (const order of [[1, 2, 3, 4], [1, 3, 2, 4]]) equal(toSmiles(Molecule.fromJSON({ a: [[6, 0, 0, 0, 0], [9, 1, 0, 0, 0], [17, 0, 1, 0, 0], [35, -1, 0, 0, 0], [53, 0, -1, 0, 0]], b: order.map((k) => [0, k, 1]) })).includes('@'), false);
});

await test('R and S, E and Z of molecules whose labels are known', () => {
  const known = {
    '(R)-2-Butanol': 'R', '(S)-2-Butanol': 'S', '(Z)-2-Butene': 'Z', '(E)-2-Butene': 'E',
    'L-Alanine': 'S', 'D-Alanine': 'R', '(R)-Limonene': 'R', '(S)-Limonene': 'S', '(R)-Carvone': 'R', '(S)-Carvone': 'S',
    'L-Tartaric acid': 'RR', 'meso-Tartaric acid': 'RS', '(S)-Ibuprofen': 'S',
    'L-Phenylalanine': 'S', 'L-Cysteine': 'R',                       // cysteine: sulfur outranks the acid's oxygens
    'α-D-Glucose': 'RRSSS', 'β-D-Glucose': 'RRRSS',                   // (2S,3R,4S,5S,6R) and (2R,3R,4S,5S,6R)
    Cholesterol: 'RRRRSSSS',                                         // 3S 8S 9S 10R 13R 14S 17R 20R
    Menthol: 'RRS', Nicotine: 'S', Adrenaline: 'R', 'Penicillin G': 'RRS', 'Vitamin C': 'RS',
    Capsaicin: 'E', Glycine: '', Butane: '', Cyclohexane: '', Benzene: '',
  };
  const wrong = [];
  for (const [name, want] of Object.entries(known)) {
    const got = labels(example(name));
    if (got !== want) wrong.push(`${name}: ${got || 'nothing'}, not ${want || 'nothing'}`);
  }
  equal(wrong, []);
  // cis and trans rings are told apart by their centres
  equal([labels(example('cis-1,2-Dimethylcyclohexane')), labels(example('trans-1,2-Dimethylcyclohexane'))].sort(), ['RR', 'RS'].sort(), 'dimethylcyclohexanes');
});

await test('which molecules are their own mirror image', () => {
  const chiral = ['(R)-2-Butanol', '(S)-2-Butanol', 'L-Alanine', 'D-Alanine', '(R)-Limonene', '(S)-Limonene', '(R)-Carvone', '(S)-Carvone', 'L-Tartaric acid',
    'trans-1,2-Dimethylcyclohexane', '(S)-Ibuprofen', 'L-Phenylalanine', 'L-Cysteine', 'α-D-Glucose', 'β-D-Glucose', 'Sucrose', 'Cholesterol', 'Vitamin C',
    'Nicotine', 'Penicillin G', 'Menthol', 'Adrenaline', '(R)-Thalidomide'];
  const wrong = [];
  for (const item of EXAMPLES.flatMap((s) => s.items)) if (isOwnMirror(open(item)) === chiral.includes(item.name)) wrong.push(item.name);
  equal(wrong, []);

  const table = (atoms, bonds) => Molecule.fromJSON({ a: atoms.map(([el, ...p]) => [el, ...p, 0]), b: bonds });
  // allenes: with two unlike groups at each end there are two hands, though no centre has a label
  const allene = (a, b, c, d) => table([[6, 0, 0, 0], [6, 0, 0, 1.3], [6, 0, 0, -1.3], [a, 1, 0, 1.9], [b, -1, 0, 1.9], [c, 0, 1, -1.9], [d, 0, -1, -1.9]],
    [[0, 1, 2], [0, 2, 2], [1, 3, 1], [1, 4, 1], [2, 5, 1], [2, 6, 1]]);
  equal([allene(9, 1, 9, 1), allene(9, 1, 17, 1), allene(9, 1, 1, 1), allene(9, 9, 17, 1)].map(isOwnMirror), [false, false, true, true], 'allenes');
  // inositols: the first CIP rule finds no labels in the ring, but the pattern of up and down can have a hand
  const inositol = (ups) => {
    const atoms = [], bonds = [];
    [...ups].forEach((u, k) => {
      const x = Math.cos(k * Math.PI / 3), y = Math.sin(k * Math.PI / 3), z = u === 'u' ? 1 : -1;
      atoms.push([6, 1.5 * x, 1.5 * y, 0], [8, 2 * x, 2 * y, 1.2 * z], [1, 2 * x, 2 * y, -z], [1, 2.9 * x, 2.9 * y, 1.3 * z]);
      bonds.push([4 * k, 4 * ((k + 1) % 6), 1], [4 * k, 4 * k + 1, 1], [4 * k, 4 * k + 2, 1], [4 * k + 1, 4 * k + 3, 1]);
    });
    return table(atoms, bonds);
  };
  equal([inositol('uuuuuu'), inositol('uuuuud'), inositol('ududud'), inositol('uudddu'), inositol('uudduu'), inositol('uududd')].map(isOwnMirror),
    [true, true, true, true, true, false], 'cis, myo and others, and chiro');
  // rows of double bonds: an even number has two hands, an odd number is flat
  const row = (n, flat) => {
    const atoms = [], bonds = [];
    for (let k = 0; k <= n; k++) { atoms.push([6, 0, 0, 1.3 * k]); if (k) bonds.push([k - 1, k, 2]); }
    const far = flat ? [[1, 0], [-1, 0]] : [[0, 1], [0, -1]];
    atoms.push([9, 1, 0, -0.6], [1, -1, 0, -0.6], [9, ...far[0], 1.3 * n + 0.6], [1, ...far[1], 1.3 * n + 0.6]);
    bonds.push([0, n + 1, 1], [0, n + 2, 1], [n, n + 3, 1], [n, n + 4, 1]);
    return table(atoms, bonds);
  };
  equal([row(2), row(3, true), row(4)].map(isOwnMirror), [false, true, false], 'rows of double bonds');
  // one arm E and the other Z: no label at the carbon between them, and still two hands
  const arms = chain(['Cl', 'C', 'C', 'C', 'C', 'C', 'Cl']), carbons = arms.atoms.filter((a) => a.el === 6);
  cycleBond(arms, arms.bondBetween(carbons[0], carbons[1]));
  cycleBond(arms, arms.bondBetween(carbons[3], carbons[4]));
  transmute(arms, neighbours(carbons[2]).find((x) => x.el === 1), 9);
  settle(arms);
  equal([labels(arms), isOwnMirror(arms)], ['EE', true], 'two arms alike');
  const [cl, h] = [17, 1].map((z) => neighbours(carbons[4]).find((x) => x.el === z));
  [cl.p, h.p] = [h.p, cl.p];
  equal([labels(arms), isOwnMirror(arms)], ['EZ', false], 'one E and one Z');
});

await test('E and Z of a double bond that was built by hand', () => {
  const m = chain(['C', 'C', 'C', 'C']);
  const carbons = m.atoms.filter((a) => a.el === 6);
  const middle = m.bonds.find((b) => b.a.el === 6 && b.b.el === 6 && neighbours(b.a).filter((n) => n.el === 6).length === 2 && neighbours(b.b).filter((n) => n.el === 6).length === 2);
  cycleBond(m, middle);
  settle(m);
  equal(carbons.length, 4);
  equal(labels(m), 'E', 'a chain grows anti, so its double bond is E');
  equal(labels(chain(['C', 'C', 'C'])), '', 'propane has none');
});

await test('every example opens, settles in the force field and keeps its shape', () => {
  let worst = ['', 0], count = 0;
  const trouble = [];
  for (const set of EXAMPLES) {
    for (const item of set.items) {
      count++;
      const m = open(item), before = m.clone(), marks = labels(m), f = formulaText(m);
      const derived = perceive(m);
      if (m.atoms.some((a) => derived.atom[a.i].over)) trouble.push(`${item.name}: an atom with too many bonds`);
      const ff = new ForceField(m);
      ff.minimize(12000);
      ff.sync();
      if (!ff.settled) trouble.push(`${item.name}: not settled after 12000 steps`);
      if (formulaText(m) !== f) trouble.push(`${item.name}: formula changed`);
      if (labels(m) !== marks) trouble.push(`${item.name}: stereo went from ${marks} to ${labels(m)}`);
      for (const b of m.bonds) {
        const d = V.dist(b.a.p, b.b.p);
        if (d < 0.85 || d > 2.9) trouble.push(`${item.name}: a bond of ${d.toFixed(2)} Å`);
      }
      for (let i = 0; i < m.atoms.length; i++) for (let j = i + 1; j < m.atoms.length; j++) {
        if (!m.bondBetween(m.atoms[i], m.atoms[j]) && V.dist(m.atoms[i].p, m.atoms[j].p) < 1.2) trouble.push(`${item.name}: two atoms on top of each other`);
      }
      // how far it moved from where PubChem had it (nothing in the force field shifts or turns the whole molecule)
      const moved = Math.sqrt(m.atoms.reduce((s, a, i) => s + V.dist(a.p, before.atoms[i].p) ** 2, 0) / m.atoms.length);
      if (!item.build && moved > worst[1]) worst = [item.name, moved];
    }
  }
  equal(trouble, []);
  note(`${count} examples settle; the one that moves most from its PubChem shape is ${worst[0]} (${worst[1].toFixed(2)} Å rms)`);
});

const ONTO_METHANE = {
  Phenyl: 'C₇H₈', Cyclohexyl: 'C₇H₁₄', Cyclopentyl: 'C₆H₁₂', Cyclopropyl: 'C₄H₈', Isopropyl: 'C₄H₁₀', 'tert-Butyl': 'C₅H₁₂', Vinyl: 'C₃H₆', Ethynyl: 'C₃H₄',
  Carboxyl: 'C₂H₄O₂', Aldehyde: 'C₂H₄O', Acetyl: 'C₃H₆O', Amide: 'C₂H₅NO', 'Methyl ester': 'C₃H₆O₂', Methoxy: 'C₂H₆O', Nitro: 'CH₃NO₂', Cyano: 'C₂H₃N',
  Trifluoromethyl: 'C₂H₃F₃', 'Sulfonic acid': 'CH₄O₃S', Phosphate: 'CH₅O₄P',
};

await test('every group goes onto methane and onto benzene', () => {
  const trouble = [];
  for (const g of GROUPS) {
    for (const host of ['Methane', 'Benzene']) {
      const m = example(host), h = m.atoms.find((a) => a.el === 1);
      const r = attach(m, h, { name: g.name, mol: Molecule.fromJSON(g.data), at: g.at, leave: g.leave });
      if (!r.ok) { trouble.push(`${g.name} on ${host}: ${r.why}`); continue; }
      settle(m);
      if (host === 'Methane' && formulaText(m) !== ONTO_METHANE[g.name]) trouble.push(`${g.name} on methane: ${formulaText(m)}, not ${ONTO_METHANE[g.name]}`);
      if (m.pieces().length !== 1) trouble.push(`${g.name} on ${host}: in pieces`);
      if (m.atoms.some((a) => perceive(m).atom[a.i].over)) trouble.push(`${g.name} on ${host}: too many bonds somewhere`);
      for (const b of m.bonds) {
        const d = V.dist(b.a.p, b.b.p);
        if (d < 0.85 || d > 2.2) trouble.push(`${g.name} on ${host}: a bond of ${d.toFixed(2)} Å`);
      }
    }
  }
  equal(trouble, []);
});

await test('the turn about the middle bond of library butane costs what it should', () => {
  const m = example('Butane');
  settle(m);
  const c = m.atoms.filter((a) => a.el === 6);
  const ends = c.filter((a) => neighbours(a).filter((n) => n.el === 6).length === 1), mid = c.filter((a) => !ends.includes(a));
  const i = neighbours(mid[0]).find((n) => ends.includes(n)), l = neighbours(mid[1]).find((n) => ends.includes(n));
  near(Math.abs(V.dihedral(i.p, mid[0].p, mid[1].p, l.p)) * 180 / Math.PI, 180, 3, 'it is anti');
  ok(new ForceField(m).energy() * KJ < 15, 'and nearly free of strain');
});

// fumaric acid as PubChem sends it (CID 444972): the computed shape is that of maleic acid
const FUMARIC_3D = `444972
  -OEChem-12272601023D

 12 11  0     0  0  0  0  0  0999 V2000
    1.8166   -0.3326    1.1897 O   0  0  0  0  0  0  0  0  0  0  0  0
   -2.7358   -0.0859    0.0215 O   0  0  0  0  0  0  0  0  0  0  0  0
    1.8573   -0.4747   -1.0807 O   0  0  0  0  0  0  0  0  0  0  0  0
   -0.7986   -1.2906    0.0077 O   0  0  0  0  0  0  0  0  0  0  0  0
    0.5582    1.2264   -0.0555 C   0  0  0  0  0  0  0  0  0  0  0  0
   -0.7761    1.1186   -0.0301 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.4679    0.0629   -0.0541 C   0  0  0  0  0  0  0  0  0  0  0  0
   -1.3895   -0.2241    0.0014 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.0290    2.2034   -0.0772 H   0  0  0  0  0  0  0  0  0  0  0  0
   -1.4105    1.9971   -0.0315 H   0  0  0  0  0  0  0  0  0  0  0  0
    2.4203   -1.1057    1.1745 H   0  0  0  0  0  0  0  0  0  0  0  0
   -3.1938   -0.9532    0.0425 H   0  0  0  0  0  0  0  0  0  0  0  0
  1  7  1  0  0  0  0
  1 11  1  0  0  0  0
  2  8  1  0  0  0  0
  2 12  1  0  0  0  0
  3  7  2  0  0  0  0
  4  8  2  0  0  0  0
  5  6  2  0  0  0  0
  5  7  1  0  0  0  0
  5  9  1  0  0  0  0
  6  8  1  0  0  0  0
  6 10  1  0  0  0  0
M  END
`;
const FUMARIC_2D = `444972
  -OEChem-12272601022D

 12 11  0     0  0  0  0  0  0999 V2000
    6.8671   -0.2500    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
    2.5369    0.2500    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
    6.0010    1.2500    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
    3.4030   -1.2500    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
    5.1350   -0.2500    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    4.2690    0.2500    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    6.0010    0.2500    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    3.4030   -0.2500    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    5.1350   -0.8700    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
    4.2690    0.8700    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
    7.4040    0.0600    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
    2.0000   -0.0600    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
  1  7  1  0  0  0  0
  1 11  1  0  0  0  0
  2  8  1  0  0  0  0
  2 12  1  0  0  0  0
  3  7  2  0  0  0  0
  4  8  2  0  0  0  0
  5  6  2  0  0  0  0
  5  7  1  0  0  0  0
  5  9  1  0  0  0  0
  6  8  1  0  0  0  0
  6 10  1  0  0  0  0
M  END
`;

await test('a shape from PubChem with the wrong E or Z is turned as its drawing says', () => {
  const shape = parseMol(FUMARIC_3D).mol, drawing = parseMol(FUMARIC_2D);
  equal(labels(shape), 'Z', 'as it comes');
  ok(matchDrawing(shape, drawing.mol, drawing.either), 'it can be turned');
  equal(labels(shape), 'E', 'turned');
  settle(shape);
  equal(labels(shape), 'E', 'and it stays so');
  equal(toSmiles(shape).includes('/'), true, 'the SMILES says which');
  const same = parseMol(FUMARIC_3D).mol, before = same.atoms.map((a) => [...a.p]);
  matchDrawing(same, drawing.mol, drawing.mol.bonds.filter((b) => b.order === 2));
  equal(same.atoms.map((a) => [...a.p]), before, 'a drawing that says neither leaves the shape');
});

await test('a double bond in a ring is not turned by itself', () => {
  const ring = () => {
    const m = new Molecule(), at = Array.from({ length: 8 }, (_, i) => m.addAtom(6, [Math.cos(i * Math.PI / 4) * 2, Math.sin(i * Math.PI / 4) * 2, 0]));
    at.forEach((a, i) => m.addBond(a, at[(i + 1) % 8], i === 0 ? 2 : 1));
    for (const i of [0, 1]) m.addBond(at[i], m.addAtom(1, [at[i].p[0] * 1.5, at[i].p[1] * 1.5, 0]), 1);
    return m;
  };
  const drawing = ring(), shape = ring();
  shape.atoms[7].p = [3.5, 0.5, 0];                     // across from atom 2: E, where the drawing has Z
  const before = shape.atoms.map((a) => [...a.p]);
  equal(matchDrawing(shape, drawing), false);
  equal(shape.atoms.map((a) => [...a.p]), before);
});

await test('a molecule opened from PubChem has the E or Z of its drawing', async () => {
  const real = window.fetch;
  window.fetch = async (url) => new Response(String(url).includes('/property/') ? JSON.stringify({ PropertyTable: { Properties: [{ CID: 444972, Title: 'Fumaric Acid' }] } })
    : String(url).includes('record_type=3d') ? FUMARIC_3D : FUMARIC_2D);
  try {
    const found = await fromName('fumaric acid');
    equal([labels(found.mol), found.drawn, found.name], ['E', false, 'Fumaric Acid']);
  } finally { window.fetch = real; }
});

// 2,4-hexadiene, one end open (CID 59531262): the two records number the molecule from different ends
const DIENE_3D = `59531262
  -OEChem-12272601303D

 16 15  0     0  0  0  0  0  0999 V2000
   -0.6962   -0.8429    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    0.4353    0.0566   -0.0001 C   0  0  0  0  0  0  0  0  0  0  0  0
   -1.9691   -0.4207    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.7080   -0.3658   -0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -2.3635    1.0199   -0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    2.8856    0.5529    0.0001 C   0  0  0  0  0  0  0  0  0  0  0  0
   -0.4982   -1.9114    0.0049 H   0  0  0  0  0  0  0  0  0  0  0  0
    0.2510    1.1266    0.0084 H   0  0  0  0  0  0  0  0  0  0  0  0
   -2.7661   -1.1591    0.0141 H   0  0  0  0  0  0  0  0  0  0  0  0
    1.9285   -1.4307   -0.0036 H   0  0  0  0  0  0  0  0  0  0  0  0
   -2.2081    1.4679    0.9861 H   0  0  0  0  0  0  0  0  0  0  0  0
   -3.4306    1.1013   -0.2342 H   0  0  0  0  0  0  0  0  0  0  0  0
   -1.8318    1.5978   -0.7619 H   0  0  0  0  0  0  0  0  0  0  0  0
    3.4993    0.3712   -0.8875 H   0  0  0  0  0  0  0  0  0  0  0  0
    3.5003    0.3698    0.8866 H   0  0  0  0  0  0  0  0  0  0  0  0
    2.5914    1.6072    0.0010 H   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0  0  0  0
  1  3  2  0  0  0  0
  1  7  1  0  0  0  0
  2  4  2  3  0  0  0
  2  8  1  0  0  0  0
  3  5  1  0  0  0  0
  3  9  1  0  0  0  0
  4  6  1  0  0  0  0
  4 10  1  0  0  0  0
  5 11  1  0  0  0  0
  5 12  1  0  0  0  0
  5 13  1  0  0  0  0
  6 14  1  0  0  0  0
  6 15  1  0  0  0  0
  6 16  1  0  0  0  0
M  END
`;
const DIENE_2D = `59531262
  -OEChem-12272601302D

 16 15  0     0  0  0  0  0  0999 V2000
    3.7320   -0.0600    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    4.5981    0.4400    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    2.8660    0.4400    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    5.4641   -0.0600    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    2.0000   -0.0600    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    5.4641   -1.0600    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    3.7320   -0.6800    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
    4.5981    1.0600    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
    2.8660    1.0600    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
    6.0010    0.2500    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
    1.6900    0.4769    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
    1.4631   -0.3700    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
    2.3100   -0.5969    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
    4.8441   -1.0600    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
    5.4641   -1.6800    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
    6.0841   -1.0600    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0  0  0  0
  1  3  2  3  0  0  0
  1  7  1  0  0  0  0
  2  4  2  0  0  0  0
  2  8  1  0  0  0  0
  3  5  1  0  0  0  0
  3  9  1  0  0  0  0
  4  6  1  0  0  0  0
  4 10  1  0  0  0  0
  5 11  1  0  0  0  0
  5 12  1  0  0  0  0
  5 13  1  0  0  0  0
  6 14  1  0  0  0  0
  6 15  1  0  0  0  0
  6 16  1  0  0  0  0
M  END
`;

await test('a double bond that one of PubChem\'s records leaves open is not turned', () => {
  const shape = parseMol(DIENE_3D), drawing = parseMol(DIENE_2D), before = shape.mol.atoms.map((a) => [...a.p]);
  ok(matchDrawing(shape.mol, drawing.mol, [...drawing.either, ...shape.either]));
  equal(shape.mol.atoms.map((a) => [...a.p]), before);
});
