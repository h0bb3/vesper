// The infrared spectrum: which bands a molecule gets, which atoms and bonds are theirs, the curve and its drawing.
import { test, ok, equal, near } from './harness.js';
import { Molecule, hydrogens } from '../src/molecule.js';
import { wantedHydrogens } from '../src/chem.js';
import { irBands, irMissing, irNone, irSvg, layIr, transmittance, FROM, TO } from '../src/ir.js';
import { fromCentre } from '../src/builder.js';
import { EXAMPLES } from '../src/library.js';
import { Z, EL } from '../src/periodic.js';

const examples = EXAMPLES.flatMap((s) => s.items);
const example = (name) => {
  const e = examples.find((x) => x.name === name);
  return e.data ? Molecule.fromJSON(e.data) : fromCentre(...e.build);
};
/** As in groups.test.js: "C C O" and "0-1 1=2", with the hydrogens filled in. */
const make = (atoms, bonds = '') => {
  const m = new Molecule();
  for (const t of atoms.split(' ')) { const [, sym, q] = /^([A-Z][a-z]?)([+-]?)$/.exec(t); m.addAtom(Z[sym], [m.atoms.length, 0, 0], { '+': 1, '-': -1 }[q] || 0); }
  for (const t of bonds.split(' ').filter(Boolean)) { const [, a, k, b] = /^(\d+)([-=#])(\d+)$/.exec(t); m.addBond(m.atoms[a], m.atoms[b], { '-': 1, '=': 2, '#': 3 }[k]); }
  for (const a of [...m.atoms]) for (let k = wantedHydrogens(a) - hydrogens(a).length; k > 0; k--) m.addBond(a, m.addAtom(1, [a.i, 1, k]));
  return m;
};
const at = (mol, name, more) => irBands(mol, more).filter((b) => b.name === name).map((b) => b.at);
const find = (mol, at, more) => irBands(mol, more).find((b) => b.at === at);
const symbols = (b) => b.atoms.map((a) => EL[a.el].sym).sort().join(' ');

await test('infrared: the bands a student looks for', () => {
  for (const [name, bands] of Object.entries({
    Ethanol: { 'O–H stretch': [3340], 'C–H stretch': [2960], 'C–O stretch': [1050] }, Phenol: { 'O–H stretch': [3330], 'C–O stretch': [1230] },
    Acetone: { 'C=O stretch': [1715], 'O–H stretch': [], 'C–O stretch': [] }, 'Acetic acid': { 'O–H stretch': [3000], 'C=O stretch': [1710], 'C–O stretch': [1280] },
    'Ethyl acetate': { 'C=O stretch': [1740], 'C–O stretch': [1240, 1050] }, Acetamide: { 'C=O stretch': [1660], 'N–H stretch': [3350], 'N–H bend': [1625] },
    Acetonitrile: { 'C≡N stretch': [2250] }, Aniline: { 'N–H stretch': [3355], 'C–N stretch': [1280] },
    Vanillin: { 'C=O stretch': [1695], 'C–H stretch': [2960, 2720], 'C–O stretch': [1245, 1230, 1040] },
    Aspirin: { 'C=O stretch': [1765, 1690], 'O–H stretch': [3000], 'C=C stretch': [1600, 1495], '=C–H bend': [750] },
    'Penicillin G': { 'C=O stretch': [1765, 1710, 1655] }, Caffeine: { 'C=O stretch': [1705] }, 'L-Cysteine': { 'S–H stretch': [2560] },
    'Carbon dioxide': { 'O=C=O stretch': [2349], 'O=C=O bend': [667] }, Water: { 'O–H stretch': [3400], 'H–O–H bend': [1640] },
  })) for (const [kind, want] of Object.entries(bands)) equal(at(example(name), kind), want, `${name}, ${kind}`);
});

await test('infrared: other groups, and what moves a C=O', () => {
  for (const [what, a, b, kind, want] of [
    ['nitromethane', 'C N+ O O-', '0-1 1=2 1-3', 'N–O stretch', [1555, 1380]],
    ['acetyl chloride', 'C C O Cl', '0-1 1=2 1-3', 'C=O stretch', [1800]],
    ['acetic anhydride', 'C C O O C O C', '0-1 1=2 1-3 3-4 4=5 4-6', 'C=O stretch', [1760]],
    ['acetate', 'C C O O-', '0-1 1=2 1-3', 'CO₂⁻ stretch', [1580, 1405]],
    ['cyclopentanone', 'C C C C C O', '0-1 1-2 2-3 3-4 4-0 0=5', 'C=O stretch', [1745]],
    ['cyclobutanone', 'C C C C O', '0-1 1-2 2-3 3-0 0=4', 'C=O stretch', [1780]],
    ['methyl vinyl ketone', 'C C O C C', '0-1 1=2 1-3 3=4', 'C=O stretch', [1683]],
    ['dimethyl sulfoxide', 'C S O C', '0-1 1=2 1-3', 'S=O stretch', [1050]],
    ['dimethyl sulfone', 'C S O O C', '0-1 1=2 1=3 1-4', 'S=O stretch', [1310, 1140]],
    ['chloroethane', 'C C Cl', '0-1 1-2', 'C–Cl stretch', [700]],
    ['bromobenzene', 'C C C C C C Br', '0=1 1-2 2=3 3-4 4=5 5-0 0-6', 'C–Br stretch', [1070]],
    ['methyl isocyanate', 'C N C O', '0-1 1=2 2=3', 'N=C=O stretch', [2270]],
    ['its C=O is not told twice', 'C N C O', '0-1 1=2 2=3', 'C=O stretch', []],
    ['methyl azide', 'C N N+ N-', '0-1 1=2 2=3', 'N=N=N stretch', [2110]],
    ['anisole, on both sides of its O', 'C C C C C C O C', '0=1 1-2 2=3 3-4 4=5 5-0 0-6 6-7', 'C–O stretch', [1245, 1040]],
  ]) equal(at(make(a, b), kind), want, what);
  const both = irBands(make('C C C C C C O C', '0=1 1-2 2=3 3-4 4=5 5-0 0-6 6-7')).filter((b) => b.name === 'C–O stretch');
  equal(both.map((b) => b.bonds.length), [1, 1]);
  ok(both[0].bonds[0] !== both[1].bonds[0], 'a bond each');
});

await test('infrared: what shifts no charge gives no band', () => {
  equal([at(example('Ethene'), 'C=C stretch'), at(example('Ethyne'), 'C≡C stretch'), at(example('(E)-2-Butene'), 'C=C stretch')], [[], [], []]);
  equal([at(example('(Z)-2-Butene'), 'C=C stretch'), at(make('C C C', '0#1 1-2'), 'C≡C stretch')], [[1650], [2120]]);
  equal([at(example('Benzene'), 'C=C stretch'), at(example('Toluene'), 'C=C stretch')], [[1495], [1600, 1495]]);
  const n2 = make('N N', '0#1');
  equal(irBands(n2).length, 0);
  ok(/straight through/.test(irNone(n2, [])) && /Without a bond/.test(irNone(make('Na+'), [])), 'and the reason is told');
  const sf6 = example('Sulfur hexafluoride');
  equal([irBands(sf6).length, irMissing(sf6, [])], [0, ['S–F']]);
  ok(/nothing on the bonds/.test(irNone(sf6, [])));
});

await test('infrared: the H on a double bond and round a ring', () => {
  const ring = (...on) => make(`C C C C C C${' C'.repeat(on.length)}`, `0=1 1-2 2=3 3-4 4=5 5-0${on.map((k, n) => ` ${k}-${6 + n}`).join('')}`);
  equal([[], [0], [0, 1], [0, 2], [0, 3], [0, 2, 4]].map((on) => at(ring(...on), '=C–H bend')), [[674], [750], [750], [780], [825], [870]]);
  equal(['Ethene', '(Z)-2-Butene', '(E)-2-Butene', '(R)-Limonene'].map((n) => at(example(n), '=C–H bend')), [[949], [700], [965], [890, 815]]);
});

await test('infrared: the pure compound and a dilute solution', () => {
  const say = (name, dilute) => irBands(example(name), { dilute }).filter((b) => b.name === 'O–H stretch').map((b) => [b.at, b.shape]);
  equal([say('Ethanol', false), say('Ethanol', true)], [[[3340, 'broad']], [[3620, 'sharp']]]);
  equal([say('Acetic acid', true), say('Acetic acid dimer', true)], [[[3530, 'sharp']], [[3000, 'broad']]], 'the pair keeps its hydrogen bonds');
  equal(say('Salicylic acid', true), [[3530, 'sharp'], [3400, 'broad']], 'and so does an O–H bonded within the molecule');
  // the same bonds in another shape: the answer is not the kept one
  const m = example('Salicylic acid'), bonded = () => irBands(m, { dilute: true }).filter((b) => b.shape === 'broad' && b.name === 'O–H stretch').length, before = bonded();
  const phenol = m.atoms.find((a) => a.el === 8 && a.bonds.length === 2 && hydrogens(a).length && a.bonds.some((b) => [b.a, b.b].some((c) => c.el === 6 && c.bonds.every((x) => x.a.el !== 8 && x.b.el !== 8 || x === b))));
  hydrogens(phenol)[0].p = [50, 50, 50];
  equal([before, bonded()], [1, 0]);
});

await test('infrared: the atoms and bonds of each band', () => {
  const aspirin = example('Aspirin');
  equal([1765, 1690, 1600, 3000, 750].map((n) => [symbols(find(aspirin, n)), find(aspirin, n).bonds.length]), [['C O', 1], ['C O', 1], ['C C C C C C', 6], ['H O', 1], ['C C C C C C H H H H', 4]]);
  ok(find(aspirin, 1765).atoms[0] !== find(aspirin, 1690).atoms[0], 'the ester and the acid are apart');
  equal([symbols(find(example('Acetonitrile'), 2250)), find(example('Acetone'), 2960).count, symbols(find(example('Ethanol'), 1050))], ['C N', 2, 'C O']);
  for (const e of examples) {
    const m = example(e.name);
    for (const dilute of [false, true]) {
      const list = irBands(m, { dilute });
      equal(new Set(list.map((b) => b.key)).size, list.length, `${e.name}: each band once`);
      for (const b of list) {
        const what = `${e.name}, ${b.key}`;
        ok(b.atoms.length > 1 && b.bonds.length && b.atoms.every((a) => m.atoms.includes(a)) && b.bonds.every((x) => m.bonds.includes(x) && b.atoms.includes(x.a) && b.atoms.includes(x.b)), what);
        ok(b.from > b.to && b.from <= FROM && b.to >= TO && b.peaks.every((p) => p <= b.from && p >= b.to), `${what}: its dips lie in its range`);
        ok(['strong', 'medium', 'weak'].includes(b.strength) && ['sharp', 'broad'].includes(b.shape) && b.width > 0, what);
      }
      ok(list.every((b, k) => !k || b.at <= list[k - 1].at), `${e.name}: from high to low`);
    }
  }
});

await test('infrared: the curve dips where the bands are', () => {
  for (const name of ['Ethanol', 'Aspirin', 'Acetonitrile', 'Benzene']) {
    const list = irBands(example(name));
    for (let v = TO; v <= FROM; v += 7) { const t = transmittance(list, v); ok(t > 0 && t < 1, name); }
  }
  const acetone = irBands(example('Acetone')), ethanol = irBands(example('Ethanol'));
  ok(transmittance(acetone, 1715) < 0.15 && transmittance(acetone, 1900) > 0.9 && transmittance(acetone, 3400) > 0.9);
  ok(transmittance(ethanol, 3340) < 0.15 && transmittance(ethanol, 3240) < 0.6 && transmittance(ethanol, 3900) > 0.85, 'a broad O–H');
  near(transmittance([], 1000), 0.966, 0.001);
});

await test('infrared: the drawing', () => {
  const read = (text) => { const doc = new DOMParser().parseFromString(text, 'image/svg+xml'); ok(!doc.querySelector('parsererror'), 'it is XML'); return doc.documentElement; };
  for (const name of ['Aspirin', 'Ethanol', 'Acetone', 'Acetonitrile', 'Benzene', 'Capsaicin']) {
    const list = irBands(example(name)), file = irSvg(list, { title: name }), svg = read(file);
    ok(!/var\(|NaN|undefined/.test(file), name);
    equal(svg.querySelector('title').textContent, `${name}: estimated infrared spectrum`);
    equal(svg.querySelectorAll('.row').length, list.length, `${name}: every band is listed`);
    equal(svg.querySelectorAll('.dip').length, new Set(list.flatMap((b) => b.peaks)).size, `${name}: every dip has its number`);
    const places = [...svg.querySelectorAll('.dip')].map((t) => +/translate\(([\d.]+)/.exec(t.getAttribute('transform'))[1]);
    ok(places.every((x, k) => x < 960 && x > 60 && (!k || x - places[k - 1] > 12)), `${name}: the numbers stand apart: ${places}`);
    const line = svg.querySelector('.curve').getAttribute('d').slice(1).split('L').map((p) => p.split(' ').map(Number));
    ok(line.every(([x, y], k) => (!k || x >= line[k - 1][0]) && y >= 100 && y <= 370), `${name}: the curve goes from left to right inside the frame`);
    const page = read(irSvg(list, { page: true, width: 330, height: 130, on: list[1].key }));
    equal([page.querySelectorAll('.band').length, page.querySelectorAll('.lit').length], [list.length, 1]);
    const { zones, x } = layIr(list, { width: 330, height: 130 });
    ok(zones.every((z, k) => z.length && z.some(([a, b]) => list[k].peaks.some((p) => x(p) >= a - 0.01 && x(p) <= b + 0.01))), `${name}: every band can be pressed at a dip`);
    const all = zones.flat().sort((p, q) => p[0] - q[0]);
    ok(all.every((z, k) => !k || z[0] >= all[k - 1][1] - 0.01), 'and no two in the same place');
  }
  const { x } = layIr([], { width: 500, height: 100 });
  ok(x(4000) < x(3000) && x(3000) < x(2000) && x(2000) < x(400), 'high wavenumbers to the left');
  ok(/a &lt;b&gt;/.test(irSvg([], { title: 'a <b>' })));
});
