// The 2D formula: what is written out and what is left to the corners, that nothing lies on anything else, and that the
// wedges say what the 3D shape says. For that the drawing is read back, as a drawing from elsewhere is.
import { test, ok, equal, near, note } from './harness.js';
import { Molecule, hydrogens, neighbours, other } from '../src/molecule.js';
import { wantedHydrogens } from '../src/chem.js';
import { fromCentre, fromDrawing } from '../src/builder.js';
import { EXAMPLES } from '../src/library.js';
import { stereoLabels } from '../src/stereo.js';
import { depict, skeletalSvg, centresOf, MOST } from '../src/skeletal.js';
import { Z, EL } from '../src/periodic.js';
import * as V from '../src/vec.js';

const all = EXAMPLES.flatMap((s) => s.items), build = (e) => (e.data ? Molecule.fromJSON(e.data) : fromCentre(...e.build));
const example = (name) => build(all.find((x) => x.name === name));
const parse = (text) => { const doc = new DOMParser().parseFromString(text, 'image/svg+xml'); ok(!doc.querySelector('parsererror'), 'not valid XML'); return doc; };
/** The words in the drawing, in order of the alphabet. */
const words = (mol) => [...parse(skeletalSvg(mol)).querySelectorAll('text')].map((t) => t.textContent).sort().join(' ');
const count = (mol, sel) => parse(skeletalSvg(mol)).querySelectorAll(sel).length;
/** As in groups.test.js: a molecule without a shape. */
const make = (atoms, bonds = '') => {
  const m = new Molecule();
  for (const t of atoms.split(' ')) { const [, sym, q] = /^([A-Z][a-z]?)([+-]?)$/.exec(t); m.addAtom(Z[sym], [m.atoms.length, 0, 0], { '+': 1, '-': -1 }[q] || 0); }
  for (const t of bonds.split(' ').filter(Boolean)) { const [, a, k, b] = /^(\d+)([-=#])(\d+)$/.exec(t); m.addBond(m.atoms[a], m.atoms[b], { '-': 1, '=': 2, '#': 3 }[k]); }
  for (const a of [...m.atoms]) for (let k = wantedHydrogens(a) - hydrogens(a).length; k > 0; k--) m.addBond(a, m.addAtom(1, [a.i, 1, k]));
  return m;
};
/** The hand of the neighbours, above or below zero. */
const hand = (a, list) => { const o = list.length === 4 ? list[3].p : a.p, [x, y, z] = list.map((n) => V.sub(n.p, o)); return Math.sign(V.dot(V.cross(x, y), z)); };
/** Reads the drawing of a molecule as a flat file is read. What is wrong with it, or ''. */
function readBack(mol) {
  const { places, bonds, wedges, notes } = depict(mol), back = new Molecule(), to = new Map();
  for (const [a, p] of places) to.set(a, back.addAtom(a.el, [p[0] * 1.4, p[1] * 1.4, 0], a.q));
  const drawn = [];
  for (const b of bonds) {
    back.addBond(to.get(b.a), to.get(b.b), b.order);
    const w = wedges.get(b);
    if (w) drawn.push([to.get(w.from), to.get(other(b, w.from)), w.up]);
  }
  fromDrawing(back, drawn, true);
  const wrong = [], was = stereoLabels(mol), is = stereoLabels(back);
  if (back.atoms.length !== mol.atoms.length) wrong.push('other hydrogens');
  for (const a of centresOf(mol)) {
    const list = neighbours(a).filter((x) => places.has(x));
    if (hand(a, list) !== hand(to.get(a), list.map((x) => to.get(x)))) wrong.push(`the hand of ${EL[a.el].sym}${a.i}`);
    if (was.get(a) !== is.get(to.get(a))) wrong.push(`${was.get(a)} became ${is.get(to.get(a))}`);
  }
  for (const b of bonds) if (!notes.has(b) && was.get(b) !== is.get(back.bondBetween(to.get(b.a), to.get(b.b)))) wrong.push(`${was.get(b)} at a double bond`);
  return wrong.join(', ');
}

await test('2D formula: what is written, and what is a corner', () => {
  const want = {
    Methane: 'CH4', Water: 'H2O', Ammonia: 'NH3', Ammonium: 'NH4+', Hydronium: 'H3O+', Ethane: 'CH3 CH3', Ethene: 'CH2 CH2', Ethyne: 'CH CH', Methylamine: 'CH3 NH2',
    Butane: '', Cyclohexane: '', Benzene: '', Toluene: '', Ethanol: 'OH', 'Carbon dioxide': 'C O O', 'Acetic acid': 'O OH', Pyridine: 'N', Carbonate: 'O O− O−',
    Aspirin: 'O O O OH', Paracetamol: 'NH O OH', Caffeine: 'N N N N O O', 'L-Alanine': 'NH2 O OH', 'L-Cysteine': 'NH2 O OH SH',
  };
  // a hydrogen to the left of its atom or over it is a text of its own: H2 N
  const tidy = (t) => t.split(' ').filter(Boolean).sort().join(' ');
  for (const [name, w] of Object.entries(want)) {
    const { places, hs } = depict(example(name)), got = words(example(name));
    const letters = (s) => [...s.replace(/ /g, '')].sort().join('');
    equal(letters(got), letters(w), `${name} (${tidy(got)}, ${places.size} atoms, ${[...hs.values()]})`);
  }
  equal(words(make('N+ H H H C C O O-', '0-1 0-2 0-3 0-4 4-5 5=6 5-7')).replace(/ /g, '').split('').sort().join(''), '+3HNOO−', 'glycine as a zwitterion');
});

await test('2D formula: what must be written although it is carbon', () => {
  const m = example('Butane');
  const c = m.atoms.find((a) => a.el === 6);
  m.removeAtom(hydrogens(c)[0]);
  ok(/C•/.test(words(m)) && /H/.test(words(m)), `a radical shows itself: ${words(m)}`);
  equal(words(make('C C C C C', '0-1 1=2 2=3 3-4')), 'C', 'the middle of an allene');
  equal(words(make('C C+ C C', '0-1 1-2 1-3')), '+ C', 'a cation, its charge over it');
  equal(words(make('H H', '0-1')), 'H H', 'hydrogen');
  equal(words(make('Na+ Cl-')), 'Cl− Na+', 'a salt');
});

await test('2D formula: bonds', () => {
  equal(count(example('Benzene'), 'path'), 9, 'benzene: six bonds and three second strokes');
  equal(count(example('Cyclohexane'), 'path'), 6, 'cyclohexane');
  equal(count(example('Acetonitrile'), 'path'), 4, 'a triple bond and a single one');
  // the second strokes of benzene are inside the ring
  const { places } = depict(example('Benzene')), pts = [...places.values()], c = [0, 1].map((k) => pts.reduce((s, p) => s + p[k], 0) / 6);
  for (const p of pts) near(Math.hypot(p[0] - c[0], p[1] - c[1]), 1, 1e-6, 'a regular hexagon');
  const strokes = [...parse(skeletalSvg(example('Benzene'))).querySelectorAll('path')].map((p) => p.getAttribute('d').match(/-?[\d.]+/g).map(Number)).map(([a, b, x, y]) => Math.hypot((a + x) / 2 - c[0] * 40, (b + y) / 2 + c[1] * 40));
  equal([strokes.filter((r) => r > 34).length, strokes.filter((r) => r < 30).length], [6, 3], 'on the ring and inside it');
});

await test('2D formula: the wedge of alanine', () => {
  for (const [name, up, down] of [['L-Alanine', 1, 0], ['D-Alanine', 0, 1]]) {
    const { wedges, places } = depict(example(name)), [[bond, w]] = wedges, n = other(bond, w.from);
    equal([wedges.size, n.el, count(example(name), '.wedge'), count(example(name), '.hash')], [1, 7, up, down], name);
    // L: with the N towards the eye the way N, COOH, CH3 runs anticlockwise (S)
    const near4 = neighbours(w.from), acid = near4.find((x) => x.el === 6 && x.bonds.some((b) => b.order === 2)), methyl = near4.find((x) => x.el === 6 && x !== acid);
    const at = (a) => V.sub([...places.get(a), 0], [...places.get(w.from), 0]), runs = V.cross(at(acid), at(methyl))[2];
    ok((runs > 0) === (w.up === (name === 'L-Alanine')), `${name}: read by hand`);
  }
});

await test('2D formula: read back, every example has its R, S, E and Z', () => {
  for (const e of all) equal(readBack(build(e)), '', e.name);
});

await test('2D formula: cis and trans without R and S', () => {
  const ring = make('C C C C C C C C', '0-1 1-2 2-3 3-4 4-5 5-0 0-6 3-7');
  const shape = (cis) => {
    const m = ring.clone(), up = [0.25, -0.25, 0.25, -0.25, 0.25, -0.25];
    for (let k = 0; k < 6; k++) m.atoms[k].p = [1.45 * Math.cos(k * Math.PI / 3), 1.45 * Math.sin(k * Math.PI / 3), up[k]];
    for (const a of m.atoms.slice(0, 6)) {
      const out = neighbours(a).filter((x) => x.i > 5), outward = V.norm([a.p[0], a.p[1], 0]);
      const first = out.find((x) => x.el === 6) || out[0], second = out.find((x) => x !== first), side = a.i === 3 && !cis ? -1 : 1;
      first.p = V.add(a.p, V.add(V.scale(outward, 0.8), [0, 0, side])); second.p = V.add(a.p, V.add(V.scale(outward, 0.8), [0, 0, -side]));
    }
    return m;
  };
  for (const cis of [true, false]) {
    const m = shape(cis), ups = [...depict(m).wedges.values()].map((w) => w.up);
    equal([stereoLabels(m).size, ups.length, ups[0] === ups[1]], [0, 2, cis], cis ? 'cis' : 'trans');
  }
  equal(depict(make('C C C C C C C', '0-1 1-2 2-3 3-4 4-5 5-0 0-6')).wedges.size, 0, 'methylcyclohexane has none');
});

await test('2D formula: nothing lies on anything else', () => {
  for (const e of all) {
    const { places, bonds } = depict(build(e)), list = [...places];
    for (const b of bonds) { const p = places.get(b.a), q = places.get(b.b), l = Math.hypot(p[0] - q[0], p[1] - q[1]); ok(l > 0.65 && l < 1.1, `${e.name}: a bond is ${l.toFixed(2)} long`); }
    list.forEach(([a, p], i) => { for (const [b, q] of list.slice(0, i)) ok(Math.hypot(p[0] - q[0], p[1] - q[1]) > 0.55, `${e.name}: ${EL[a.el].sym}${a.i} on ${EL[b.el].sym}${b.i}`); });
    const cross = (o, a, b) => (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0]);
    bonds.forEach((b, i) => { for (const c of bonds.slice(0, i)) {
      if ([c.a, c.b].some((x) => x === b.a || x === b.b)) continue;
      const [p, q, r, s] = [b.a, b.b, c.a, c.b].map((a) => places.get(a));
      ok(!(cross(p, q, r) * cross(p, q, s) < -1e-9 && cross(r, s, p) * cross(r, s, q) < -1e-9), `${e.name}: two bonds cross`);
    } });
  }
});

await test('2D formula: the file stands on its own, and the page has its colours', () => {
  const file = skeletalSvg(example('Aspirin'), { title: 'A<b> & "c"\u0001' }), page = skeletalSvg(example('Aspirin'), { page: true });
  equal(parse(file).querySelector('title').textContent, 'A<b> & "c": skeletal formula', 'the title');
  ok(!file.includes('var(') && file.includes('fill="#ffffff"') && file.startsWith('<svg xmlns="http://www.w3.org/2000/svg"'), 'on white, without the page');
  ok(page.includes('var(--ink)') && page.includes('var(--atom-o)') && !page.includes('<rect'), 'as the page is');
});

await test('2D formula: large and odd molecules', () => {
  const chain = (n) => make(Array(n).fill('C').join(' '), Array.from({ length: n - 1 }, (_, i) => `${i}-${i + 1}`).join(' '));
  const t = performance.now();
  depict(chain(MOST));
  const took = performance.now() - t;
  note(`2D formula of ${MOST} atoms in a row: ${took.toFixed(0)} ms`);
  ok(took < 3000, `the largest takes ${took.toFixed(0)} ms`);
  let said = '';
  try { depict(chain(MOST + 1)); } catch (e) { said = e.message; }
  ok(said.startsWith('Too large for a 2D formula'), said);
  parse(skeletalSvg(make('C C C C C C C C', '0-1 1-2 2-3 3-0 4-5 5-6 6-7 7-4 0-4 1-5 2-6 3-7')));      // cubane, all in a row to begin with
  parse(skeletalSvg(make('C C C C C C C', '0-1 1-2 2-3 3-4 4-5 5-0 0-6 6-3')));                          // norbornane
  equal(parse(skeletalSvg(make('O O O O O'))).querySelectorAll('text').length, 10, 'five waters');
});

await test('2D formula: three double bonds in a row keep their cis and trans, and charges stand clear of the bonds', () => {
  for (const cis of [true, false]) {
    const m = make('C C C C C C', '0-1 1=2 2=3 3=4 4-5'), xs = [-0.8, 0, 1.3, 2.6, 3.9, 4.7];
    m.atoms.slice(0, 6).forEach((a, i) => { a.p = [xs[i], i === 0 ? 1.2 : i === 5 ? (cis ? 1.2 : -1.2) : 0, 0]; });
    const { places } = depict(m), [a, b, , , e, f] = m.atoms.map((x) => places.get(x)), side = (p) => Math.sign((e[0] - b[0]) * (p[1] - b[1]) - (e[1] - b[1]) * (p[0] - b[0]));
    equal(side(a) === side(f), cis, cis ? 'cis' : 'trans');
  }
  // C≡O with a minus on C: at the far side of the C, not over the bond
  const doc = parse(skeletalSvg(make('C- O+', '0#1'))), x = (t) => +[...doc.querySelectorAll('text')].find((e) => e.textContent.includes(t)).getAttribute('x');
  ok(x('−') < x('C'), 'the minus is over the bond');
  let said = '';
  try { skeletalSvg(new Molecule()); } catch (e) { said = e.message; }
  equal(said, 'There is nothing to draw');
});

// ---- what the review found
const cisIn = (mol, i, j, k, l) => { const { places } = depict(mol), [a, b, c, d] = [i, j, k, l].map((n) => places.get(mol.atoms[n])), side = (p) => Math.sign((c[0] - b[0]) * (p[1] - b[1]) - (c[1] - b[1]) * (p[0] - b[0])); return side(a) === side(d); };
/** Puts the four neighbours of atom i in a tetrahedron around it. */
const tetra = (m, i) => { const a = m.atoms[i]; neighbours(a).forEach((x, k) => { x.p = V.add(a.p, [[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]][k]); }); };

await test('2D formula: a large ring with a double bond and something on it', () => {
  const m = make('C C C C C C C C C', '0-8 0=1 1-2 2-3 3-4 4-5 5-6 6-7 7-0');
  m.atoms.forEach((a, i) => { a.p = i < 8 ? [1.9 * Math.cos(i * Math.PI / 4), 1.9 * Math.sin(i * Math.PI / 4), 0] : [3.4, 0, i]; });
  equal([depict(m).places.size, depict(m).notes.size], [9, 0]);
  const n = 320, big = make(Array(n).fill('C').join(' '), Array.from({ length: n }, (_, i) => `${i}${i ? '-' : '='}${(i + 1) % n}`).join(' ')), r = 0.75 / Math.sin(Math.PI / n);
  big.atoms.slice(0, n).forEach((a, i) => { a.p = [r * Math.cos(i * 2 * Math.PI / n), r * Math.sin(i * 2 * Math.PI / n), 0]; });
  big.atoms[0].p = V.scale(big.atoms[0].p, 1.03); big.atoms[1].p = V.scale(big.atoms[1].p, 0.97);
  const t = performance.now(), { notes } = depict(big), took = performance.now() - t;
  note(`2D formula of a ring of ${n} with a trans double bond: ${took.toFixed(0)} ms, ${notes.size} in words`);
  ok(took < 4000, `it takes ${took.toFixed(0)} ms`);
});

await test('2D formula: crowded groups do not turn a Z into an E', () => {
  const m = make('C C C C C C C C C C', '0-1 1-2 1-3 1-4 4=5 5-6 6-7 6-8 6-9');
  [[0, 0], [0, 0], [0, 0], [0, 0], [1.3, 0], [2.6, 0], [3.4, 1.3], [0, 0], [0, 0], [0, 0]].forEach((p, i) => { m.atoms[i].p = [...p, 0]; });
  m.atoms[1].p = [0.5, 1.3, 0];
  ok(cisIn(m, 1, 4, 5, 6), 'drawn as E');
});

await test('2D formula: a phosphine with a hydrogen shows its hand', () => {
  const m = make('C P C C', '0-1 1-2 2-3'), p = m.atoms[1];
  p.p = [0, 0, 0];
  neighbours(p).forEach((x, k) => { x.p = [1.5 * Math.cos(k * 2.09), 1.5 * Math.sin(k * 2.09), -0.8]; });
  const was = [...depict(m).wedges.values()].map((w) => w.up);
  for (const a of m.atoms) a.p[0] *= -1;
  equal([was.length, [...depict(m).wedges.values()].map((w) => w.up)], [1, [!was[0]]]);
});

await test('2D formula: the middle between two centres', () => {
  // pentane-2,3,4-triol: O on 1, 2 and 3 of C0–C1–C2–C3–C4; heptane-2,4,6-triol with CH2 between
  for (const [atoms, bonds, ends, middle] of [['C C C C C O O O', '0-1 1-2 2-3 3-4 1-5 2-6 3-7', [1, 3], 2], ['C C C C C C C O O O', '0-1 1-2 2-3 3-4 4-5 5-6 1-7 3-8 5-9', [1, 5], 3]]) {
    const seen = {};
    for (const flip of [false, true]) {
      const m = make(atoms, bonds);
      m.atoms.forEach((a, i) => { if (a.el !== 1) a.p = [i * 1.3, i % 2, 0]; });
      // on each centre the O towards the eye and the H away from it, or the other way round
      for (const i of [...ends, middle]) for (const x of neighbours(m.atoms[i])) if (x.el !== 6) x.p = V.add(m.atoms[i].p, [0, i % 2 ? 0.7 : -0.7, (x.el === 8) === (flip && i === ends[1]) ? -1 : 1]);
      seen[centresOf(m).has(m.atoms[middle])] = true;
    }
    equal(Object.keys(seen).sort(), ['false', 'true'], `${atoms.length > 16 ? 'heptane' : 'pentane'}: a centre in one of the two forms only`);
  }
});

await test('2D formula: cisplatin and transplatin, and a phosphate that has no hand', () => {
  const square = (order) => { const m = make('Pt Cl Cl N N', '0-1 0-2 0-3 0-4'); m.atoms[0].p = [0, 0, 0]; order.forEach((i, k) => { m.atoms[i].p = [2 * Math.cos(k * Math.PI / 2), 2 * Math.sin(k * Math.PI / 2), 0]; }); return m; };
  for (const [order, apart] of [[[1, 2, 3, 4], Math.SQRT2], [[1, 3, 2, 4], 2]]) {
    const m = square(order), { places } = depict(m), [p, q] = [1, 2].map((i) => places.get(m.atoms[i]));
    near(Math.hypot(p[0] - q[0], p[1] - q[1]), apart, 0.01, order.join());
  }
  const p = make('C O P O O- O C C', '0-1 1-2 2=3 2-4 2-5 5-6 6-7');
  tetra(p, 2);
  equal(centresOf(p).size, 0, 'methyl ethyl phosphate');
});
