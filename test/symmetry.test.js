// Point groups and their elements: of the examples, of shapes made from each group's own operations, and of shapes a little off.
import { test, ok, equal, near } from './harness.js';
import { Molecule, neighbours } from '../src/molecule.js';
import { symmetry, symmetryWords, kindWords, TOLERANCE } from '../src/symmetry.js';
import { polarity } from '../src/chem.js';
import { Scene, symmetryShapes } from '../src/view.js';
import { ForceField } from '../src/forcefield.js';
import { fromCentre } from '../src/builder.js';
import { EXAMPLES } from '../src/library.js';
import * as V from '../src/vec.js';

const all = EXAMPLES.flatMap((s) => s.items);
const make = (e) => (e.data ? Molecule.fromJSON(e.data) : fromCentre(...e.build));
const example = (name) => make(all.find((x) => x.name === name));
const settled = (m) => { const ff = new ForceField(m); ff.minimize(12000); ff.sync(); return m; };
const kinds = (m) => symmetry(m).kinds.map((k) => k.key + (k.count > 1 ? `×${k.count === Infinity ? '∞' : k.count}` : '')).join(' ');
const raw = (atoms) => { const m = new Molecule(); for (const [el, ...p] of atoms) m.addAtom(el, p); return m; };

// operations as functions of a point
const Z = [0, 0, 1], X = [1, 0, 0], D = V.norm([1, 1, 1]);
const C = (n, axis = Z) => (p) => V.rotate(p, axis, 2 * Math.PI / n);
const mirror = (normal) => (p) => V.addScaled(p, normal, -2 * V.dot(p, normal));
const S = (n, axis = Z) => (p) => mirror(axis)(C(n, axis)(p));
const inversion = (p) => V.scale(p, -1);
/** Where a group takes a point, from a few operations that make it up. */
const orbit = (p, ops) => {
  const out = [p];
  for (const q of out) for (const op of ops) { const r = op(q); if (!out.some((x) => V.dist(x, r) < 1e-6)) out.push(r); }
  return out;
};
/** Four sorts of atoms in general places, so that the shape has this symmetry and no more. It is turned and moved off the axes. */
const shape = (ops, off = 0) => raw([[6, [1.9, 0.7, 0.8]], [8, [2.6, 1.814, 1.45]], [7, [1.1, 2.9, -0.7]], [9, [3.7, 0.9, 2.2]]].flatMap(([el, p]) => orbit(V.scale(p, 5), ops).map((q, i) => {
  const r = V.rotate(q, V.norm([0.3, -0.8, 0.5]), 1.1);
  return [el, ...r.map((x, k) => x + 3 - k + off * Math.sin(7.3 * i + 2.1 * k + el))];
})));
const PHI = (1 + Math.sqrt(5)) / 2, FIVE = V.norm([0, 1, PHI]);
const GROUPS = { C1: [], Cs: [mirror(Z)], Ci: [inversion], S4: [S(4)], S6: [S(6)], S8: [S(8)],
  T: [C(2), C(3, D)], Th: [C(2), C(3, D), inversion], Td: [S(4), C(3, D)], O: [C(4), C(3, D)], Oh: [C(4), C(3, D), inversion],
  I: [C(5, FIVE), C(3, D)], Ih: [C(5, FIVE), C(3, D), inversion] };
for (const n of [2, 3, 4, 5, 6, 8]) {
  Object.assign(GROUPS, { [`C${n}`]: [C(n)], [`C${n}v`]: [C(n), mirror(X)], [`C${n}h`]: [C(n), mirror(Z)],
    [`D${n}`]: [C(n), C(2, X)], [`D${n}h`]: [C(n), C(2, X), mirror(Z)], [`D${n}d`]: [S(2 * n), C(2, X)] });
}

await test('symmetry: every point group is told from a shape made with its operations', () => {
  equal(Object.entries(GROUPS).map(([name, ops]) => [name, symmetry(shape(ops)).name]).filter(([a, b]) => a !== b), []);
  equal(symmetry(raw([[2, 1, 2, 3]])).name, 'Kh', 'a single atom');
  equal(symmetry(new Molecule()), null, 'an empty table');
  equal(symmetry(raw([[6, 0, 0, 0], [6, 0, 0, 0], [6, 0, 0, 0], [1, 0, 0.2, 0], [1, 0.2, 0, 0]])).name, 'C1', 'atoms on top of each other');
});

await test('symmetry: also when the atoms are a little off, and then the elements stand at exact angles', () => {
  for (const [name, ops] of Object.entries(GROUPS)) if (!/^[SI]|8/.test(name)) equal(symmetry(shape(ops, 0.006)).name, name, 'off');
  const { kinds: [c4] } = symmetry(shape(GROUPS.Oh, 0.006));
  equal([c4.key, c4.count], ['C4', 3]);
  for (let i = 0; i < 3; i++) near(V.dot(c4.items[i].dir, c4.items[(i + 1) % 3].dir), 0, 1e-4, 'right angles');
});

await test('symmetry: the elements really leave the shape as it is', () => {
  for (const e of all) {
    const m = settled(make(e)), found = symmetry(m);
    // the O atoms of nitrate and its like count as alike, though they are drawn with bonds of different length
    const give = ['Nitrate', 'Carbonate', 'Sulfate', 'Phosphate'].includes(e.name) ? 0.2 : TOLERANCE * 1.5;
    for (const k of found.kinds) for (const { dir } of k.items) {
      const op = { axis: C(k.sub === '∞' ? 7 : +k.sub, dir), plane: dir && mirror(dir), centre: inversion, improper: S(+k.sub, dir) }[k.what];
      for (const a of m.atoms) {
        const p = V.add(found.middle, op(V.sub(a.p, found.middle)));
        ok(m.atoms.some((b) => b.el === a.el && V.dist(b.p, p) < give), `${e.name}: ${k.key} moves ${a.el} ${a.i} off`);
      }
    }
  }
});

await test('symmetry: the point groups that textbooks give', () => {
  for (const [name, group, elements] of [['Water', 'C2v', 'C2 σv×2'], ['Ammonia', 'C3v', 'C3 σv×3'], ['Methane', 'Td', 'C3×4 C2×3 σd×6 S4×3'],
    ['Benzene', 'D6h', 'C6 C2×6 σh σv×3 σd×3 i S6'], ['Carbon dioxide', 'D∞h', 'C∞ C2×∞ σh σv×∞ i'], ['Boron trifluoride', 'D3h', 'C3 C2×3 σh σv×3 S3'],
    ['Sulfur hexafluoride', 'Oh', 'C4×3 C3×4 C2×6 σh×3 σd×6 i S4×3 S6×4'], ['Xenon tetrafluoride', 'D4h', 'C4 C2×4 σh σv×2 σd×2 i S4'], ['Phosphorus pentachloride', 'D3h'],
    ['Sulfur tetrafluoride', 'C2v'], ['Chlorine trifluoride', 'C2v'], ['Bromine pentafluoride', 'C4v'], ['Iodine heptafluoride', 'D5h'], ['Ethene', 'D2h', 'C2×3 σ×3 i'], ['Ethyne', 'D∞h'],
    ['Ethane', 'D3d', 'C3 C2×3 σd×3 i S6'], ['Cyclohexane', 'D3d'], ['Butane', 'C2h', 'C2 σh i'], ['(E)-2-Butene', 'C2h'], ['(Z)-2-Butene', 'C2v'], ['Naphthalene', 'D2h'], ['Chloroform', 'C3v'],
    ['trans-1,2-Dimethylcyclohexane', 'C2'], ['Phenol', 'Cs', 'σ'], ['L-Alanine', 'C1', '']]) {
    const m = settled(example(name));
    equal(symmetry(m).name, group, name);
    if (elements != null) equal(kinds(m), elements, name);
  }
  for (const [name, group] of [['Nitrate', 'D3h'], ['Carbonate', 'D3h'], ['Sulfate', 'Td'], ['Phosphate', 'Td']]) equal(symmetry(settled(example(name))).name, group, `${name}: its O atoms are alike`);
  // trans-1,2-dichloroethene, and hydrogen cyanide, whose ends differ
  const trans = raw([[6, 0.66, 0, 0], [6, -0.66, 0, 0], [17, 1.5, 1.5, 0], [17, -1.5, -1.5, 0], [1, 1.2, -0.94, 0], [1, -1.2, 0.94, 0]]);
  equal([symmetry(trans).name, kinds(trans)], ['C2h', 'C2 σh i']);
  equal(symmetry(raw([[1, 0, 0, 0], [6, 1.07, 0, 0], [7, 2.22, 0, 0]])).name, 'C∞v');
  const [axis, plane] = symmetry(example('Water')).kinds, water = example('Water'), o = water.atoms.find((a) => a.el === 8);
  near(Math.abs(V.dot(axis.items[0].dir, V.norm(V.sub(o.p, symmetry(water).middle)))), 1, 1e-3, 'the axis goes through O');
  for (const { dir } of plane.items) near(V.dot(dir, axis.items[0].dir), 0, 1e-6, 'and lies in both planes');
});

await test('symmetry: near the limits', () => {
  equal(symmetry(raw([[8, 1.16, 0, 0], [8, -1.16, 0, 0], [6, 0, 0.08, 0]])).name, 'C2v', 'CO2 bent by more than the tolerance');
  equal(symmetry(raw([[7, 0.7, 0.45, 0.025], [8, -0.7, 0.45, -0.025], [6, 6, 0, 0], [6, -6, 0, 0]])).name, 'Cs', 'two atoms near the middle that are off, and two far out');
  const m = settled(example('Nitrate')), n = m.atoms.find((a) => a.el === 7), b = n.bonds.find((x) => x.order === 1), o = b.a === n ? b.b : b.a;
  o.p = V.lerp(n.p, o.p, 1.3);
  equal(symmetry(m).name, 'C2v', 'nitrate with one bond pulled out');
  const ring = (k) => raw(Array.from({ length: k }, (_, i) => [6, 0.22 * k * Math.cos(2 * Math.PI * i / k), 0.22 * k * Math.sin(2 * Math.PI * i / k), 0]));
  for (const k of [61, 72, 130]) equal([symmetry(ring(k)).name, symmetry(ring(k)).kinds.at(-1).key], [`D${k}h`, `S${k}`], 'a large ring');
  const square = raw([[6, 1, 0, 0], [6, -1, 0, 0], [6, 0, 1, 0], [6, 0, -1, 0], [8, 1.5, 1.5, 0], [8, 1.5, -1.5, 0], [8, -1.5, 1.5, 0], [8, -1.5, -1.5, 0]]);
  equal(kinds(square), 'C4 C2×4 σh σv×2 σd×2 i S4', 'as many atoms in each upright plane');
});

await test('symmetry: a tremor of the atoms does not change which axis is the second', () => {
  const m = settled(example('Benzene')), dirs = () => symmetry(m).kinds.flatMap((k) => k.items.map((x) => x.dir || [0, 0, 0])), before = dirs();
  for (let t = 1; t < 6; t++) {
    for (const a of m.atoms) a.p = a.p.map((x, k) => x + 1e-4 * Math.sin(97 * a.i + 31 * k + t));
    dirs().forEach((d, i) => ok(V.dist(d, before[i]) < 0.01, `element ${i}`));
  }
});

await test('symmetry: it follows the shape: turning ethane goes from D3d over D3 to D3h', () => {
  const m = example('Ethane'), [a, b] = m.atoms.filter((x) => x.el === 6), axis = V.norm(V.sub(b.p, a.p)), at = [];
  for (let k = 0; k < 3; k++) {
    at.push(symmetry(m).name);
    for (const h of neighbours(b)) if (h !== a) h.p = V.rotateAbout(h.p, b.p, axis, Math.PI / 6);
  }
  equal(at, ['D3d', 'D3', 'D3h']);
});

await test('symmetry: what it says of dipoles and of mirror images holds', () => {
  for (const e of all) {
    const m = settled(make(e)), one = m.pieces().length === 1 && !m.atoms.reduce((s, a) => s + a.q, 0), { is, so } = symmetryWords(symmetry(m), one);
    ok(is.length > 10 && !/undefined|NaN/.test(is + so), e.name);
    if (so.includes('cannot have a dipole')) equal(polarity(m).dir, null, e.name);
    for (const k of symmetry(m).kinds) { const w = kindWords(k, symmetry(m).group); ok(w.name && w.does && !/undefined|NaN/.test(w.name + w.does), `${e.name}: ${k.key}`); }
  }
  for (const [name, ops] of Object.entries(GROUPS)) {
    const { is, so } = symmetryWords(symmetry(shape(ops)), true);
    ok(!/undefined|NaN/.test(is + so), name);
    equal(so.includes('is chiral'), /^(C\d|D\d|T|O|I)$/.test(name), `${name}: chiral`);
    equal(so.includes('cannot have a dipole'), !/^(C1|Cs|C\dv?)$/.test(name), `${name}: no dipole`);
  }
});

await test('symmetry: a large molecule is quickly done with', () => {
  const m = shape(GROUPS.Ih), t0 = performance.now();
  equal([m.atoms.length, symmetry(m).name], [480, 'Ih']);
  ok(performance.now() - t0 < 1500, `${performance.now() - t0} ms`);
});

await test('symmetry: drawn as rods, sheets and a ball, only when asked for, and out past the atoms', () => {
  const m = example('Benzene'), found = symmetry(m), c = [0.5, 0.5, 0.5], theme = { edge: c, accent: c, pair: c, dot: c, dipole: c, hbond: c, axis: c, plane: c, centre: c };
  const list = found.kinds.filter((k) => k.what !== 'improper').flatMap((kind) => kind.items.map((item) => ({ kind, item })));
  const shapes = symmetryShapes(m, found, list, () => 0.6);
  equal([shapes.axes.length, shapes.planes.length, shapes.centre.kind.key, shapes.points.length], [7, 7, 'i', 7 * 4 + 7 * 2]);
  for (const { u, v, dir } of shapes.planes) for (const a of m.atoms) {
    const d = V.sub(a.p, found.middle);
    near(V.dot(u, dir), 0, 1e-6); near(V.dot(u, v), 0, 1e-6);
    ok(Math.abs(V.dot(d, V.norm(u))) < V.len(u) && Math.abs(V.dot(d, V.norm(v))) < V.len(v), 'the plane is as wide as the molecule');
  }
  for (const style of ['ball', 'fill', 'stick']) {
    const count = (symmetry) => { const s = new Scene().build(m, { style, hydrogens: true, theme, symmetry }); return [s.sheetCount, s.veilBallCount, s.rodCount]; };
    const off = count(null), on = count(shapes);
    equal([off[0], off[1], on[0], on[1], on[2] - off[2]], [0, 0, 7, 1, 7 + 7 * 4], style);
  }
});
