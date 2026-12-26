// The electrostatic surface: closed, around every atom, and red and blue where they should be.
import { test, ok, equal, near } from './harness.js';
import { Molecule } from '../src/molecule.js';
import { polarity } from '../src/chem.js';
import { surface, surfaceRadius, spacing, Skin, CORNER } from '../src/surface.js';
import { fromCentre } from '../src/builder.js';
import { EXAMPLES } from '../src/library.js';
import { EL } from '../src/periodic.js';
import * as V from '../src/vec.js';

const example = (name) => {
  const e = EXAMPLES.flatMap((s) => s.items).find((x) => x.name === name);
  return e.data ? Molecule.fromJSON(e.data) : fromCentre(...e.build);
};
const corners = (s) => Array.from({ length: s.data.length / CORNER }, (_, i) => {
  const d = s.data.subarray(i * CORNER, (i + 1) * CORNER);
  return { p: [...d.subarray(0, 3)], n: [...d.subarray(3, 6)], v: d[6] };
});
/** The colour straight out from an atom in a direction: that of the corner nearest to that ray. */
const beside = (list, from, dir) => list.reduce((best, c) => {
  const d = V.sub(c.p, from), along = V.dot(d, dir), off = along > 0 ? V.len(V.addScaled(d, dir, -along)) : Infinity;
  return off < best.off ? { off, v: c.v } : best;
}, { off: Infinity }).v;

await test('surface: closed, with its front outwards', () => {
  for (const name of ['Water', 'Benzene', 'Aspirin', 'Cholesterol']) for (const moving of [false, true]) {
    const s = surface(example(name), { moving }), edges = new Map();
    let volume = 0;
    const at = (i) => [...s.data.subarray(i * CORNER, i * CORNER + 3)];
    for (let i = 0; i < s.index.length; i += 3) {
      const t = [...s.index.subarray(i, i + 3)], [a, b, c] = t.map(at);
      volume += V.dot(a, V.cross(b, c)) / 6;
      t.forEach((x, k) => { const y = t[(k + 1) % 3]; edges.set(`${x},${y}`, (edges.get(`${x},${y}`) || 0) + 1); });
    }
    for (const [e, n] of edges) equal(edges.get(e.split(',').reverse().join()), n, `${name}: a hole at ${e}`);
    ok(volume > 20, `${name}: volume ${volume}`);
    ok(s.data.every(Number.isFinite), `${name}: all numbers`);
  }
});

await test('surface: outside every atom at its van der Waals radius, and near it', () => {
  for (const name of ['Water', 'Aspirin', 'Cholesterol', 'Sulfur hexafluoride']) for (const moving of [false, true]) {
    const m = example(name);
    const s = surface(m, { moving }), list = corners(s).map((c) => c.p);
    for (let i = 0; i < s.index.length; i += 3) list.push([0, 1, 2].map((k) => (list[s.index[i]][k] + list[s.index[i + 1]][k] + list[s.index[i + 2]][k]) / 3));      // the middles of the triangles too
    for (const p of list) {
      const gap = Math.min(...m.atoms.map((a) => V.dist(a.p, p) - EL[a.el].vdw));
      ok(gap > 0.05 && gap < 1, `${name}${moving ? ', moving' : ''}: ${gap.toFixed(2)} Å from the nearest atom`);
    }
  }
});

await test('surface: an atom alone has a ball of its radius, white without a charge', () => {
  const m = new Molecule();
  m.addAtom(2, [1, 2, 3]);
  for (const { p, n, v } of corners(surface(m))) {
    near(V.dist(p, [1, 2, 3]), surfaceRadius(2), 0.01);
    near(V.dot(n, V.norm(V.sub(p, [1, 2, 3]))), 1, 1e-4);
    near(v, 0, 1e-6);
  }
  equal(surface(new Molecule()), null);
});

await test('surface: water is red outside the oxygen and blue outside the hydrogens', () => {
  const m = example('Water'), o = m.atoms.find((a) => a.el === 8), hs = m.atoms.filter((a) => a.el === 1), list = corners(surface(m));
  const back = V.norm(V.sub(V.scale(o.p, 2), V.add(hs[0].p, hs[1].p)));
  ok(beside(list, o.p, back) < -0.6, `oxygen ${beside(list, o.p, back)}`);
  for (const h of hs) ok(beside(list, h.p, V.norm(V.sub(h.p, o.p))) > 0.4, 'hydrogen');
  near(polarity(m).charges.reduce((s, q) => s + q, 0), 0, 1e-9, 'the charges of water');
});

await test('surface: benzene is red on its flat sides and blue at its edge; methane is nearly white', () => {
  const m = example('Benzene'), list = corners(surface(m)), c = m.centroid(), cs = m.atoms.filter((a) => a.el === 6), hs = m.atoms.filter((a) => a.el === 1);
  const up = V.norm(V.cross(V.sub(cs[0].p, c), V.sub(cs[1].p, c)));
  for (const s of [1, -1]) ok(beside(list, c, V.scale(up, s)) < -0.25, 'flat side');
  for (const h of hs) ok(beside(list, h.p, V.norm(V.sub(h.p, c))) > 0.08, 'edge');
  ok(corners(surface(example('Methane'))).every((x) => Math.abs(x.v) < 0.15), 'methane');
});

await test('surface: aspirin is red at C=O and blue at O–H; ions are one colour all over', () => {
  const m = example('Aspirin'), list = corners(surface(m));
  const carbonyl = m.atoms.filter((a) => a.el === 8 && a.bonds.length === 1), h = m.atoms.find((a) => a.el === 1 && [a.bonds[0].a, a.bonds[0].b].some((x) => x.el === 8));
  equal(carbonyl.length, 2);
  const nearest = (a) => list.filter((c) => V.dist(c.p, a.p) < surfaceRadius(a.el) + 0.05).map((c) => c.v);
  for (const o of carbonyl) ok(Math.min(...nearest(o)) < -0.5, 'C=O');
  ok(Math.max(...nearest(h)) > 0.4, 'O–H');
  ok(corners(surface(example('Ammonium'))).every((x) => x.v > 0.9), 'ammonium');
  ok(corners(surface(example('Nitrate'))).every((x) => x.v < -0.9), 'nitrate');
});

await test('surface: a large molecule, and one in pieces far apart, get a coarser one', () => {
  ok(spacing(500) > spacing(100) && spacing(100) > spacing(10) && spacing(10, true) > spacing(10));
  const m = new Molecule();
  for (let i = 0; i < 600; i++) m.addAtom(6, [(i % 10) * 1.6, (Math.floor(i / 10) % 10) * 1.6, Math.floor(i / 100) * 1.6]);
  m.addAtom(8, [150, 150, 150]);
  const s = surface(m);
  ok(s.data.length / CORNER < 40000, `${s.data.length / CORNER} corners`);
  const far = corners(s).filter((c) => V.dist(c.p, [150, 150, 150]) < 3);
  ok(far.length > 50 && far.every((c) => Math.abs(V.dist(c.p, [150, 150, 150]) - surfaceRadius(8)) < 0.02), `the far piece has a whole ball of its own: ${far.length}`);
});

await test('surface: charges far away, which are taken together, give the potential they should', () => {
  const m = example('Cholesterol'), { charges } = polarity(m);
  let off = 0;
  for (const { p, v } of corners(surface(m))) off = Math.max(off, Math.abs(v - Math.tanh(m.atoms.reduce((s, a, i) => s + charges[i] / V.dist(p, a.p), 0) / 0.075 * 0.973)));
  ok(off < 0.02, `off by ${off}`);
});

await test('surface: made anew only when an atom has moved or changed', () => {
  const m = example('Ethanol'), skin = new Skin(), first = skin.of(m, false);
  ok(skin.of(m, false) === first && skin.of(m, true) === first, 'nothing has moved');
  m.atoms[0].p[0] += 0.1;
  skin.cost = 1000;
  ok(skin.of(m, true) === first && skin.late, 'one that takes long may lag behind while the atoms move');
  skin.cost = 0;
  const coarse = skin.of(m, true);
  ok(coarse !== first && coarse.data.length < first.data.length, 'coarser while it moves');
  const fine = skin.of(m, false);
  ok(fine !== coarse && fine.data.length > coarse.data.length, 'and fine again at rest');
  m.touch();
  skin.cost = 1000;
  ok(skin.of(m, false) !== fine, 'another bond or charge');
});
