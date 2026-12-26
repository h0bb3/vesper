// The model for a 3D printer: closed skins that reach into each other, in millimetres, standing on the plate.
import { test, ok, equal, near } from './harness.js';
import { Molecule } from '../src/molecule.js';
import { solid, binaryStl, textStl, MM } from '../src/stl.js';
import { atomRadius } from '../src/view.js';
import { fromCentre } from '../src/builder.js';
import { EXAMPLES } from '../src/library.js';
import * as V from '../src/vec.js';

const STYLES = ['ball', 'fill', 'stick'];
const read = (e) => (e.data ? Molecule.fromJSON(e.data) : fromCentre(...e.build));
const example = (name) => read(EXAMPLES.flatMap((s) => s.items).find((x) => x.name === name));
const corner = (t, i) => [t[i], t[i + 1], t[i + 2]];

/** The closed skins of a model: [{ volume, inside(p) }]. Throws when an edge is not shared by exactly two triangles, one each way. */
function skins(t) {
  const names = new Map(), id = (i) => { const k = corner(t, i).join(); if (!names.has(k)) names.set(k, names.size); return names.get(k); };
  const edges = new Map(), up = [], top = (a) => { while (up[a] !== a) a = up[a]; return a; }, faces = [];
  for (let i = 0; i < t.length; i += 9) {
    const c = [id(i), id(i + 3), id(i + 6)];
    if (new Set(c).size < 3) throw new Error('a triangle without an area');
    for (const k of c) up[k] ??= k;
    up[top(c[0])] = top(c[1]); up[top(c[1])] = top(c[2]);
    for (let k = 0; k < 3; k++) {
      const key = `${c[k]} ${c[(k + 1) % 3]}`;
      if (edges.has(key)) throw new Error('an edge twice the same way');
      edges.set(key, 1);
    }
    faces.push([c[0], i]);
  }
  for (const key of edges.keys()) if (!edges.has(key.split(' ').reverse().join(' '))) throw new Error('an open edge');
  const all = new Map();
  for (const [c, i] of faces) { const k = top(c); if (!all.has(k)) all.set(k, []); all.get(k).push(i); }
  return [...all.values()].map((list) => ({
    volume: list.reduce((sum, i) => sum + V.dot(corner(t, i), V.cross(corner(t, i + 3), corner(t, i + 6))) / 6, 0),
    points: list.flatMap((i) => [corner(t, i), corner(t, i + 3), corner(t, i + 6)]),
    // the skins are convex: inside is behind every face
    inside: (p) => list.every((i) => V.dot(V.sub(p, corner(t, i)), V.cross(V.sub(corner(t, i + 3), corner(t, i)), V.sub(corner(t, i + 6), corner(t, i)))) < -1e-9),
  }));
}
const range = (t, k) => { let lo = Infinity, hi = -Infinity; for (let i = k; i < t.length; i += 3) { lo = Math.min(lo, t[i]); hi = Math.max(hi, t[i]); } return [lo, hi]; };

await test('STL: every example in every style is closed, faces outwards, and stands on the plate around the origin', () => {
  for (const e of EXAMPLES.flatMap((s) => s.items)) for (const style of STYLES) {
    const mol = read(e), { triangles, size } = solid(mol, { style, most: 1500 });
    // rounded as in the text file, where skins that nearly coincide would become one
    try { for (const s of skins(triangles.map((v) => +v.toFixed(3)))) ok(s.volume > 0, 'inside out'); } catch (err) { throw new Error(`${e.name}, ${style}: ${err.message}`); }
    const [x, y, z] = [0, 1, 2].map((k) => range(triangles, k));
    ok(z[0] === 0, `${e.name}, ${style}: the lowest point is at ${z[0]}`);
    near(x[0] + x[1], 0, 1e-9, 'middle in x'); near(y[0] + y[1], 0, 1e-9, 'middle in y');
    near(z[1], size[2], 1e-9, 'height');
  }
});

await test('STL: one skin for each atom and rod, and no loose parts in a molecule', () => {
  const count = (name, style, more) => skins(solid(example(name), { style, ...more }).triangles).length;
  equal([count('Water', 'ball'), count('Water', 'fill'), count('Water', 'stick')], [5, 3, 5], 'water');
  equal(count('Carbon dioxide', 'ball'), 3 + 4, 'two double bonds');
  equal(count('Carbon dioxide', 'stick'), 3 + 4 + 3 * 3, 'and a crossbar with round ends at each atom');
  for (const e of EXAMPLES.flatMap((s) => s.items)) for (const style of ['ball', 'stick']) {
    const { triangles, pieces } = solid(read(e), { style, most: 1500 }), all = skins(triangles);
    if (all.length > 60) continue;
    // joined when a corner of one lies inside the other
    const seen = new Set(), groups = [];
    for (const s of all) {
      if (seen.has(s)) continue;
      const group = [s]; seen.add(s);
      for (const a of group) for (const b of all) if (!seen.has(b) && (a.points.some(b.inside) || b.points.some(a.inside))) { seen.add(b); group.push(b); }
      groups.push(group);
    }
    equal(groups.length, pieces, `${e.name}, ${style}`);
  }
});

await test('STL: exactly straight double bonds share a crossbar, and overlapping balls are one piece', () => {
  const line = new Molecule(), [o, c, p] = [[8, -1.2], [6, 0], [8, 1.2]].map(([el, x]) => line.addAtom(el, [x, 0, 0]));
  line.addBond(o, c, 2); line.addBond(c, p, 2);
  equal(skins(solid(line, { style: 'stick' }).triangles).length, 3 + 4 + 3 * 3);
  const neon = (d) => { const m = new Molecule(); m.addAtom(10, [0, 0, 0]); m.addAtom(10, [d, 0, 0]); return solid(m, { style: 'fill' }).pieces; };
  equal([neon(3.05), neon(3.1)], [1, 2], 'neon');
});

await test('STL: 12 mm to an angstrom, and never mirrored', () => {
  equal(MM, 12);
  const far = new Molecule();
  far.addAtom(8, [0, 0, 0]); far.addAtom(8, [10, 0, 0]);
  const { size, pieces } = solid(far, { style: 'fill' });
  near(size[0], (10 + 2 * atomRadius(far.atoms[0], 'fill')) * 12, 0.2, 'length');
  equal(pieces, 2, 'pieces');
  const mol = example('L-Alanine'), all = skins(solid(mol, { style: 'fill' }).triangles);
  const middle = all.map((s) => [0, 1, 2].map((k) => { const v = s.points.map((p) => p[k]); return (Math.min(...v) + Math.max(...v)) / 2; }));
  equal(all.length, mol.atoms.length);
  mol.atoms.forEach((a, i) => mol.atoms.forEach((b, j) => near(V.dist(middle[i], middle[j]), V.dist(a.p, b.p) * 12, 0.3, 'a distance')));
  const hand = (p) => V.dot(V.sub(p[1], p[0]), V.cross(V.sub(p[2], p[0]), V.sub(p[3], p[0])));
  const four = [0, 1, 2, 3, 4, 5, 6].flatMap((i) => [[i, i + 1, i + 2, i + 3]]).sort((a, b) => Math.abs(hand(b.map((i) => mol.atoms[i].p))) - Math.abs(hand(a.map((i) => mol.atoms[i].p))))[0];
  near(hand(four.map((i) => middle[i])) / hand(four.map((i) => mol.atoms[i].p)) / 12 ** 3, 1, 0.05, 'the hand');
});

await test('STL: a flat molecule lies down, hidden hydrogens are left out, and pieces are counted', () => {
  const { size } = solid(example('Benzene'), { style: 'ball' });
  ok(size[2] < 12 && size[0] > 50 && size[1] > 50, `benzene is ${size}`);
  const balls = (name, hydrogens) => skins(solid(example(name), { style: 'fill', hydrogens }).triangles).length;
  equal([balls('Ethanol', true), balls('Ethanol', false), balls('Methane', false), balls('Water', false)], [9, 4, 1, 3], 'atoms');
  equal([solid(example('Water dimer'), { style: 'ball' }).pieces, solid(example('Water dimer'), { style: 'fill' }).pieces], [2, 1], 'water dimer');
});

await test('STL: the binary file and the text say the same', () => {
  const mol = example('Aspirin');
  for (const style of STYLES) {
    const { triangles } = solid(mol, { style }), { data } = binaryStl(mol, 'solid Aspirin C₉H₈O₄ é', { style }), view = new DataView(data), n = view.getUint32(80, true);
    equal([n, data.byteLength], [triangles.length / 9, 84 + 50 * n], style);
    const head = String.fromCharCode(...new Uint8Array(data, 0, 80));
    ok(head.startsWith('Vesper, mm: solid Aspirin C9H8O4\0'), head);
    const f = (at, k) => [0, 4, 8].map((d) => view.getFloat32(at + 12 * k + d, true)), seen = [];
    let low = Infinity;
    for (let i = 0, at = 84; i < n; i++, at += 50) {
      const [m, a, b, c] = [0, 1, 2, 3].map((k) => f(at, k));
      near(V.len(m), 1, 1e-5, 'a normal');
      ok(V.dot(m, V.norm(V.cross(V.sub(b, a), V.sub(c, a)))) > 0.99, 'a normal that fits its triangle');
      low = Math.min(low, a[2], b[2], c[2]); seen.push(...a, ...b, ...c);
    }
    ok(low === 0, `lowest ${low}`);
    skins(seen);      // closed still, with the figures of the file

    const text = textStl(mol, 'Aspirin\nendsolid', { style }), lines = text.split('\n');
    equal([lines[0], lines.at(-2), lines.at(-1)], ['solid Vesper Aspirin endsolid', 'endsolid Vesper Aspirin endsolid', '']);
    ok(/^[\n -~]*$/.test(text), 'only ASCII');
    const facets = text.match(/^facet normal \S+ \S+ \S+\nouter loop\n(vertex \S+ \S+ \S+\n){3}endloop\nendfacet$/gm);
    equal(facets.length * 7 + 3, lines.length, 'nothing but facets');
    ok(facets.length <= 20000 && text.length < 5e6, `${facets.length} triangles, ${text.length} characters`);
    const numbers = [...text.matchAll(/^vertex (\S+) (\S+) (\S+)$/gm)].flatMap((m) => m.slice(1).map(Number));
    ok(numbers.every(Number.isFinite), 'figures');
    equal(range(numbers, 2)[0], 0, 'lowest');
    skins(numbers);
  }
});

await test('STL: nothing on the table is refused, and a huge molecule gets coarser', () => {
  for (const write of [binaryStl, textStl]) {
    let said = '';
    try { write(new Molecule(), 'x', {}); } catch (e) { said = e.message; }
    equal(said, 'There is no molecule to print');
  }
  const big = new Molecule();
  for (let i = 0; i < 1000; i++) big.addAtom(6, [i % 10 * 1.5, Math.floor(i / 10) % 10 * 1.5, Math.floor(i / 100) * 1.5]);
  const n = solid(big, { style: 'fill' }).triangles.length / 9;
  ok(n > 100000 && n <= 400000, `${n} triangles`);
});
