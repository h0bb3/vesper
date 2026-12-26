// The symmetry of a shape: its point group, and its rotation axes, mirror planes and centre of inversion. Told from where
// the atoms lie and which elements they are, not from the bonds: how a resonance structure happens to be drawn says nothing.
import { equalEnds } from './chem.js';
import { idealBondLength } from './forcefield.js';
import { other } from './molecule.js';
import * as V from './vec.js';

/** How far (ångström) an atom may be from where an operation puts another of its kind. Shapes that have settled are not exact. */
export const TOLERANCE = 0.06;

/** The unit quaternion of the turn that takes the points `from` as near as can be to `to` (Horn's method). */
function fit(from, to) {
  const s = [[0, 0, 0], [0, 0, 0], [0, 0, 0]];
  from.forEach((p, k) => { for (let i = 0; i < 3; i++) for (let j = 0; j < 3; j++) s[i][j] += p[i] * to[k][j]; });
  const [[xx, xy, xz], [yx, yy, yz], [zx, zy, zz]] = s;
  const m = [[xx - yy - zz, xy + yx, zx + xz, yz - zy], [xy + yx, yy - xx - zz, yz + zy, zx - xz], [zx + xz, yz + zy, zz - xx - yy, xy - yx], [yz - zy, zx - xz, xy - yx, xx + yy + zz]];
  const e = [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]];
  for (let sweep = 0; sweep < 30; sweep++) {                    // the largest eigenvector, by Jacobi's turns
    let off = 0;
    for (let i = 0; i < 4; i++) for (let j = i + 1; j < 4; j++) {
      off += Math.abs(m[i][j]);
      if (Math.abs(m[i][j]) < 1e-14) continue;
      const a = 0.5 * Math.atan2(2 * m[i][j], m[i][i] - m[j][j]), c = Math.cos(a), t = Math.sin(a);
      for (let k = 0; k < 4; k++) { const x = m[k][i], y = m[k][j]; m[k][i] = c * x + t * y; m[k][j] = c * y - t * x; }
      for (let k = 0; k < 4; k++) { const x = m[i][k], y = m[j][k]; m[i][k] = c * x + t * y; m[j][k] = c * y - t * x; }
      for (let k = 0; k < 4; k++) { const x = e[k][i], y = e[k][j]; e[k][i] = c * x + t * y; e[k][j] = c * y - t * x; }
    }
    if (off < 1e-12) break;
  }
  const best = [0, 1, 2, 3].reduce((a, b) => (m[b][b] > m[a][a] ? b : a));
  return V.qNorm(e.map((row) => row[best]));
}

/** What an operation makes of a point. An operation is { q, s, to }: a turn, then through the middle when s is -1; atom i lands on atom to[i]. */
const put = (op, p) => V.scale(V.qRotate(op.q, p), op.s);

/** All the operations that put every atom on one of the same element: a group, the identity included. `points` lie around
 *  the origin and not on one line. */
function operations(atoms, points) {
  const n = atoms.length, far = points.map(V.len);
  const alike = (i) => atoms.map((_, j) => j).filter((j) => atoms[j].el === atoms[i].el && Math.abs(far[j] - far[i]) <= TOLERANCE);
  // two atoms and where they go settle an operation: the two with the fewest places to go
  const places = atoms.map((_, i) => alike(i));
  const order = atoms.map((_, i) => i).filter((i) => far[i] > 0.4).sort((i, j) => places[i].length - places[j].length || far[j] - far[i]);
  if (order.length < 2) return [{ s: 1, q: V.qIdentity(), to: atoms.map((_, i) => i) }];      // atoms on top of each other, as in a broken file
  const a = order[0], slant = (i) => V.len(V.cross(points[a], points[i])) / (far[a] * far[i]);
  const b = order.find((i) => slant(i) > 0.3) ?? order.reduce((i, j) => (slant(j) > slant(i) ? j : i));
  const key = (to, s) => (to[a] * n + to[b]) * s + (s < 0 ? -1 : 0), found = new Map();

  // the atoms by the cube of 1 Å they are in
  const cubes = new Map(), cube = (x, y, z) => `${Math.floor(x)},${Math.floor(y)},${Math.floor(z)}`, SAME = 0.4;      // no two atoms are that close
  points.forEach((p, i) => { const c = cube(...p); if (!cubes.has(c)) cubes.set(c, []); cubes.get(c).push(i); });
  const near = ([x, y, z]) => new Set([-SAME, SAME].flatMap((i) => [-SAME, SAME].flatMap((j) => [-SAME, SAME].map((k) => cube(x + i, y + j, z + k)))));
  /** Which atom each one lands on, or null when some land on none or two on one. */
  const landing = (op) => {
    const taken = new Uint8Array(n), to = [];
    for (let i = 0; i < n; i++) {
      const p = put(op, points[i]);
      let j = null;
      for (const c of near(p)) for (const k of cubes.get(c) || []) if (!taken[k] && atoms[k].el === atoms[i].el && V.dist(p, points[k]) < SAME) j = k;
      if (j == null) return null;
      taken[j] = 1; to.push(j);
    }
    return to;
  };
  const search = (a, b) => {
    for (const i of places[a]) for (const j of places[b]) {
      if (i === j || Math.abs(V.dist(points[a], points[b]) - V.dist(points[i], points[j])) > 2 * TOLERANCE) continue;
      for (const s of [1, -1]) {
        const op = { s, q: fit([points[a], points[b]], [V.scale(points[i], s), V.scale(points[j], s)]) };
        op.to = landing(op);
        if (!op.to || found.has(key(op.to, s))) continue;
        op.q = fit(points, op.to.map((k) => V.scale(points[k], s)));
        op.off = Math.max(...points.map((p, k) => V.dist(put(op, p), points[op.to[k]])));
        if (op.off <= TOLERANCE) found.set(key(op.to, s), op);
      }
    }
  };
  search(a, b);
  // two atoms near the middle that are a little off throw one far out much further off: then the outermost are asked too
  const most = far.indexOf(Math.max(...far)), lever = (i) => V.len(V.cross(points[most], points[i]));
  if (far[most] > 3 * Math.min(far[a], far[b])) search(most, order.reduce((i, j) => (lever(j) > lever(i) ? j : i)));
  // near the limit some operations of a group may count and others not: then only the best ones that make up a group of their own
  const list = [...found.values()].sort((x, y) => x.off - y.off);
  const closed = (ops) => {
    const keys = new Set(ops.map((o) => key(o.to, o.s)));
    return ops.every((x) => ops.every((y) => keys.has((x.to[y.to[a]] * n + x.to[y.to[b]]) * x.s * y.s + (x.s * y.s < 0 ? -1 : 0))));
  };
  while (list.length > 1 && !closed(list)) list.pop();
  // the shape as it would be if it were exact, and the operations of that one: so the axes and planes stand at exact angles
  let exact = points;
  for (let round = 0, moved = 1; round < 8 && moved > 1e-7; round++) {
    const from = exact;
    exact = from.map((_, i) => V.scale(list.reduce((sum, op) => V.add(sum, V.scale(V.qRotate(V.qConj(op.q), from[op.to[i]]), op.s)), [0, 0, 0]), 1 / list.length));
    for (const op of list) op.q = fit(exact, op.to.map((k) => V.scale(exact[k], op.s)));
    moved = Math.max(...exact.map((p, i) => V.dist(p, from[i])));
  }
  // in an order that a tremor of the atoms does not change: the second of six axes stays the second
  return list.sort((x, y) => { const i = x.to.findIndex((t, k) => t !== y.to[k]); return i < 0 ? y.s - x.s : x.to[i] - y.to[i]; });
}

const TINY = 0.004;      // radians: the operations are exact by now, and a ring of a hundred atoms has axes 1.8° apart
const along = (u, v) => V.len(V.cross(u, v)) < TINY;
const across = (u, v) => Math.abs(V.dot(u, v)) < TINY;

/** The axes and planes of a group: { axes: [{ dir, n, s }…] (n: Cn, s: Sn or 0), planes: [normal…], centre }. */
function elementsOf(ops, points) {
  const axes = [], planes = [];
  let centre = false;
  for (const { q, s } of ops) {
    const half = Math.hypot(q[0], q[1], q[2]), angle = 2 * Math.atan2(half, Math.abs(q[3]));
    if (angle < TINY) { if (s < 0) centre = true; continue; }
    let dir = V.norm(q);
    if ((points.map((p) => V.dot(p, dir)).find((x) => Math.abs(x) > 0.1) || 0) < 0) dir = V.scale(dir, -1);      // the same end each time
    if (s < 0 && angle > Math.PI - TINY) { planes.push(dir); continue; }
    let axis = axes.find((x) => along(x.dir, dir));
    if (!axis) axes.push(axis = { dir, n: 1, s: 0, improper: [] });
    if (s > 0) axis.n++;
    else axis.improper.push(angle / Math.PI + 1);              // through the middle and turned: turned by half a turn more, and mirrored
  }
  // done twice an improper turn is a proper one, so it goes in steps of a whole or of half a step of the axis
  for (const axis of axes) if (axis.improper.length) axis.s = axis.improper.some((halves) => Math.round(halves * axis.n) % 2) ? 2 * axis.n : axis.n;
  axes.sort((x, y) => y.n - x.n || y.s - x.s);
  return { axes, planes, centre };
}

const NAMED = { T: 'tetrahedron', O: 'octahedron', I: 'icosahedron' };

/** The point group of what elementsOf gives: [letter, order, ending], as ['D', 6, 'h']. */
function nameOf({ axes, planes, centre }) {
  if (axes.filter((x) => x.n > 2).length > 1) {
    if (axes[0].n === 5) return ['I', '', centre ? 'h' : ''];
    if (axes[0].n === 4) return ['O', '', centre ? 'h' : ''];
    return ['T', '', centre ? 'h' : planes.length ? 'd' : ''];
  }
  if (!axes.length) return planes.length ? ['C', '', 's'] : centre ? ['C', '', 'i'] : ['C', 1, ''];
  const [main] = axes, level = planes.some((p) => along(p, main.dir));
  if (axes.slice(1).some((x) => across(x.dir, main.dir))) return ['D', main.n, level ? 'h' : planes.length ? 'd' : ''];
  if (level) return ['C', main.n, 'h'];
  if (planes.length) return ['C', main.n, 'v'];
  return main.s ? ['S', main.s, ''] : ['C', main.n, ''];
}

/** The kinds of elements, those that share a symbol together: [{ key, letter, sub, what, count, items: [{ dir }…] }…]. */
function kindsOf(group, { axes, planes, centre }, points) {
  const kinds = [], put = (letter, sub, what, item) => {
    const key = letter + sub;
    let kind = kinds.find((k) => k.key === key);
    if (!kind) kinds.push(kind = { key, letter, sub: String(sub), what, count: 0, items: [] });
    kind.count++; kind.items.push(item);
  };
  const [letter, n, end] = group, main = axes[0]?.dir, cubic = letter in NAMED;
  for (const { dir, n: order } of axes) if (order > 1) put('C', order, 'axis', { dir });
  const lies = (normal) => points.filter((p) => Math.abs(V.dot(p, normal)) < 0.1).length;
  // with an even main axis every second plane along it is of another sort: the sort with more atoms in it is σv
  const upright = main ? planes.filter((p) => across(p, main)) : [];
  const second = (normal) => Math.round(Math.acos(Math.min(1, Math.abs(V.dot(normal, upright[0])))) / (Math.PI / n)) % 2;
  const other = upright.find(second), swap = other && lies(other) > lies(upright[0]) ? 1 : 0;
  const mark = (normal) => {
    if (letter === 'C' && end === 's' || (n === 2 && end === 'h' && letter === 'D') || (cubic && letter === 'I')) return '';
    if (cubic) return end === 'd' ? 'd' : axes.some((x) => x.n === (letter === 'O' ? 4 : 2) && along(x.dir, normal)) ? 'h' : 'd';
    if (along(normal, main)) return 'h';
    if (end === 'd') return 'd';
    return n % 2 === 0 && n > 2 && second(normal) !== swap ? 'd' : 'v';
  };
  const marked = planes.map((dir) => ({ dir, sub: mark(dir) })).sort((x, y) => 'hvd'.indexOf(x.sub) - 'hvd'.indexOf(y.sub));
  for (const { dir, sub } of marked) put('σ', sub, 'plane', { dir });
  if (centre) put('i', '', 'centre', {});
  for (const { dir, s } of axes) if (s) put('S', s, 'improper', { dir });
  return kinds;
}

/** Where the atoms count as being. The O atoms of nitrate are alike, though one is drawn with a double bond, which the force field
 *  makes shorter: that difference is taken away, and no other. A shape from elsewhere may have them alike already. */
function placesOf(mol) {
  const at = mol.atoms.map((a) => a.p), spread = (list) => Math.max(...list) - Math.min(...list);
  for (const { centre, bonds } of equalEnds(mol)) {
    const long = bonds.map((b) => V.dist(b.a.p, b.b.p)), ideal = bonds.map((b) => idealBondLength(mol, b)), mean = ideal.reduce((s, x) => s + x, 0) / ideal.length;
    const evened = long.map((x, k) => x + mean - ideal[k]);
    if (spread(evened) < spread(long)) bonds.forEach((b, k) => { const x = other(b, centre); if (long[k] > 0.1) at[x.i] = V.lerp(centre.p, x.p, evened[k] / long[k]); });
  }
  return at;
}

function work(mol) {
  const { atoms } = mol, places = placesOf(mol), middle = V.scale(places.reduce(V.add, [0, 0, 0]), 1 / atoms.length), points = places.map((p) => V.sub(p, middle));
  if (atoms.length === 1) return { group: ['K', '', 'h'], linear: false, middle, kinds: [] };
  const end = points.reduce((p, q) => (V.len(q) > V.len(p) ? q : p)), dir = V.norm(end);
  if (points.every((p) => V.len(V.cross(p, dir)) <= TOLERANCE / 2)) {
    const taken = new Set();                                    // is each atom's place on the other side taken by one of its kind?
    const even = points.every((p, i) => { const j = points.findIndex((q, k) => !taken.has(k) && atoms[k].el === atoms[i].el && V.len(V.add(p, q)) <= TOLERANCE); return j >= 0 && taken.add(j); });
    const u = V.perpendicular(dir), sides = [{ dir: u }, { dir: V.cross(dir, u) }];
    const kind = (letter, sub, what, items, count = items.length) => ({ key: letter + sub, letter, sub, what, count, items });
    return { group: [even ? 'D' : 'C', '∞', even ? 'h' : 'v'], linear: true, middle, kinds: [
      kind('C', '∞', 'axis', [{ dir }]), ...(even ? [kind('C', '2', 'axis', sides, Infinity), kind('σ', 'h', 'plane', [{ dir }])] : []),
      kind('σ', 'v', 'plane', sides, Infinity), ...(even ? [kind('i', '', 'centre', [{}])] : [])] };
  }
  const found = elementsOf(operations(atoms, points), points), group = nameOf(found);
  return { group, linear: false, middle, kinds: kindsOf(group, found, points) };
}

const kept = new WeakMap();

/** The symmetry of the shape as it is now, or null for an empty table: { group: [letter, order, ending], name: 'D6h', middle,
 *  kinds: [{ key: 'C6', letter, sub, what: 'axis' | 'plane' | 'centre' | 'improper', count (Infinity in a line), items: [{ dir }…] }…] }.
 *  All elements go through `middle`; `dir` is the direction of an axis or the normal of a plane. */
export function symmetry(mol) {
  if (!mol.atoms.length) return null;
  const old = kept.get(mol);
  if (old && old.version === mol.version && mol.atoms.every((a, i) => a.p.every((x, k) => x === old.at[i][k]))) return old.found;
  const found = work(mol);
  found.name = found.group.join('');
  kept.set(mol, { version: mol.version, at: mol.atoms.map((a) => a.p.slice()), found });
  return found;
}

/** Whether a shape of this symmetry differs from its mirror image, and whether it may have a dipole. */
const chiral = ({ group, kinds }) => group[0] !== 'K' && kinds.every((k) => k.what === 'axis');
const mayPull = ({ group: [letter, , end] }) => letter === 'C' && end !== 'h' && end !== 'i';

/** What the point group says, in words: { is, so }, so being what follows from it. `lone`: one uncharged molecule, of which a dipole can be told. */
export function symmetryWords(found, lone) {
  const [letter, n, end] = found.group, turns = `${+(360 / n).toFixed(1)}° turns`, plural = (what) => `${n} ${what}`;
  const is = {
    K: () => 'A single atom looks the same from every side.',
    C: () => (n === '∞' ? 'All atoms lie on one line and its two ends differ: any turn about the line, and any mirror plane along it, leaves the shape as it is.'
      : n === 1 ? 'No turn, mirror plane or centre brings this shape back to itself.'
        : end === 's' ? 'One mirror plane, and nothing more.'
          : end === 'i' ? 'A centre of inversion, and nothing more.'
            : `One axis of ${turns}, ${{ v: `with ${plural('mirror planes')} along it`, h: 'with a mirror plane across it', '': 'and no mirror plane' }[end]}.`),
    S: () => `One axis: turned by ${+(360 / n).toFixed(1)}° and then reflected in the plane at right angles to it, the shape is back.`,
    D: () => (n === '∞' ? 'All atoms lie on one line and its two halves are alike: any turn about the line, and any mirror plane along it, leaves the shape as it is. So does the plane across its middle.'
      : n === 2 && end !== 'd' ? `Three axes of half turns at right angles to each other, ${end ? 'and a mirror plane across each' : 'and no mirror plane'}.`
        : `One axis of ${turns} and ${plural('axes')} of half turns across it, ${{ h: `with ${plural('mirror planes')} along the first and one across it`, d: `with ${plural('mirror planes')} between those`, '': 'and no mirror plane' }[end]}.`),
    T: () => ({ d: 'The full symmetry of a tetrahedron.', h: 'The turns of a tetrahedron, with a centre and three mirror planes.', '': 'The turns of a tetrahedron, without its mirror planes.' }[end]),
    O: () => (end ? 'The full symmetry of an octahedron, which is also that of a cube.' : 'The turns of an octahedron, without its mirror planes.'),
    I: () => (end ? 'The full symmetry of an icosahedron.' : 'The turns of an icosahedron, without its mirror planes.'),
  }[letter]();
  const so = [];
  if (chiral(found)) so.push('With no mirror plane, centre or S axis, this shape is chiral: it differs from its mirror image.');
  if (lone && letter !== 'K') {
    if (!mayPull(found)) so.push('A molecule of this symmetry cannot have a dipole.');
    else if (n !== 1) so.push(`If it has a dipole, it lies ${end === 's' ? 'in that plane' : 'along that axis'}.`);
  }
  return { is, so: so.join(' ') };
}

/** What one kind of element is, in words: { name, does }. */
export function kindWords({ letter, sub, what }, [group, order]) {
  const angle = +(360 / sub).toFixed(1), main = !(group in NAMED) && order !== '' ? { h: ', across the main axis', v: ', along the main axis', d: ', along the main axis' }[sub] || '' : '';
  if (what === 'axis') return { name: 'axis', does: sub === '∞' ? 'any turn about it leaves the shape as it is' : `a turn of ${angle}° about it brings the shape back` };
  if (what === 'plane') return { name: `mirror plane${main}`, does: 'each side is the mirror image of the other' };
  if (what === 'centre') return { name: 'centre of inversion', does: 'from each atom, straight through it and as far again, lies one of the same element' };
  return { name: 'improper axis', does: `a turn of ${angle}° and then a reflection in the plane at right angles to the axis brings the shape back` };
}
