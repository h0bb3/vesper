// The molecule as a solid for a 3D printer: an STL file in millimetres, in the style it is drawn in. Each atom and each rod of a
// bond is a closed skin of its own, and they reach well into each other: a slicer takes them as one body.
import { atomRadius, bondSide, hiddenHydrogen } from './view.js';
import * as V from './vec.js';

/** Millimetres for an angstrom: the same for every molecule, so that two printed ones can be compared. */
export const MM = 12;

// In angstrom, as SIZES in view.js, but double and triple bonds have thicker rods farther apart: drawn as on the screen they would be
// under 1.5 mm thick, or melt together. [half the distance between the outer rods, radius]
const RODS = { ball: { 1: [0, 0.105], 2: [0.16, 0.1], 3: [0.25, 0.083] }, stick: { 1: [0, 0.15], 2: [0.16, 0.1], 3: [0.25, 0.083] } };
const PAST = 0.2;         // a rod ends this part of its radius past the middle of the atom: rods in line overlap, and no two ends lie in one plane
const ROUND = 1.04;       // and the ball at the end of a rod as thick as itself is this much wider, to hold all of that end
const FINE = 0.05;        // mm that a flat side may lie inside the true curve, when there is room for it
const MOST = { binary: 400000, text: 20000 };      // triangles, 20 and 2.5 MB: beyond them everything gets coarser, down to eight sides

/** The balls and rods to print, in angstrom: { balls: [{ p, r }], rods: [{ from, to, r }], pieces }. */
function parts(mol, { style, hydrogens }) {
  const atoms = mol.atoms.filter((a) => hydrogens || !hiddenHydrogen(a)), drawn = new Set(atoms), balls = [], rods = [], bars = [];
  const radius = (a) => atomRadius(a, style) * (style === 'stick' ? ROUND : 1);
  const group = new Map(atoms.map((a) => [a, a])), top = (a) => { while (group.get(a) !== a) a = group.get(a); return a; };
  for (const a of atoms) balls.push({ p: a.p, r: radius(a) });
  if (style !== 'fill') {
    for (const bond of mol.bonds) {
      const { a, b, order } = bond;
      if (!drawn.has(a) || !drawn.has(b)) continue;
      group.set(top(a), top(b));
      const [off, r] = RODS[style][order], n = V.norm(V.sub(b.p, a.p)), side = order > 1 ? bondSide(bond) : [0, 0, 0];
      for (const s of { 1: [0], 2: [-off, off], 3: [-off, 0, off] }[order]) {
        rods.push({ from: V.addScaled(V.addScaled(a.p, side, s), n, -PAST * r), to: V.addScaled(V.addScaled(b.p, side, s), n, PAST * r), r });
      }
      // a stick is thinner than two or three rods side by side: a rounded crossbar at each end holds them
      if (style === 'stick' && order > 1) {
        for (const atom of [a, b]) {
          // two double bonds in line, as in CO₂, share the one between them: the same skin twice is a broken model
          if (bars.some((x) => x.atom === atom && x.off === off && Math.abs(V.dot(x.side, side)) > 0.995)) continue;
          bars.push({ atom, off, side });
          const { p } = atom;
          const ends = [-off, off].map((s) => V.addScaled(p, side, s));
          rods.push({ from: ends[0], to: ends[1], r });
          for (const end of ends) balls.push({ p: end, r: r * ROUND });
        }
      }
    }
  }
  atoms.forEach((a, i) => {
    for (const b of atoms.slice(i + 1)) if (V.dist(a.p, b.p) < radius(a) + radius(b) - 0.01) group.set(top(a), top(b));
  });
  return { balls, rods, pieces: atoms.filter((a) => group.get(a) === a).length, points: atoms.map((a) => a.p) };
}

/** An even number of sides for a circle of radius r (mm) that stay within `off` mm of it. */
const sides = (r, off, least) => Math.min(64, Math.max(least, 2 * Math.ceil(Math.PI / Math.acos(Math.max(0, 1 - off / r)) / 2)));
const ballSize = (n) => 2 * n * (n / 2 - 1), rodSize = (n) => 4 * n - 4;

/** The model in millimetres: { triangles: nine numbers each, counter-clockwise from outside; size: [x, y, z]; pieces: how many loose
 *  parts it has }. It lies on its flattest side, on z = 0, with x and y around 0. */
export function solid(mol, { style = 'ball', hydrogens = true, most = MOST.binary } = {}) {
  if (!mol.atoms.length) throw new Error('There is no molecule to print');
  const { balls, rods, pieces, points } = parts(mol, { style, hydrogens });
  const [x, y] = V.spreadAxes(points), z = V.cross(x, y), o = points[0];      // right-handed: turned, never mirrored
  const turn = (v) => [V.dot(v, x), V.dot(v, y), V.dot(v, z)], place = (p) => V.scale(turn(V.sub(p, o)), MM);

  let off = FINE, least = 16, count;
  for (;;) {
    count = 0;
    for (const b of balls) count += ballSize(b.n = sides(b.r * MM, off, least));
    for (const r of rods) count += rodSize(r.n = sides(r.r * MM, off, least));
    if (count <= most || (off > 20 && least === 8)) break;
    off *= 1.25; least = Math.max(8, least - 2);
  }

  const out = new Float64Array(count * 9);
  let at = 0;
  const face = (a, b, c) => { out.set(a, at); out.set(b, at + 3); out.set(c, at + 6); at += 9; };
  for (const { p, r, n } of balls) {
    const c = place(p), R = r * MM, rows = n / 2, ring = [];
    for (let i = 0; i <= rows; i++) {
      const up = Math.PI * i / rows, wide = R * Math.sin(up), h = c[2] - R * Math.cos(up);
      ring.push(Array.from({ length: n }, (_, k) => [c[0] + wide * Math.cos(2 * Math.PI * k / n), c[1] + wide * Math.sin(2 * Math.PI * k / n), h]));
    }
    const low = [c[0], c[1], c[2] - R], high = [c[0], c[1], c[2] + R];
    for (let k = 0; k < n; k++) {
      const m = (k + 1) % n;
      face(low, ring[1][m], ring[1][k]);
      for (let i = 1; i < rows - 1; i++) {
        face(ring[i][k], ring[i][m], ring[i + 1][m]);
        face(ring[i][k], ring[i + 1][m], ring[i + 1][k]);
      }
      face(high, ring[rows - 1][k], ring[rows - 1][m]);
    }
  }
  for (const { from, to, r, n } of rods) {
    const a = place(from), b = place(to), axis = V.norm(V.sub(b, a)), e1 = V.perpendicular(axis), e2 = V.cross(axis, e1);
    const around = Array.from({ length: n }, (_, k) => V.add(V.scale(e1, r * MM * Math.cos(2 * Math.PI * k / n)), V.scale(e2, r * MM * Math.sin(2 * Math.PI * k / n))));
    const A = around.map((v) => V.add(a, v)), B = around.map((v) => V.add(b, v));
    for (let k = 0; k < n; k++) {
      const m = (k + 1) % n;
      face(A[k], A[m], B[m]);
      face(A[k], B[m], B[k]);
      if (k && m) { face(A[0], A[m], A[k]); face(B[0], B[k], B[m]); }
    }
  }

  const lo = [Infinity, Infinity, Infinity], hi = [-Infinity, -Infinity, -Infinity];
  for (let i = 0; i < out.length; i++) { const k = i % 3; if (out[i] < lo[k]) lo[k] = out[i]; if (out[i] > hi[k]) hi[k] = out[i]; }
  const zero = [(lo[0] + hi[0]) / 2, (lo[1] + hi[1]) / 2, lo[2]];
  for (let i = 0; i < out.length; i++) out[i] -= zero[i % 3];
  return { triangles: out, size: hi.map((v, k) => v - lo[k]), pieces };
}

function normal(t, i) {
  const a = [t[i], t[i + 1], t[i + 2]];
  return V.norm(V.cross(V.sub([t[i + 3], t[i + 4], t[i + 5]], a), V.sub([t[i + 6], t[i + 7], t[i + 8]], a)));
}

/** A title for the inside of the file: STL knows only ASCII. */
const plain = (title) => title.replace(/[₀-₉]/g, (d) => '₀₁₂₃₄₅₆₇₈₉'.indexOf(d)).replace(/[^ -~]+/g, ' ').replace(/ +/g, ' ').trim().slice(0, 50) || 'molecule';

/** { data: ArrayBuffer of a binary STL file, size, pieces }. opts: { style, hydrogens } as in the settings. */
export function binaryStl(mol, title, opts) {
  const { triangles: t, size, pieces } = solid(mol, opts), count = t.length / 9, data = new ArrayBuffer(84 + 50 * count), view = new DataView(data);
  // the header may not begin with "solid": some programs would take the file for text
  [...`Vesper, mm: ${plain(title)}`].forEach((c, i) => view.setUint8(i, c.charCodeAt(0)));
  view.setUint32(80, count, true);
  for (let i = 0, at = 84; i < t.length; i += 9, at += 50) {
    normal(t, i).forEach((v, k) => view.setFloat32(at + 4 * k, v, true));
    for (let k = 0; k < 9; k++) view.setFloat32(at + 12 + 4 * k, t[i + k], true);
  }
  return { data, size, pieces };
}

/** The same as text, coarser where it would be long: a triangle takes more than twice the room of a binary one. */
export function textStl(mol, title, opts) {
  const { triangles: t } = solid(mol, { most: MOST.text, ...opts }), name = `Vesper ${plain(title)}`, lines = [`solid ${name}`];
  const say = (list, digits) => list.map((v) => String(+v.toFixed(digits))).join(' ');
  for (let i = 0; i < t.length; i += 9) {
    lines.push(`facet normal ${say(normal(t, i), 4)}`, 'outer loop');
    for (let k = 0; k < 9; k += 3) lines.push(`vertex ${say([t[i + k], t[i + k + 1], t[i + k + 2]], 3)}`);
    lines.push('endloop', 'endfacet');
  }
  return [...lines, `endsolid ${name}`, ''].join('\n');
}
