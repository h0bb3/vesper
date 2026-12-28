// Six-membered rings that are not aromatic: chair, boat, twist-boat, half-chair or planar, which groups are axial and which
// equatorial, what the A-values say about the two chairs, the flip from one to the other, and the drawing of the ring.
import { neighbours, other } from './molecule.js';
import { perceive } from './chem.js';
import { ForceField, KJ } from './forcefield.js';
import { EL } from './periodic.js';
import { HUES, PAPER, PAGE, widthOf, n1, esc } from './skeletal.js';
import { groupLabel, runs, wide, FONT } from './newman.js';
import { stereoLabels, corner, FLAT } from './stereo.js';
import * as V from './vec.js';

const DEG = 180 / Math.PI;
const sum = (list) => list.reduce((s, v) => V.add(s, v), [0, 0, 0]);
const dirTo = (a, b) => V.norm(V.sub(b.p, a.p));

/** The rings: [[atom…]…], each six atoms in order round. One counts when a bond of it is in no smaller ring, or when it goes round two
 *  rings of five (norbornane, also with an epoxide on it, but not the hexagons of cubane), at least one atom of it has four electron domains, and it is not aromatic. All of them are found: perceive picks one of several of the same size. */
export function sixRings(mol) {
  if (mol._six?.version === mol.version) return mol._six.rings;
  const d = perceive(mol), found = new Map();
  const bondsOf = (path) => path.map((a, k) => mol.bondBetween(a, path[(k + 1) % 6]));
  const across = (path) => path.some((a, k) => [2, 3].some((n) => mol.bondBetween(a, path[(k + n) % 6])));
  for (const bond of mol.bonds) {
    const { ring } = d.bond.get(bond);
    if (ring !== 6 && ring !== 5) continue;
    const walk = (path) => {
      const last = path[path.length - 1];
      if (path.length === 6) {
        if (!mol.bondBetween(last, bond.a) || (ring === 5 && (across(path) || bondsOf(path).filter((b) => d.bond.get(b).ring < 5).length > 2))) return;
        const key = path.map((a) => a.i).sort((p, q) => p - q).join('-');
        if (!found.has(key)) found.set(key, path);
        return;
      }
      for (const n of neighbours(last)) if (!path.includes(n) && n.bonds.length > 1) walk([...path, n]);
    };
    walk([bond.a, bond.b]);
  }
  const rings = [...found.values()].filter((r) => r.some((a) => d.atom[a.i].sn === 4) && !bondsOf(r).every((b) => d.bond.get(b).aromatic)).map((r) => {
    const at = r.indexOf(r.reduce((p, q) => (q.i < p.i ? q : p))), round = [...r.slice(at), ...r.slice(0, at)];      // the same order however the bonds were made
    return round[1].i < round[5].i ? round : [round[0], ...round.slice(1).reverse()];
  }).sort((p, q) => { const [a, b] = [p, q].map((r) => r.map((x) => x.i).sort((x, y) => x - y)), k = a.findIndex((x, i) => x !== b[i]); return a[k] - b[k]; });
  mol._six = { version: mol.version, rings };
  return rings;
}

/** Cremer and Pople's puckering (J. Am. Chem. Soc. 1975, 97, 1354) of six atoms in order: { centre, normal, z: each one's height over the
 *  mean plane, Q in Å, theta 0° to 180° and phi 0° to 360° }. Seen with the normal towards the eye the atoms run clockwise. */
export function puckering(atoms) {
  const centre = V.scale(sum(atoms.map((a) => a.p)), 1 / 6), r = atoms.map((a) => V.sub(a.p, centre));
  const wave = (f) => sum(r.map((v, j) => V.scale(v, f(j * Math.PI / 3))));
  const normal = V.norm(V.cross(wave(Math.sin), wave(Math.cos))), z = r.map((v) => V.dot(v, normal));
  const a = Math.sqrt(1 / 3) * z.reduce((s, h, j) => s + h * Math.cos(2 * j * Math.PI / 3), 0), b = -Math.sqrt(1 / 3) * z.reduce((s, h, j) => s + h * Math.sin(2 * j * Math.PI / 3), 0);
  const q2 = Math.hypot(a, b), q3 = Math.sqrt(1 / 6) * z.reduce((s, h, j) => s + (j % 2 ? -h : h), 0);
  return { centre, normal, z, Q: Math.hypot(q2, q3), theta: Math.atan2(q2, q3) * DEG, phi: (Math.atan2(b, a) * DEG + 360) % 360 };
}

const LEAST = 0.12;                                   // Å: a ring that is puckered less is called planar. Cyclohexane has 0.56
/** On the sphere of puckered rings the chairs are the poles, boats and twist-boats take turns on the equator (every 30° of phi), and
 *  half-chairs (theta 51°) and envelopes (55°) lie between. Envelopes go with the half-chairs. */
export function kindOf({ Q, theta, phi }) {
  if (Q < LEAST) return 'Planar';
  const off = Math.min(theta, 180 - theta);
  if (off < 27) return 'Chair';
  if (off < 72) return 'Half-chair';
  return Math.abs(((phi + 30) % 60) - 30) < 15 ? 'Boat' : 'Twist-boat';
}

// ---- the groups on a ring

/** A-values in kcal/mol: how much lower a cyclohexane with this one group is when it is equatorial. By what the group is made of, as `make`
 *  writes it: [A-value, the group in words]. From the tables students meet (Eliel and Wilen, Stereochemistry of Organic Compounds, and handouts after it). */
const A_VALUES = {
  F: [0.24, 'F'], Cl: [0.43, 'Cl'], Br: [0.38, 'Br'], I: [0.43, 'I'],
  OH: [0.87, 'OH'], 'O(CH3)': [0.6, 'OCH₃'], 'O(CH2(CH3))': [0.9, 'OCH₂CH₃'], 'O(C(=O)(CH3))': [0.68, 'OCOCH₃'],
  SH: [0.9, 'SH'], 'S(CH3)': [1.0, 'SCH₃'],
  NH2: [1.6, 'NH₂'], 'NH3+': [1.9, 'NH₃⁺'], 'NH(CH3)': [1.0, 'NHCH₃'], 'N(CH3)(CH3)': [2.1, 'N(CH₃)₂'], 'N+(CH3)(CH3)(CH3)': [2.4, 'N(CH₃)₃⁺'], 'N+(=O)(O-)': [1.1, 'NO₂'],
  CH3: [1.74, 'CH₃'], 'CH2(CH3)': [1.79, 'CH₂CH₃'], 'CH(CH3)(CH3)': [2.21, 'CH(CH₃)₂'], 'C(CH3)(CH3)(CH3)': [4.9, 'C(CH₃)₃'],
  'C(F)(F)(F)': [2.4, 'CF₃'], 'CH2(OH)': [1.76, 'CH₂OH'], 'CH(=CH2)': [1.35, 'CH=CH₂'], 'C(#CH)': [0.41, 'C≡CH'], 'C(#N)': [0.2, 'CN'],
  'C(=O)(OH)': [1.35, 'COOH'], 'C(=O)(O-)': [1.92, 'COO⁻'], 'C(=O)(O(CH3))': [1.27, 'COOCH₃'], 'C(=O)(O(CH2(CH3)))': [1.2, 'COOCH₂CH₃'], 'C(=O)(CH3)': [1.17, 'COCH₃'],
};
const PHENYL = [2.8, 'C₆H₅'];

/** What a group is made of, the same however it is drawn, or null when it runs in a ring or is larger than anything in the table. */
function make(mol, x, from) {
  const seen = new Set([from]);
  const write = (a, before) => {
    if (seen.has(a) || seen.size > 20) return null;
    seen.add(a);
    let h = 0;
    const parts = [];
    for (const b of a.bonds) {
      const n = other(b, a);
      if (n === before) continue;
      if (n.el === 1 && !n.q && n.bonds.length === 1) { h++; continue; }
      const t = write(n, a);
      if (t == null) return null;
      parts.push(`(${['', '', '=', '#'][b.order]}${t})`);
    }
    return `${EL[a.el].sym}${h ? `H${h > 1 ? h : ''}` : ''}${a.q ? (Math.abs(a.q) > 1 ? Math.abs(a.q) : '') + (a.q > 0 ? '+' : '-') : ''}${parts.sort().join('')}`;
  };
  return write(x, from);
}

/** The atoms from x on, without passing any of `stop`. */
function beyond(x, stop) {
  const seen = new Set([x]);
  for (const todo = [x]; todo.length;) for (const n of neighbours(todo.pop())) if (!seen.has(n) && !stop.has(n)) { seen.add(n); todo.push(n); }
  return seen;
}

/** The directions in which an atom of the ring holds something outside it, with that of a lone pair last: { groups: [atom…], dirs }. */
function outside(a, inRing, sn) {
  const groups = neighbours(a).filter((n) => !inRing.has(n)), dirs = groups.map((n) => dirTo(a, n));
  if (sn === 4 && dirs.length === 1) dirs.push(V.norm(V.scale(sum(neighbours(a).map((n) => dirTo(a, n))), -1)));
  return { groups, dirs };
}

/** What stands on the ring: [{ at: the ring's atom, atom, bond, place: 'axial', 'equatorial', 'isoclinal' (between the two, as on some atoms of a
 *  twist-boat) or 'in plane' (on a flat atom), up: 1 on the side of the normal or -1, above: whether it points up in the drawing, text, a: the A-value or null, ring: it goes on in another ring, atoms }…]. */
function groupsOn(mol, atoms, normal) {
  const d = perceive(mol).atom, inRing = new Set(atoms), out = [];
  for (const at of atoms) {
    const { groups, dirs } = outside(at, inRing, d[at.i].sn), high = dirs.map((v) => V.dot(v, normal));
    groups.forEach((atom, k) => {
      const rest = high[1 - k], steep = Math.abs(high[k]), side = beyond(atom, new Set([at])), ring = atoms.some((x) => side.has(x)) || neighbours(at).some((n) => n !== atom && side.has(n));
      let place = 'in plane';
      if (d[at.i].sn === 4 && dirs.length === 2) place = Math.abs(steep - Math.abs(rest)) < 0.2 ? 'isoclinal' : steep > Math.abs(rest) ? 'axial' : 'equatorial';
      const label = groupLabel(mol, atom, at), plain = atom.el === 1 && !atom.q, known = plain ? [0, 'H'] : ring ? null : label === PHENYL[1] ? PHENYL : A_VALUES[make(mol, atom, at)];
      // of two groups on one atom one is on each side, also when a flat ring atom's neighbour tips them both a little
      const up = rest == null ? (high[k] < 0 ? -1 : 1) : high[k] >= rest ? 1 : -1;
      out.push({ at, atom, bond: mol.bondBetween(at, atom), place, up, text: known ? known[1] : label, a: known ? known[0] : null, ring, above: true, atoms: ring ? [atom] : [...side] });
    });
  }
  return out;
}

// ---- the whole ring

/** Everything about one ring: { key, atoms, kind, envelope, Q, theta, phi, normal, centre, z, torsions, groups, held: why it cannot flip or '' , chairs }. */
function read(mol, atoms) {
  const p = puckering(atoms), kind = kindOf(p), groups = groupsOn(mol, atoms, p.normal);
  const ring = {
    key: atoms.map((a) => a.i).sort((x, y) => x - y).join('-'), atoms, kind, ...p, groups,
    envelope: kind === 'Half-chair' && Math.abs(((p.phi + 30) % 60) - 30) < 15,
    torsions: atoms.map((a, j) => V.dihedral(a.p, atoms[(j + 1) % 6].p, atoms[(j + 2) % 6].p, atoms[(j + 3) % 6].p) * DEG),
  };
  const { way } = corners(ring);
  for (const g of groups) g.above = g.up * way > 0;
  ring.held = whyHeld(mol, ring);
  ring.chairs = compare(mol, ring);
  return ring;
}

/** All six-membered rings that are not aromatic, as they are now. */
export const ringConformations = (mol) => sixRings(mol).map((atoms) => read(mol, atoms));

/** The two chairs by A-values: { here, there: the sums in kcal/mol of what is axial in this chair and in the other, gap: there − here, missing: groups without a value }.
 *  With any missing all three are null: a sum of the others would pass for the whole. */
function compare(mol, { kind, groups, held }) {
  if (kind !== 'Chair' || held) return null;
  const missing = [...new Set(groups.filter((g) => g.a == null && g.place !== 'in plane').map((g) => g.text))];
  const add = (place) => (missing.length ? null : groups.filter((g) => g.place === place).reduce((s, g) => s + g.a, 0));
  const here = add('axial'), there = add('equatorial');
  return { here, there, gap: missing.length ? null : there - here, missing };
}

/** The pieces that hang on the ring: [{ atoms: Set, ends: [{ j: the place in the ring, first: the atom there }…] }…]. */
function piecesOn(atoms) {
  const inRing = new Set(atoms), out = [];
  atoms.forEach((a, j) => {
    for (const first of neighbours(a)) {
      if (inRing.has(first)) continue;
      const known = out.find((p) => p.atoms.has(first));
      if (known) known.ends.push({ j, first }); else out.push({ atoms: beyond(first, inRing), ends: [{ j, first }] });
    }
  });
  return out;
}

/** How many atoms the shortest way from x to y has, inside `among`. */
function stepsBetween(x, y, among) {
  const seen = new Set([x]);
  for (let edge = [x], n = 1; edge.length; n++) {
    if (edge.includes(y)) return n;
    edge = edge.flatMap((a) => neighbours(a).filter((b) => among.has(b) && !seen.has(b) && seen.add(b)));
  }
  return Infinity;
}

/** Why a ring cannot flip, as far as its bonds and faces tell, or ''. What only strain forbids is found by trying (flipRing). */
function whyHeld(mol, { atoms, kind, groups }) {
  if (kind === 'Planar') return 'This ring is flat: there is nothing to flip';
  const d = perceive(mol).atom, inRing = new Set(atoms);
  if (atoms.some((a) => d[a.i].sn > 4 || neighbours(a).filter((n) => !inRing.has(n)).length > 2)) return 'An atom of this ring has more than four neighbours or lone pairs: Vesper does not flip it';
  for (const { atoms: piece, ends } of piecesOn(atoms)) {
    for (const [k, p] of ends.entries()) for (const q of ends.slice(0, k)) {
      const apart = Math.min(Math.abs(p.j - q.j), 6 - Math.abs(p.j - q.j)), steps = stepsBetween(p.first, q.first, piece);
      if (apart > 1) return steps <= 4 ? 'This ring is bridged: the bridge holds its shape, so it cannot flip' : 'This ring is bridged by a longer chain: Vesper does not flip such rings';
      if (apart !== 1 || steps > 6 || p.first === q.first) continue;
      const [a, b] = [p, q].map((e) => groups.find((g) => g.at === atoms[e.j] && g.atom === e.first));
      if (!isBoat({ kind }) && a.place !== 'in plane' && b.place !== 'in plane' && a.up !== b.up) return 'This ring is trans-fused to another: flipped, the bonds to that ring would point straight away from each other, so it cannot flip';
    }
  }
  return '';
}

// ---- the flip

/** The S and P with three neighbours and a lone pair that have a hand to keep (N turns over by itself): all but those with two groups that are
 *  surely the same. Also beside an aromatic ring, where perceive lets the ring share the lone pair (see `hands` in stereo.js). Every atom's class is split by
 *  those of its neighbours until none splits more. That tells open chains apart for certain, but not rings (cis and trans, dicyclopropylmethyl and
 *  norbornyl), so a group with a ring in it, or with a centre that has a hand but no label, counts as unlike any other: to refuse a flip does no harm. */
function handed(mol) {
  const d = perceive(mol), list = mol.atoms.filter((a) => (a.el === 16 || a.el === 15) && a.bonds.length === 3 && d.atom[a.i].lp === 1);
  const marks = stereoLabels(mol), order = (b) => `${d.bond.get(b).aromatic ? 1.5 : b.order}${marks.get(b) || ''}`;
  let kind = mol.atoms.map((a) => `${a.el}.${a.q}.${marks.get(a) || ''}`);
  for (let count = 0; ;) {
    const seen = new Map(), next = mol.atoms.map((a) => [kind[a.i], ...a.bonds.map((b) => `${order(b)}:${kind[other(b, a).i]}`).sort()].join());
    kind = next.map((k) => { if (!seen.has(k)) seen.set(k, seen.size); return seen.get(k); });
    if (seen.size === count) break;
    count = seen.size;
  }
  const sure = (x) => !d.atom[x.i].inRing && (marks.has(x) || x.bonds.length < 4 || new Set(neighbours(x).map((n) => kind[n.i])).size < x.bonds.length);
  return new Set(list.filter((a) => new Set(a.bonds.map((b) => { const n = other(b, a); return [...beyond(n, new Set([a]))].every(sure) ? `${order(b)}:${kind[n.i]}` : n; })).size === 3));
}

/** The hand of every atom with four neighbours, and of those in `three` (flat below 0.1, as for `stereoKind`), and every label. */
const handsOf = (mol, three) => [
  ...mol.atoms.map((a) => {
    const four = a.bonds.length === 4, v = four ? corner(neighbours(a)) : three.has(a) ? corner([a, ...neighbours(a)]) : 0;
    return Math.abs(v) > (four ? FLAT : 0.1) ? Math.sign(v) : 0;
  }),
  ...[...stereoLabels(mol)].map(([x, t]) => `${x.order ? `${x.a.i}-${x.b.i}` : x.i}${t}`),
].join();

const turnFrom = (u, r) => { const e = V.norm(V.addScaled(r, u, -V.dot(r, u))); return [u, e, V.cross(u, e)]; };
/** Moves atoms as one stiff body, from the axes `from` at the point p to the axes `to` at q. */
function carry(list, p, from, q, to) {
  for (const x of list) { const v = V.sub(x.p, p); x.p = V.add(q, sum(from.map((e, k) => V.scale(to[k], V.dot(v, e))))); }
}

/** Puts the ring's atoms on the other side of its mean plane. At each of them the two groups change place in the mirrored ring, so that its hand
 *  stays: what was axial and up is equatorial and up. Each group moves as a stiff body. */
function turnOver(mol, atoms) {
  const d = perceive(mol).atom, inRing = new Set(atoms), { centre, normal } = puckering(atoms);
  const mirror = (v) => V.addScaled(v, normal, -2 * V.dot(v, normal));
  const was = atoms.map((a) => a.p), to = was.map((p) => V.add(centre, mirror(V.sub(p, centre)))), pieces = piecesOn(atoms);
  const places = atoms.map((a) => { const { groups, dirs } = outside(a, inRing, d[a.i].sn); return groups.map((g, k) => ({ g, from: dirs[k], to: mirror(dirs.length === 2 ? dirs[1 - k] : dirs[k]) })); });
  for (const { atoms: piece, ends } of pieces) {
    const { j } = ends[0], back = (j + 5) % 6, seat = (e) => places[e.j].find((x) => x.g === e.first), one = seat(ends[0]);
    if (ends.every((e) => e.j === j)) {               // one bond, or a ring that has just this atom in common
      const axis = (way) => (ends.length === 1 ? one[way] : V.norm(V.add(one[way], seat(ends[1])[way])));
      const side = (way, p) => (ends.length === 1 ? V.sub(p[back], p[j]) : one[way]);
      carry(piece, was[j], turnFrom(axis('from'), side('from', was)), to[j], turnFrom(axis('to'), side('to', to)));
    } else for (const e of ends) e.first.p = V.addScaled(to[e.j], seat(e).to, V.dist(e.first.p, was[e.j]));      // a fused ring: the force field brings the rest of it along
  }
  atoms.forEach((a, k) => { a.p = to[k]; });
  return pieces.some((p) => new Set(p.ends.map((e) => e.j)).size > 1);
}

const HOLD = 200;                                     // kcal/mol/Å²: the springs that keep a ring in its new shape while the rest follows
/** Lets everything settle, `atoms` held at the points `at` first. */
function settleWith(ff, atoms, at) {
  ff.pins = atoms.map((a, k) => ({ i: a.i, t: at[k], k: HOLD }));
  ff.load();
  ff.minimize(800);
  ff.pins = [];
  const e = ff.minimize(4000);
  ff.sync();
  return e;
}

/** Presses a ring into each of its two chairs in turn, settles, and leaves the molecule in the lower of those that `good` accepts, or, when that is
 *  lower or none is accepted, as it was. Returns the energy, Infinity for a shape that is not accepted. */
function pressChair(mol, ff, ring, good, energy) {
  const places = () => mol.atoms.map((a) => [...a.p]), put = (at) => mol.atoms.forEach((a, k) => { a.p = [...at[k]]; }), start = places();      // copies: the force field writes into the atoms' own
  let best = { energy: good() ? energy : Infinity, at: start };
  for (const s of [1, -1]) {
    put(start);
    const { normal, z } = puckering(ring), e = settleWith(ff, ring, ring.map((a, j) => V.addScaled(a.p, normal, (j % 2 ? -s : s) * 0.24 - z[j])));
    if (good() && e < best.energy) best = { energy: e, at: places() };
  }
  put(best.at);
  return best.energy;
}

export const isBoat = ({ kind }) => kind === 'Boat' || kind === 'Twist-boat';

/** Flips a ring (its number in ringConformations, from 0) and settles the molecule: a chair into the other chair, a half-chair into its mirror image, and
 *  a boat, which lies on the way between the chairs, into the lower of them. R, S, E and Z stay. Returns { ok: true } or, with nothing moved, { ok: false, why }. */
export function flipRing(mol, index) {
  const atoms = sixRings(mol)[index], no = (why) => ({ ok: false, why });
  if (!atoms) return no('There is no such ring');
  const before = read(mol, atoms);
  if (before.held) return no(before.held);
  const copy = mol.clone(), mine = sixRings(copy), ring = mine[index], three = handed(copy), hands = handsOf(copy, three), boat = isBoat(before);
  const now = (r) => kindOf(puckering(r)), chairs = mine.filter((r) => r !== ring && now(r) === 'Chair');
  const good = () => {
    if (handsOf(copy, three) !== hands || now(ring) !== (boat ? 'Chair' : before.kind)) return false;
    const { z } = puckering(ring), size = (list) => Math.hypot(...list);
    return boat || z.reduce((s, h, j) => s + h * before.z[j], 0) < -0.5 * size(z) * size(before.z);
  };
  /** What else was a chair may have stopped half-way, as a boat. */
  const pressAll = (energy) => { for (const r of before.kind === 'Chair' ? [...chairs, ring] : chairs) if (now(r) !== 'Chair') energy = pressChair(copy, ff, r, good, energy); return energy; };
  const ff = new ForceField(copy), start = copy.atoms.map((a) => [...a.p]);
  if (boat) pressAll(pressChair(copy, ff, ring, good, Infinity));
  else {
    // a ring fused to it has to flip as well. Where that fails from this ring, it may work from the other
    const joined = chairs.filter((r) => r.filter((a) => ring.includes(a)).length === 2);
    let best = null;
    for (const first of [ring, ...joined]) {
      copy.atoms.forEach((a, k) => { a.p = [...start[k]]; });
      const fused = turnOver(copy, first);
      let energy = settleWith(ff, fused ? first : [], first.map((a) => [...a.p]));
      if (fused) energy = pressAll(energy);
      if (!good()) continue;
      const left = chairs.filter((r) => now(r) !== 'Chair').length;      // a neighbour that stays a boat is the second best
      if (!best || left < best.left || (left === best.left && energy < best.energy)) best = { left, energy, at: copy.atoms.map((a) => [...a.p]) };
      if (!left) break;
    }
    if (best) copy.atoms.forEach((a, k) => { a.p = best.at[k]; });
  }
  if (!good() && handsOf(copy, three) !== hands) return no('Vesper found no way to flip this ring that surely keeps the stereochemistry');
  if (!good() && now(ring) === 'Planar') return no('This ring settles flat: there is no other shape to flip it to');
  if (!good()) return no(boat ? 'The rest of the molecule holds this ring: it does not stay in a chair' : 'The rest of the molecule holds this ring: flipped, it does not stay so');
  mol.atoms.forEach((a, k) => { a.p = [...copy.atoms[k].p]; });
  return { ok: true };
}

// ---- in words

export const PLACES = ['axial', 'equatorial', 'isoclinal'];
/** The groups in one place: 'CH₃, 5 × H', or ''. A bond that belongs to another ring is called just that. */
export function groupWords({ groups }, place) {
  const count = new Map();
  for (const g of groups) if (g.place === place) { const t = g.ring ? 'ring bond' : g.text; count.set(t, (count.get(t) || 0) + 1); }
  return [...count].sort(([p], [q]) => (p === 'H') - (q === 'H')).map(([t, n]) => (n > 1 ? `${n} × ${t}` : t)).join(', ');
}

export const kjText = (kcal) => `${(kcal * KJ).toFixed(1)} kJ/mol`;
/** Which chair the A-values favour, in a line, or '' where they say nothing. */
export function chairWords({ chairs, kind, held }) {
  if (!chairs) return held ? `${held}.` : '';
  if (chairs.gap == null) return `No comparison of the two chairs: the table has no A‑value for ${chairs.missing.join(', ')}.`;
  if (Math.abs(chairs.gap) < 0.005) return chairs.here ? 'By A‑values the two chairs are alike.' : 'The two chairs are alike.';
  return `${chairs.gap > 0 ? 'This chair' : 'The other chair'} is lower by about ${kjText(Math.abs(chairs.gap))} by A‑values.`;
}
/** What to know about the kind of ring, or ''. */
export const kindNote = ({ kind, envelope, atoms }) => ({
  Chair: atoms.some((a) => a.el !== 6 || a.bonds.some((b) => b.order > 1)) ? 'A‑values are measured on cyclohexane: for this ring they are a rough guide.' : '',
  'Half-chair': `${envelope ? 'Close to an envelope: five atoms nearly in a plane. ' : ''}Next to a flat atom one says pseudoaxial and pseudoequatorial.`,
  Boat: 'The axial bonds at the bow and the stern are the flagpoles.',
  'Twist-boat': 'Isoclinal bonds are neither axial nor equatorial.',
  Planar: 'On a flat ring the bonds are neither axial nor equatorial.',
}[kind]);

// ---- how it is looked at, and drawn

const LIFT = 17 / DEG, TURN = 19 / DEG;               // how far from above, and turned aside, so that a chair looks as in a textbook

/** Which atom stands to the right, which way they run, and how the ring is turned: { at, way: 1 when they run clockwise in ring order seen from above, turn }.
 *  The first two go by the bonds alone, so a flip leaves every atom at its corner. The two chairs are turned to different sides, or one of them would hide its own atoms. A pyranose stands as sugars are drawn: O behind to the right, C1 to the right. */
function standing(ring) {
  const { at, way } = corners(ring), high = way * ring.z[at];
  return { at, way, turn: high < (ring.kind === 'Chair' ? 0 : -0.1) ? -TURN : TURN };
}

function corners({ atoms, groups }) {
  const oxygens = atoms.filter((a) => a.el === 8);
  if (oxygens.length === 1) {
    const o = atoms.indexOf(oxygens[0]), holds = (j) => groups.some((g) => g.at === atoms[j] && g.atom.el === 8), next = (o + 1) % 6, last = (o + 5) % 6;
    return holds(last) && !holds(next) ? { at: last, way: -1 } : { at: next, way: 1 };
  }
  const size = (j) => Math.max(0, ...groups.filter((g) => g.at === atoms[j] && g.atom.el !== 1).map((g) => 1000 * !g.ring + g.atoms.length));
  return { at: [0, 1, 2, 3, 4, 5].reduce((p, q) => (size(q) > size(p) ? q : p)), way: 1 };
}

/** How to look at the ring as it is drawn: { right, up, back }, back towards the eye. */
export function ringView(ring) {
  const { at, way, turn } = standing(ring), over = V.scale(ring.normal, way), out = V.sub(ring.atoms[at].p, ring.centre);
  const right = V.rotate(V.norm(V.addScaled(out, over, -V.dot(out, over))), over, -turn), away = V.cross(over, right);
  return { right, up: V.add(V.scale(over, Math.cos(LIFT)), V.scale(away, Math.sin(LIFT))), back: V.add(V.scale(over, Math.sin(LIFT)), V.scale(away, -Math.cos(LIFT))) };
}

const TONES = { axial: 0, equatorial: 2, isoclinal: 1 };
/** Which of the four colours of the theme (--cip1 to --cip4) a place has. */
export const toneOf = (place) => TONES[place] ?? 3;
const INK = { ...PAPER, soft: '#555555', ground: '#ffffff', tones: ['#c9286a', '#a85a00', '#1b6fb8', '#646b78'] };
const VARS = { ...PAGE, soft: 'var(--soft)', ground: 'var(--raised)', tones: [1, 2, 3, 4].map((k) => `var(--cip${k})`) };
const SCALE = 31, SIZE = 0.8;                         // pixels to an ångström, and the letters against those of the Newman projection

/** Where everything stands: { bonds: [{ from, to, order, far, tone }…], letters, labels: [{ x, y, half, group }…], box: [left, top, right, bottom] }. An ideal ring
 *  of its kind, with ideal axial and equatorial bonds, so that a trembling molecule does not make a trembling drawing. */
export function layRing(ring) {
  const { at, way, turn } = standing(ring), { atoms, z, groups, kind } = ring;
  const seen = ([x, y, h]) => [SCALE * x, -SCALE * (h * Math.cos(LIFT) + y * Math.sin(LIFT)), y * Math.cos(LIFT) - h * Math.sin(LIFT)];      // to the right, down, away
  const round = atoms.map((a, j) => { const t = turn - way * (j - at) * Math.PI / 3; return [Math.cos(t), Math.sin(t)]; });
  const high = z.map((h) => way * (kind === 'Chair' ? Math.sign(h) * 0.26 : kind === 'Planar' ? 0 : Math.round(h * 20) / 20)), solid = round.map(([x, y], j) => [1.46 * x, 1.46 * y, high[j]]);
  const flat = solid.map(seen), bonds = [], labels = [];
  atoms.forEach((a, j) => {
    const b = (j + 1) % 6, bond = a.bonds.find((x) => other(x, a) === atoms[b]);
    bonds.push({ from: flat[j], to: flat[b], order: bond.order, far: (flat[j][2] + flat[b][2]) / 2, tone: null });
  });
  const boxes = atoms.flatMap((a, j) => {             // what a label keeps clear of: the atoms and bonds of the ring
    const [p, q] = [flat[j], flat[(j + 1) % 6]];
    return [0, 0.25, 0.5, 0.75].map((t) => ({ x: p[0] + (q[0] - p[0]) * t, y: p[1] + (q[1] - p[1]) * t, half: t || a.el === 6 ? 2 : 6, tall: t || a.el === 6 ? 2 : 7 }));
  });
  const meet = (p, q) => Math.max(0, p.half + q.half + 1.5 - Math.abs(p.x - q.x)) * Math.max(0, p.tall + q.tall + 0.5 - Math.abs(p.y - q.y));
  // where the bond to a label would run through another label, and the points of a bond
  const along = (p, q) => [0.4, 0.7, 0.95].map((t) => ({ x: p[0] + (q[0] - p[0]) * t, y: p[1] + (q[1] - p[1]) * t, half: 1, tall: 1 })), names = [];
  const place = (g) => {
    const j = atoms.indexOf(g.at), [x, y] = round[j], up = way * g.up, small = g.text === 'H';
    const dir = { axial: [0, 0, up], equatorial: [0.943 * x, 0.943 * y, 0.333 * up], isoclinal: [0.816 * x, 0.816 * y, 0.577 * up], 'in plane': [x, y, 0] }[g.place];
    let best = null;
    // straight out if it can, then a little aside, as one does by hand where two long names stand side by side
    const tries = [0, 0.2, -0.2, 0.4, -0.4, 0.6, -0.6].flatMap((lean) => (small ? [0.62, 0.8, 0.5, 1, 1.2] : lean ? [0.85, 1.05, 1.3, 1.6, 1.9, 2.3, 2.7] : [0.85, 1.05, 0.7, 1.3, 1.6, 1.9]).map((long) => [long, lean]));
    for (const [long, lean] of tries) {
      if (lean && best.on < 5 && best.cost < 40) break;                // a bond that only brushes a name stays upright
      const flown = seen(solid[j].map((c, k) => c + long * dir[k])), [fx, fy] = [flown[0] - flat[j][0], flown[1] - flat[j][1]];
      const to = [flat[j][0] + fx * Math.cos(lean) - fy * Math.sin(lean), flat[j][1] + fx * Math.sin(lean) + fy * Math.cos(lean), flown[2]], dx = to[0] - flat[j][0], dy = to[1] - flat[j][1], l = Math.hypot(dx, dy) || 1, half = SIZE * wide(g.text) / 2, tall = 6;
      const reach = Math.min(half / (Math.abs(dx / l) || 1e-6), tall / (Math.abs(dy / l) || 1e-6)) + 2;      // the label begins where the bond ends
      const box = { x: to[0] + dx / l * reach, y: to[1] + dy / l * reach, half, tall }, on = boxes.reduce((s, b) => s + meet(box, b), 0), cost = on + along(flat[j], to).reduce((s, p) => s + names.reduce((t, b) => t + meet(p, b), 0), 0);
      if (!best || cost < best.cost - 0.01) best = { cost, on, box, to };
      if (!cost) break;
    }
    boxes.push(best.box, ...along(flat[j], best.to).slice(0, 2));
    names.push(best.box);
    bonds.push({ from: flat[j], to: best.to, order: g.bond.order, far: (flat[j][2] + best.to[2]) / 2, tone: toneOf(g.place) });
    labels.push({ ...best.box, group: g });
  };
  for (const g of [...groups].sort((p, q) => (p.text === 'H') - (q.text === 'H'))) place(g);
  const letters = atoms.flatMap((a, j) => (a.el === 6 && !a.q ? [] : [{ x: flat[j][0], y: flat[j][1], atom: a }]));
  const ends = [...labels, ...letters.map((l) => ({ ...l, half: 8, tall: 8 })), ...flat.map(([x, y]) => ({ x, y, half: 2, tall: 2 }))];
  const box = [Math.min(...ends.map((e) => e.x - e.half)) - 3, Math.min(...ends.map((e) => e.y - e.tall)) - 3, Math.max(...ends.map((e) => e.x + e.half)) + 3, Math.max(...ends.map((e) => e.y + e.tall)) + 3];
  return { bonds, letters, labels, box };
}

function figure(ring, hue) {
  const { bonds, letters, labels, box } = layRing(ring), out = [];
  const path = (p, q, colour, width) => `<path d="M${n1(p[0])} ${n1(p[1])}L${n1(q[0])} ${n1(q[1])}" stroke="${colour}" stroke-width="${width}"/>`;
  for (const b of [...bonds].sort((p, q) => q.far - p.far)) {      // the far ones first: a near one has a rim that cuts them
    const colour = b.tone == null || b.tone === 3 ? hue.line : hue.tones[b.tone], [p, q] = [b.from, b.to], l = Math.hypot(q[0] - p[0], q[1] - p[1]) || 1;
    const rim = (t) => [p[0] + (q[0] - p[0]) * t, p[1] + (q[1] - p[1]) * t];
    out.push(path(rim(0.16), rim(0.84), hue.ground, 6), path(p, q, colour, b.tone == null ? 2.2 : 1.8));
    if (b.order < 2) continue;
    let [x, y] = [-(q[1] - p[1]) / l * 3.6, (q[0] - p[0]) / l * 3.6];
    if ((p[0] + q[0]) / 2 * x + (p[1] + q[1]) / 2 * y > 0) [x, y] = [-x, -y];      // the second line on the side of the ring's middle
    for (const s of b.order > 2 ? [1, -1] : [1]) out.push(path([rim(0.14)[0] + s * x, rim(0.14)[1] + s * y], [rim(0.86)[0] + s * x, rim(0.86)[1] + s * y], colour, 1.8));
  }
  for (const { x, y, atom } of letters) {
    const q = atom.q ? `${Math.abs(atom.q) > 1 ? Math.abs(atom.q) : ''}${atom.q > 0 ? '+' : '−'}` : '';
    out.push(`<circle cx="${n1(x)}" cy="${n1(y)}" r="7.5" fill="${hue.ground}"/><text class="atom" x="${n1(x)}" y="${n1(y + 4.6)}" text-anchor="middle" font-size="13" font-weight="700" fill="${HUES[atom.el] ? hue[HUES[atom.el]] : hue.line}">${EL[atom.el].sym}${q ? `<tspan dy="-4" font-size="9">${q}</tspan>` : ''}</text>`);
  }
  for (const { x, y, half, group } of labels) {
    let dy = 0;
    const html = runs(group.text).map((r) => { const by = (r.dy - dy) * SIZE; dy = r.dy; return `<tspan${by ? ` dy="${n1(by)}"` : ''}${r.size === FONT ? '' : ` font-size="${n1(r.size * SIZE)}"`}>${esc(r.text)}</tspan>`; }).join('');
    out.push(`<text class="group ${group.place.replace(' ', '-')}" x="${n1(x - half)}" y="${n1(y + 4.3)}" fill="${group.place === 'in plane' ? hue.line : hue.tones[toneOf(group.place)]}">${html}</text>`);
  }
  return { box, body: out.join('\n') };
}

/** The drawing of one ring as the text of an SVG file, on white with its groups and what the A-values say under it. `page`: for Vesper's own page
 *  instead, in its colours and without words. */
export function ringSvg(ring, { title = '', page = false } = {}) {
  const { box: [left, top, right, bottom], body } = figure(ring, page ? VARS : INK), w = right - left, h = bottom - top;
  const what = `${ring.kind[0].toLowerCase()}${ring.kind.slice(1)} ring${['axial', 'equatorial'].map((p) => [p, groupWords(ring, p)]).filter(([, t]) => t).map(([p, t]) => `, ${p}: ${t}`).join('')}`, name = `${title ? `${title}: ` : ''}${what}`;
  const font = `font-family="Arial, Helvetica, sans-serif" font-size="${FONT * SIZE}"`;
  if (page) return `<svg xmlns="http://www.w3.org/2000/svg" width="${n1(w)}" height="${n1(h)}" viewBox="${n1(left)} ${n1(top)} ${n1(w)} ${n1(h)}" role="img" aria-label="${esc(name)}"><g ${font} stroke-linecap="round">${body}</g></svg>`;
  const width = 600, room = width - 60, scale = Math.min(2, room / w), rows = [];
  const add = (text, size, colour, first = 19) => {
    let line = '', gap = first;
    const put = () => { rows.push({ text: line, size, colour, gap }); gap = size + 5; line = ''; };
    for (const word of text.split(' ')) for (const bit of widthOf(word, size) > room ? word.match(/.{1,24}/gu) : [word]) {
      if (line && widthOf(`${line} ${bit}`, size) > room) put();
      line = line ? `${line} ${bit}` : bit;
    }
    put();
  };
  add(`${title ? `${title}: ` : ''}${title ? ring.kind.toLowerCase() : ring.kind} ring`, 17, INK.line, 28);
  const head = rows.length;
  for (const p of PLACES) { const t = groupWords(ring, p); if (t) add(`${p[0].toUpperCase()}${p.slice(1)}: ${t}`, 14, INK.tones[toneOf(p)], 22); }
  const says = chairWords(ring);
  if (says) add(says, 13, INK.line, 22);
  if (kindNote(ring)) add(kindNote(ring), 13, INK.line);
  add(`Puckering (Cremer–Pople): Q ${ring.Q.toFixed(2)} Å, θ ${ring.theta.toFixed(0)}°, φ ${ring.phi.toFixed(0)}°.`, 13, INK.line);
  add(`Drawn by Vesper as an ideal ring of its kind.${ring.chairs ? ' A‑values are estimates for cyclohexane with one group: groups that touch each other are not counted.' : ''}`, 12, INK.soft, 24);
  let y = 0, middle = 0;
  const words = rows.map((r, k) => { if (k === head) { middle = y + 16; y += 26 + scale * h; } y += r.gap; return `<text x="30" y="${n1(y)}" font-size="${r.size}" fill="${r.colour}">${esc(r.text)}</text>`; }).join('\n');
  return `<svg xmlns="http://www.w3.org/2000/svg" width="${width}" height="${n1(y + 16)}" viewBox="0 0 ${width} ${n1(y + 16)}" role="img">
<title>${esc(name)}</title>
<rect width="${width}" height="${n1(y + 16)}" fill="#ffffff"/>
<g ${font} stroke-linecap="round">
<g transform="translate(${n1(width / 2 - scale * (left + right) / 2)} ${n1(middle - scale * top)}) scale(${n1(scale)})">
${body}
</g>
${words}
</g>
</svg>
`;
}
