// R and S at stereocentres, E and Z at double bonds: the Cahn-Ingold-Prelog rules, as far as rule 1
// (atomic number, sphere by sphere outwards, with duplicate atoms for multiple bonds and ring closures).
// Where rule 1 leaves a tie that the later rules would break, no label is given.
import { perceive } from './chem.js';
import { neighbours, other } from './molecule.js';
import * as V from './vec.js';

const DEPTH = 8;

/** A place in the tree of paths leading away from a stereocentre. A duplicate has a number but no atom. */
const node = (atom, z, from, path) => ({ atom, z, from, path });

function children(n) {
  if (!n.atom) return [];
  const out = [];
  for (const b of n.atom.bonds) {
    const x = other(b, n.atom);
    if (x === n.from) {                                        // the way we came: a multiple bond leaves duplicates of it
      for (let k = 1; k < b.order; k++) out.push(node(null, x.el, n.atom, null));
      continue;
    }
    if (n.path.has(x)) out.push(node(null, x.el, n.atom, null));              // a ring closes: a duplicate ends the path
    else out.push(node(x, x.el, n.atom, new Set(n.path).add(x)));
    for (let k = 1; k < b.order; k++) out.push(node(null, x.el, n.atom, null));
  }
  // highest first; equal atoms by what they carry in turn
  const key = (c) => (c.atom ? neighbours(c.atom).filter((y) => y !== c.from).map((y) => y.el).sort((p, q) => q - p) : []);
  return out.map((c) => ({ c, k: key(c) })).sort((p, q) => q.c.z - p.c.z || lex(q.k, p.k)).map((t) => t.c);
}

function lex(a, b) {
  for (let i = 0; i < Math.max(a.length, b.length); i++) {
    const d = (a[i] || 0) - (b[i] || 0);
    if (d) return d;
  }
  return 0;
}

/** Above zero when branch a outranks branch b at `centre`, below when b outranks a, zero for a tie. */
function compare(centre, a, b) {
  if (a.el !== b.el) return a.el - b.el;
  let A = [[node(a, a.el, centre, new Set([centre, a]))]], B = [[node(b, b.el, centre, new Set([centre, b]))]];
  for (let depth = 0; depth < DEPTH; depth++) {
    const nextA = A.flat().map(children), nextB = B.flat().map(children);
    if (!nextA.flat().length && !nextB.flat().length) return 0;
    for (let g = 0; g < Math.max(nextA.length, nextB.length); g++) {
      const d = lex((nextA[g] || []).map((n) => n.z), (nextB[g] || []).map((n) => n.z));
      if (d) return d;
    }
    A = nextA; B = nextB;
  }
  return 0;
}

/** The neighbours of an atom from highest to lowest priority, or null when two of them tie. */
function ranked(centre, list) {
  const order = list.slice().sort((p, q) => compare(centre, q, p));
  for (let i = 0; i + 1 < order.length; i++) if (compare(centre, order[i], order[i + 1]) === 0) return null;
  return order;
}

/** What can carry a label, from the bonds alone: cached until they change. */
function analyse(mol) {
  if (mol._stereo && mol._stereo.version === mol.version) return mol._stereo;
  const d = perceive(mol), centres = [], bonds = [];
  for (const a of mol.atoms) {
    const info = d.atom[a.i], nb = neighbours(a);
    const four = info.sigma === 4 && info.sn === 4;
    const three = info.sigma === 3 && info.sn === 4 && info.lpShape === 1 && (a.el === 16 || a.el === 15);   // sulfoxides, phosphines
    if (!(four || three) || nb.filter((x) => x.el === 1).length > 1) continue;
    const order = ranked(a, nb);
    if (order) centres.push({ atom: a, order });
  }
  for (const bond of mol.bonds) {
    if (bond.order !== 2) continue;
    const ring = d.bond.get(bond).ring;
    if (ring && ring < 8) continue;
    const ends = [];
    for (const [x, y] of [[bond.a, bond.b], [bond.b, bond.a]]) {
      const info = d.atom[x.i], subs = neighbours(x).filter((n) => n !== y);
      if (![6, 7, 14, 15].includes(x.el) || info.sn !== 3 || x.bonds.filter((b) => b.order > 1).length !== 1 || !subs.length) break;
      if (subs.length === 1 && info.lpShape === 0) break;
      const order = subs.length === 1 ? subs : ranked(x, subs);
      if (!order) break;
      ends.push(order[0]);
    }
    if (ends.length === 2) bonds.push({ bond, high: ends });
  }
  return (mol._stereo = { version: mol.version, centres, bonds });
}

/** Map: atom to 'R' or 'S', bond to 'E' or 'Z', read from the shape the molecule has now. */
export function stereoLabels(mol) {
  const out = new Map(), { centres, bonds } = analyse(mol);
  for (const { atom, order } of centres) {
    const [a, b, c] = order.map((x) => V.sub(x.p, atom.p));
    const turn = V.dot(V.cross(a, b), c);         // above zero: a to b to c runs anticlockwise, seen with the lowest behind
    if (Math.abs(turn) > 0.05) out.set(atom, turn > 0 ? 'S' : 'R');
  }
  for (const { bond, high } of bonds) {
    const t = Math.abs(V.dihedral(high[0].p, bond.a.p, bond.b.p, high[1].p));
    out.set(bond, t < Math.PI / 2 ? 'Z' : 'E');
  }
  return out;
}

/** The atoms and double bonds that have a label, for writing SMILES. */
export const stereoParts = analyse;

// ---- whether the mirror image is the same molecule

const plainH = (a) => a.el === 1 && !a.q && a.bonds.length === 1 && other(a.bonds[0], a).el !== 1;
const heavy = (a) => neighbours(a).filter((x) => !plainH(x));
const volume = ([a, b, c, d]) => V.dot(V.cross(V.sub(b.p, a.p), V.sub(c.p, a.p)), V.sub(d.p, a.p));

/** Every four atoms whose arrangement has a hand that does not turn over by itself: around a centre, labelled or not,
 *  at the ends of an allene or a longer row of double bonds, and beside the bond between two aromatic rings that cannot pass each other. */
function hands(mol) {
  const d = perceive(mol), out = [];
  for (const a of mol.atoms) {
    const info = d.atom[a.i], nb = neighbours(a);
    if (info.sigma === 4 && info.sn === 4) out.push(nb);
    else if (info.sigma === 3 && info.sn === 4 && info.lpShape === 1 && (a.el === 16 || a.el === 15)) out.push([a, ...nb]);
  }
  const inRow = (a) => a.bonds.length === 2 && a.bonds.every((b) => b.order === 2);
  for (const start of mol.atoms) {
    const first = !inRow(start) && start.bonds.find((b) => b.order === 2);
    if (!first) continue;
    let bond = first, end = other(first, start), doubles = 1;
    while (inRow(end)) { bond = end.bonds.find((b) => b !== bond); end = other(bond, end); doubles++; }
    // an odd number of them is flat, as one double bond is
    if (doubles % 2 === 0 && start.i < end.i) out.push([[start, first], [end, bond]].flatMap(([x, row]) => x.bonds.filter((b) => b !== row).map((b) => other(b, x))));
  }
  for (const b of mol.bonds) {
    if (b.order !== 1 || d.bond.get(b).ring || !d.atom[b.a.i].aromatic || !d.atom[b.b.i].aromatic) continue;
    const beside = [b.a, b.b].flatMap((x) => neighbours(x).filter((y) => y !== b.a && y !== b.b));
    if (beside.filter((x) => heavy(x).length > 2).length > 2) out.push(beside);
  }
  // two hydrogens on one atom can always trade places
  const twins = (four) => { const on = four.filter(plainH).map((h) => other(h.bonds[0], h)); return new Set(on).size < on.length; };
  return out.filter((four) => four.length === 4 && !twins(four) && Math.abs(volume(four)) > 0.1);
}

/** Whether the mirror image is the same molecule, as for butane and meso-tartaric acid: then the atoms can trade places
 *  so that every bond is kept, with its E or Z, and every hand is turned round. Null when there are too many ways to try them all.
 *  The twist of a helicene is not seen. */
export function isOwnMirror(mol) {
  const four = hands(mol);
  if (!four.length) return true;
  const d = perceive(mol), marks = stereoLabels(mol), atoms = mol.atoms.filter((a) => !plainH(a));
  const kind = (b) => (d.bond.get(b).aromatic ? 'a' : `${b.order}${marks.get(b) || ''}`);

  // atoms that differ in themselves or in what is around them get different numbers
  let colour = new Map(), count = 0;
  const number = (key) => {
    const numbers = new Map(), next = new Map();
    for (const a of atoms) { const k = key(a); if (!numbers.has(k)) numbers.set(k, numbers.size); next.set(a, numbers.get(k)); }
    colour = next;
    return numbers.size;
  };
  let now = number((a) => `${a.el},${a.q},${a.bonds.length},${heavy(a).length}`);
  while (now > count) {
    count = now;
    now = number((a) => `${colour.get(a)}|${a.bonds.filter((b) => !plainH(other(b, a))).map((b) => `${kind(b)}:${colour.get(other(b, a))}`).sort()}`);
  }

  // one atom after another, each next to one before it where there is one
  const place = new Map(), from = new Map(), queue = [];
  for (const start of atoms) {
    if (place.has(start)) continue;
    place.set(start, queue.length); queue.push(start);
    for (let i = queue.length - 1; i < queue.length; i++) {
      for (const x of heavy(queue[i])) if (!place.has(x)) { place.set(x, queue.length); from.set(x, queue[i]); queue.push(x); }
    }
  }
  const base = (a) => (plainH(a) ? other(a.bonds[0], a) : a);
  const due = queue.map(() => []);                             // the hands that can be compared once this atom has its place
  for (const f of four) due[Math.max(...f.map((a) => place.get(base(a))))].push(f);

  const to = new Map(), taken = new Set();
  const image = (a) => (plainH(a) ? neighbours(to.get(base(a))).find(plainH) : to.get(a));
  const fits = (a, x) => colour.get(a) === colour.get(x) && !taken.has(x) && a.bonds.every((b) => {
    const y = to.get(other(b, a)), there = y && mol.bondBetween(x, y);
    return !y || (there && kind(there) === kind(b));
  });
  const choices = (a) => (from.has(a) ? heavy(to.get(from.get(a))) : atoms).filter((x) => fits(a, x));
  // left[i]: what is left to try for atom i. A loop, since a protein has more atoms than calls can be nested
  const left = [choices(queue[0])];
  for (let steps = 0; steps < 50000; steps++) {
    const i = left.length - 1, a = queue[i];
    if (to.has(a)) { taken.delete(to.get(a)); to.delete(a); }
    const x = left[i].pop();
    if (!x) {
      left.pop();
      if (!left.length) return false;
      continue;
    }
    to.set(a, x); taken.add(x);
    if (!due[i].every((f) => volume(f) * volume(f.map(image)) < 0)) continue;
    if (i === queue.length - 1) return true;
    left.push(choices(queue[i + 1]));
  }
  return null;
}
