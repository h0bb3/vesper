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
