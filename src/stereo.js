// R and S at stereocentres, E and Z at double bonds: the Cahn-Ingold-Prelog rules, as far as rule 1
// (atomic number, sphere by sphere outwards, with duplicate atoms for multiple bonds and ring closures).
// Where rule 1 leaves a tie that the later rules would break, no label is given. Then why each label is what it is: the
// priorities 1 to 4 with the first point of difference, chiral, meso or achiral, and the figure of a centre or a double bond.
import { equalEnds, perceive } from './chem.js';
import { Molecule, neighbours, other } from './molecule.js';
import { EL } from './periodic.js';
import { groupLabel, runs, wide, FONT } from './newman.js';
import { centresOf, classes, esc, n1, widthOf } from './skeletal.js';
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

const WORK = 12000, TOO_LONG = new Error('too much to rank in full');      // places looked at for all sites of a molecule, though LEAST for each: cages have paths without end
const LEAST = 2000;
let work = 0;

/** The same, but equal atoms by all that follows, as far as DEPTH: the full rule. `children` looks one atom ahead only, and leaves
 *  what ties there in the order the bonds were made. */
function sorted(n) {
  if (--work < 0) throw TOO_LONG;
  if (!n.atom || n.path.size > DEPTH + 1) return [];
  return (n.kids ||= children(n).sort((p, q) => q.z - p.z || walk(q, p, sorted)?.d || 0));
}

function lex(a, b) {
  for (let i = 0; i < Math.max(a.length, b.length); i++) {
    const d = (a[i] || 0) - (b[i] || 0);
    if (d) return d;
  }
  return 0;
}

/** Where branches a and b at `centre` first differ, or null for a tie: { d, sphere, from, a, b }. d: above zero when a outranks b.
 *  From the second sphere on, `from` is the element that the atomic numbers a and b hang on. */
function difference(centre, a, b, kids = children) {
  if (a.el !== b.el) return { d: a.el - b.el, sphere: 1, from: centre.el, a: [a.el], b: [b.el] };
  return walk(node(a, a.el, centre, new Set([centre, a])), node(b, b.el, centre, new Set([centre, b])), kids);
}

/** Two branches side by side, sphere by sphere, to the first difference. `kids` gives what follows a place, highest first. */
function walk(a, b, kids) {
  let A = [[a]], B = [[b]];
  for (let depth = 0; depth < DEPTH; depth++) {
    const nextA = A.flat().map(kids), nextB = B.flat().map(kids);
    if (!nextA.flat().length && !nextB.flat().length) return null;
    for (let g = 0; g < Math.max(nextA.length, nextB.length); g++) {
      const p = (nextA[g] || []).map((n) => n.z), q = (nextB[g] || []).map((n) => n.z), d = lex(p, q);
      if (d) return { d, sphere: depth + 2, from: (A.flat()[g] || B.flat()[g]).z, a: p, b: q };
    }
    A = nextA; B = nextB;
  }
  return null;
}

/** Above zero when branch a outranks branch b at `centre`, below when b outranks a, zero for a tie. */
const compare = (centre, a, b, kids) => difference(centre, a, b, kids)?.d ?? 0;

/** The neighbours of an atom from highest to lowest priority, or null when two of them tie. */
function ranked(centre, list, kids) {
  const order = list.slice().sort((p, q) => compare(centre, q, p, kids));
  for (let i = 0; i + 1 < order.length; i++) if (compare(centre, order[i], order[i + 1], kids) === 0) return null;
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
      ends.push(order);
    }
    if (ends.length === 2) bonds.push({ bond, high: ends.map((o) => o[0]), low: ends.map((o) => o[1] || null) });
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
/** The hand of four atoms, or of a trans double bond in a ring (x, a, b, y and the two across from it): on which side of its plane the chain runs. */
const volume = (f) => (f.length === 6 ? over(f) : corner(f));
const over = ([x, a, b, y, p, q]) => V.dot(V.cross(V.sub(b.p, a.p), V.sub(V.sub(x.p, a.p), V.sub(y.p, b.p))), V.sub(V.lerp(p.p, q.p, 0.5), V.lerp(a.p, b.p, 0.5)));
const corner = ([a, b, c, d]) => V.dot(V.cross(V.sub(b.p, a.p), V.sub(c.p, a.p)), V.sub(d.p, a.p));

/** The =O and –O⁻ of a phosphate and the like, which are one kind of atom however they are drawn: { centres, bonds, atoms }. */
function evenEnds(mol) {
  const list = equalEnds(mol), bonds = new Set(list.flatMap((e) => e.bonds));
  return { centres: new Set(list.map((e) => e.centre)), bonds, atoms: new Set([...bonds].map((b) => (b.a.bonds.length === 1 ? b.a : b.b))) };
}

/** Every four atoms whose arrangement has a hand that does not turn over by itself: around a centre, labelled or not (`centre` says which),
 *  at a trans double bond in a ring of eight, at the ends of an allene or a longer row of double bonds, and beside the bond between two aromatic rings that cannot pass each other. */
function hands(mol) {
  const d = perceive(mol), out = [], even = evenEnds(mol).centres;
  for (const a of mol.atoms) {
    const info = d.atom[a.i], nb = neighbours(a);
    if (even.has(a)) continue;
    if (info.sigma === 4 && info.sn === 4) out.push(Object.assign(nb, { centre: a }));
    // a sulfoxide keeps its hand also when it is drawn S⁺–O⁻ beside a ring, where perceive lets the ring share the lone pair
    else if (info.sigma === 3 && info.lp === 1 && (a.el === 16 || a.el === 15)) out.push(Object.assign([a, ...nb], { centre: a }));
  }
  for (const b of mol.bonds) {
    const ring = b.order === 2 && d.bond.get(b).ring === 8 && d.rings.find((r) => r.atoms.length === 8 && r.atoms.includes(b.a) && r.atoms.includes(b.b))?.atoms;
    if (!ring) continue;
    const [x, y] = [[b.a, b.b], [b.b, b.a]].map(([a, o]) => neighbours(a).find((n) => n !== o && ring.includes(n)));
    if (Math.abs(V.dihedral(x.p, b.a.p, b.b.p, y.p)) > Math.PI / 2) {      // trans-cyclooctene cannot turn its chain round
      const at = ring.indexOf(b.a), way = ring[(at + 1) % 8] === b.b ? 1 : 7;      // round the ring: a, b, y, –, p, q, –, x
      out.push([x, b.a, b.b, y, ring[(at + 4 * way) % 8], ring[(at + 5 * way) % 8]]);
    }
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
  return out.filter((four) => four.length >= 4 && !twins(four) && Math.abs(volume(four)) > 0.1);
}

/** Whether the mirror image is the same molecule, as for butane and meso-tartaric acid: then the atoms can trade places
 *  so that every bond is kept, with its E or Z, and every hand is turned round. Null when there are too many ways to try them all.
 *  The twist of a helicene is not seen. */
export const isOwnMirror = (mol) => ownMirror(mol, new Set());

/** The same with the centres in `turned` thought of as having the other hand. */
function ownMirror(mol, turned) {
  const four = hands(mol);
  if (!four.length) return true;
  const d = perceive(mol), marks = stereoLabels(mol), atoms = mol.atoms.filter((a) => !plainH(a));
  const even = evenEnds(mol), kind = (b) => (even.bonds.has(b) ? 'e' : d.bond.get(b).aromatic ? 'a' : `${b.order}${marks.get(b) || ''}`);

  // atoms that differ in themselves or in what is around them get different numbers
  let colour = new Map(), count = 0;
  const number = (key) => {
    const numbers = new Map(), next = new Map();
    for (const a of atoms) { const k = key(a); if (!numbers.has(k)) numbers.set(k, numbers.size); next.set(a, numbers.get(k)); }
    colour = next;
    return numbers.size;
  };
  let now = number((a) => `${a.el},${even.atoms.has(a) ? 'e' : a.q},${a.bonds.length},${heavy(a).length}`);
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
  const hand = (f, centre) => volume(f) * (centre && turned.has(centre) ? -1 : 1);
  for (const f of four) due[Math.max(...(f.centre ? [...f, f.centre] : f).map((a) => place.get(base(a))))].push(f);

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
    if (!due[i].every((f) => hand(f, f.centre) * hand(f.map(image), f.centre && to.get(f.centre)) < 0)) continue;
    if (i === queue.length - 1) return true;
    left.push(choices(queue[i + 1]));
  }
  return null;
}

// ---- why: the priorities, and what the molecule is as a whole

const LONE = 'lone pair';
const set = (list) => (list.length ? `(${list.map((z) => EL[z].sym).join(', ')})` : '(nothing)');

/** The first point of difference between two branches, in words. */
function reason(centre, a, b, kids) {
  if (!b) return 'a lone pair always comes last';
  const left = work;
  work = Infinity;                                     // the order is known by now, and took no more than this will
  const { sphere, from, a: p, b: q } = difference(centre, a, b, kids), el = EL[from].sym;
  work = left;
  if (sphere === 1) return `${EL[a.el].sym} before ${EL[b.el].sym}, atomic number ${a.el} > ${b.el}`;
  return `${sphere === 2 ? '' : `alike as far as sphere ${sphere - 1}, then `}${el}${set(p)} before ${el}${set(q)} in sphere ${sphere}`;
}

/** What hangs on `apart`, shared out among the atoms of `starts`: each atom goes with the one it is nearest to, in a ring too. */
function shareOut(starts, apart) {
  const mine = new Map(starts.map((s) => [s, [s]])), seen = new Set([...apart, ...starts]), queue = starts.map((s) => [s, s]);
  for (const [a, start] of queue) for (const x of neighbours(a)) if (!seen.has(x)) { seen.add(x); mine.get(start).push(x); queue.push([x, start]); }
  return mine;
}

/** The priorities behind every label: from the bonds alone, so they are kept until those change. */
function reasons(mol) {
  const found = analyse(mol);
  if (found.sites) return found.sites;
  const even = evenEnds(mol).centres;
  const branch = (rank, atom, from, mine) => ({ rank, atom, atoms: atom ? mine.get(atom) : [], text: atom ? groupLabel(mol, atom, from) : LONE });
  const share = Math.max(LEAST, WORK / (found.centres.length + found.bonds.length));
  /** The order by the full rule; null for one that is not settled within DEPTH, undefined when it would take too long. */
  const inFull = (from, list) => { work = share; try { return ranked(from, list, sorted); } catch (e) { if (e !== TOO_LONG) throw e; } };
  const AHEAD = 'Vesper settles ties between branches one atom ahead, which is not enough here.';
  const open = `${AHEAD} The full rule does not settle them either within the ${DEPTH + 1} spheres that Vesper looks at.`;
  const unsure = 'The branches here have too many ways to go for Vesper to rank them in full: it has settled ties one atom ahead, and the letter may be another.';
  const odd = (from, to) => { const at = to.map((x) => from.indexOf(x)); return at.reduce((n, x, k) => n + at.slice(k + 1).filter((y) => y < x).length, 0) % 2 === 1; };
  const centres = found.centres.map(({ atom, order: label }) => {
    // the label goes by the order of `analyse`. The full rule may put two pairs otherwise and give the same letter: then its order is told
    const full = inFull(atom, label), agrees = full && !odd(label, full), order = agrees ? full : label;
    const mine = shareOut(order, [atom]), all = order.length < 4 ? [...order, null] : order, shares = even.has(atom);
    const notes = [shares && `Not a true stereocentre: two of its groups are alike and share the charge, however it is drawn.`, full === null && open, full === undefined && unsure,
      full && !agrees && `${AHEAD} Ranked in full, the groups numbered here follow in the order ${full.map((x) => label.indexOf(x) + 1).join(', ')}, which gives the other letter.`];
    return { key: `a${atom.i}`, atom, shares, branches: all.map((x, k) => branch(k + 1, x, atom, mine)), whys: order.map((x, k) => (k + 1 < all.length ? reason(atom, x, all[k + 1], agrees ? sorted : children) : '')).filter(Boolean), note: notes.filter(Boolean).join(' ') };
  });
  const bonds = found.bonds.map(({ bond, high, low }) => {
    const mine = shareOut([...high, ...low].filter(Boolean), [bond.a, bond.b]), sides = [bond.a, bond.b];
    const full = sides.map((x, k) => (low[k] ? inFull(x, [high[k], low[k]]) : [high[k], null])), turned = sides.filter((x, k) => full[k] && full[k][0] !== high[k]);
    const agrees = full.every(Boolean) && turned.length !== 1;      // turned at both ends, the letter is the same: then the full order is told
    const ends = sides.map((x, k) => {
      const [one, two] = agrees ? full[k] : [high[k], low[k]];
      return { atom: x, high: branch(1, one, x, mine), low: branch(2, two, x, mine), why: reason(x, one, two, agrees ? sorted : children) };
    });
    const note = full.includes(null) ? open : full.includes(undefined) ? unsure : full.every(Boolean) && !agrees ? `${AHEAD} Ranked in full, 1 and 2 on ${sides.indexOf(turned[0]) ? 'the second' : 'the first'} atom of the double bond (${EL[turned[0].el].sym}) change places, which gives the other letter.` : '';
    return { key: `b${bond.a.i}-${bond.b.i}`, bond, ends, note };
  });
  return (found.sites = [...centres, ...bonds]);
}

/** Every labelled centre and double bond with what decides it, in the shape the molecule has now:
 *    centre   { key, label: 'R' | 'S', atom, branches: [{ rank: 1 to 4, atom, atoms, text }…], whys: [why 1 goes before 2, 2 before 3, 3 before 4], note }
 *    bond     { key, label: 'E' | 'Z', bond, ends: [{ atom, high, low, why }, …], note }
 *  A branch that is a lone pair has no atom. */
export function stereoSites(mol) {
  const marks = stereoLabels(mol);
  return reasons(mol).filter((s) => marks.has(s.atom || s.bond)).map((s) => ({ ...s, label: marks.get(s.atom || s.bond) }));
}

/** Whether a molecule that is its own mirror image has stereocentres that could make it chiral: those with a label, or, where the first
 *  CIP rule gives none (inositols), those that make another molecule with a hand when some of them are turned. Null when there are
 *  too many patterns to try them all, and none of those tried has a hand. `size`: all atoms on the table, since a try takes longer
 *  in a large molecule and every molecule there may need its own. */
function isMeso(mol, size) {
  if (stereoSites(mol).some((s) => s.atom && !s.shares)) return true;
  if (hands(mol).filter((f) => f.centre).length < 2) return false;      // a long chain: nothing to look for, and centresOf is slow
  const even = evenEnds(mol).centres, list = [...centresOf(mol)].filter((a) => !even.has(a)), n = list.length;
  const handed = (turned) => ownMirror(mol, new Set(turned)) === false;
  // which patterns are tried goes by numbers only, never by the order of the atoms: all, or every one and two centres, or none
  if (n <= 9 && 2 ** (n - 1) * size <= 12000) {
    for (let k = 1; k < 2 ** (n - 1); k++) if (handed(list.filter((_, at) => k >> at & 1))) return true;
    return false;
  }
  if (n * (n + 1) / 2 * size <= 12000) for (let x = 0; x < n; x++) for (let y = x; y < n; y++) if (handed([list[x], list[y]])) return true;
  return n < 2 ? false : null;
}

/** 'Chiral', 'Meso' or 'Achiral', or null when it cannot be told, and why: { kind, why }. */
export function stereoKind(mol) {
  const same = isOwnMirror(mol);
  if (same === null) return { kind: null, why: 'too many ways to lay it on its mirror image to try them all' };
  const labelled = stereoSites(mol).some((s) => s.atom && !s.shares), pieces = mol.pieces();
  if (!same) return { kind: 'Chiral', why: `the mirror image is another molecule, its enantiomer${labelled ? '' : ', though no atom here can be labelled R or S'}` };
  if (flattened(mol)) return { kind: null, why: 'a sulfur here is drawn S⁺ beside a double bond or an aromatic ring, and Vesper lays such a sulfur flat, though a real sulfoxide or sulfonium ion has a hand. Drawn as S=O a sulfoxide keeps it' };
  const each = pieces.length > 1 ? pieces.map(alone) : [mol];
  if (each.length > 1 && each.some((m) => isOwnMirror(m) === false)) return { kind: 'Achiral', why: 'as a whole: each chiral molecule here has its mirror image beside it' };
  let open = false;
  if (each.some((m) => { const is = isMeso(m, mol.atoms.length); open ||= is === null; return is; })) return { kind: 'Meso', why: `it has stereocentres${labelled ? '' : ', though the first CIP rule cannot label them'}, yet the mirror image is the same molecule: achiral` };
  return { kind: 'Achiral', why: `the mirror image is the same molecule${open ? '. It has so many centres without a label that Vesper has not tried whether it is meso' : ''}` };
}

/** Whether a sulfur with three different groups and a lone pair, which has a hand in reality, lies flat here (see `conj` in perceive). */
function flattened(mol) {
  const d = perceive(mol), flat = mol.atoms.filter((a) => a.el === 16 && d.atom[a.i].sigma === 3 && d.atom[a.i].lp === 1 && d.atom[a.i].conj && Math.abs(volume([a, ...neighbours(a)])) <= 0.1);
  if (!flat.length) return false;
  const number = classes(mol);
  return flat.some((a) => new Set(neighbours(a).map((x) => number.get(x) ?? 'H')).size === 3);
}

/** One piece as a molecule of its own. */
function alone(atoms) {
  const m = new Molecule(), to = new Map(atoms.map((a) => [a, m.addAtom(a.el, a.p, a.q)]));
  for (const b of new Set(atoms.flatMap((a) => a.bonds))) m.addBond(to.get(b.a), to.get(b.b), b.order);
  return m;
}

/** All of it: { kind, why, sites }. */
export function stereoDetails(mol) {
  return { ...stereoKind(mol), sites: stereoSites(mol) };
}

/** The label in words. */
export const siteWords = (site) => (site.atom ? `${site.label}: 1 → 2 → 3 runs ${site.label === 'R' ? 'clockwise' : 'anticlockwise'}` : `${site.label}: the two 1s are on ${site.label === 'Z' ? 'the same side' : 'opposite sides'}`);
/** What stands where, from the highest priority to the lowest. */
export const siteGroups = (site) => (site.atom ? site.branches.map((b) => b.text).join(' > ') : site.ends.map((e) => `${e.high.text} > ${e.low.text}`).join(' and '));
/** The lines that say why: [[what is compared, the first difference]…]. */
export const siteWhys = (site) => (site.atom ? site.whys.map((w, k) => [`${k + 1} before ${k + 2}`, w]) : site.ends.map((e) => [`On ${EL[e.atom.el].sym}, ${e.high.text} before ${e.low.text}`, e.why]));

/** How to look at a site: { right, up, back }, back towards the eye. At a centre the lowest priority points straight away and 1 is up,
 *  at a double bond its plane is seen from the front with the first 1 up: as stereoSvg draws them. */
export function siteView(site) {
  let back, up;
  if (site.atom) {
    const p = site.atom.p, last = site.branches[3].atom, out = site.branches.filter((b) => b.atom).map((b) => V.norm(V.sub(b.atom.p, p)));
    back = V.norm(last ? V.sub(p, last.p) : out.reduce((s, v) => V.add(s, v), [0, 0, 0]));      // a lone pair points away from the three bonds
    up = V.addScaled(out[0], back, -V.dot(out[0], back));
  } else {
    const { a, b } = site.bond, right = V.norm(V.sub(b.p, a.p)), one = V.sub(site.ends[0].high.atom.p, a.p);
    up = V.norm(V.addScaled(one, right, -V.dot(one, right)));
    return { right, up, back: V.cross(right, up) };
  }
  up = V.len(up) < 0.05 ? V.perpendicular(back) : V.norm(up);
  return { right: V.cross(up, back), up, back };
}

// ---- the figure

const INK = { line: '#111111', soft: '#555555', arrow: '#5a48d6', on: '#ffffff', ground: '#ffffff', tones: ['#c9286a', '#a85a00', '#1b6fb8', '#646b78'] };
const VARS = { line: 'var(--ink)', soft: 'var(--soft)', arrow: 'var(--accent)', on: 'var(--badge-ink)', ground: 'var(--raised)', tones: [1, 2, 3, 4].map((k) => `var(--cip${k})`) };
const ROUND = 10, OUT = 44, TALL = 116;               // pixels: a number's circle, how far from the middle it stands, the height of the figure

/** The figure round its middle: { half: how far it reaches to the sides, body }. */
function figure(site, hue) {
  let half = 0;
  const disc = (x, y, text, tone) => `<circle cx="${n1(x)}" cy="${n1(y)}" r="${ROUND}" fill="${hue.tones[tone]}"/><text class="rank" x="${n1(x)}" y="${n1(y + 4.5)}" text-anchor="middle" font-size="12.5" font-weight="700" fill="${hue.on}">${text}</text>`;
  /** A group's name; `side`: -1 ends at x, 0 stands in the middle of it, 1 begins there. */
  const name = (x, y, text, side) => {
    const w = wide(text), from = x + (side - 1) * w / 2;
    half = Math.max(half, Math.abs(from), Math.abs(from + w));
    let dy = 0;
    return `<text class="group" x="${n1(from)}" y="${n1(y + 5)}" fill="${hue.line}">${runs(text).map((r) => { const by = r.dy - dy; dy = r.dy; return `<tspan${by ? ` dy="${by}"` : ''}${r.size === FONT ? '' : ` font-size="${r.size}"`}>${esc(r.text)}</tspan>`; }).join('')}</text>`;
  };
  const line = (x1, y1, x2, y2, more = '') => `<path d="M${n1(x1)} ${n1(y1)}L${n1(x2)} ${n1(y2)}" stroke="${hue.line}" stroke-width="2" stroke-linecap="round"${more}/>`;
  const atom = (x, y, el) => `<circle cx="${n1(x)}" cy="${n1(y)}" r="10" fill="${hue.ground}"/><text x="${n1(x)}" y="${n1(y + 5)}" text-anchor="middle" font-weight="700" fill="${hue.line}">${EL[el].sym}</text>`;
  if (site.atom) {
    const way = site.label === 'R' ? 1 : -1, y0 = 4, at = (deg, r) => [way * r * Math.sin(deg / 57.29578), y0 - r * Math.cos(deg / 57.29578)];
    const [one, two, three, four] = site.branches, [x2, y2] = at(120, OUT), [x3, y3] = at(240, OUT), [x4, y4] = at(300, 23), [sx, sy] = at(24, 27), [ex, ey] = at(214, 27);
    const tip = at(226, 27), wing = [at(209, 21.5), at(209, 32.5)];
    const body = [
      disc(x4, y4, 4, 3), name(x4 - way * (ROUND + 4), y4, four.text, -way),
      ...[0, 120, 240].map((deg) => line(...at(deg, 8), ...at(deg, OUT))), atom(0, y0, site.atom.el),
      `<path class="turn" d="M${n1(sx)} ${n1(sy)}A27 27 0 1 ${way > 0 ? 1 : 0} ${n1(ex)} ${n1(ey)}" fill="none" stroke="${hue.arrow}" stroke-width="2.5"/><path d="M${[tip, ...wing].map((p) => p.map(n1).join(' ')).join('L')}Z" fill="${hue.arrow}"/>`,
      disc(...at(0, OUT), 1, 0), name(way * (ROUND + 4), y0 - OUT, one.text, way),
      disc(x2, y2, 2, 1), name(x2, y2 + ROUND + 9, two.text, 0), disc(x3, y3, 3, 2), name(x3, y3 + ROUND + 9, three.text, 0),
    ];
    return { half: Math.max(half, OUT + ROUND) + 4, body: body.join('\n') };
  }
  const body = [`<path d="M-84 0H84" stroke="${hue.soft}" stroke-width="1" stroke-dasharray="3 4"/>`, line(-20, -3, 20, -3), line(-20, 3, 20, 3)];
  site.ends.forEach(({ atom: x, high, low }, k) => {
    const side = k ? 1 : -1, up = k && site.label === 'E' ? 1 : -1;
    for (const [b, y, tone] of [[high, up * 36, 0], [low, -up * 36, 3]]) body.push(line(side * 26, 0, side * 46, y * 0.96, b.atom ? '' : ' stroke-dasharray="2 3.5"'), disc(side * 48, y, b.rank, tone), name(side * (48 + ROUND + 4), y, b.text, side));
    body.push(atom(side * 26, 0, x.el));
  });
  return { half: Math.max(half, 84) + 4, body: body.join('\n') };
}

/** The figure of one site as the text of an SVG file, on white with the priorities and their reasons under it. `page`: for Vesper's own
 *  page instead, in its colours and without words. A centre is seen with 4 pointing away, a double bond from the front. */
export function stereoSvg(site, { title = '', page = false } = {}) {
  const { half, body } = figure(site, page ? VARS : INK), what = `${site.atom ? 'stereocentre' : 'double bond'} ${site.label}, ${siteGroups(site)}`, name = `${title ? `${title}: ` : ''}${what}`;
  const font = `font-family="Arial, Helvetica, sans-serif" font-size="${FONT}"`;
  if (page) return `<svg xmlns="http://www.w3.org/2000/svg" width="${n1(2 * half)}" height="${TALL}" viewBox="${n1(-half)} ${-TALL / 2} ${n1(2 * half)} ${TALL}" role="img" aria-label="${esc(name)}"><g ${font}>${body}</g></svg>`;
  const width = 600, room = width - 60, scale = Math.min(1.6, room / (2 * half)), rows = [];
  const add = (text, size, colour, first = 19) => {
    let line = '', gap = first;
    const put = () => { rows.push({ text: line, size, colour, gap }); gap = size + 5; line = ''; };
    for (const word of text.split(' ')) for (let bit of widthOf(word, size) > room ? word.match(/.{1,24}/gu) : [word]) {      // a very long name is cut where it must be
      if (line && widthOf(`${line} ${bit}`, size) > room) put();
      line = line ? `${line} ${bit}` : bit;
    }
    put();
  };
  add(title ? `${title}: ${site.atom ? 'stereocentre' : 'double bond'} ${site.label}` : what[0].toUpperCase() + what.slice(1), 17, INK.line, 28);
  const head = rows.length;
  add(siteWords(site) + (site.atom ? ', seen with 4 pointing away' : ''), 14, INK.line, 24);
  add(site.atom ? site.branches.map((b) => `${b.rank} = ${b.text}`).join(',  ') : site.ends.map((e) => `On ${EL[e.atom.el].sym}: 1 = ${e.high.text}, 2 = ${e.low.text}`).join(';  '), 13, INK.line, 22);
  for (const [which, why] of siteWhys(site)) add(`${which}: ${why}`, 13, INK.line);
  if (site.note) add(site.note, 13, INK.line);
  add('Drawn by Vesper. Priorities by the first Cahn–Ingold–Prelog rule: atomic number, sphere by sphere outwards; an atom at a double or triple bond counts once for each.', 12, INK.soft, 24);
  let y = 0;
  const middle = () => { const at = y + 14 + scale * TALL / 2; y += 20 + scale * TALL; return at; };
  let centre = 0;
  const words = rows.map((r, k) => { if (k === head) centre = middle(); y += r.gap; return `<text x="30" y="${n1(y)}" font-size="${r.size}" fill="${r.colour}">${esc(r.text)}</text>`; }).join('\n');
  return `<svg xmlns="http://www.w3.org/2000/svg" width="${width}" height="${n1(y + 16)}" viewBox="0 0 ${width} ${n1(y + 16)}" role="img">
<title>${esc(name)}</title>
<rect width="${width}" height="${n1(y + 16)}" fill="#ffffff"/>
<g ${font}>
<g transform="translate(${width / 2} ${n1(centre)}) scale(${n1(scale)})">
${body}
</g>
${words}
</g>
</svg>
`;
}
