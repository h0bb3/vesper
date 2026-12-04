// The edits a person makes: put down an atom, turn one into another element, grow a new one, change a
// bond, join two atoms, attach a group, erase. Each leaves a complete molecule with its hydrogens in
// place and new atoms where VSEPR would put them; the caller then lets the force field settle it.
// Each returns { ok: true } or { ok: false, why: 'words for the person' }.
import { Molecule, neighbours, other, hydrogens, heavyNeighbours } from './molecule.js';
import { perceive, wantedHydrogens, roomFor, allowedValences, bondOrderSum } from './chem.js';
import { ForceField, idealBondLength, spread, W_PAIR, W_DOUBLE } from './forcefield.js';
import { EL, valenceElectrons } from './periodic.js';
import * as V from './vec.js';

/** Hydrogens fill every open valence by themselves, unless the person turns that off. */
export const settings = { autoH: true };

const ok = { ok: true };
const no = (why) => ({ ok: false, why });
const dirTo = (from, to) => V.norm(V.sub(to.p, from.p));

/** Unit vectors for `count` new bonds on an atom, clear of its bonds and of the lone pairs it will have. */
export function freeDirections(mol, atom, count) {
  const fixed = neighbours(atom).map((n) => dirTo(atom, n));
  const v = valenceElectrons(atom.el);
  const free = v == null ? 0 : v - atom.q - bondOrderSum(atom) - count;
  const pairs = Math.max(0, Math.floor(free / 2));
  const dirs = spread(fixed, fixed.map(() => 1), [...Array(count).fill(1), ...Array(pairs).fill(W_PAIR)]);
  return dirs.slice(0, count);
}

/** Sets a bond to the length it would like, moving the far atom (and what hangs on it, if given). */
function setLength(mol, bond, from, moving) {
  const to = other(bond, from);
  const want = idealBondLength(mol, bond);
  const shift = V.scale(dirTo(from, to), want - V.dist(from.p, to.p));
  for (const a of moving || [to]) a.p = V.add(a.p, shift);
}

/** Turns a set of atoms about the bond a-b to where the force field likes them best: staggered, or flat. */
function spin(mol, a, b, moving) {
  if (!moving.length) return;
  const axis = dirTo(a, b), start = moving.map((m) => m.p);
  const ff = new ForceField(mol);
  let best = 0, low = Infinity;
  for (let k = 0; k < 12; k++) {
    moving.forEach((m, i) => { m.p = V.rotateAbout(start[i], b.p, axis, k * Math.PI / 6); });
    ff.load();
    const e = ff.energy();
    if (e < low - 1e-6) { low = e; best = k; }
  }
  moving.forEach((m, i) => { m.p = V.rotateAbout(start[i], b.p, axis, best * Math.PI / 6); });
}

/** Adds or removes hydrogens so that the atom has the bonds its element wants.
 *  `toward`: a point; hydrogens pointing that way go first (a new bond is coming from there). */
export function adjustHydrogens(mol, atom, toward = null) {
  if (!settings.autoH || !mol.atoms.includes(atom)) return [];
  const want = wantedHydrogens(atom);
  if (atom.el === 1) {
    if (!want) return [];
    const h = mol.addAtom(1, V.add(atom.p, [0.74, 0, 0]));
    mol.addBond(atom, h);
    return [h];
  }
  const have = hydrogens(atom).filter((h) => h.bonds.length === 1);
  if (have.length > want) {
    const aim = toward ? V.norm(V.sub(toward, atom.p)) : null;
    const order = aim ? have.slice().sort((p, q) => V.dot(dirTo(atom, q), aim) - V.dot(dirTo(atom, p), aim)) : have.slice().reverse();
    for (const h of order.slice(0, have.length - want)) mol.removeAtom(h);
    return [];
  }
  const count = want - have.length;
  if (!count) return [];
  const anchors = neighbours(atom);
  const added = freeDirections(mol, atom, count).map((u) => {
    const h = mol.addAtom(1, V.addScaled(atom.p, u, 1.0));
    mol.addBond(atom, h);
    return h;
  });
  for (const h of added) setLength(mol, h.bonds[0], atom);
  if (anchors.length === 1) spin(mol, anchors[0], atom, added);
  return added;
}

/** The first atom on an empty table, or another piece beside what is there. */
export function place(mol, el, p) {
  const atom = mol.addAtom(el, p);
  adjustHydrogens(mol, atom);
  return { ok: true, atom };
}

/** Turns an atom into another element. A hydrogen that becomes carbon is how a chain grows. */
export function transmute(mol, atom, el) {
  if (atom.el === el) return no(`That is ${EL[el].name.toLowerCase()} already`);
  const heavy = heavyNeighbours(atom);
  if (el === 1) {
    if (heavy.length > 1) return no('Hydrogen makes one bond: erase the atom instead');
    for (const h of hydrogens(atom)) if (heavy.length || hydrogens(atom).length > 1) mol.removeAtom(h);
    for (const b of atom.bonds) b.order = 1;
    atom.el = 1; atom.q = 0;
    mol.touch();
    for (const b of atom.bonds) setLength(mol, b, other(b, atom));
    for (const n of heavy) adjustHydrogens(mol, n);
    return ok;
  }
  const allowed = allowedValences(el, 0);
  const load = atom.bonds.reduce((s, b) => s + (other(b, atom).el === 1 ? 0 : b.order), 0);
  if (settings.autoH && allowed && allowed[allowed.length - 1] < load) return no(`${EL[el].name} cannot make ${load} bonds`);
  const wasHydrogen = atom.el === 1;
  atom.el = el; atom.q = 0;
  mol.touch();
  if (wasHydrogen && atom.bonds.length === 1) setLength(mol, atom.bonds[0], other(atom.bonds[0], atom));
  adjustHydrogens(mol, atom);
  for (const b of atom.bonds) if (other(b, atom).el === 1 && other(b, atom).bonds.length === 1) setLength(mol, b, atom);
  return ok;
}

/** A new atom bonded to `parent`. With hydrogens on the parent, the one nearest `hint` (a direction) turns
 *  into it; without, the parent takes one more bond if its element can (the way to SF6). */
export function grow(mol, parent, el, hint = null) {
  if (parent.el === 1 && parent.bonds.length === 1 && other(parent.bonds[0], parent).el !== 1) return transmute(mol, parent, el);
  const hs = hydrogens(parent).filter((h) => h.bonds.length === 1);
  if (settings.autoH && hs.length && el !== 1) {
    // the hydrogen nearest the hint; without one, the one that points away from the rest, so chains grow straight
    const heavy = mol.atoms.filter((a) => a.el !== 1);
    const mid = V.scale(heavy.reduce((c, a) => V.add(c, a.p), [0, 0, 0]), 1 / heavy.length);
    const score = (h) => (hint ? V.dot(dirTo(parent, h), hint) : V.dist(h.p, mid));
    const pick = hs.slice().sort((p, q) => score(q) - score(p))[0];
    const r = transmute(mol, pick, el);
    return r.ok ? { ok: true, atom: pick } : r;
  }
  if (settings.autoH && el === 1) return no('Hydrogens are added by themselves');
  if (settings.autoH && !roomFor(parent, 1)) return no(`${EL[parent.el].name} has no room for another bond`);
  const anchors = neighbours(parent);
  const [u] = freeDirections(mol, parent, 1);
  const atom = mol.addAtom(el, V.addScaled(parent.p, u, 1.5));
  const bond = mol.addBond(parent, atom);
  setLength(mol, bond, parent);
  const added = adjustHydrogens(mol, atom);
  for (const b of atom.bonds) if (b !== bond) setLength(mol, b, atom);
  if (anchors.length === 1) spin(mol, anchors[0], parent, [atom, ...added]);
  adjustHydrogens(mol, parent);
  return { ok: true, atom };
}

/** Sets the order of a bond (1, 2 or 3); the atoms at its ends give up or take back hydrogens. */
export function setBondOrder(mol, bond, order) {
  if (order === bond.order) return ok;
  if (order > 1 && (bond.a.el === 1 || bond.b.el === 1)) return no('Hydrogen makes single bonds only');
  const more = order - bond.order;
  if (settings.autoH && more > 0 && !(roomFor(bond.a, more) && roomFor(bond.b, more))) return no('No room for more bonds here');
  bond.order = order;
  mol.touch();
  adjustHydrogens(mol, bond.a);
  adjustHydrogens(mol, bond.b);
  return ok;
}

/** Single to double to triple and back to single, skipping what the atoms have no room for. */
export function cycleBond(mol, bond) {
  for (const order of [bond.order + 1, bond.order + 2, 1]) {
    if (order > 3) continue;
    if (order === bond.order) return no('This bond can only be single');
    if (setBondOrder(mol, bond, order).ok) return ok;
  }
  return no('This bond can only be single');
}

/** A hydrogen stands for the place it holds on its atom: joining "to a hydrogen" joins to that atom. */
const seat = (atom) => (atom.el === 1 && atom.bonds.length === 1 && other(atom.bonds[0], atom).el !== 1 ? other(atom.bonds[0], atom) : atom);

/** Joins two atoms with a bond (closing a ring, or making one molecule of two); one more bond if they are joined. */
export function connect(mol, a, b) {
  a = seat(a); b = seat(b);
  if (a === b) return no('Those are the same atom');
  const bond = mol.bondBetween(a, b);
  if (bond) return bond.order < 3 ? setBondOrder(mol, bond, bond.order + 1) : no('A triple bond is the most there is');
  if (settings.autoH && !(roomFor(a, 1) && roomFor(b, 1))) return no('No room for another bond there');
  mol.addBond(a, b);
  adjustHydrogens(mol, a, b.p);
  adjustHydrogens(mol, b, a.p);
  return ok;
}

/** Removes an atom (with its hydrogens) or a bond; what it was joined to gets hydrogens back. */
export function erase(mol, target) {
  if (target.order) {                                   // a bond
    const { a, b } = target;
    if (a.el === 1 && b.el !== 1) return erase(mol, a);
    if (b.el === 1) return erase(mol, b);
    mol.removeBond(target);
    adjustHydrogens(mol, a);
    adjustHydrogens(mol, b);
    return ok;
  }
  const atom = target, around = neighbours(atom);
  if (atom.el === 1 && around.length === 1 && around[0].el !== 1) {
    if (settings.autoH) return no('Hydrogens look after themselves: turn that off in the menu to remove one');
    mol.removeAtom(atom);
    return ok;
  }
  for (const h of hydrogens(atom)) if (h.bonds.length === 1) mol.removeAtom(h);
  const left = neighbours(atom);
  mol.removeAtom(atom);
  for (const n of left) adjustHydrogens(mol, n);
  return ok;
}

export function setCharge(mol, atom, q) {
  if (Math.abs(q) > 3) return no('That is as far as charges go here');
  atom.q = q;
  mol.touch();
  adjustHydrogens(mol, atom);
  for (const b of atom.bonds) if (other(b, atom).el === 1) setLength(mol, b, atom);
  return ok;
}

/** Attaches a group in place of a hydrogen. `group`: { mol, at, leave }: a whole small molecule, the index of
 *  the atom that makes the new bond, and of the atom that leaves (with all that hangs on it) to free it.
 *  On an empty table, or with nothing to attach to, the whole small molecule is put down. */
export function attach(mol, target, group) {
  const g = group.mol;
  if (!target) {
    const base = mol.atoms.length;
    const shift = mol.atoms.length ? [bounds(mol) + bounds(g) + 2.5, 0, 0] : [0, 0, 0];
    const c = g.centroid(), home = mol.atoms.length ? mol.centroid() : [0, 0, 0];
    for (const a of g.atoms) mol.addAtom(a.el, V.add(V.add(V.sub(a.p, c), home), shift), a.q);
    for (const b of g.bonds) mol.addBond(mol.atoms[base + b.a.i], mol.atoms[base + b.b.i], b.order);
    return { ok: true, added: mol.atoms.slice(base) };
  }
  let host = seat(target), leaving = target !== host ? target : hydrogens(host).find((h) => h.bonds.length === 1);
  if (host.el === 1) return no('Attach it to an atom that can bond further');
  let d;
  if (leaving) d = dirTo(host, leaving);
  else if (!settings.autoH || roomFor(host, 1)) [d] = freeDirections(mol, host, 1);
  else return no(`${EL[host.el].name} has no room for another bond`);

  const F = g.atoms[group.at], L = g.atoms[group.leave];
  const gone = new Set([L]);                           // the leaving atom and everything beyond it
  for (const todo = [L]; todo.length;) {
    for (const n of neighbours(todo.pop())) if (n !== F && !gone.has(n)) { gone.add(n); todo.push(n); }
  }
  // turn the group so that its free valence points back at the host
  const e = dirTo(F, L), back = V.scale(d, -1);
  let axis = V.cross(e, back);
  const turn = Math.acos(Math.max(-1, Math.min(1, V.dot(e, back))));
  axis = V.len(axis) < 1e-6 ? V.perpendicular(e) : V.norm(axis);
  if (leaving) mol.removeAtom(leaving);
  const anchor = V.addScaled(host.p, d, 1.5), copy = new Map();
  for (const a of g.atoms) if (!gone.has(a)) copy.set(a, mol.addAtom(a.el, V.add(anchor, V.rotate(V.sub(a.p, F.p), axis, turn)), a.q));
  for (const b of g.bonds) if (copy.has(b.a) && copy.has(b.b)) mol.addBond(copy.get(b.a), copy.get(b.b), b.order);
  const added = [...copy.values()], bond = mol.addBond(host, copy.get(F));
  setLength(mol, bond, host, added);
  spin(mol, host, copy.get(F), added);
  adjustHydrogens(mol, host);
  return { ok: true, added };
}

const bounds = (mol) => { const c = mol.centroid(); return Math.max(0, ...mol.atoms.map((a) => V.dist(a.p, c))); };

/** A molecule from a centre and what is bonded to it, the way VSEPR examples are given: 'S' with
 *  ['F', 'F', '=O', 'O-'] and so on. '=' and '#' set the bond order, + and - at the end the charge.
 *  Hydrogens fill what is left open; the shape is settled before it is returned. */
export function fromCentre(centre, ligands = []) {
  const parse = (s) => {
    const m = /^([=#]?)([A-Z][a-z]?)(\d?[+-])?$/.exec(s);
    const sign = m[3] ? (m[3].endsWith('+') ? 1 : -1) * (parseInt(m[3], 10) || 1) : 0;
    return { order: m[1] === '=' ? 2 : m[1] === '#' ? 3 : 1, el: EL.findIndex((e) => e && e.sym === m[2]), q: sign };
  };
  const mol = new Molecule(), c = parse(centre);
  const was = settings.autoH;
  settings.autoH = false;
  const centreAtom = mol.addAtom(c.el, [0, 0, 0], c.q);
  const parts = ligands.map(parse);
  const v = valenceElectrons(c.el) ?? 0;
  const pairs = Math.max(0, Math.floor((v - c.q - parts.reduce((s, p) => s + p.order, 0)) / 2));
  const dirs = spread([], [], [...parts.map((p) => (p.order > 1 ? W_DOUBLE : 1)), ...Array(pairs).fill(W_PAIR)]);
  parts.forEach((p, i) => mol.addBond(centreAtom, mol.addAtom(p.el, V.scale(dirs[i], 1.6), p.q), p.order));
  for (const b of mol.bonds) setLength(mol, b, centreAtom);
  settings.autoH = true;
  for (const a of [...mol.atoms]) {
    adjustHydrogens(mol, a);
    for (const b of a.bonds) if (other(b, a).el === 1 && other(b, a).bonds.length === 1) setLength(mol, b, a);
  }
  settings.autoH = was;
  const ff = new ForceField(mol);
  ff.minimize(1500);
  ff.sync();
  return mol;
}

/** Lets the force field settle a molecule, all at once (for tests and for building examples). */
export function settle(mol, steps = 3000) {
  const ff = new ForceField(mol);
  const e = ff.minimize(steps);
  ff.sync();
  return e;
}

export { perceive };
