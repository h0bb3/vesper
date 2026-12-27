// The mass spectrum by electron impact (EI, 70 eV). Two halves that deserve unlike trust: the masses and the isotope pattern are
// calculated, from the isotopes found in nature. Which bonds break, and how high the peaks are, is estimated with the rules students
// learn: α-cleavage, the stable cations, the small molecules that leave. No energies are calculated.
import { Molecule, neighbours, other, hydrogens, heavyNeighbours } from './molecule.js';
import { perceive, chargeText, subscript } from './chem.js';
import { widthOf, n1, esc } from './skeletal.js';
import { EL, hillOrder, isMetal } from './periodic.js';
import { ISOTOPES } from './isotopes.js';

export const ELECTRON = 0.000549;                     // u: what a cation lacks
const SUP = '⁰¹²³⁴⁵⁶⁷⁸⁹';
const superscript = (n) => String(n).split('').map((d) => SUP[d]).join('');
const HALOGENS = [9, 17, 35, 53];

// ---- masses and isotopes

/** The isotope of an element that is most common, as [mass number, mass, share]. */
const common = (el) => ISOTOPES[el].reduce((p, q) => (q[2] > p[2] ? q : p));
const tally = (atoms) => { const n = new Map(); for (const a of atoms) n.set(a.el, (n.get(a.el) || 0) + 1); return n; };
export const nominalMass = (atoms) => atoms.reduce((s, a) => s + common(a.el)[0], 0);
/** The mass with the most common isotope of every element. */
export const monoisotopicMass = (atoms) => atoms.reduce((s, a) => s + common(a.el)[1], 0);

/** How the isotopes spread the mass: [{ off: mass numbers above that of the most common isotopes, p: share of all molecules, mass: their mean }…],
 *  from light to heavy. Each element's own spread is worked out atom by atom, then all are folded together. What is too rare to matter is
 *  dropped on the way, but never 0 itself, which all else is compared with: of forty Br hardly one molecule in 10¹² has only ⁷⁹Br. */
export function isotopePattern(atoms) {
  const fold = (p, q) => {
    const out = new Map();
    for (const [a, [x, m]] of p) for (const [b, [y, n]] of q) {
      const share = x * y;
      if (share < 1e-12 && (a || b)) continue;
      const at = out.get(a + b) || [0, 0];
      at[0] += share; at[1] += share * (m + n);       // the mass is kept times the share, for the mean
      out.set(a + b, at);
    }
    for (const v of out.values()) v[1] /= v[0];
    return out;
  };
  let all = new Map([[0, [1, 0]]]);
  for (const [el, n] of tally(atoms)) {
    const main = common(el)[0], one = new Map(ISOTOPES[el].map(([a, mass, share]) => [a - main, [share, mass]]));
    for (let k = 0; k < n; k++) all = fold(all, one);
  }
  return [...all].map(([off, [p, mass]]) => ({ off, p, mass })).sort((p, q) => p.off - q.off);
}

/** The most common way to be `off` mass numbers heavier: [[mass number, element, how many]…], with at most four atoms that are not of the
 *  common isotope, or null. */
function heavier(atoms, off) {
  const counts = tally(atoms), kinds = [];
  for (const [el, n] of counts) { const main = common(el); for (const [a, , share] of ISOTOPES[el]) if (a !== main[0]) kinds.push({ el, a, step: a - main[0], ratio: share / main[2], n }); }
  kinds.sort((p, q) => q.n * q.ratio - p.n * p.ratio).splice(10);
  let best = null, most = 0;
  const go = (k, left, sum, chance, taken, used) => {
    if (sum === off && taken.length && chance > most) { most = chance; best = taken; }
    if (k === kinds.length || !left) return;
    const { el, a, step, ratio, n } = kinds[k], had = used.get(el) || 0;
    let c = chance;
    go(k + 1, left, sum, chance, taken, used);
    for (let m = 1; m <= left && had + m <= n; m++) {
      c *= ratio * (n - had - m + 1) / m;
      go(k + 1, left - m, sum + m * step, c, [...taken, [a, el, m]], new Map(used).set(el, had + m));
    }
  };
  go(0, 4, 0, 1, [], new Map());
  return best;
}
const COUNT = ['', 'one', 'two', 'three', 'four'];
const isotopeName = (a, el) => `${superscript(a)}${EL[el].sym}`;

// ---- words for ions

function formulaOf(atoms) {
  const counts = {};
  for (const a of atoms) counts[EL[a.el].sym] = (counts[EL[a.el].sym] || 0) + 1;
  return hillOrder(counts).map((s) => s + (counts[s] > 1 ? subscript(counts[s]) : '')).join('');
}
const odd = (atoms) => atoms.reduce((s, a) => s + a.el, 0) % 2 === 1;
/** An ion with one charge: C₂H₅O⁺, or C₂H₆O⁺• when an electron is left alone. */
const ionText = (atoms) => `${formulaOf(atoms)}⁺${odd(atoms) ? '' : '•'}`;
const CALLED = { 'H₂O': 'water', CO: 'carbon monoxide', 'CO₂': 'carbon dioxide', 'C₂H₂O': 'ketene', 'C₂H₄': 'ethene', 'C₂H₂': 'ethyne', CHN: 'hydrogen cyanide', 'CH₂O': 'formaldehyde', 'CH₄O': 'methanol', NO: 'nitric oxide', HO: 'hydroxyl', 'CH₃': 'methyl', 'C₂H₅': 'ethyl', 'CH₃O': 'methoxy', 'CHO₂': 'COOH' };
const WRITTEN = { HO: 'OH', CHN: 'HCN', ClH: 'HCl', BrH: 'HBr', FH: 'HF', HI: 'HI', 'CHO₂': 'COOH', 'H₂N': 'NH₂', 'CH₃O': 'CH₃O', 'CH₄O': 'CH₃OH' };
/** The molecular ion. A radical that has lost its lone electron has none left alone. */
const parentText = (atoms) => `M⁺${odd(atoms) ? '' : '•'}`;
/** What has left, in one step: 'CH₃•', 'H₂O'. A radical leaves with a dot. */
const lostText = (atoms) => { const f = formulaOf(atoms); return `${unlike(f, atoms)?.[0] || WRITTEN[f] || f}${odd(atoms) ? '•' : ''}`; };
const lostName = (atoms) => { const f = formulaOf(atoms), name = unlike(f, atoms)?.[1] || CALLED[f]; return name && name !== 'COOH' ? name : ''; };
/** Two formulas are also those of another group than the usual one, which the bonds tell: [how it is written, its name], or undefined. */
function unlike(f, atoms) {
  const c = atoms.find(carbon);
  if (f === 'CH₃O' && hydrogens(c).length < 3) return ['CH₂OH', 'hydroxymethyl'];
  if (f === 'CHO₂' && withH(c)) return ['HCOO', 'formate'];
}

// ---- what an atom is part of

/** In an aromatic ring that spreads a charge: one with a C=O in it, as in uracil, does not count. */
const arene = (mol, a) => { const d = perceive(mol); return d.atom[a.i].rings.some((k) => d.rings[k].aromatic && !d.rings[k].atoms.some(oxo)); };

const carbon = (a) => a.el === 6;
const bonded = (a, order) => a.bonds.find((b) => b.order === order);
const oxo = (c) => { const b = carbon(c) && c.bonds.find((x) => x.order === 2 && other(x, c).el === 8 && other(x, c).bonds.length === 1); return b ? other(b, c) : null; };
const sp3 = (a) => carbon(a) && a.bonds.length === 4;
const withH = (a) => hydrogens(a)[0];
const nitro = (n) => n.el === 7 && neighbours(n).filter((x) => x.el === 8 && x.bonds.length === 1).length === 2;

/** All that hangs on `start` without passing the atoms in `wall`. */
function reach(start, wall) {
  const seen = new Set([start]);
  for (const x of seen) for (const y of neighbours(x)) if (!wall.has(y)) seen.add(y);
  return seen;
}
/** The two halves that a bond holds together, [that of a, that of b], or null in a ring. */
function halves(mol, bond) {
  if (perceive(mol).bond.get(bond).ring) return null;
  const { a, b } = bond, A = new Set([a]);
  for (const x of A) for (const y of neighbours(x)) if (x !== a || y !== b) A.add(y);
  return A.has(b) ? null : [A, new Set(mol.atoms.filter((x) => !A.has(x)))];
}
const without = (all, lost) => new Set([...all].filter((x) => !lost.has(x)));

/** The molecule that is left when `lost` goes, with the bonds in `more` ([a, b, order]) made or changed: { mol, back: its atoms → those of `mol` }. */
function rest(mol, lost, more = []) {
  const m = new Molecule(), to = new Map(), back = new Map();
  for (const a of mol.atoms) if (!lost.has(a)) { const x = m.addAtom(a.el, a.p, a.q); to.set(a, x); back.set(x, a); }
  for (const b of mol.bonds) if (to.has(b.a) && to.has(b.b)) m.addBond(to.get(b.a), to.get(b.b), b.order);
  for (const [a, b, order] of more) { const there = m.bondBetween(to.get(a), to.get(b)); if (there) there.order = order; else m.addBond(to.get(a), to.get(b), order); }
  m.touch();
  return { mol: m, back };
}

// ---- how high the peak of the molecular ion stands, on the scale of the rules below

/** The smallest molecules follow no rule but their own. What leaves them, one piece after the other, beside 100 for the molecular ion. */
const SMALL = {
  'CH₄': [['H', 86], ['HH', 16]], 'H₃N': [['H', 80], ['HH', 8]], 'H₂O': [['H', 21]], 'C₂H₆': [['HH', 380], ['H', 84], ['HH H', 125]], 'C₂H₄': [['H', 62], ['HH', 60]], 'C₂H₂': [['H', 20]],
  'CO₂': [['O', 10]], 'O₂S': [['O', 50]], 'H₂S': [['H', 42], ['HH', 44]], ClH: [['H', 17]], CO: [], 'N₂': [], 'O₂': [], 'H₂': [], 'N₂O': [['N', 31], ['NN', 5]],
};

function parent(mol) {
  const d = perceive(mol), arenes = d.rings.filter((r) => r.aromatic).length, cs = mol.atoms.filter(carbon);
  let height = 100, factor = 1;
  const low = (h) => { height = Math.min(height, h); };
  if (!cs.length) low(mol.atoms.some((a) => a.bonds.length > 4) ? 0.7 : 15);
  for (const a of mol.atoms) {
    const near = neighbours(a), arene = near.some((x) => d.atom[x.i].aromatic);
    if (a.el === 8 && withH(a)) { const c = heavyNeighbours(a)[0]; if (c && sp3(c)) { factor *= d.rings.length > 2 ? 0.8 : 0.25; low(32); } else if (c && oxo(c)) { factor *= 0.7; low(16); } }
    else if (a.el === 8 && a.bonds.length === 2 && near.every(carbon)) { if (near.some(oxo)) { factor *= near.some(sp3) ? 0.6 : 0.5; low(5); } else low(10); }
    else if (a.el === 7 && !a.q) { if (near.some(oxo)) low(22); else if (bonded(a, 3)) low(15); else if (!d.atom[a.i].aromatic && !arene) { low(14); if (near.some((x) => sp3(x) && heavyNeighbours(x).length > 1)) factor *= 0.6; } }
    else if (carbon(a) && oxo(a) && !near.some((x) => x.el === 7 || (x.el === 8 && x !== oxo(a)))) low(withH(a) ? 12 : 15);
    else if (a.el === 16) low(30);
    else if (HALOGENS.includes(a.el) && near[0] && sp3(near[0])) { const n = near[0].bonds.filter((b) => HALOGENS.includes(other(b, near[0]).el)).length; low(n > 2 ? 1.2 : n === 2 ? 40 : { 9: 2, 17: 4, 35: 10, 53: 20 }[a.el]); }
  }
  const base = arenes ? (arenes > 1 ? 40 : 25) : d.rings.length > 2 ? 40 : d.rings.length && mol.atoms.every((a) => a.bonds.every((b) => b.order === 1)) ? 15 : d.rings.length ? 9 : cs.some((c) => c.bonds.some((b) => b.order > 1 && carbon(other(b, c)))) ? 9 : 0;
  if (base) height = base;
  else if (height === 100) height = cs.length > 4 ? 8 / cs.length : 2;
  return Math.max(0.3, height * factor);
}

// ---- which side of a broken bond keeps the charge

const SIZE = [0, 1.2, 9, 45, 45, 32, 20, 13, 9];
/** How well the atom a carries the charge once its bond to b is gone: [score, name, why]. */
function cation(mol, a, b, side) {
  const d = perceive(mol), near = neighbours(a).filter((x) => x !== b), heavy = near.filter((x) => x.el !== 1), found = [[0, '', '']];
  const add = (score, how, why) => found.push([score, how, why]);
  if (a.q) return found[0];
  if (carbon(a)) {
    if (bonded(a, 3)) return found[0];
    if (oxo(a)) {
      const o = heavy.find((x) => x.el === 8 && x !== oxo(a)), n = heavy.find((x) => x.el === 7), r = heavy.find(carbon), acyl = 'α-cleavage: the bond beside the C=O breaks, and the C=O keeps the charge, ';
      const left = mol.atoms.filter((y) => carbon(y) && !side.has(y)).length;
      if (o?.q) return found[0];                       // –COO⁻ has no acylium ion
      if (o) return withH(o) ? [left > 1 ? 12 : 45, 'α-cleavage', `${acyl}as HO–C≡O⁺: a sign of a carboxylic acid.`] : [8, 'α-cleavage', `${acyl}as RO–C≡O⁺, from an ester.`];
      if (n) return [60, 'α-cleavage', `${acyl}as R₂N–C≡O⁺: a sign of an amide.`];
      if (!r && !withH(a)) return [20, 'cleavage', 'The bond beside the C=O breaks, and the C=O keeps the charge.'];
      if (!r) return [left > 1 ? 20 : 60, 'α-cleavage', `${acyl}as H–C≡O⁺, from an aldehyde.`];
      if (arene(mol, r)) return [200, 'acylium ion', `${acyl}as an acylium ion, Ar–C≡O⁺. The aromatic ring helps to carry it, so this peak is often the highest.`];
      return [bonded(r, 2) ? 110 : 100 / (1 + 0.35 * ([...side].filter(carbon).length - 2)), 'acylium ion', `${acyl}as an acylium ion, R–C≡O⁺.`];
    }
    if (d.atom[a.i].aromatic) return [35, 'aryl cation', 'The bond from the ring breaks, and the ring keeps the charge as an aryl cation.'];
    const twin = bonded(a, 2) && other(bonded(a, 2), a);
    if (twin?.el === 7) return [12, 'nitrilium ion', 'The bond beside the C=N breaks, and N shares its lone pair with the carbon: a nitrilium ion, with C≡N⁺.'];
    if (twin && !carbon(twin)) return [12, 'cleavage', `The bond beside the C=${EL[twin.el].sym} breaks, and this part keeps the charge.`];
    if (twin && carbon(b) && sp3(b) && !d.rings.length && [a, twin].some((c) => neighbours(c).some((x) => carbon(x) && x !== a && x !== b && x !== twin))) return [60, 'allyl cation', 'The H atoms move along the chain first, so that the bond breaks one carbon from the C=C: an allyl cation, with the charge spread over three carbons.'];
    if (twin) return [12, 'vinyl cation', 'The bond beside the C=C breaks, and the C=C keeps the charge.'];
    for (const x of heavy) {
      const ring = arene(mol, x);
      if (x.el === 7 && !x.q) { const poor = d.atom[x.i].aromatic ? 60 : neighbours(x).some((y) => y !== a && (oxo(y) || y.el === 16)) ? 80 : 250; add(poor, 'α-cleavage', 'α-cleavage: the bond next to the C–N breaks, and N shares its lone pair with the carbon: an iminium ion, C=N⁺.'); }
      if (x.el === 8) add(withH(x) ? 100 : neighbours(x).some((y) => y !== a && oxo(y)) ? 5 : 90, 'α-cleavage', 'α-cleavage: the bond next to the C–O breaks, and O shares a lone pair with the carbon: an oxonium ion, C=O⁺.');
      if (x.el === 16 && x.bonds.length === 2) add(90, 'α-cleavage', 'α-cleavage: the bond next to the C–S breaks, and S shares a lone pair with the carbon.');
      if (HALOGENS.includes(x.el)) add(x.el === 9 ? 40 : 100, 'halogen loss', 'The carbon keeps the charge: the halogens left on it share their lone pairs with it.');
      if (carbon(x) && ring) add(200, 'benzyl cleavage', near.filter((y) => y.el === 1).length === 2 && d.rings.some((r) => r.aromatic && r.atoms.includes(x) && r.atoms.every(carbon))
        ? 'The bond next to the CH₂ on the ring breaks (benzylic). The benzyl cation spreads the charge over the ring, and turns into a ring of seven, the tropylium ion.' : 'The bond next to the carbon on the ring breaks (benzylic): the ring spreads the charge.');
      else if (carbon(x) && bonded(x, 2) && carbon(other(bonded(x, 2), x))) add(60, 'allyl cleavage', 'The bond one carbon from the C=C breaks: an allyl cation, with the charge spread over three carbons.');
      if (x.el === 14) add(20, 'cleavage', 'A single bond breaks, and this part keeps the charge.');
      if (carbon(x) && bonded(x, 3)) add(40, 'cleavage', 'The bond next to the triple-bonded carbon breaks.');
    }
    const cs = heavy.filter(carbon).length, n = [...side].filter(carbon).length;
    const pulled = heavy.some(oxo) ? 0.08 : [...side].some((x) => x.el !== 1 && !carbon(x)) ? 0.3 : 1;      // a C=O near a cation makes it worse, and so do other atoms that draw electrons
    add((cs > 2 ? 110 : cs === 2 ? 60 : SIZE[n] ?? 60 / n) * pulled, cs > 2 ? 'tertiary cation' : cs === 2 ? 'secondary cation' : 'alkyl cation', cs > 1 ? `${carbon(b) ? 'A C–C bond breaks where the chain branches' : `The ${b.el === 1 ? 'C–H' : `C–${EL[b.el].sym}`} bond breaks where the carbon has ${cs > 2 ? 'three' : 'two'} others beside it`}: the ${cs > 2 ? 'tertiary' : 'secondary'} cation is more stable than others here.` : carbon(b) ? 'A single bond of the chain breaks, and this piece keeps the charge.' : `The C–${EL[b.el].sym} bond breaks, and the carbon keeps the charge.`);
    return found.reduce((p, q) => (q[0] > p[0] ? q : p));
  }
  const plain = 'A single bond breaks, and this part keeps the charge.';
  if (a.el === 8) return heavy.some((x) => d.atom[x.i].aromatic) && carbon(b) && sp3(b) ? [17, 'cleavage', 'The O–C bond of the ether breaks, and the O on the ring keeps the charge.'] : found[0];
  if (a.el === 14) return [200, 'cleavage', 'A bond from silicon breaks: R₃Si⁺ is very stable.'];
  if (a.el === 16) return a.bonds.length > 2 ? [60, 'cleavage', plain] : withH(a) ? found[0] : [15, 'cleavage', plain];
  if (a.el === 7) return found[0];
  if (HALOGENS.includes(a.el) && a.bonds.length === 1) return found[0];
  return [60, 'cleavage', HALOGENS.includes(b.el) ? `The bond to ${EL[b.el].sym} breaks, and the atom in the middle keeps the charge.` : plain];
}

/** How readily b leaves a, as a radical with all that hangs on it. */
function leaving(mol, b, a) {
  const d = perceive(mol).atom, aromatic = d[a.i].aromatic, acyl = !!oxo(a);
  if (b.q && !nitro(b)) return 0;
  if (aromatic) return { 17: 0.45, 35: 1, 53: 1 }[b.el] || (nitro(b) ? 1 : 0);
  if (b.el === 1) {
    if (!carbon(a)) return 0;
    const near = heavyNeighbours(a), n = near.find((x) => x.el === 7), methyl = near.length === 1;
    if (acyl) return 0.18;
    if (n) return !d[n.i].aromatic && !mol.atoms.some((x) => carbon(x) && hydrogens(x).length !== 3) ? 0.18 : 0.04;
    if (methyl && near.some((x) => arene(mol, x) || (x.el === 8 && withH(x)) || bonded(x, 3))) return 0.18;
    if (near.length === 2 && near.some((x) => x.el === 8 && withH(x)) && mol.atoms.filter(carbon).length < 3) return 0.18;      // ethanol
    return methyl && near.some((x) => bonded(x, 2) && !oxo(x)) && !perceive(mol).rings.length ? (mol.atoms.filter(carbon).length === 3 ? 0.22 : 0.1) : 0.015;      // propene has no other way to an allyl cation
  }
  if (HALOGENS.includes(b.el)) return b.el === 9 ? (carbon(a) ? 0.08 : 1) : b.el === 17 ? 0.8 : 1;
  if (b.el === 8) return b.bonds.length < 2 ? 0 : withH(b) ? (acyl ? 0.15 : 0.02) : acyl ? 0.4 : neighbours(b).some((x) => x !== a && d[x.i].aromatic) ? 0.9 : 0.25;
  if (b.el === 7) return nitro(b) ? 1 : acyl ? 0.18 : neighbours(b).some((x) => x !== a && oxo(x)) ? 0.5 : 0.03;
  if (b.el === 16) return 0.4;
  if (carbon(b)) {
    if (d[b.i].aromatic || bonded(b, 3)) return 0.15;
    if (oxo(b)) return 0.9;
    if (bonded(b, 2)) return 0.2;
    return heavyNeighbours(b).length > 1 ? 1 : 0.35;
  }
  return 0.3;
}

// ---- the rules

const WORK = 4e5;                                     // atoms squared, as the time grows: about 200 rounds for sucrose, three for 390 atoms

/** Finds the fragments of a neutral molecule. `emit(kept, steps, score, how, why)` gets each, with the atoms of `mol` it keeps; `steps`: what left, one after the other.
 *  `work` is what may still be spent on what is left after a whole molecule has gone: with many groups alike the ways multiply. */
function cleave(mol, emit, depth = 0, work = { left: WORK }) {
  const d = perceive(mol), all = new Set(mol.atoms), onRing = (a) => arene(mol, a);
  /** What a fragment loses next. */
  const next = (kept, steps, lost, score, how, why) => { const left = without(kept, lost); if (left.size) emit(left, [...steps, lost], score, how, why); return left; };
  /** Loses a whole molecule and is a molecule itself, that breaks by the same rules. */
  const lose = (lost, score, how, why, more) => {
    emit(without(all, lost), [lost], score, how, why);
    if (depth > 1 || !more || work.left <= 0) return;
    work.left -= mol.atoms.length ** 2;
    const { mol: left, back } = rest(mol, lost, more), scale = Math.min(how === 'loss of water' ? 0.7 : 2.5, score / parent(left));
    cleave(left, (kept, steps, s, h, w) => emit(new Set([...kept].map((x) => back.get(x))), [lost, ...steps.map((l) => new Set([...l].map((x) => back.get(x))))], s * scale * 0.8, h, w), depth + 1, work);
  };
  /** A ring that has only C and H loses ethyne: two CH beside each other, as far as can be from what else is there. */
  const ethyne = (kept, steps, score) => {
    const ring = d.rings.find((r) => r.aromatic && r.atoms.length === 6 && r.atoms.every((a) => carbon(a) && kept.has(a)));
    if (!ring) return;
    const free = (k) => { const a = ring.atoms[(k + 6) % 6]; return withH(a) && kept.has(withH(a)) ? 1 : 0; }, spot = [0, 1, 2, 3, 4, 5].filter((k) => free(k) && free(k + 1)).sort((p, q) => free(q - 1) + free(q + 2) - free(p - 1) - free(p + 2) || free(q - 2) - free(p - 2))[0];
    if (spot === undefined) return;
    const two = [ring.atoms[spot], ring.atoms[(spot + 1) % 6]];
    next(kept, steps, new Set(two.flatMap((a) => [a, withH(a)])), score, 'ring opening', 'The ring opens and loses ethyne. Which two carbons leave cannot be told: the atoms shown are one choice.');
  };
  const isPhenyl = (s) => s.size === 11 && [...s].filter(carbon).length === 6, isBenzyl = (s) => s.size === 14 && [...s].filter(carbon).length === 7;

  // one bond breaks. Of the pieces that could leave the same carbon the best goes first
  const cuts = [], near2 = (a) => (oxo(a) ? heavyNeighbours(a).filter((x) => x !== oxo(a)) : []);
  const held = (a, b) => b.el === 8 && near2(a).some((r) => onRing(r) && orthoH(mol, r));      // an acid with an OH beside it loses water instead
  for (const bond of mol.bonds) {
    if (bond.order !== 1) continue;
    const sides = halves(mol, bond);
    if (!sides) continue;
    [[bond.a, bond.b, sides[0]], [bond.b, bond.a, sides[1]]].forEach(([a, b, side]) => {
      if (a.el === 1) return;
      const quick = leaving(mol, b, a) * (held(a, b) ? 0.3 : 1);
      if (!quick) return;
      const [score, how, why] = cation(mol, a, b, side);
      if (score) cuts.push({ a, b, side, quick, score: score * quick, how, why });
    });
  }
  const acetate = (c) => { const x = oxo(c) && neighbours(c).find((y) => (y.el === 8 && y !== oxo(c)) || y.el === 7), r = heavyNeighbours(c).find(carbon); return x && r && sp3(r) && withH(r) && !d.atom[c.i].inRing && neighbours(x).some((y) => y !== c && onRing(y)); };
  const eager = mol.atoms.find((c) => acetate(c));          // it leaves so readily that little else happens to M itself
  for (const c of cuts) {
    const { a, b, side, quick, how, why } = c, first = !carbon(b) || !cuts.some((o) => o.a === a && carbon(o.b) && o.quick > quick * 1.5) || how === 'alkyl cation', score = c.score * (first ? 1 : 0.35) * (eager && (eager !== a || carbon(b)) ? 0.2 : 1), steps = [without(all, side)];
    emit(side, steps, score, how, why);
    if (isBenzyl(side)) ethyne(side, steps, score * 0.13);
    if (onRing(a) && isPhenyl(side)) ethyne(side, steps, score * 0.4);
    const o = oxo(a);
    if (o) {                                           // an acylium ion loses CO
      const r = neighbours(a).find((x) => x !== o && x !== b && carbon(x));
      if (!r || bonded(r, 3)) continue;
      const cs = heavyNeighbours(r).filter(carbon).length - 1, share = onRing(r) ? 0.55 : cs > 2 ? 0.6 : cs || heavyNeighbours(r).some((x) => onRing(x)) ? 0.35 : 0.12;
      const left = next(side, steps, new Set([a, o]), score * share, 'loss of CO', 'The acylium ion loses carbon monoxide, and what hung on the C=O keeps the charge.');
      if (isPhenyl(left)) ethyne(left, [...steps, new Set([a, o])], score * share * 0.5);
    } else if (sp3(a)) {
      for (const x of neighbours(a)) {                 // C=O⁺–CH₂–CH₃ and C=N⁺–CH₂–CH₃ lose the alkene, and an H stays
        if (x === b || !((x.el === 8 && score > 0) || x.el === 7) || x.q) continue;
        const c2 = neighbours(x).find((y) => y !== a && sp3(y) && !d.bond.get(mol.bondBetween(x, y)).ring), beta = c2 && neighbours(c2).find((y) => y !== x && sp3(y) && withH(y));
        if (!beta) continue;
        const gone = reach(c2, new Set([x])), h = withH(beta);
        gone.delete(h);
        if (![...gone].some((y) => !side.has(y))) next(side, steps, gone, score * (x.el === 8 ? 0.95 : 0.5), 'alkene loss', `The ion loses an alkene from the other side of ${EL[x.el].sym}; one H of it moves to ${EL[x.el].sym} and stays.`);
        break;
      }
      const hal = neighbours(a).filter((x) => x !== b && HALOGENS.includes(x.el)), h = withH(a);
      if (hal.length > 1 && h && h !== b) next(side, steps, new Set([hal[0], h]), score * 0.35, `loss of H${EL[hal[0].el].sym}`, `The ion loses a molecule of H${EL[hal[0].el].sym}.`);
    }
  }

  // whole molecules leave, with an H that moves
  const hydroxyl = mol.atoms.map((o) => { const c = o.el === 8 && withH(o) && heavyNeighbours(o)[0]; return c && sp3(c) ? { o, c, y: neighbours(c).find((x) => sp3(x) && withH(x)) } : null; }).find((x) => x?.y);
  if (hydroxyl) {
    const { o, c, y } = hydroxyl, n = mol.atoms.filter(carbon).length;
    lose(new Set([o, withH(o), withH(y)]), d.atom[c.i].inRing ? 20 : n < 5 ? 3 : 14, 'loss of water', 'An alcohol loses water: the OH leaves with an H from a carbon nearby. Which H cannot be told: the one shown is one choice.', [[c, y, 2]]);
  }
  const hal = mol.atoms.map((x) => { const c = HALOGENS.includes(x.el) && neighbours(x)[0]; return c && sp3(c) ? { x, c, y: neighbours(c).find((z) => sp3(z) && withH(z)) } : null; }).find((x) => x?.y);
  if (hal) lose(new Set([hal.x, withH(hal.y)]), { 9: 6, 17: 16, 35: 3, 53: 1 }[hal.x.el], `loss of H${EL[hal.x.el].sym}`, `H${EL[hal.x.el].sym} leaves as a molecule, with an H from the carbon next to it.`);

  for (const c of mol.atoms) {
    const o = oxo(c);
    if (!o) continue;
    const x = heavyNeighbours(c).find((y) => (y.el === 8 && y !== o) || y.el === 7), r = heavyNeighbours(c).find(carbon), ring = r && onRing(r);
    // an aromatic acid or ester with an H on O or N beside it
    const beside = ring && x?.el === 8 && orthoH(mol, r);
    if (beside) {
      const gone = without(reach(x, new Set([c])), new Set());
      gone.add(beside.h);
      const left = next(all, [], gone, 28, 'ortho effect', `The group beside it on the ring gives its H to the acid or ester, which leaves as ${lostText([...gone])}. Only neighbours on the ring can do this.`);
      next(left, [gone], new Set([c, o]), 25, 'loss of CO', 'After the ortho effect the C=O leaves too, as carbon monoxide.');
    }
    // the acetate of a phenol, the acetamide of an aniline
    if (acetate(c)) {
      const h = withH(r), gone = reach(c, new Set([x]));
      gone.delete(h);
      lose(gone, 40, 'ketene loss', `The C=O side leaves as ${formulaOf([...gone]) === 'C₂H₂O' ? 'ketene, CH₂=C=O' : 'a ketene'}, and gives an H to the ${EL[x.el].sym} on the ring.`, [[x, h, 1]]);
    }
    // McLafferty: an H three carbons out from the C=O comes over in a ring of six
    for (const a of heavyNeighbours(c).filter((y) => sp3(y) || (y.el === 8 && y !== o && !withH(y)))) {
      const outer = a.el === 8, b = neighbours(a).find((y) => y !== c && sp3(y) && !d.bond.get(mol.bondBetween(a, y)).ring && neighbours(y).some((z) => z !== a && sp3(z) && withH(z)));
      if (!b) continue;
      const g = neighbours(b).find((z) => z !== a && sp3(z) && withH(z)), h = withH(g), gone = reach(b, new Set([a]));
      if (gone.has(c)) continue;
      const alkyl = new Set(gone), arom = heavyNeighbours(c).some((y) => onRing(y));
      gone.delete(h);
      if (!outer) next(all, [], gone, arom ? 60 : x ? 45 : withH(c) ? 45 : 40, 'McLafferty', 'McLafferty rearrangement: the O of the C=O takes an H three carbons away, and the chain leaves as an alkene.');
      else {
        lose(gone, arom ? 25 : 4, 'alkene loss', 'The O–C bond of the ester breaks: the chain leaves as an alkene, and one H of it moves to the acid.', arom ? [[a, h, 1]] : null);
        if ([...alkyl].filter(carbon).length > 2) next(all, [], new Set([...without(all, alkyl), h]), 25, 'loss of the acid', 'The ester loses its acid as a whole molecule, with an H of the chain: the alkene keeps the charge.');
      }
      break;
    }
    if (c.bonds.length === 3 && x?.el === 8 && withH(x) && r && sp3(r) && heavyNeighbours(r).some((y) => y !== c && oxo(y)) && withH(x)) {      // malonic acids, β-keto acids
      const gone = new Set([c, o, x]);
      lose(gone, 30, 'loss of CO₂', 'An acid with another C=O two carbons away loses carbon dioxide easily, and its H stays.', [[r, withH(x), 1]]);
    }
  }

  for (const n of mol.atoms) {                         // R–N between two C=O in a ring, as in caffeine, uracil and thalidomide
    if (n.el !== 7 || !d.atom[n.i].inRing) continue;
    const two = heavyNeighbours(n).filter((c) => oxo(c) && d.bond.get(mol.bondBetween(n, c)).ring);
    if (two.length !== 2) continue;
    const c1 = two.find((c) => neighbours(c).some((y) => y !== n && y.el === 7)) || two[0], c2 = two.find((c) => c !== c1), gone = new Set([n, c1, oxo(c1)]);
    for (const y of neighbours(n)) if (!two.includes(y)) for (const z of reach(y, new Set([n]))) gone.add(z);
    if (gone.has(c2)) continue;
    const left = next(all, [], gone, 4, 'ring opening', 'The ring opens where N stands between two C=O, and N leaves with one of them as an isocyanate, R–N=C=O.');
    next(left, [gone], new Set([c2, oxo(c2)]), 14, 'loss of CO', 'After the isocyanate the other C=O leaves too, as carbon monoxide.');
    break;
  }

  for (const r of d.rings) {
    const n = r.atoms.length, at = (k) => r.atoms[(k + n) % n], single = (k) => mol.bondBetween(at(k), at(k + 1)).order === 1;
    if (r.aromatic) {
      const heavy = mol.atoms.filter((a) => a.el !== 1).length, arenas = d.rings.length === 1;
      const oh = r.atoms.map((c) => ({ c, x: neighbours(c).find((y) => !r.atoms.includes(y) && (y.el === 8 || y.el === 7) && hydrogens(y).length === (y.el === 8 ? 1 : 2) && !y.q) })).find((y) => y.x);
      if (oh && r.atoms.every(carbon)) {
        const { c, x } = oh, h = withH(x), few = heavy > 9 ? 0.4 : 1;
        if (x.el === 8) {
          next(all, [], new Set([c, x]), 7 * few, 'loss of CO', 'A phenol loses carbon monoxide: the ring takes over the H and closes to a ring of five.');
          next(all, [], new Set([c, x, h]), 5 * few, 'loss of CHO', 'A phenol loses CO and an H: a ring of five is left.');
        } else next(all, [], new Set([c, x, h]), 8 * few, 'loss of HCN', 'An aniline loses hydrogen cyanide, the N with the ring carbon it stands on: a ring of five is left.');
      }
      const pyr = r.atoms.some(oxo) ? -1 : r.atoms.findIndex((a) => a.el === 7 && !a.q), ch = pyr >= 0 && [at(pyr + 1), at(pyr - 1)].find((c) => carbon(c) && withH(c));
      if (ch) { const h = r.atoms[pyr].bonds.length === 2 || withH(r.atoms[pyr]) ? withH(ch) : null; if (h) next(all, [], new Set([r.atoms[pyr], ch, h]), heavy < 8 ? 16 : 4, 'loss of HCN', 'A ring with N in it opens and loses hydrogen cyanide.'); }
      if (arenas && mol.atoms.length === 12 && r.atoms.every((c) => carbon(c) && withH(c))) emit(without(all, new Set([withH(at(0))])), [new Set([withH(at(0))])], 5, 'loss of H', 'One H leaves: the ring keeps the charge as a phenyl cation.');
      if (mol.atoms.every((a) => a.el === 1 || (carbon(a) && onRing(a)))) ethyne(all, [], arenas ? 5 : 3);
      const ether = arenas && r.atoms.map((c) => neighbours(c).find((o) => o.el === 8 && neighbours(o).some((m) => m !== c && sp3(m) && hydrogens(m).length === 3))).find(Boolean);
      if (ether) { const m = neighbours(ether).find((y) => sp3(y) && hydrogens(y).length === 3); next(all, [], new Set([ether, m, ...hydrogens(m).slice(0, 2)]), heavy < 10 ? 8 : 2, 'loss of CH₂O', 'The methoxy group leaves as formaldehyde, and one H of it moves to the ring.'); }
      continue;
    }
    if (n === 6) {                                     // the Diels–Alder reaction backwards
      const k = r.atoms.findIndex((a, i) => !single(i)), cc = k >= 0 && carbon(at(k)) && carbon(at(k + 1)) && [1, 2, 3, 4, 5].every((s) => single(k + s));
      if (cc) {
        const [b1, b2] = [mol.bondBetween(at(k + 2), at(k + 3)), mol.bondBetween(at(k + 4), at(k + 5))], ene = new Set([at(k + 3)]);
        for (const x of ene) for (const b of x.bonds) if (b !== b1 && b !== b2) ene.add(other(b, x));
        if (!ene.has(at(k + 2)) && !ene.has(at(k + 5))) {
          const plain = d.rings.length === 1, why = 'Retro-Diels–Alder: a ring of six with a C=C opens into a diene and an alkene. ';
          next(all, [], ene, plain ? 35 : 5, 'retro-Diels–Alder', `${why}The diene keeps the charge.`);
          if (ene.size > 6) next(all, [], without(all, ene), plain ? 7 : 3, 'retro-Diels–Alder', `${why}Here the alkene keeps the charge.`);
        }
      }
    }
    if (n > 3 && r.atoms.every((a) => sp3(a))) {
      const k = r.atoms.findIndex((a, i) => hydrogens(a).length === 2 && hydrogens(at(i + 1)).length === 2);
      if (k >= 0) next(all, [], new Set([at(k), at(k + 1)].flatMap((c) => [c, ...hydrogens(c)])), d.rings.length > 1 ? 2 : mol.atoms.every((a) => a.el === 1 || carbon(a)) ? 20 : 5, 'ring opening', 'The ring opens and loses ethene, two CH₂ beside each other. Which two cannot be told: the atoms shown are one choice.');
    }
  }
  for (const n of mol.atoms) {                         // Ar–CH₂–CH₂–NHR, as in dopamine
    const c = n.el === 7 && !n.q && withH(n) && neighbours(n).find((x) => sp3(x) && heavyNeighbours(x).length === 2), b = c && neighbours(c).find((x) => x !== n && sp3(x) && heavyNeighbours(x).length === 2), r = b && neighbours(b).find((x) => x !== c && onRing(x));
    if (!r || d.atom[c.i].inRing) continue;
    const gone = reach(c, new Set([b])), phenol = d.rings.some((k) => k.aromatic && k.atoms.includes(r) && k.atoms.some((y) => neighbours(y).some((o) => o.el === 8 && withH(o))));
    gone.delete(withH(n));
    next(all, [], gone, phenol ? 280 : 30, 'loss of an imine', 'The chain breaks beside the CH₂ on the ring, and an H of the N–H moves to the ring: the rest leaves as an imine, C=N.');
    break;
  }
  const no2 = mol.atoms.find((a) => nitro(a) && neighbours(a).some(onRing));
  if (no2) next(all, [], new Set([no2, neighbours(no2).find((x) => x.el === 8 && x.bonds.length === 1 && x.q) || neighbours(no2).find((x) => x.el === 8)]), 7, 'loss of NO', 'The nitro group turns round and loses nitric oxide: one O stays on the ring.');
}

/** An H on O or N on the ring carbon beside r: { x, h }, or null. */
function orthoH(mol, r) {
  for (const c of neighbours(r)) if (carbon(c) && perceive(mol).atom[c.i].aromatic) for (const x of neighbours(c)) if ((x.el === 8 || x.el === 7) && !x.q && withH(x) && !perceive(mol).atom[x.i].aromatic) return { x, h: withH(x) };
  return null;
}

// ---- the spectrum

const LEAST = 1;                                      // % of the base peak: lower fragments are not told
const MOST = 14;                                      // fragments told, the highest

/** All that the page and an agent need, kept until the bonds change:
 *    { mono, nominal, charge, peaks: [the molecular ion, its isotope peaks, then the fragments from high m/z to low] }
 *  A peak: { key, off: mass numbers from M (null for a fragment), mz, exact: with the isotopes that `how` names (null when it names none), height: % of the base peak, ofM: % of M, name, formula, how, why, steps: what left,
 *            atoms: those that are lit, gone: those that have left, lines: [[m/z, height]…] with the isotopes of a fragment,
 *            base: the m/z of the highest line of all, when that is one of its own, or false } */
export function massSpectrum(mol) {
  const d = perceive(mol);
  if (d.ms) return d.ms;
  const charge = mol.atoms.reduce((s, a) => s + a.q, 0), out = { mono: 0, nominal: 0, charge, peaks: [] };
  if (blocked(mol)) return (d.ms = out);
  const z = Math.abs(charge) || 1, all = mol.atoms, taken = charge || 1, fragments = new Map();
  out.mono = monoisotopicMass(all); out.nominal = nominalMass(all);
  let top = 100;
  if (!charge) {
    top = parent(mol);
    const emit = (kept, steps, score, how, why) => {
      const atoms = [...kept];
      if (atoms.length === all.length || !atoms.some((a) => a.el !== 1)) return;
      const formula = formulaOf(atoms), old = fragments.get(formula);
      if (!old || score > old.score) fragments.set(formula, { atoms, steps, score, how, why });
    };
    const small = SMALL[formulaOf(all)];
    if (small) {
      top = 100;
      for (const [text, score] of small) {
        const gone = new Set(), outer = [...all].sort((p, q) => p.bonds.length - q.bonds.length);      // the N at the end of N₂O, not the one in the middle
        const steps = text.split(' ').map((part) => new Set([...part].map((c) => { const a = outer.find((x) => EL[x.el].sym === c && !gone.has(x)); gone.add(a); return a; })));
        const words = steps.map((s) => lostText([...s]));
        emit(without(new Set(all), gone), steps, score, `loss of ${words.join(' and ').replaceAll('•', '')}`, `${words.join(' leaves, then ')}${words.length > 1 ? '' : ' leaves'}, and the rest keeps the charge.`);
      }
    } else if (!all.some((a) => d.atom[a.i].radical)) cleave(mol, emit);
  }
  // the isotopes: M and its neighbours each a peak of their own, those of a fragment with it
  const spread = isotopePattern(all), M = spread.find((l) => l.off === 0).p || Number.MIN_VALUE, high = Math.max(...spread.map((l) => l.p)), name = charge ? 'M' : parentText(all);
  const seen = spread.filter((l) => l.off === 0 || l.p > high * 0.001).sort((p, q) => q.p - p.p), shown = [...new Set([spread.find((l) => l.off === 0), ...seen])].slice(0, 13).sort((p, q) => p.off - q.off);
  const ions = [...fragments.values()].map((f) => {
    const mz = nominalMass(f.atoms), lines = isotopePattern(f.atoms), main = lines.find((l) => l.off === 0).p;
    const most = Math.max(...lines.map((l) => l.p)), scale = f.score / (main || Number.MIN_VALUE);
    return { ...f, mz, tall: most * scale, lines: lines.filter((l) => !l.off || l.p >= most * 0.005).map((l) => [mz + l.off, l.p * scale]) };
  });
  const parents = shown.map((l) => ({ l, mz: (out.nominal + l.off) / z, score: top * l.p / M }));
  let tallest = 0;
  const heights = () => {
    const sum = new Map();
    for (const [mz, h] of [...parents.map((p) => [p.mz, p.score]), ...ions.flatMap((i) => i.lines)]) sum.set(mz, (sum.get(mz) || 0) + h);
    tallest = Math.max(...sum.values());
    return sum;
  };
  heights();
  ions.sort((p, q) => q.tall - p.tall);                 // by the highest line: with many Br that is far above the one with ⁷⁹Br only
  ions.splice(MOST);
  for (let k = ions.length - 1; k >= 0; k--) if (ions[k].tall < tallest * LEAST / 100) ions.splice(k, 1);
  const sum = heights(), pc = (h) => h / tallest * 100, base = [...sum].find(([, h]) => h === tallest)[0];
  for (const { l, mz, score } of parents) {
    const heavy = l.off ? heavier(all, l.off) : null, els = new Set(heavy?.map(([, el]) => el)), words = heavy ? heavy.map(([a, el, n]) => `${COUNT[n]} ${isotopeName(a, el)}`).join(' and ') : 'several of the rarer isotopes';
    out.peaks.push({
      key: l.off ? `M${l.off > 0 ? '+' : '−'}${Math.abs(l.off)}` : 'M', off: l.off, mz, exact: l.off && !heavy ? null : (out.mono + (heavy || []).reduce((s, [a, el, n]) => s + n * (ISOTOPES[el].find((i) => i[0] === a)[1] - common(el)[1]), 0) - taken * ELECTRON) / z, height: pc(score), ofM: l.p / M * 100, formula: `${formulaOf(all)}${charge ? chargeText(charge) : odd(all) ? '⁺' : '⁺•'}`,
      name: l.off ? `M${l.off > 0 ? '+' : '−'}${Math.abs(l.off)}` : name, how: l.off ? `with ${words}` : charge ? 'the ion itself' : 'the molecular ion',
      why: !l.off ? (charge ? 'The ion as it is, with the most common isotope of each element.' : 'The whole molecule, which has lost one electron and nothing else, with the most common isotope of each element.')
        : `The same ion ${l.off > 0 ? 'with' : 'where'} ${heavy ? `${words}${l.off > 0 ? ` in place of the common ${[...els].map((el) => isotopeName(common(el)[0], el)).join(' and ')}` : ' in place of the common isotope'}${all.filter((a) => els.has(a.el)).length > 1 ? '. It can be any of the atoms that are lit' : ''}` : words}.`,
      steps: [], atoms: l.off && heavy ? all.filter((a) => els.has(a.el)) : all, gone: [], lines: [[mz, pc(score)]], base: mz === base && base,
    });
  }
  const owner = new Map();
  for (const [key, mz, score] of [...parents.map((p) => [p, p.mz, p.score]), ...ions.flatMap((i) => i.lines.map(([mz, h]) => [i, mz, h]))]) if (!(owner.get(mz)?.[1] >= score)) owner.set(mz, [key, score]);
  /** What stands at its m/z, isotopes of others included, when most of that is its own. */
  const seenAt = (of, mz, score) => pc(owner.get(mz)[0] === of ? sum.get(mz) : score);
  parents.forEach((q, k) => { out.peaks[k].height = seenAt(q, q.mz, q.score); });
  const left = ions.map((f) => {
    const kept = new Set(f.atoms);
    return {
      key: `F${formulaOf(f.atoms)}`, off: null, mz: f.mz, exact: monoisotopicMass(f.atoms) - ELECTRON, height: seenAt(f, f.mz, f.score), ofM: null, formula: ionText(f.atoms), name: ionText(f.atoms), how: f.how, why: f.why,
      steps: f.steps.map((s) => lostText([...s])), called: f.steps.map((s) => lostName([...s])), atoms: f.atoms, gone: all.filter((a) => !kept.has(a)), lines: f.lines.map(([mz, h]) => [mz, pc(h)]), base: owner.get(base)[0] === f && base,
    };
  });
  out.peaks.push(...left.sort((p, q) => q.mz - p.mz || q.height - p.height));
  return (d.ms = out);
}

/** Why there can be no spectrum, in words, or ''. */
function blocked(mol) {
  if (!mol.atoms.length) return 'There is no molecule here.';
  const bare = [...new Set(mol.atoms.map((a) => a.el))].filter((el) => !ISOTOPES[el]);
  if (bare.length) return `${bare.map((el) => EL[el].name).join(' and ')} has no isotopes in nature, so there is no pattern to show.`;
  const pieces = mol.pieces();
  if (pieces.length > 1) return pieces.some((p) => p.reduce((s, a) => s + a.q, 0)) ? 'This is made of separate ions. A salt does not evaporate, and each ion would give a spectrum of its own: open one at a time to see it.' : 'There are several molecules here, and each gives a spectrum of its own: open one at a time to see it.';
  return '';
}
export const msNone = blocked;

/** The nitrogen rule for this molecule, in words. */
export function nitrogenRule(mol) {
  const { nominal, charge } = massSpectrum(mol), n = mol.atoms.filter((a) => a.el === 7).length;
  if (charge) return 'It is about neutral molecules, not ions like this one.';
  const has = n ? `${n} N` : 'no N', is = nominal % 2 ? 'odd' : 'even';
  if ((nominal + n) % 2) return `Does not hold here: ${nominal} is ${is} with ${has}. It is about molecules without unpaired electrons, of the common elements.`;
  return n % 2 ? `M is odd (${nominal}), so the number of N is odd: here ${n}.` : `M is even (${nominal}), so there is no N or an even number: here ${n || 'none'}.`;
}

/** What the reader should know about this very molecule, in words, or ''. */
export function msNotes(mol) {
  const { peaks, charge } = massSpectrum(mol), words = [];
  if (!peaks.length) return '';
  if (charge) return `An ion is measured as it is, from a solution (electrospray), so no fragments are shown.${Math.abs(charge) > 1 ? ` With a charge of ${Math.abs(charge)} it lies at its mass divided by ${Math.abs(charge)}.` : ''}`;
  const M = peaks.find((p) => p.key === 'M'), sugar = mol.atoms.filter((a) => a.el === 8 && withH(a) && heavyNeighbours(a).some(sp3)).length > 3;
  if (mol.atoms.some((a) => perceive(mol).atom[a.i].radical)) words.push('With an unpaired electron the rules for fragments do not apply, so only the molecular ion is shown.');
  else if (peaks.every((p) => p.off !== null) && !['CO', 'N₂', 'O₂', 'H₂'].includes(formulaOf(mol.atoms))) words.push('None of the rules for fragments fits this molecule, so only the molecular ion is shown.');
  if (mol.atoms.some((a) => a.q > 0 && a.el === 7 && withH(a)) && mol.atoms.some((a) => a.q < 0)) words.push('It evaporates without the charges on its atoms, and that form breaks in other ways: move the H⁺ back to see them.');
  if (mol.atoms.some((a) => isMetal(a.el))) words.push('The rules say little of bonds to metals.');
  if (sugar || M.mz > 800) words.push('A molecule like this hardly evaporates whole. It is usually measured from a solution (electrospray), as [M + H]⁺ or [M + Na]⁺.');
  else if (M.height < 3) words.push('The molecular ion of such a molecule breaks so easily that its peak may be missing.');
  return words.join(' ');
}

// ---- words for a peak

export const mzText = (p) => String(+p.mz.toFixed(1));
export const heightText = (h) => (h > 9999 ? 'over 9999' : h >= 10 ? h.toFixed(0) : h >= 0.1 ? h.toFixed(1) : '<0.1');
/** 'loses CH₃• (methyl)', 'loses CO, then CH₃•', or ''. */
export const lossText = (p) => (p.steps.length ? `loses ${p.steps.map((s, k) => (p.called[k] && p.steps.length === 1 ? `${s} (${p.called[k]})` : s)).join(', then ')}` : '');
/** The base peak can be a line with a heavier isotope: PCl₄⁺ is highest at 173, not 171. */
const baseText = (p) => (p.base === false ? '' : p.base === p.mz ? ', base\u00a0peak' : `, base peak at ${p.base}`);
const percent = (h) => `${heightText(h)}\u00a0%`;       // never apart at the end of a line
/** The second line of a row. */
export const peakText = (p) => (p.off === null ? `${lossText(p)} · ${percent(p.height)}${baseText(p)}` : p.off ? `${p.how} · ${percent(p.ofM)} of M` : `${p.how} · ${percent(p.height)}${baseText(p)}`);

// ---- the drawing

const INK = { paper: { line: '#111111', soft: '#5b6270', grid: '#dddddd' }, page: { line: 'var(--ink)', soft: 'var(--soft)', grid: 'var(--line)' } };
const REACH = 22;                                     // pixels: a press so far from a line still means it
const CLOSE = 6;

/** Where things are, in pixels: { left, right, top, bottom, x(m/z), y(height), sticks: [{ mz, height, key, x }…], zones: [[key, from, to]…] }.
 *  `view`: 'all', or 'ion' for M and its isotopes alone, the highest of them at the top. Peaks at the same m/z are one line; it belongs to
 *  the one that gives most of it. */
export function layMs(peaks, view, { width, height, top = 20, left = 34, right = 10, foot = 18 }) {
  const list = view === 'ion' ? peaks.filter((p) => p.off !== null) : peaks, most = view === 'ion' ? Math.max(...list.map((p) => p.lines[0][1])) : 100, at = new Map();
  for (const p of list) for (const [mz, h] of p.lines) { const s = at.get(mz) || { mz, height: 0, own: 0 }; s.height += h / most * 100; if (h > s.own) { s.own = h; s.key = p.key; } at.set(mz, s); }
  const all = [...at.values()].sort((p, q) => p.mz - q.mz), edge = [all[0].mz, all[all.length - 1].mz], unit = list.length > 1 ? Math.min(...list.slice(1).map((p, k) => Math.abs(p.mz - list[k].mz)).filter(Boolean)) : 1;
  const room = view === 'ion' ? Math.max(1.5 * unit, (6 * unit - edge[1] + edge[0]) / 2) : 0, from = view === 'ion' ? edge[0] - room : Math.max(0, Math.min(edge[0] - 4, Math.floor(edge[0] / 10) * 10)), to = view === 'ion' ? edge[1] + room : Math.max(edge[1] * 1.04, edge[1] + 4);
  const end = width - right, bottom = height - foot, x = (mz) => left + (mz - from) / (to - from) * (end - left), y = (h) => bottom - h / 100 * (bottom - top);
  const sticks = all.map((s) => ({ ...s, x: x(s.mz) }));
  // a low line close to one more than twice as high cannot be meant: the finger wants the high one, and rows, arrows and the enlarged view reach the other
  const own = sticks.filter((s) => !sticks.some((o) => Math.abs(o.x - s.x) < CLOSE && o.height > 2 * s.height));
  const zones = own.map((s, k) => [s.key, Math.max(0, s.x - REACH, k ? (own[k - 1].x + s.x) / 2 : 0), Math.min(width, s.x + REACH, k < own.length - 1 ? (own[k + 1].x + s.x) / 2 : width)]);
  return { left, right: end, top, bottom, from, to, unit, x, y, sticks, zones, most };
}

/** Round figures on the m/z axis, as many as there is room for. */
function ticksOf(lay, room, view) {
  const wide = (step) => step / (lay.to - lay.from) * (lay.right - lay.left), step = (view === 'ion' ? [lay.unit, 2 * lay.unit, 5 * lay.unit] : [1, 2, 5, 10, 20, 50, 100, 200, 500]).find((s) => wide(s) >= room) || 1000, out = [];
  for (let t = Math.ceil(lay.from / step - 1e-6) * step; t <= lay.to; t += step) out.push(+t.toFixed(2));
  return out;
}

/** The m/z over the lines, the highest first, where it lies on no other line and on no other figure. */
function labelsOf(lay, size, first, min = 0) {
  const taken = [], out = [];
  for (const s of [...lay.sticks].sort((p, q) => (q.key === first) - (p.key === first) || q.height - p.height)) {
    const words = String(+s.mz.toFixed(1)), half = widthOf(words, size) / 2 + 2, x = Math.max(lay.left + half, Math.min(lay.right - half, s.x)), y = Math.min(lay.y(s.height) - 4, lay.bottom - 5), box = [x - half, x + half, y - size, y + 2];
    if (s.height < min && s.key !== first) continue;
    if (taken.some(([a, b, c, d]) => box[0] < b && box[1] > a && box[2] < d && box[3] > c) || lay.sticks.some((o) => o !== s && o.x > box[0] && o.x < box[1] && lay.y(o.height) < box[3])) continue;
    taken.push(box);
    out.push({ words, x, y, key: s.key });
  }
  return out;
}

/** A long name is cut, so that what the chart is stays in sight. */
function heading(title, what, room, size) {
  const letters = [...title];
  if (!title) return what[0].toUpperCase() + what.slice(1);
  if (widthOf(`${title}: ${what}`, size) <= room) return `${title}: ${what}`;
  while (letters.length && widthOf(`${letters.join('')}…: ${what}`, size) > room) letters.pop();
  return `${letters.join('').trim()}…: ${what}`;
}

const lines = (lay, sticks) => sticks.map((s) => `M${s.x.toFixed(2)} ${n1(lay.bottom)}V${n1(Math.min(lay.bottom - 1, lay.y(s.height)))}`).join('');

/** One chart: its frame, its lines and the figures. */
function chart(lay, view, hue, size, page, on) {
  const ticks = ticksOf(lay, page ? 40 : 44, view), text = (x, y, words, more = '') => `<text x="${n1(x)}" y="${n1(y)}"${more}>${esc(words)}</text>`, last = lay.right - (page ? 24 : -20);
  const lit = lay.sticks.filter((s) => s.key === on), wide = Math.max(1.4, Math.min(view === 'ion' ? 5 : 2.4, (lay.right - lay.left) / (lay.to - lay.from) * 0.7));
  return `<path d="${[50, 100].map((h) => `M${n1(lay.left)} ${n1(lay.y(h))}H${n1(lay.right)}`).join('')}" fill="none" stroke="${hue.grid}" stroke-width="1"/>
${lit.map((s) => `<rect class="range" x="${n1(s.x - 6)}" y="${n1(lay.top - 2)}" width="12" height="${n1(lay.bottom - lay.top + 2)}" rx="3" fill="var(--accent)" opacity="0.16"/>`).join('')}
<path d="M${n1(lay.left)} ${n1(lay.bottom)}H${n1(lay.right)}${ticks.map((t) => `M${n1(lay.x(t))} ${n1(lay.bottom)}v4`).join('')}" fill="none" stroke="${hue.soft}" stroke-width="1"/>
<path class="curve" d="${lines(lay, lay.sticks)}" fill="none" stroke="${hue.line}" stroke-width="${n1(wide)}"/>
${lit.length ? `<path class="lit" d="${lines(lay, lit)}" fill="none" stroke="var(--accent)" stroke-width="${n1(wide + 1)}"/>` : ''}
<g fill="${hue.soft}" font-family="Arial, Helvetica, sans-serif" font-size="${size}">${[50, 100].map((h) => text(lay.left - 5, lay.y(h) + 4, h, ' text-anchor="end"')).join('')}${ticks.filter((t) => lay.x(t) + widthOf(String(t), size) / 2 < last - 2).map((t) => text(lay.x(t), lay.bottom + (page ? 15 : 18), t, ' text-anchor="middle"')).join('')}</g>
<g fill="${hue.line}" font-family="Arial, Helvetica, sans-serif" font-size="${size}">${labelsOf(lay, size, on, page ? 4 : 2).map((l) => text(l.x, l.y, l.words, ` text-anchor="middle"${on && l.key === on ? ' class="mark" fill="var(--accent)" font-weight="700"' : ''}`)).join('')}</g>`;
}

/** The spectrum as the text of an SVG file, on white, with the isotope pattern of M beside it and all peaks listed under them. `page`: for
 *  Vesper's own page instead, one of the two (`view`), `width` by `height` pixels in its colours, each line to be pressed (data-key) and the
 *  peak with the key `on` marked. `notes`: told in the file. */
export function msSvg(spectrum, { title = '', page = false, view = 'all', width = 960, height = page ? 190 : 400, on = null, notes = '' } = {}) {
  const { peaks, mono, charge } = spectrum, hue = INK[page ? 'page' : 'paper'], what = charge ? 'isotope pattern' : 'estimated mass spectrum (EI)', name = `${title ? `${title}: ` : ''}${what}`;
  const text = (x, y, words, more = '') => `<text x="${n1(x)}" y="${n1(y)}"${more}>${esc(words)}</text>`;
  const open = (h, inner) => `<svg xmlns="http://www.w3.org/2000/svg" width="${n1(width)}" height="${n1(h)}" viewBox="0 0 ${n1(width)} ${n1(h)}" role="img"${page ? ` aria-label="${esc(name)}"` : ''}>${inner}
</svg>
`;
  if (page) {
    const lay = layMs(peaks, view, { width, height }), of = new Map(peaks.map((p) => [p.key, p]));
    return open(height, `
${chart(lay, view, hue, 11, true, on)}
${text(width, height - 3, 'm/z', ` text-anchor="end" fill="${hue.soft}" font-family="Arial, Helvetica, sans-serif" font-size="11"`)}
${lay.zones.filter(([, a, b]) => b > a).map(([key, a, b]) => { const p = of.get(key); return `<g class="band" data-act="peak" data-key="${esc(key)}"><title>${esc(`m/z ${mzText(p)}: ${p.name}, ${peakText(p)}`)}</title><rect x="${a.toFixed(2)}" y="0" width="${(b - a).toFixed(2)}" height="${n1(lay.bottom)}" fill="transparent"/></g>`; }).join('\n')}`);
  }
  const parents = peaks.filter((p) => p.off !== null), split = charge ? 30 : 640, small = 13;
  const whole = charge ? null : layMs(peaks, 'all', { width: split - 10, height, top: 80, left: 60, right: 10, foot: 50 }), ion = layMs(peaks, 'ion', { width: width - 30, height, top: 80, left: split + 40, right: 0, foot: 50 });
  const row = (p) => `${mzText(p)}  ${p.name}${p.off === null ? `, ${heightText(p.height)} %, ${lossText(p)}${p.how.startsWith('loss of') ? '' : `: ${p.how}`}` : p.off ? `, ${heightText(p.ofM)} % of M, ${p.how}` : `, ${heightText(p.height)} %, ${p.how}`}`;
  const cut = (words, room) => { const l = [...words]; if (widthOf(words, small) <= room) return words; while (l.length && widthOf(`${l.join('')}…`, small) > room) l.pop(); return `${l.join('')}…`; };
  const rows = peaks.map(row), per = Math.ceil(rows.length / 2), column = (width - 60) / 2 + 5, list = height + 24;
  const wrap = (words) => { const out = ['']; for (const w of words.split(' ')) { const now = out[out.length - 1]; if (widthOf(`${now} ${w}`, 12) > width - 60) out.push(w); else out[out.length - 1] = now ? `${now} ${w}` : w; } return out; };
  const foot = [`Monoisotopic mass ${mono.toFixed(4)}. Masses and isotope patterns are calculated from the isotopes found in nature.`, ...(notes ? wrap(notes) : []), charge ? 'Drawn by Vesper. Not measured.' : 'Drawn by Vesper. Which fragments form, and how high all peaks are, is estimated from general rules. Not measured.'], tall = list + per * 19 + 17 * foot.length + 8;
  const under = (lay, words) => text((lay.left + lay.right) / 2, lay.bottom + 38, words, ' text-anchor="middle"');
  return open(tall, `
<title>${esc(name)}</title>
<rect width="${n1(width)}" height="${n1(tall)}" fill="#ffffff"/>
${whole ? `<g class="whole">${chart(whole, 'all', hue, 12, false, null)}</g>` : ''}
<g class="isotopes">${chart(ion, 'ion', hue, 12, false, null)}</g>
<g fill="${hue.line}" font-family="Arial, Helvetica, sans-serif" font-size="${small}">
${text(30, 24, heading(title, what, width - 60, 17), ' font-size="17"')}
${whole ? text(whole.left, 50, 'Relative intensity, %', ` font-size="12" fill="${hue.soft}"`) : ''}${text(ion.left, 50, `${charge ? 'The ion' : parents.find((p) => !p.off).name}${parents.length > 1 ? ' and its isotopes' : ''}, enlarged`, ` font-size="12" fill="${hue.soft}"`)}
${whole ? under(whole, 'm/z') : ''}${under(ion, 'm/z')}
${rows.map((r, k) => text(30 + Math.floor(k / per) * column, list + (k % per) * 19, cut(r, column - 14), ' class="row"')).join('\n')}
${foot.map((words, k) => text(30, tall - 12 - 17 * (foot.length - 1 - k), words, ` class="foot" font-size="12" fill="${hue.soft}"`)).join('\n')}
</g>`);
}
