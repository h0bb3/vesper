// What the bonds say about each atom: how many bonds it wants, its lone pairs, its steric number,
// hybridisation and shape (VSEPR), the rings it is in and whether they are aromatic. And, from the positions too,
// how the bonds' polarity adds up to a dipole.
import { EL, group, period, valenceElectrons, isMetal, hillOrder } from './periodic.js';
import { neighbours, other, hydrogens } from './molecule.js';
import * as V from './vec.js';

export const bondOrderSum = (atom) => atom.bonds.reduce((s, b) => s + b.order, 0);

/** The total bond orders an atom of this element and charge may have, smallest first.
 *  The octet rule gives the first; from the third period on, expanded octets give the rest (PCl5, SF6, XeF4).
 *  null: no rule here (most metals), so hydrogens are never added on their own. */
export function allowedValences(el, q = 0) {
  if (el === 1) return [q === 0 ? 1 : 0];
  if (el === 2) return [0];
  const v = valenceElectrons(el);
  if (v == null) return null;
  if (isMetal(el) && el !== 4 && el !== 13) return null;      // Be and Al are kept: BeCl2, AlCl3
  const e = v - q;
  if (e <= 0) return [0];
  if (e <= 4) return [e];
  const base = Math.max(0, 8 - e);
  if (period(el) < 3) return [base];
  const out = [];
  for (let n = base; n <= e; n += 2) out.push(n);
  return out;
}

/** How many hydrogens an atom should carry, given its bonds to everything else. */
export function wantedHydrogens(atom) {
  const allowed = allowedValences(atom.el, atom.q);
  if (!allowed) return 0;
  let heavy = 0;
  for (const b of atom.bonds) if (other(b, atom).el !== 1 || atom.el === 1) heavy += b.order;
  if (atom.el === 1) return heavy === 0 && atom.q === 0 ? 1 : 0;   // a lone H becomes H2
  const target = allowed.find((n) => n >= heavy);
  return target === undefined ? 0 : target - heavy;
}

/** Could this atom take `extra` more bond order, shedding hydrogens or expanding its octet if it may? */
export function roomFor(atom, extra) {
  const allowed = allowedValences(atom.el, atom.q);
  if (!allowed) return true;
  let heavy = 0;
  for (const b of atom.bonds) if (other(b, atom).el !== 1) heavy += b.order;
  return allowed[allowed.length - 1] >= heavy + extra;
}

/** Lone pairs and unpaired electrons on an atom, and whether it has more bonds than it has electrons for. */
export function electrons(atom) {
  const v = valenceElectrons(atom.el);
  if (v == null) return { known: false, lp: 0, radical: 0, over: false };
  const bos = bondOrderSum(atom);
  const free = v - atom.q - bos;
  const shell = atom.el <= 2 ? 2 : 8;
  const over = free < 0 || (period(atom.el) <= 2 && 2 * bos + Math.max(0, free) > shell);
  return { known: true, lp: Math.max(0, Math.floor(free / 2)), radical: free > 0 ? free % 2 : 0, over };
}

const SHAPES = {
  '2,0': 'linear', '3,0': 'trigonal planar', '2,1': 'bent',
  '4,0': 'tetrahedral', '3,1': 'trigonal pyramidal', '2,2': 'bent',
  '5,0': 'trigonal bipyramidal', '4,1': 'seesaw', '3,2': 'T-shaped', '2,3': 'linear',
  '6,0': 'octahedral', '5,1': 'square pyramidal', '4,2': 'square planar', '3,3': 'T-shaped', '2,4': 'linear',
  '7,0': 'pentagonal bipyramidal', '6,1': 'pentagonal pyramidal', '5,2': 'pentagonal planar',
};
const HYBRID = ['', '', 'sp', 'sp²', 'sp³', 'sp³d', 'sp³d²', 'sp³d³'];
const ELECTRON_GEOMETRY = ['', '', 'linear', 'trigonal planar', 'tetrahedral', 'trigonal bipyramidal', 'octahedral', 'pentagonal bipyramidal'];

/** Everything derived from the bonds alone, cached until they change:
 *    rings   [{ atoms: [atom…], aromatic }]
 *    atom    by atom.i: { sigma, lp, radical, over, conj, sn, hyb, shape, axe, inRing, aromatic, rings: [index…] }
 *    bond    Map bond → { ring: smallest ring size or 0, aromatic }
 */
export function perceive(mol) {
  if (mol._derived) return mol._derived;
  const rings = findRings(mol);
  const atomInfo = mol.atoms.map((a) => ({ ...electrons(a), sigma: a.bonds.length, conj: false, inRing: false, aromatic: false, rings: [] }));
  const bondInfo = new Map(mol.bonds.map((b) => [b, { ring: 0, aromatic: false }]));
  rings.forEach((ring, r) => {
    const n = ring.atoms.length;
    ring.atoms.forEach((a, k) => {
      atomInfo[a.i].inRing = true;
      atomInfo[a.i].rings.push(r);
      const info = bondInfo.get(mol.bondBetween(a, ring.atoms[(k + 1) % n]));
      if (!info.ring || n < info.ring) info.ring = n;
    });
  });
  for (const ring of rings) {
    ring.aromatic = isAromatic(mol, ring, atomInfo, bondInfo);
    if (!ring.aromatic) continue;
    const n = ring.atoms.length;
    ring.atoms.forEach((a, k) => {
      atomInfo[a.i].aromatic = true;
      bondInfo.get(mol.bondBetween(a, ring.atoms[(k + 1) % n])).aromatic = true;
    });
  }
  // A lone pair next to a pi bond is shared with it (amides, anilines, esters, enols, pyrrole, furan):
  // the atom is then flat, sp2, and one pair fewer counts for its shape.
  for (const a of mol.atoms) {
    const info = atomInfo[a.i];
    if (!info.lp || a.bonds.some((b) => b.order > 1)) continue;
    if (!(a.el === 7 || a.el === 8 || a.el === 16 || (a.el === 6 && a.q < 0))) continue;
    info.conj = neighbours(a).some((x) => (x.el === 6 || x.el === 7 || x.el === 5)
      && (atomInfo[x.i].aromatic || x.bonds.some((b) => b.order > 1 && other(b, x) !== a)));
  }
  for (const a of mol.atoms) {
    const info = atomInfo[a.i];
    info.lpShape = info.lp - (info.conj ? 1 : 0);
    info.sn = info.sigma + info.lpShape;
    info.hyb = a.el === 1 || !info.known ? '' : HYBRID[info.sn] || '';
    info.shape = info.sigma >= 2 ? SHAPES[`${info.sigma},${info.lpShape}`] || '' : '';
    info.electronGeometry = info.sigma >= 2 ? ELECTRON_GEOMETRY[info.sn] || '' : '';
    info.axe = info.sigma >= 2 ? `AX${sub(info.sigma)}${info.lpShape ? 'E' + sub(info.lpShape) : ''}` : '';
  }
  return (mol._derived = { rings, atom: atomInfo, bond: bondInfo });
}

const SUBS = '₀₁₂₃₄₅₆₇₈₉';
const sub = (n) => (n === 1 ? '' : String(n).split('').map((d) => SUBS[d]).join(''));
export const subscript = (n) => String(n).split('').map((d) => SUBS[d]).join('');

/** The smallest ring through each ring bond, each ring once. */
function findRings(mol) {
  const found = new Map();
  for (const bond of mol.bonds) {
    // shortest way from a to b that does not use this bond
    const prev = new Map([[bond.a, null]]);
    let frontier = [bond.a], reached = false;
    while (frontier.length && !reached) {
      const next = [];
      for (const x of frontier) {
        for (const b of x.bonds) {
          if (b === bond) continue;
          const y = other(b, x);
          if (prev.has(y)) continue;
          prev.set(y, x);
          if (y === bond.b) { reached = true; break; }
          next.push(y);
        }
        if (reached) break;
      }
      frontier = next;
    }
    if (!reached) continue;
    const atoms = [];
    for (let x = bond.b; x; x = prev.get(x)) atoms.push(x);
    const key = atoms.map((a) => a.i).sort((p, q) => p - q).join(',');
    if (!found.has(key)) found.set(key, { atoms, aromatic: false });
  }
  return [...found.values()];
}

/** Hueckel's rule on one ring of a Kekule structure: 4n + 2 pi electrons, every atom able to take part. */
function isAromatic(mol, ring, atomInfo, bondInfo) {
  const inRing = new Set(ring.atoms);
  let pi = 0;
  for (const a of ring.atoms) {
    if (a.bonds.some((b) => b.order === 3)) return false;
    const double = a.bonds.find((b) => b.order === 2);
    if (double) {
      const x = other(double, a);
      if (inRing.has(x) || bondInfo.get(double).ring) pi += 1;       // in this ring, or in the ring fused to it
      else if (x.el === 8 || x.el === 7 || x.el === 16) pi += 0;      // C=O in a pyridone gives nothing
      else return false;
      continue;
    }
    const info = atomInfo[a.i];
    if (info.lp >= 1 && (a.el === 7 || a.el === 8 || a.el === 16 || a.el === 34 || (a.el === 6 && a.q < 0))) pi += 2;
    else if (info.lp === 0 && !info.radical && info.sigma === 3 && (a.el === 5 || (a.el === 6 && a.q > 0))) pi += 0;
    else return false;
  }
  return pi % 4 === 2;
}

/** How many hydrogens a drawing leaves out: what fromDrawing would put in, counted without finding room for them. */
export const missingHydrogens = (mol) => mol.atoms.reduce((s, a) => s + (a.el === 1 ? 0 : wantedHydrogens(a) - hydrogens(a).filter((h) => h.bonds.length === 1).length), 0);

/** { parts: [[symbol, count]…] in Hill order, charge }. `more`: hydrogens to count besides those that are there. */
export function formula(mol, more = 0) {
  const counts = more ? { H: more } : {};
  let charge = 0;
  for (const a of mol.atoms) {
    counts[EL[a.el].sym] = (counts[EL[a.el].sym] || 0) + 1;
    charge += a.q;
  }
  if (!counts.H) delete counts.H;
  return { parts: hillOrder(counts).map((s) => [s, counts[s]]), charge };
}

const SUPS = { '+': '⁺', '-': '⁻', 0: '⁰', 1: '¹', 2: '²', 3: '³', 4: '⁴', 5: '⁵', 6: '⁶', 7: '⁷', 8: '⁸', 9: '⁹' };

export function chargeText(q) {
  if (!q) return '';
  const n = Math.abs(q) === 1 ? '' : String(Math.abs(q));
  return (n + (q > 0 ? '+' : '-')).split('').map((c) => SUPS[c]).join('');
}

export function formulaText(mol, more = 0) {
  const f = formula(mol, more);
  return f.parts.map(([s, n]) => s + (n > 1 ? subscript(n) : '')).join('') + chargeText(f.charge);
}

export const molarMass = (mol) => mol.atoms.reduce((s, a) => s + EL[a.el].mass, 0);

const PULL = 0.18;        // the charge (e) that one step of Pauling electronegativity moves along a single bond: from HCl, 1.08 D at 1.27 Å
const DEBYE = 4.803;      // one elementary charge moved one ångström
const POLAR_BOND = 0.395; // from this difference in electronegativity on a bond is called polar: N–O (0.40) and C–Br are, C–H (0.35) is not
// What an uncharged N or O gives away (e) of a lone pair it shares: with the aromatic ring it sits in (pyrrole, furan), or with the
// ring or double bond next to it (aniline, amides). Set by the measured dipoles of those four, whose direction it decides
const GIVES = { 7: { ring: 0.3, beside: 0.12 }, 8: { ring: 0.15, beside: 0.06 } };
const POLAR = 0.15;       // debye: below this a molecule is called nonpolar. What is left over in hydrocarbons is under 0.1

/** The bonds to equal ends that are drawn unlike, as in a carboxylate, nitrate or sulfonate: they share the double bonds and
 *  the charge. [{ centre, bonds }…] */
export function equalEnds(mol) {
  const out = [];
  for (const centre of mol.atoms) {
    const ends = new Map();
    for (const b of centre.bonds) {
      const x = other(b, centre);
      if (x.bonds.length === 1 && x.el !== 1) ends.set(x.el, [...(ends.get(x.el) || []), b]);
    }
    for (const bonds of ends.values()) if (new Set(bonds.map((b) => b.order)).size > 1) out.push({ centre, bonds });
  }
  return out;
}

/** Which way the electrons are pulled, from Pauling's electronegativities, the formal charges and where the atoms are.
 *    kind     'polar' | 'nonpolar' | 'ion' (charged as a whole) | 'pieces' (several molecules, or ions among them) | 'salt' (ions only)
 *    dipole   from δ+ to δ−, in debye, as this simple model has it; null unless there is one neutral molecule
 *    dir      the same as a unit vector, only when the molecule is polar
 *    even     nonpolar by symmetry, although its bonds pull: they do so evenly in all directions
 *    shares   a lone pair shared with a pi bond has moved charge too
 *    charges  what each atom has, by its number: its share of the formal charges and what its bonds pull away or give it
 *    marks    Map atom → 1 (δ+) or -1 (δ−), for atoms in clearly polar bonds that carry no formal charge */
export function polarity(mol) {
  const info = perceive(mol).bond, order = new Map(), formal = mol.atoms.map((a) => a.q);
  for (const b of mol.bonds) order.set(b, info.get(b).aromatic ? 1.5 : b.order);
  for (const { centre, bonds } of equalEnds(mol)) {
    const mean = (f) => bonds.reduce((s, b) => s + f(b), 0) / bonds.length;
    const o = mean((b) => b.order), q = mean((b) => other(b, centre).q);
    for (const b of bonds) { order.set(b, o); formal[other(b, centre).i] = q; }
  }
  // N2O, azides, diazo compounds and nitrile oxides: X=Y+=Z- and X-–Y+≡Z are two drawings of one molecule, so take the middle of both
  for (const y of mol.atoms) {
    if (y.q !== 1 || y.bonds.length !== 2) continue;
    const is = y.bonds.map((b) => b.order - other(b, y).q);
    if (Math.min(...is) !== 2 || Math.max(...is) !== 3 || y.bonds.reduce((s, b) => s + other(b, y).q, 0) !== -1) continue;
    y.bonds.forEach((b, k) => { order.set(b, is[k] - 0.5); formal[other(b, y).i] = -0.5; });
  }
  const charge = formal.slice(), clear = formal.slice();
  let pulls = false;
  for (const b of mol.bonds) {
    const p = EL[b.a.el].en, q = EL[b.b.el].en;
    if (p == null || q == null) continue;
    const moved = (q - p) * PULL * order.get(b);                 // above zero: a loses it to b
    if (moved) pulls = true;
    charge[b.a.i] += moved; charge[b.b.i] -= moved;
    if (Math.abs(q - p) >= POLAR_BOND) { clear[b.a.i] += moved; clear[b.b.i] -= moved; }
  }
  const shares = shareLonePairs(mol, charge);
  const marks = new Map();
  for (const a of mol.atoms) if (!a.q && Math.abs(clear[a.i]) > 0.05) marks.set(a, Math.sign(clear[a.i]));

  const pieces = mol.pieces(), net = (atoms) => atoms.reduce((s, a) => s + a.q, 0);
  const none = (kind) => ({ kind, dipole: null, dir: null, even: false, shares, charges: charge, marks });
  if (pieces.length > 1) return none(pieces.every(net) ? 'salt' : 'pieces');
  if (net(mol.atoms)) return none('ion');
  const c = mol.centroid();
  const dipole = mol.atoms.reduce((s, a) => V.addScaled(s, V.sub(a.p, c), -charge[a.i] * DEBYE), [0, 0, 0]), size = V.len(dipole);
  if (size >= POLAR) return { kind: 'polar', dipole, dir: V.scale(dipole, 1 / size), even: false, shares, charges: charge, marks };
  return { kind: 'nonpolar', dipole, dir: null, even: pulls && balanced(mol, c), shares, charges: charge, marks };
}

/** Moves what each N and O gives away of a shared lone pair, in `charge`. True when any did. */
function shareLonePairs(mol, charge) {
  const { rings, atom } = perceive(mol);
  let any = false;
  const give = (a, amount, to) => { if (!to.length) return; any = true; charge[a.i] += amount; for (const x of to) charge[x.i] -= amount / to.length; };
  for (const a of mol.atoms) {
    const gives = GIVES[a.el];
    if (!gives || a.q || !atom[a.i].conj) continue;
    const own = atom[a.i].rings.map((r) => rings[r]).find((r) => r.aromatic);
    if (own) { give(a, gives.ring, own.atoms.filter((x) => x !== a)); continue; }
    const beside = neighbours(a).map((y) => {
      const ring = atom[y.i].rings.map((r) => rings[r]).find((r) => r.aromatic);
      if (ring) {                                                // ortho and para
        const at = ring.atoms.indexOf(y), n = ring.atoms.length;
        return ring.atoms.filter((x, k) => { const d = Math.abs(k - at); return Math.min(d, n - d) % 2; });
      }
      return y.bonds.filter((b) => b.order > 1).map((b) => other(b, y));
    }).filter((to) => to.length);
    for (const to of beside) give(a, gives.beside / beside.length, to);
  }
  return any;
}

/** Do the atoms of each element lie evenly around the centre? They do in every molecule whose symmetry forbids a dipole
 *  (CO2, methane, benzene), and not in one where it is merely small (toluene, propane). */
function balanced(mol, centre) {
  const sums = new Map();
  for (const a of mol.atoms) {
    const s = sums.get(a.el) || { n: 0, v: [0, 0, 0] };
    s.n++; s.v = V.add(s.v, V.sub(a.p, centre));
    sums.set(a.el, s);
  }
  return [...sums.values()].every((s) => V.len(s.v) / s.n < 0.05);
}

/** What polarity() found in words: { title, why }. */
export function polarityWords(mol) {
  const { kind, even, shares, marks } = polarity(mol), d = perceive(mol);
  if (kind === 'salt') return { title: 'Ionic', why: 'It is made of separate ions, each with a charge of its own.' };
  if (kind === 'pieces') return { title: mol.atoms.some((a) => a.q) && mol.pieces().some((p) => p.reduce((s, a) => s + a.q, 0)) ? 'Molecules and ions' : 'Several molecules', why: 'Each has a polarity of its own: open one at a time to see it.' };
  if (kind === 'ion') return { title: 'Charged ion', why: 'The charge as a whole matters more than how it is spread, and the dipole of an ion depends on the point it is measured from.' };
  if (kind === 'polar') return { title: 'Polar', why: `The pulls of its bonds do not cancel in this shape: one side is slightly positive, the other slightly negative.${shares ? ' A lone pair shared with the π bonds next to it moves charge too.' : ''}` };
  if (even) return { title: 'Nonpolar (symmetric)', why: `${marks.size ? 'Its bonds are polar' : 'Its bonds are slightly polar'}, but in this shape they pull evenly in opposite directions and cancel.` };
  if (marks.size) return { title: 'Nonpolar', why: 'It has polar bonds, but in this shape their pulls almost cancel.' };
  const pair = mol.atoms.some((a) => a.bonds.length > 1 && d.atom[a.i].lp);
  return { title: 'Nonpolar', why: `Its atoms pull on the electrons almost equally.${pair ? ' Its lone pairs, which are not counted here, can still give it a small dipole.' : ''}` };
}

/** Who can give and take part in hydrogen bonds: { gives: [H…] on N, O or F, takes: [N, O or F…] with a lone pair of its own }.
 *  A pair shared with a π bond next to it (the N of an amide or pyrrole, the NH2 of adenine) is not free to take one, nor is that of a
 *  positive atom. Aniline shares only a little of its own with its ring of carbons, and does take one. */
function hydrogenBonders(mol) {
  const d = perceive(mol), can = (a) => a.el === 7 || a.el === 8 || a.el === 9;
  const free = (a) => d.atom[a.i].lpShape > 0 || (a.el === 7 && d.atom[a.i].lp > 0 && !d.atom[a.i].aromatic
    && neighbours(a).every((x) => x.bonds.every((b) => b.order === 1) || (x.el === 6 && d.atom[x.i].rings.some((r) => d.rings[r].aromatic && d.rings[r].atoms.every((y) => y.el === 6)))));
  return (d.bonders = d.bonders || {
    gives: mol.atoms.filter((h) => h.el === 1 && h.bonds.length === 1 && can(neighbours(h)[0])),
    takes: mol.atoms.filter((a) => can(a) && a.q <= 0 && free(a)),
  });
}

/** The hydrogen bonds D–H···A of the shape as it is now: [{ d, h, a, length }…], length from H to A in ångström.
 *  Told from the geometry alone: D and A at most 3.5 Å apart, H and A at most 2.6 Å, and an angle at H of 120° or more. */
export function hydrogenBonds(mol) {
  const { gives, takes } = hydrogenBonders(mol), out = [], bit = 1e-9;      // the limits themselves count, wherever the molecule lies
  for (const h of gives) {
    const d = neighbours(h)[0];
    for (const a of takes) {
      if (a === d || Math.abs(a.p[0] - h.p[0]) > 2.6 + bit) continue;
      const length = V.dist(h.p, a.p);
      if (length > 2.6 + bit || V.dist(d.p, a.p) > 3.5 + bit || V.angle(d.p, h.p, a.p) < 2 * Math.PI / 3 - bit || mol.bondBetween(d, a)) continue;
      out.push({ d, h, a, length });
    }
  }
  return out;
}

/** { donors: how many H on N, O or F, acceptors: how many N, O and F with a lone pair of their own, bonds: how many there are in this shape } */
export function hBondCounts(mol) {
  const { gives, takes } = hydrogenBonders(mol);
  return { donors: gives.length, acceptors: takes.length, bonds: hydrogenBonds(mol).length };
}

/** The functional groups Vesper looks for, in the order they are told, and what each one is. */
export const GROUP_KINDS = {
  'Carboxylic acid': '–COOH', Carboxylate: '–COO⁻, a carboxylic acid that has lost its H⁺', 'Acid anhydride': '–CO–O–CO–', Ester: '–CO–O–C', Carbamate: 'N–CO–O–C, or N–CO–O⁻ in a salt',
  Amide: '–CO–N', 'Acyl halide': '–CO–X, with F, Cl, Br or I as X', Thioester: '–CO–S–C', Aldehyde: '–CHO', Ketone: 'C–CO–C',
  Alcohol: '–OH on a carbon with single bonds only', Phenol: '–OH on an aromatic ring', Enol: '–OH on a C=C carbon', Thiol: '–SH',
  Amine: 'N with single bonds to carbon and hydrogen only', Ammonium: 'N⁺ with four single bonds, such as an amine that has taken up H⁺', Ether: 'C–O–C', Thioether: 'C–S–C',
  Nitrile: '–C≡N', Nitro: '–NO₂', 'Sulfonic acid': '–SO₂–OH', Sulfonate: '–SO₂–O⁻ or –SO₂–O–C', Sulfonamide: '–SO₂–N', Sulfonyl: '–SO₂–',
  Sulfate: 'S with four O', Phosphate: 'P with four O', Halide: 'F, Cl, Br or I on carbon', Alkene: 'C=C outside aromatic rings', Alkyne: 'C≡C', 'Aromatic ring': 'a flat ring that shares 4n + 2 π electrons',
};

const HALOGENS = [9, 17, 35, 53];

/** The functional groups of a molecule: [{ name, atoms: [atom…], bonds: [bond…] }…], names from GROUP_KINDS in their order.
 *  Each atom that makes a group what it is (the O of an OH, the C of a C=O) counts once: the OH of an acid is no alcohol.
 *  Two groups can still meet in an atom, as the two amides of an imide do in their N. */
export function functionalGroups(mol) {
  const { rings, atom, bond } = perceive(mol), out = [], used = new Set();
  const carbon = (a) => a.el === 6, single = (a) => a.bonds.every((b) => b.order === 1);
  const inside = (atoms) => { const all = new Set(atoms); return mol.bonds.filter((b) => all.has(b.a) && all.has(b.b)); };
  const add = (name, atoms, bonds = inside(atoms)) => { out.push({ name, atoms, bonds }); for (const a of atoms) used.add(a); };
  const withH = (atoms) => atoms.flatMap((a) => [a, ...hydrogens(a)]);
  /** The O of a C=O. */
  const oxo = (c) => { const b = carbon(c) && c.bonds.length === 3 && c.bonds.find((x) => x.order === 2); return b && other(b, c).el === 8 && other(b, c).bonds.length === 1 ? other(b, c) : null; };
  /** What a single-bonded O carries besides `from`: 'H', 'C', '-' (nothing, but a charge) or ''. */
  const carries = (o, from) => {
    if (o.bonds.length === 1) return o.q === -1 ? '-' : '';
    const x = o.bonds.length === 2 && !o.q && single(o) ? neighbours(o).find((n) => n !== from) : null;
    return x ? { 1: 'H', 6: 'C' }[x.el] || '' : '';
  };

  for (const c of mol.atoms) {
    const o = oxo(c);
    if (!o || used.has(c)) continue;
    const rest = neighbours(c).filter((x) => x !== o), of = (...els) => rest.filter((x) => els.includes(x.el));
    const os = of(8), ns = of(7), on = os.map((x) => carries(x, c));
    if (of(...HALOGENS).length) { for (const x of rest) if (!carbon(x)) used.add(x); add('Acyl halide', [c, o, ...of(...HALOGENS)]); }      // also a chloroformate
    else if (os.length) {
      const bridge = os.find((x, k) => on[k] === 'C' && oxo(neighbours(x).find((n) => n !== c)));
      if (bridge) {
        const far = neighbours(bridge).find((n) => n !== c);
        for (const x of [...rest, ...neighbours(far)]) if (!carbon(x)) used.add(x);
        add('Acid anhydride', [c, o, bridge, far, oxo(far)]);
      } else if (on.includes('C') || (ns.length && on[0] === '-')) add(ns.length ? 'Carbamate' : 'Ester', [c, o, ...withH([...os, ...ns])]);
      else if (os.length === 1 && on[0]) { for (const n of ns) used.add(n); add(on[0] === 'H' ? 'Carboxylic acid' : 'Carboxylate', [c, o, ...withH(os)]); }
      else for (const x of rest) if (!carbon(x)) used.add(x);            // carbonic acid, a peroxy acid: none of these
    } else if (ns.length) {
      if (ns.every((n) => n.bonds.every((b) => b.order === 1 || carbon(other(b, n))))) add('Amide', [c, o, ...withH(ns)]);
    } else if (of(16).some((s) => s.bonds.length === 2 && neighbours(s).every(carbon))) add('Thioester', [c, o, ...of(16)]);
    else if (rest.every((x) => x.el === 6 || x.el === 1)) add(of(1).length ? 'Aldehyde' : 'Ketone', [c, o, ...of(1)]);
  }

  for (const a of mol.atoms) {
    const near = neighbours(a), os = near.filter((x) => x.el === 8);
    if (a.el === 7 && near.length === 3 && os.filter((x) => x.bonds.length === 1).length === 2 && near.some((x) => x.el === 6 || x.el === 7)) add('Nitro', [a, ...os]);
    else if (a.el === 15 && os.length === 4 && near.length === 4) add('Phosphate', [a, ...withH(os)]);
    else if (a.el === 16 && near.length === 4) {
      // an O that S alone holds: S=O, or S⁺–O⁻ in a drawing that keeps the octet
      const ends = os.filter((x) => x.bonds.length === 1 && (x.bonds[0].order === 2 || x.q === -1)), more = os.filter((x) => !ends.includes(x)), ns = near.filter((x) => x.el === 7);
      if (ends.length < 2) continue;
      if (os.length === 4) add('Sulfate', [a, ...withH(os)]);
      else if (ns.length) add('Sulfonamide', [a, ...withH([...os, ...ns])]);
      else if (more.length || ends.length === 3) add(more.length && carries(more[0], a) === 'H' ? 'Sulfonic acid' : 'Sulfonate', [a, ...withH(os)]);
      else add('Sulfonyl', [a, ...os]);
    }
  }

  for (const a of mol.atoms) {
    if (used.has(a) || atom[a.i].aromatic) continue;
    const near = neighbours(a), cs = near.filter(carbon), hs = hydrogens(a), c = cs[0];
    if (!c || !single(a) || cs.length + hs.length < near.length) continue;
    if ((a.el === 8 || a.el === 16) && !a.q && near.length === 2) {
      if (!hs.length) add(a.el === 8 ? 'Ether' : 'Thioether', [a, ...cs], a.bonds.slice());      // not the third side of an epoxide
      else if (a.el === 16) add('Thiol', [a, ...hs]);
      else if (atom[c.i].aromatic) add('Phenol', [a, ...hs]);
      else if (single(c)) add('Alcohol', [a, ...hs]);
      else if (c.bonds.some((b) => b.order === 2 && carbon(other(b, c)))) add('Enol', [a, ...hs]);
    } else if (a.el === 7 && near.length === 4 && a.q === 1) add('Ammonium', [a, ...hs]);
    else if (a.el === 7 && near.length === 3 && !a.q) {
      // beside C=N or C=S it belongs to an amidine or a thioamide, which are not told
      if (!cs.some((x) => !atom[x.i].aromatic && x.bonds.some((b) => b.order === 2 && !carbon(other(b, x))))) add('Amine', [a, ...hs]);
    } else if (HALOGENS.includes(a.el) && near.length === 1) add('Halide', [a, c]);
  }

  for (const b of mol.bonds) {
    const { a, b: z } = b, c = carbon(a) ? a : z, x = c === a ? z : a;
    if (!carbon(c)) continue;
    if (b.order === 3 && x.el === 7 && x.bonds.length === 1 && neighbours(c).some((n) => n !== x && carbon(n))) add('Nitrile', [c, x], [b]);
    else if (carbon(x) && b.order === 3) add('Alkyne', [c, x], [b]);
    else if (carbon(x) && b.order === 2 && !bond.get(b).aromatic) add('Alkene', [c, x], [b]);
  }
  for (const r of rings) if (r.aromatic) add('Aromatic ring', r.atoms, r.atoms.map((a, k) => mol.bondBetween(a, r.atoms[(k + 1) % r.atoms.length])));

  const order = Object.keys(GROUP_KINDS);
  return out.sort((p, q) => order.indexOf(p.name) - order.indexOf(q.name));
}

/** The partner group of an element, for the words on an atom's card. */
export function describe(mol, atom) {
  const d = perceive(mol).atom[atom.i];
  return { ...d, el: EL[atom.el], charge: atom.q, group: group(atom.el) };
}
