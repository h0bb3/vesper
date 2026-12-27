// The ¹H and ¹³C NMR spectra: which atoms are equivalent, about where each kind of H and C lies, and how neighbours split
// a signal. Nothing is calculated from the electrons: a signal starts where its kind of atom usually lies and is moved by what
// hangs next to it, with the additive tables students use (Curphy and Morrison, Pascual and Matter, Grant and Paul).
import { neighbours, other, hydrogens, heavyNeighbours } from './molecule.js';
import { perceive } from './chem.js';
import { classes, widthOf, n1, esc } from './skeletal.js';
import { stereoLabels } from './stereo.js';
import { EL } from './periodic.js';
import * as V from './vec.js';

/** The two spectra: the ends of the chart in ppm, and how many decimals an estimate deserves. */
export const NUCLEI = {
  H: { sign: '¹H', from: 12, to: 0, places: 1, spread: 0.3, name: 'proton' },
  C: { sign: '¹³C', from: 220, to: 0, places: 0, spread: 6, name: 'carbon' },
};
const HALOGEN = { 9: 'F', 17: 'Cl', 35: 'Br', 53: 'I' };
const SUB = ['', '', '₂', '₃', '₄'];
/** What a second, third and fourth strong neighbour still adds. */
const FADE_H = [1, 0.75, 0.5, 0.4], FADE_C = [1, 0.8, 0.7, 0.6];

// ---- the tables. The kinds of neighbour are those of kindOf

/** H on a carbon with four single bonds: what a neighbour adds on CH₃, CH₂ and CH, and from one carbon further away. */
const ALKYL_H = {
  F: [3.3, 3.2, 3.2, 0.3], Cl: [2.3, 2.3, 2.55, 0.55], Br: [1.8, 2.18, 2.68, 0.7], I: [1.28, 1.95, 2.75, 0.8],
  aryl: [1.4, 1.45, 1.33, 0.35], vinyl: [0.78, 0.75, 1.0, 0.1], alkynyl: [0.9, 0.9, 1.0, 0.2], CN: [1.1, 1.1, 1.0, 0.4], imine: [1.1, 1.05, 1.0, 0.2],
  CHO: [1.25, 1.15, 1.0, 0.2], COR: [1.25, 1.15, 1.05, 0.15], COOH: [1.2, 1.1, 1.05, 0.25], COO: [1.0, 0.95, 0.95, 0.15], COOR: [1.15, 1.1, 1.05, 0.25], CON: [1.1, 1.0, 1.0, 0.2], COX: [1.75, 1.7, 1.5, 0.3],
  OH: [2.45, 2.35, 2.2, 0.35], OR: [2.43, 2.25, 2.0, 0.3], OAr: [2.9, 2.8, 2.8, 0.45], OCOR: [2.8, 2.9, 3.3, 0.4], Oq: [2.4, 2.3, 2.2, 0.3],
  N: [1.35, 1.4, 1.35, 0.15], NCO: [1.9, 2.0, 2.4, 0.2], NAr: [2.7, 2.8, 2.9, 0.4], 'N=': [2.2, 2.2, 2.0, 0.3], Nq: [2.35, 2.0, 2.0, 0.4], NO2: [3.4, 3.15, 3.05, 0.6],
  S: [1.2, 1.3, 1.3, 0.35], SH: [1.15, 1.3, 1.5, 0.35], SO: [1.9, 1.8, 1.7, 0.4], P: [0.6, 0.5, 0.5, 0.2], Si: [-0.9, -0.65, -0.6, 0.05],
};
/** H on a C=C: what a group adds from the same carbon, from the other one on the same side, and from across. */
const ALKENE_H = {
  alkyl: [0.45, -0.22, -0.28], ring: [0.69, -0.25, -0.28], CX: [0.66, 0.61, 0.31], F: [1.54, -0.4, -1.02], Cl: [1.08, 0.18, 0.13], Br: [1.07, 0.45, 0.55], I: [1.14, 0.81, 0.88],
  aryl: [1.38, 0.36, -0.07], vinyl: [1.0, -0.09, -0.23], alkynyl: [0.47, 0.38, 0.12], CN: [0.27, 0.75, 0.55], imine: [0.98, 0.9, 0.5],
  CHO: [1.02, 0.95, 1.17], COR: [1.1, 1.12, 0.87], COOH: [0.97, 1.41, 0.71], COO: [0.9, 1.1, 0.5], COOR: [0.8, 1.18, 0.55], CON: [1.37, 0.98, 0.46], COX: [1.11, 1.46, 1.01],
  OH: [1.22, -1.07, -1.21], OR: [1.22, -1.07, -1.21], OAr: [1.21, -0.6, -1.0], OCOR: [2.11, -0.35, -0.64], Oq: [1.2, -1.1, -1.2],
  N: [0.8, -1.26, -1.21], NCO: [2.08, -0.57, -0.72], NAr: [2.08, -0.57, -0.72], 'N=': [1.5, -0.3, -0.5], Nq: [1.5, 0.4, 0.2], NO2: [1.87, 1.3, 0.62],
  S: [1.11, -0.29, -0.13], SH: [1.11, -0.29, -0.13], SO: [1.55, 1.16, 0.93], P: [0.66, 0.88, 0.67], Si: [0.6, 0.6, 0.4],
};
/** H on an aromatic ring of six: from ortho, meta and para. `fused`: another aromatic ring on that bond. `ringN`: an N in the ring. */
const RING_H = {
  alkyl: [-0.16, -0.08, -0.18], CX: [0.32, 0.14, 0.2], F: [-0.26, 0, -0.2], Cl: [0.03, -0.02, -0.09], Br: [0.18, -0.08, -0.04], I: [0.39, -0.21, 0],
  aryl: [0.37, 0.2, 0.1], vinyl: [0.06, -0.03, -0.1], alkynyl: [0.19, 0.02, 0], CN: [0.36, 0.18, 0.28], imine: [0.5, 0.12, 0.2],
  CHO: [0.56, 0.22, 0.29], COR: [0.62, 0.14, 0.21], COOH: [0.85, 0.18, 0.27], COO: [0.6, 0.1, 0.2], COOR: [0.71, 0.11, 0.21], CON: [0.55, 0.12, 0.2], COX: [0.84, 0.22, 0.36],
  OH: [-0.56, -0.12, -0.45], OR: [-0.48, -0.09, -0.44], OAr: [-0.29, -0.05, -0.23], OCOR: [-0.25, 0.03, -0.13], Oq: [-0.9, -0.2, -0.9],
  N: [-0.75, -0.25, -0.65], NCO: [0.12, -0.07, -0.28], NAr: [0.1, 0.05, -0.1], 'N=': [0.3, 0.1, 0.1], Nq: [0.4, 0.2, 0.2], NO2: [0.95, 0.26, 0.38],
  S: [-0.08, -0.13, -0.23], SH: [-0.08, -0.16, -0.22], SO: [0.7, 0.3, 0.38], P: [0.45, 0.15, 0.2], Si: [0.22, 0, 0], fused: [0.4, 0.17, 0.04], ringN: [1.33, -0.02, 0.37],
};

/** A carbon with four single bonds: what a group adds from the atom next to it, and one and two carbons further away. */
const ALKYL_C = {
  F: [68, 9, -4], Cl: [31, 11, -4], Br: [20, 11, -3], I: [-6, 11, -1], aryl: [23, 9, -2], vinyl: [20, 6, -0.5], alkynyl: [4.5, 5.5, -3.5], CN: [4, 3, -3], imine: [24, 4, -2],
  CHO: [31, 0, -2], COR: [30, 1, -2], COOH: [21, 3, -2], COO: [25, 5, -2], COOR: [20, 3, -2], CON: [22, 2.5, -0.5], COX: [33, 2, -2],
  OH: [48, 10, -5], OR: [58, 8, -4], OAr: [57, 7, -4], OCOR: [51, 6, -3], Oq: [55, 10, -4],
  N: [29, 11, -5], NCO: [28, 7, -4], NAr: [35, 8, -4], 'N=': [45, 7, -4], Nq: [28, 6, -4], NO2: [63, 4, -4], S: [20, 7, -3], SH: [11, 12, -4], SO: [42, 0, -3], P: [14, 3, -2], Si: [0, 1, 0],
};
/** A carbon of a C=C: from the same carbon and from the other. Alkyl groups are counted by atoms instead. */
const ALKENE_C = {
  CX: [-5, 11], F: [25, -34], Cl: [3, -6], Br: [-8, -1], I: [-38, 7], aryl: [12, -11], vinyl: [14, -7], alkynyl: [-6, 6], CN: [-15, 14], imine: [12, 5],
  CHO: [14, 13], COR: [14, 5], COOH: [5, 9], COO: [9, 3], COOR: [6, 7], CON: [8, 3], COX: [8, 14], OH: [28, -37], OR: [29, -39], OAr: [27, -35], OCOR: [18, -27], Oq: [35, -40],
  N: [24, -32], NCO: [10, -22], NAr: [12, -20], 'N=': [15, -10], Nq: [20, -10], NO2: [22, -1], S: [12, -12], SH: [10, -10], SO: [14, 6], P: [4, 8], Si: [17, 9],
};
/** A carbon of an aromatic ring of six: from the carbon itself, ortho, meta and para. */
const RING_C = {
  CX: [2.5, -3, 0.3, 3.2], F: [34.8, -13, 1.6, -4.4], Cl: [6.3, 0.4, 1.4, -1.9], Br: [-5.8, 3.2, 1.6, -1.6], I: [-34, 8.9, 1.6, -1.1],
  aryl: [12.5, -1.2, 0.3, -1.1], vinyl: [9, -2.2, 0, -0.7], alkynyl: [-6, 3.7, -0.2, -0.3], CN: [-15.8, 3.6, 0.7, 4.3], imine: [6, -0.5, 0, 2.5],
  CHO: [8.4, 1.2, 0.5, 5.8], COR: [8.9, 0.1, -0.1, 4.4], COOH: [2.1, 1.6, -0.1, 5.2], COO: [8, 1, 0, 3], COOR: [2, 1.2, -0.1, 4.3], CON: [5, -1.2, 0.1, 3.4], COX: [4.7, 2.9, 0.4, 7],
  OH: [26.9, -12.8, 1.4, -7.4], OR: [31.4, -14.4, 1, -7.7], OAr: [28, -10, 1.2, -5.5], OCOR: [22.4, -7.1, 0.4, -3.2], Oq: [39.6, -8.2, 1.9, -13.6],
  N: [18.2, -13.4, 0.8, -10], NCO: [9.7, -8.1, 0.2, -4.4], NAr: [9, -7, 0.5, -3], 'N=': [22, -6, 0.5, 0], Nq: [2, -5.8, 2.2, 2.2], NO2: [19.9, -4.9, 0.9, 6.1],
  S: [10, -1.9, 0.2, -3.6], SH: [2.1, 0.7, 0.3, -3.2], SO: [14, -2, 1, 4.5], P: [5, 4, 0, 2], Si: [11, 4, -0.5, 0.5], fused: [7, -2, 1.4, -4.1], ringN: [0, 21.3, -4.8, 7.4],
};
const RING_C_ALKYL = [[9.2, 0.7, -0.1, -2.9], [15.6, -0.5, 0, -2.6], [20.1, -2, 0, -2.5], [22.2, -3.4, -0.4, -3.1]];      // methyl, ethyl, isopropyl, tert-butyl
/** An aromatic ring of five, by the atom that gives it a lone pair: H and C next to that atom, and H and C further away. */
const FIVE = { 8: [7.4, 6.35, 143, 110], 7: [6.7, 6.2, 118, 108], 16: [7.3, 7.1, 125, 127], 34: [7.9, 7.2, 130, 129] };
/** Branches crowd each other: a carbon with so many heavy neighbours (first), beside one with so many (second). */
const CROWD = { 13: -1.1, 14: -3.4, 23: -2.5, 24: -7.2, 32: -3.7, 33: -9.5, 34: -12, 41: -1.5, 42: -8.4, 43: -9, 44: -14 };
const RING_STRAIN = { 3: -18.7, 4: -3, 5: -9, 6: -5 };

/** What a neighbour is called in a sentence. */
const CALLED = {
  aryl: 'an aromatic ring', vinyl: 'a C=C', alkynyl: 'a C≡C', CN: 'a C≡N', imine: 'a C=N', CHO: 'a C=O', COR: 'a C=O', COOH: 'a C=O', COO: 'a CO₂⁻', COOR: 'a C=O', CON: 'a C=O', COX: 'a C=O',
  OH: 'O', OR: 'O', OAr: 'O', OCOR: 'the O of an ester', Oq: 'O', N: 'N', NCO: 'N', NAr: 'N', 'N=': 'N', Nq: 'N⁺', NO2: 'a nitro group', S: 'S', SH: 'S', SO: 'S', P: 'P', Si: 'Si', F: 'F', Cl: 'Cl', Br: 'Br', I: 'I',
};

// ---- what an atom has next to it

const carbon = (a) => a.el === 6;
const double = (a) => a.bonds.filter((b) => b.order === 2);
const triple = (a) => a.bonds.find((b) => b.order === 3);
const oxo = (c) => { const b = c.bonds.find((x) => x.order === 2 && other(x, c).el === 8 && other(x, c).bonds.length === 1); return b ? other(b, c) : null; };
const ketene = (c) => !!oxo(c) && double(c).length === 2 && double(c).some((b) => carbon(other(b, c)));
const sp3 = (a) => carbon(a) && a.bonds.length === 4;

/** The kind of a C=O carbon, by what it carries besides its O and `from`. */
function acylKind(c, from) {
  const o = oxo(c), rest = neighbours(c).filter((x) => x !== o && x !== from), has = (el) => rest.filter((x) => x.el === el);
  if (rest.some((x) => HALOGEN[x.el])) return 'COX';
  const os = has(8);
  if (os.length) return os.some((x) => x.bonds.length === 1) ? 'COO' : has(7).length ? 'CON' : os.some((x) => hydrogens(x).length) ? 'COOH' : 'COOR';
  if (has(7).length) return 'CON';
  return rest.some((x) => x.el === 1) && !has(6).length ? 'CHO' : 'COR';
}

/** What `x` is to the atom `from` that it hangs on: a name from the tables, 'alkyl', or null for what they do not have. */
function kindOf(mol, x, from) {
  const info = perceive(mol).atom, near = neighbours(x).filter((n) => n !== from), hs = hydrogens(x).length;
  if (HALOGEN[x.el]) return x.bonds.length === 1 && !x.q ? HALOGEN[x.el] : null;
  switch (x.el) {
    case 1: return 'H';
    case 6:
      if (x.q) return triple(x) ? 'CN' : null;
      if (triple(x)) return other(triple(x), x).el === 7 ? 'CN' : 'alkynyl';
      if (double(x).length > 1) return 'vinyl';
      if (oxo(x)) return acylKind(x, from);
      if (info[x.i].aromatic) return !ringFor(mol, x) && double(x).some((b) => carbon(other(b, x))) ? 'vinyl' : 'aryl';
      if (double(x).length) return carbon(other(double(x)[0], x)) ? 'vinyl' : 'imine';
      if (x.bonds.length !== 4) return null;
      return near.filter((n) => n.el === 9 || n.el === 17).length > 1 ? 'CX' : 'alkyl';
    case 7:
      if (near.length === 2 && near.every((n) => n.el === 8 && n.bonds.length === 1)) return 'NO2';
      if (info[x.i].aromatic) return 'NAr';
      if (x.q > 0) return near.length === 3 ? 'Nq' : 'N=';
      if (x.q < 0) return null;
      if (x.bonds.some((b) => b.order > 1)) return 'N=';
      return near.some((n) => (carbon(n) && (oxo(n) || (!info[n.i].aromatic && double(n).some((b) => !carbon(other(b, n)))))) || (n.el === 16 && n.bonds.length > 2)) ? 'NCO' : 'N';
    case 8: {
      if (x.bonds.length === 1) return x.q < 0 ? 'Oq' : null;
      if (hs) return 'OH';
      const y = near[0];
      if (carbon(y)) return oxo(y) ? 'OCOR' : info[y.i].aromatic || double(y).length ? 'OAr' : 'OR';
      return [7, 15, 16].includes(y.el) ? 'OCOR' : 'OR';
    }
    case 16: case 34: return x.bonds.some((b) => b.order > 1) || x.bonds.length > 2 ? 'SO' : x.q ? null : hs ? 'SH' : 'S';
    case 15: return 'P';
    case 14: return 'Si';
    default: return null;
  }
}

/** Whether p and q, on either end of the double bond x=y, are on the same side of it. */
const sameSide = (p, x, y, q) => Math.abs(V.dihedral(p.p, x.p, y.p, q.p)) < Math.PI / 2;
const alkenes = (mol) => { const info = perceive(mol).bond; return mol.bonds.filter((b) => b.order === 2 && carbon(b.a) && carbon(b.b) && !info.get(b).aromatic && double(b.a).length + double(b.b).length === 2); };

/** The N of N–C=N⁺, as in guanidinium, amidinium and imidazolium: they share the double bond and the charge, whichever is drawn with them. */
const sharing = (mol) => new Set(mol.atoms.filter(carbon).flatMap((c) => {
  const ns = neighbours(c).filter((x) => x.el === 7 && x.bonds.length === 3), plus = ns.find((x) => x.q > 0 && mol.bondBetween(c, x).order === 2);
  return plus ? ns.filter((x) => x === plus || (!x.q && x.bonds.every((b) => b.order === 1))) : [];
}));

/** A name for each atom, the same for atoms that are chemically equivalent: the bonds cannot tell them apart, nor the sides
 *  of a C=C. The two H of a CH₂ beside a stereocentre are taken as equivalent, which a measured spectrum need not agree to. */
function equivalence(mol) {
  const labels = stereoLabels(mol), sides = new Map(), list = alkenes(mol), alike = sharing(mol);
  let number = classes(mol, sides, labels, alike);
  const place = (x) => number.get(x) ?? -1;
  /** The end of the double bond at y that tells its sides apart, or null when both are alike. */
  const mark = (y, x) => { const two = neighbours(y).filter((n) => n !== x); return two.length === 2 && place(two[0]) !== place(two[1]) ? two.sort((p, q) => place(q) - place(p))[0] : two.length === 1 ? two[0] : null; };
  const ends = list.flatMap((b) => [[b.a, b.b], [b.b, b.a]]);
  for (let more = true; more;) {
    more = false;
    for (const [x, y] of ends) {
      const two = neighbours(x).filter((n) => n !== y), by = mark(y, x);
      if (two.length !== 2 || !by || two.some((n) => n.el === 1) || place(two[0]) !== place(two[1]) || sides.has(two[0])) continue;
      for (const n of two) sides.set(n, sameSide(n, x, y, by) ? 1 : 2);
      more = true;
    }
    if (more) number = classes(mol, sides, labels, alike);
  }
  const name = new Map(mol.atoms.map((a) => [a, `${place(a)}`]));
  for (const h of mol.atoms) if (h.el === 1 && h.bonds.length === 1) name.set(h, `${place(neighbours(h)[0])}H`);
  for (const [x, y] of ends) {
    const hs = hydrogens(x), by = mark(y, x);
    if (hs.length === 2 && by) for (const h of hs) name.set(h, `${name.get(h)}${sameSide(h, x, y, by) ? 'c' : 't'}`);
  }
  return name;
}

// ---- where a signal lies

/** Adds the strongest in full and the others less and less. */
const faded = (list, fade) => list.sort((p, q) => Math.abs(q) - Math.abs(p)).reduce((s, v, k) => s + v * (fade[k] ?? fade[fade.length - 1]), 0);

/** The aromatic ring to read a carbon from: a plain ring of six first. A ring with a C=O in it, as in uracil, is none: its C=C is read as such. */
function ringFor(mol, c) {
  const d = perceive(mol), all = d.atom[c.i].rings.map((r) => d.rings[r]).filter((r) => r.aromatic);
  const good = all.filter((r) => !r.atoms.some((a) => carbon(a) && neighbours(a).some((x) => !r.atoms.includes(x) && x.el === 8 && mol.bondBetween(a, x).order === 2)));
  const heavy = (r) => (r.atoms.length === 6 ? 0 : 10) + r.atoms.filter((a) => !carbon(a)).length;
  if (all.length > good.length && all.length > 1) return null;
  return good.sort((p, q) => heavy(p) - heavy(q))[0] || null;
}

/** What each atom round the ring adds to the carbon c: f(kind, how many steps away, the group's own atom). False when the tables lack one. */
function round(mol, ring, c, f) {
  const n = ring.atoms.length, at = ring.atoms.indexOf(c), info = perceive(mol).bond;
  return ring.atoms.every((y, k) => {
    const d = Math.min(Math.abs(k - at), n - Math.abs(k - at));
    if (!carbon(y)) { f(y.el === 7 ? 'ringN' : 'other', d, y); return true; }
    return neighbours(y).every((x) => {
      if (ring.atoms.includes(x) || x.el === 1) return true;
      const kind = carbon(x) && info.get(mol.bondBetween(x, y)).aromatic ? 'fused' : kindOf(mol, x, y);
      if (kind) f(kind, d, x);
      return !!kind;
    });
  });
}

/** In a ring of five: the atom that gives the lone pair, and the numbers of FIVE for it. */
const giver = (ring) => { const x = ring.atoms.find((a) => !carbon(a) && !a.bonds.some((b) => b.order === 2 && ring.atoms.includes(other(b, a)))); return x && FIVE[x.el] ? x : null; };
const stepsIn = (ring, a, b) => { const n = ring.atoms.length, d = Math.abs(ring.atoms.indexOf(a) - ring.atoms.indexOf(b)); return Math.min(d, n - d); };

/** The words for a carbon with four single bonds: what stands out next to it, or one carbon away. */
function alkylWords(mol, c, near, far) {
  const d = perceive(mol).atom[c.i], h = hydrogens(c).length, what = h ? `CH${SUB[h]}` : 'C', told = (kinds) => [...new Set(kinds.map((k) => CALLED[k]).filter(Boolean))];
  const many = (words) => { const n = near.filter((k) => CALLED[k] === words).length; return n < 2 ? words : `${['two', 'three', 'four'][n - 2]} ${words.replace(/^(an?|the) /, '').replace(/(ring|group)$/, '$1s')}`; };
  const list = told(near), away = told(far), join = (x) => (x.length > 1 ? `${x.slice(0, -1).join(', ')} and ${x[x.length - 1]}` : x[0]);
  if (list.length) return `${what} on ${join(list.map(many))}`;
  if (away.length) return `${what}, one carbon from ${join(away.slice(0, 2))}`;
  return d.inRing ? `${what} in a ring of single bonds` : `${what} of an alkyl group`;
}

/** Where the H on an atom usually lie: { at, of, range?, broad?, note? }, or null when the tables have nothing. */
function placeH(mol, h) {
  const x = neighbours(h)[0], info = perceive(mol).atom, n = hydrogens(x).length, near = heavyNeighbours(x), cs = near.filter(carbon);
  if (!x) return null;
  if (x.el === 8 || x.el === 7 || x.el === 16) return placeMobile(mol, x, n, near, cs);
  if (!carbon(x) || x.q || info[x.i].radical) return null;
  if (triple(x)) {
    const y = other(triple(x), x), next = neighbours(y).find((z) => z !== x);
    if (!carbon(y)) return null;
    return { at: next && ['aryl', 'vinyl'].includes(kindOf(mol, next, y)) ? 3.05 : 1.9, of: '≡CH', note: 'Far to the right for an H on a multiple bond: the electrons circling round the triple bond shield it.' };
  }
  if (oxo(x)) {
    if (cs.length + n < x.bonds.length - 1) return { at: 8.05, of: near.some((y) => y.el === 7) ? 'H on the C=O of a formamide' : `H on the C=O of ${near.some((y) => y.el === 8 && y !== oxo(x) && heavyNeighbours(y).length > 1) ? 'a formic ester' : 'formic acid'}` };
    const beside = cs[0] && kindOf(mol, cs[0], x);
    return { at: beside === 'aryl' ? 9.95 : beside === 'vinyl' ? 9.5 : cs.length ? 9.7 : 9.6, of: 'aldehyde, –CHO', note: 'Hardly anything else lies between 9 and 10 ppm: a sign of an aldehyde.' };
  }
  const ring = info[x.i].aromatic && ringFor(mol, x);
  if (ring) {
    const six = ring.atoms.length === 6, from = six ? null : giver(ring);
    let ortho = 0, sum = six ? 7.27 : from && FIVE[from.el][stepsIn(ring, x, from) === 1 ? 0 : 1];
    if (sum == null) return null;
    const known = round(mol, ring, x, (kind, d, y) => {
      if (!d || y === from) return;
      if (!six) { sum += kind === 'ringN' ? (d === 1 ? 1 : 0.2) : 0.7 * (RING_H[kind]?.[d - 1] || 0); return; }
      const add = RING_H[kind]?.[d - 1] || 0;
      sum += kind === 'ringN' && d === 1 && ortho++ ? add / 2 : add;
    });
    return known ? { at: sum, of: six && ring.atoms.every(carbon) ? 'H on an aromatic ring' : `H on an aromatic ring with ${[...new Set(ring.atoms.filter((a) => !carbon(a)).map((a) => EL[a.el].sym))].join(' and ')}` } : null;
  }
  if (double(x).length > 1) return null;
  if (double(x).length) {
    const y = other(double(x)[0], x);
    if (!carbon(y)) return y.el === 7 ? { at: info[x.i].aromatic ? 8.1 : 7.8, of: 'H on a C=N' } : null;
    if (double(y).length > 1) return ketene(y) ? (n === 2 ? { at: 2.4, of: '=CH₂ of a ketene' } : null) : double(y).every((b) => carbon(other(b, y))) ? { at: n === 2 ? 4.7 : 5.2, of: `=CH${SUB[n]} of an allene` } : null;
    let sum = 5.25;
    const ringed = (a, b) => { const r = perceive(mol).bond.get(mol.bondBetween(a, b)).ring; return r > 0; };
    const add = (end, z, k) => {
      const kind = kindOf(mol, z, end), row = kind === 'alkyl' && ringed(end, z) && ringed(x, y) ? 'ring' : kind;
      if (kind === 'H') return true;
      if (kind) sum += ALKENE_H[row][k];
      return !!kind;
    };
    if (!neighbours(x).every((z) => z === y || add(x, z, 0)) || !neighbours(y).every((z) => z === x || add(y, z, sameSide(h, x, y, z) ? 1 : 2))) return null;
    return { at: sum, of: n === 2 ? '=CH₂ of a C=C' : '=CH– of a C=C', shared: n === 2 };
  }
  if (x.bonds.length !== 4) return null;
  if (n === 4) return { at: 0.23, of: 'methane' };
  const kinds = near.map((y) => kindOf(mol, y, x)), beyond = [];
  if (kinds.includes(null)) return null;
  near.forEach((y, k) => { if (kinds[k] === 'alkyl' || kinds[k] === 'CX') for (const z of neighbours(y)) if (z !== x) beyond.push(kindOf(mol, z, y)); });
  const col = 3 - n, small = Math.min(...info[x.i].rings.map((r) => perceive(mol).rings[r].atoms.length));
  const base = small === 3 ? 0.3 : small === 4 ? 1.95 : small < Infinity && n === 2 ? 1.45 : [0.9, 1.25, 1.55][col];
  const at = base + faded(kinds.map((k) => ALKYL_H[k]?.[col] || 0), FADE_H) + faded(beyond.map((k) => ALKYL_H[k]?.[3] || 0), FADE_H) * [1, 0.8, 0.2][col];
  return { at, of: alkylWords(mol, x, kinds, beyond) };
}

/** H on O, N and S: they change places with those of other molecules, so their signals are broad and lie anywhere in a wide range. */
function placeMobile(mol, x, n, near, cs) {
  const info = perceive(mol).atom, c = cs[0], kind = c && kindOf(mol, c, x), set = (at, to, from, of, note = '') => ({ at, of, range: [from, to], mobile: true, note });
  if (info[x.i].radical) return null;
  if (x.el === 16) return x.bonds.length === 2 && !x.q ? (kind === 'aryl' ? set(3.4, 3, 4, 'S–H on an aromatic ring') : set(1.5, 1, 2, 'S–H')) : null;
  if (x.q < 0) return null;
  if (x.el === 8) {
    if (!near.length) return x.q ? null : set(4.8, 1.5, 5, 'water', 'About 4.8 ppm as a liquid, but 1.6 as traces in chloroform.');
    if (x.q) return null;
    if (!c) return near.some((y) => y.el === 15 || y.el === 16) ? set(10.5, 8, 12, `${EL[near[0].el].sym}–OH, an acid`) : set(8.5, 7, 11, 'O–H');
    if (oxo(c)) return set(11.5, 10, 13, 'O–H of a carboxylic acid', 'Farther to the left than nearly all other H.');
    if (info[c.i].aromatic) {
      // an OH beside a C=O holds on to it, as in salicylic acid
      const held = neighbours(c).some((y) => y !== x && carbon(y) && neighbours(y).some((z) => z !== c && carbon(z) && oxo(z) && !info[z.i].aromatic));
      return held ? set(10.8, 10, 12, 'O–H of a phenol beside a C=O', 'It is held in a hydrogen bond to the C=O, which moves it to the left.') : set(5.5, 4, 8, 'O–H of a phenol');
    }
    if (double(c).length) return carbon(other(double(c)[0], c)) ? set(8, 5, 12, 'O–H on a C=C') : set(8.5, 7, 11, 'O–H');
    return cs.length ? set(2.5, 0.5, 5, 'O–H of an alcohol') : null;
  }
  const acyl = near.some((y) => (carbon(y) && oxo(y))), sulfonyl = near.some((y) => y.el === 16 && y.bonds.length > 2);
  if (info[x.i].aromatic && (x.q > 0 || sharing(mol).has(x))) return set(12, 10, 14, 'N⁺–H in an aromatic ring');
  if (sharing(mol).has(x)) return set(7.2, 6, 9, 'N–H beside a C=N⁺');
  if (x.q > 0) return set(7.5, 6, 9, 'N⁺–H');
  if (info[x.i].aromatic) return acyl ? set(10, 8, 12, 'N–H in a flat ring, beside a C=O') : set(9, 8, 12, 'N–H in an aromatic ring');
  if (acyl) return near.filter((y) => carbon(y) && oxo(y)).length > 1 ? set(9, 8, 11, 'N–H of an imide') : set(6.5, 5, 9, 'N–H of an amide');
  if (sulfonyl) return set(5.5, 4, 8, 'N–H of a sulfonamide');
  if (kind === 'aryl') return perceive(mol).atom[c.i].rings.some((r) => perceive(mol).rings[r].atoms.some((a) => a.el === 7)) ? set(6, 5, 8, 'N–H on an aromatic ring with N') : set(3.7, 3, 5, 'N–H on an aromatic ring');
  if (x.bonds.some((b) => b.order > 1) || kind === 'imine') return set(7, 5, 10, 'N–H beside a C=N');
  if (!near.length) return set(0.5, 0, 2, 'ammonia');
  return near.every(sp3) ? set(1.5, 0.5, 4, 'N–H of an amine') : set(4, 2, 7, 'N–H');
}

/** Where a carbon usually lies: { at, of }, or null. */
function placeC(mol, c) {
  const info = perceive(mol).atom, near = neighbours(c), n = hydrogens(c).length, put = (at, of) => ({ at, of }), t = triple(c), dbl = double(c);
  if (info[c.i].radical) return null;
  if (t) {
    const y = other(t, c), rest = near.find((x) => x !== y), kind = rest && kindOf(mol, rest, c);
    if (y.el === 7) return y.bonds.length > 1 ? (c.q < 0 ? put(157, 'C of an isocyanide') : null) : !rest ? put(166, 'cyanide ion') : n ? put(111, 'hydrogen cyanide') : ['alkyl', 'aryl', 'vinyl', 'CX', 'COR', 'alkynyl'].includes(kind) ? put(118, 'C≡N') : put(113, 'C≡N');
    if (y.el === 8) return put(184, 'carbon monoxide');
    if (!carbon(y) || c.q) return null;
    const far = neighbours(y).find((x) => x !== c), flat = (k) => k === 'aryl' || k === 'vinyl', beyond = far && kindOf(mol, far, y);
    if (n) return put(hydrogens(y).length ? 72 : flat(beyond) ? 77 : 69, '≡CH');
    return kind && kind !== 'H' ? put((hydrogens(y).length ? 84 : 79) + (flat(kind) ? 5 : 0), 'C of a C≡C') : null;
  }
  if (c.q) return null;
  if (dbl.length > 1) {
    const ends = dbl.map((b) => EL[other(b, c).el].sym).sort().join('');
    const found = { OO: [125, 'carbon dioxide'], SS: [193, 'carbon disulfide'], NO: [122, 'N=C=O'], NS: [130, 'N=C=S'], CO: [195, 'C=O of a ketene'], CC: [207, 'the middle of an allene'], NN: [140, 'N=C=N'], OS: [154, 'carbonyl sulfide'] }[ends];
    return found ? put(...found) : null;
  }
  if (oxo(c)) return placeCarbonyl(mol, c, near.filter((x) => x !== oxo(c)));
  const ring = info[c.i].aromatic && ringFor(mol, c);
  if (ring) {
    const six = ring.atoms.length === 6, from = six ? null : giver(ring);
    let ortho = 0, sum = six ? 128.5 : from && FIVE[from.el][stepsIn(ring, c, from) === 1 ? 2 : 3];
    if (sum == null) return null;
    const known = round(mol, ring, c, (kind, d, y) => {
      if (y === from) return;
      if (kind === 'ringN') { sum += six ? RING_C.ringN[d] / (d === 1 && ortho++ ? 2 : 1) : d === 1 ? 17 : 0; return; }
      const row = kind === 'alkyl' ? RING_C_ALKYL[Math.min(3, heavyNeighbours(y).length - 1)] : RING_C[kind];
      const beside = !d && neighbours(c).some((x) => x.el === 7 && ring.atoms.includes(x)) && ['OH', 'OR', 'OAr', 'N', 'NCO'].includes(kind);      // less than on a ring of carbons
      sum += (row?.[d] || 0) * (beside ? 0.5 : six ? 1 : 0.8);
    });
    return known ? put(sum, `${n ? 'CH' : 'C'} of an aromatic ring`) : null;
  }
  if (dbl.length) {
    const y = other(dbl[0], c), what = n ? `=CH${SUB[n]}` : '=C';
    if (y.el === 7) return put(near.filter((x) => x.el === 7).length > 1 ? 157 : 160, 'C=N');
    if (y.el === 16) return put(near.some((x) => x.el === 7) ? 200 : 230, 'C=S');
    if (!carbon(y)) return null;
    if (double(y).length > 1) return ketene(y) ? put(n === 2 ? 3 : 20, `${what} of a ketene`) : double(y).every((b) => carbon(other(b, y))) ? put(n === 2 ? 74 : 85, `${what} of an allene`) : null;
    let sum = 123.3;
    const add = (end, k) => {
      let chains = 0;
      const known = neighbours(end).every((x) => {
        if (x === c || x === y || x.el === 1) return true;
        const kind = kindOf(mol, x, end), more = heavyNeighbours(x).length - 1;
        if (kind === 'alkyl') { sum += k ? -7.9 - 1.8 * more : 10.6 + [0, 7.2, 12, 15][more]; chains++; } else if (kind) sum += ALKENE_C[kind][k];
        return !!kind;
      });
      if (chains > 1) sum += k ? 2.5 : -4.8;              // two on one carbon crowd each other
      return known;
    };
    return add(c, 0) && add(y, 1) ? put(sum, `${what} of a C=C`) : null;
  }
  if (c.bonds.length !== 4) return null;
  return placeAlkyl(mol, c, near.filter((x) => x.el !== 1), n);
}

function placeCarbonyl(mol, c, rest) {
  const of = (el) => rest.filter((x) => x.el === el), h = of(1).length, kinds = of(6).map((x) => kindOf(mol, x, c)), conj = kinds.filter((k) => k === 'aryl' || k === 'vinyl').length;
  const rings = perceive(mol).atom[c.i].rings.map((r) => perceive(mol).rings[r].atoms.length), small = Math.min(...rings), put = (at, name) => ({ at, of: name });
  if (rest.length < 2 || kinds.includes(null)) return null;
  switch (acylKind(c, null)) {
    case 'COX': return put(conj ? 168 : 172, 'C=O of an acyl halide');
    case 'COO': return put(h ? 171 : of(6).length ? (conj ? 174 : 180) : 165, of(8).length > 1 ? 'carbonate' : 'CO₂⁻ of a carboxylate');
    case 'COOH': return put(h ? 166 : of(8).length > 1 ? 160 : conj ? 171 : 177, of(8).length > 1 ? 'C=O of carbonic acid' : 'C=O of a carboxylic acid');
    case 'COOR':
      if (of(8).length > 1) return put(155, 'C=O of a carbonate');
      if (neighbours(of(8)[0]).some((x) => x !== c && carbon(x) && oxo(x))) return put(conj ? 163 : 167, 'C=O of an acid anhydride');
      return put(h ? 161 : conj ? 166 : small === 5 ? 177 : 171, 'C=O of an ester');
    case 'CON':
      if (of(8).length) return put(156, 'C=O of a carbamate');
      if (of(7).length > 1) return put(perceive(mol).atom[c.i].aromatic ? 152 : 160, 'C=O between two N');
      return put(h ? 163 : perceive(mol).atom[c.i].aromatic ? 162 : conj ? 168 : 172, 'C=O of an amide');
    default:
      if (of(16).length) return put(conj ? 191 : 196, 'C=O of a thioester');
      if (of(6).length + h !== 2) return null;
      return h ? put(conj ? 192 : 201, 'C=O of an aldehyde') : put(({ 4: 208, 5: 218 }[small] || 207) - (conj ? 10 : 0), 'C=O of a ketone');
  }
}

/** Grant and Paul's sum over the atoms one, two and three bonds away, with the other groups in the places of carbons. */
function placeAlkyl(mol, c, near, n) {
  const kinds = near.map((x) => kindOf(mol, x, c));
  if (kinds.includes(null)) return null;
  const fluorine = kinds.filter((k) => k === 'F').length, chain = (k) => k === 'alkyl' || k === 'CX';
  if (fluorine > 1) return { at: fluorine > 2 ? 124 : 117, of: alkylWords(mol, c, kinds, []) };
  const seen = new Set([c, ...near]), second = [], third = [], crowd = (x) => CROWD[`${near.length}${heavyNeighbours(x).length}`] || 0;
  let sum = near.length === 1 && !chain(kinds[0]) && n === 3 && !HALOGEN[near[0].el] ? 0 : -2.3;
  near.forEach((x, k) => { if (chain(kinds[k])) { sum += 9.1 + crowd(x); for (const y of heavyNeighbours(x)) if (!seen.has(y)) { seen.add(y); second.push([y, kindOf(mol, y, x)]); } } });
  for (const [y, kind] of second) if (chain(kind)) for (const z of heavyNeighbours(y)) if (!seen.has(z)) { seen.add(z); third.push(kindOf(mol, z, y)); }
  sum += faded(kinds.filter((k) => !chain(k)).map((k) => ALKYL_C[k][0] + (k === 'OH' && !second.length ? 3 : 0)), FADE_C) + 7 * near.reduce((s, x, k) => s + (kinds[k] === 'N' ? heavyNeighbours(x).filter(carbon).length - 1 : 0), 0);
  for (const [, kind] of second) sum += chain(kind) ? 9.4 : ALKYL_C[kind]?.[1] || 0;
  for (const kind of third) sum += kind && chain(kind) ? -2.5 : ALKYL_C[kind]?.[2] || 0;
  const d = perceive(mol), ring = d.atom[c.i].rings.map((r) => d.rings[r].atoms).sort((p, q) => p.length - q.length)[0];
  if (ring) sum += (RING_STRAIN[ring.length] || 0) * (ring.length > 4 && !ring.every(carbon) ? 0.5 : 1);
  return { at: sum, of: n === 4 ? 'methane' : alkylWords(mol, c, kinds, second.map(([, k]) => k)) };
}

// ---- how neighbours split a signal

/** The H one carbon away that are not equivalent to h, by how strongly they couple: Map J in Hz → how many. H on O, N and S change
 *  places too fast to split anything. */
function couplings(mol, h, name) {
  const c = neighbours(h)[0], out = new Map(), info = perceive(mol).bond;
  if (!carbon(c)) return out;
  for (const b of c.bonds) {
    const y = other(b, c);
    if (!carbon(y) || b.order === 3) continue;
    for (const g of hydrogens(y)) {
      if (name.get(g) === name.get(h)) continue;
      const { aromatic, ring } = info.get(b);
      const j = aromatic ? (ring === 5 ? 3 : 8) : b.order === 2 ? (sameSide(h, c, y, g) ? 10 : 17) : (oxo(c) && double(y).length) || (oxo(y) && double(c).length) ? 8 : oxo(c) || oxo(y) ? 3 : sp3(c) || sp3(y) ? 7 : 10;
      out.set(j, (out.get(j) || 0) + 1);
    }
  }
  return out;
}

/** The lines of a signal: [[how far from its middle in Hz, how high beside the highest]…], from left to right on the chart. */
function linesOf(js) {
  let lines = new Map([[0, 1]]);
  for (const [j, n] of js) for (let k = 0; k < n; k++) {
    const next = new Map();
    for (const [at, high] of lines) for (const to of [at - j / 2, at + j / 2]) next.set(to, (next.get(to) || 0) + high);
    lines = next;
  }
  const most = Math.max(...lines.values());
  return [...lines].sort((p, q) => p[0] - q[0]).map(([at, high]) => [at, high / most]);
}

const NAMES = ['singlet', 'doublet', 'triplet', 'quartet', 'quintet', 'sextet', 'septet', 'octet', 'nonet'];
/** Its letter, and the words for why. */
function splitting(js) {
  const list = [...js].sort((p, q) => q[0] - p[0]), n = list.reduce((s, [, k]) => s + k, 0), next = `${n} H one carbon away`;
  if (!n) return ['s', 'singlet: no other kind of H one carbon away'];
  if (list.length === 1) return ['sdtq'[n] || 'm', `${NAMES[n] || `multiplet of ${n + 1} lines`}: ${n === 1 ? 'one H one carbon away' : next} (n + 1 = ${n + 1})`];
  return n === 2 ? ['dd', `doublet of doublets: two H one carbon away that couple unlike, ${list.map(([j]) => j).join(' and ')} Hz`] : ['m', `multiplet: ${n} H one carbon away, of kinds that couple unlike`];
}

/** The signals of a molecule, from the left of the chart (high ppm) to the right:
 *    [{ key, nucleus: 'H' | 'C', at: ppm, range: [higher, lower], of: its surroundings, type: 'CH₃' …, count, atoms, holders: the atoms that carry the H,
 *       split: 's' | 'd' | 't' | 'q' | 'dd' | 'm' | '', why, js: [[Hz, how many H]…], lines, broad, note }…]
 *  A signal is one kind of equivalent atoms. `¹³C` is as measured with the couplings to H taken away: one line each. */
export function nmrSignals(mol, nucleus) { return read(mol)[nucleus].signals; }

/** The atoms that are equivalent only when the C–N bond of an amide turns freely: those on its N, or one carbon further out. */
function turning(mol, name) {
  const out = new Set();
  for (const n of mol.atoms) {
    if (n.el !== 7 || n.q || n.bonds.length !== 3 || perceive(mol).atom[n.i].aromatic) continue;
    const near = neighbours(n), [p, q] = near.filter((x) => !(carbon(x) && oxo(x)));
    if (!q || near.length !== 3 || !near.some((x) => carbon(x) && oxo(x)) || name.get(p) !== name.get(q)) continue;
    for (const x of [p, q]) for (const y of [x, ...neighbours(x)]) if (y !== n) for (const z of [y, ...hydrogens(y)]) out.add(z);
  }
  return out;
}

function read(mol) {
  // kept until the bonds change, or which side of a C=C something is on: the shape decides that
  const d = perceive(mol), key = alkenes(mol).map((b) => { const [p, q] = [neighbours(b.a).find((x) => x !== b.b), neighbours(b.b).find((x) => x !== b.a)]; return p && q && sameSide(p, b.a, b.b, q) ? 'c' : 't'; }).join('');
  if (d.nmr?.key === key) return d.nmr;
  const name = equivalence(mol), slow = turning(mol, name), out = { key }, free = (a) => (a.q > 0 ? 'H⁺' : a.q < 0 ? 'H⁻' : 'H');
  for (const nucleus of ['H', 'C']) {
    const kinds = new Map(), missing = new Set(), signals = [], el = nucleus === 'H' ? 1 : 6, { spread } = NUCLEI[nucleus];
    for (const a of mol.atoms) if (a.el === el) kinds.set(name.get(a), [...(kinds.get(name.get(a)) || []), a]);
    for (const atoms of kinds.values()) {
      const a = atoms[0], all = atoms.map((x) => (el === 6 ? placeC(mol, x) : x.bonds.length === 1 ? placeH(mol, x) : null)).filter((f) => f && Number.isFinite(f.at)), holder = el === 1 ? neighbours(a)[0] : a;
      if (!all.length) { missing.add(el === 6 ? 'C' : holder ? `${EL[holder.el].sym}–H` : free(a)); continue; }
      const found = { ...all[0], at: all.reduce((s, f) => s + f.at, 0) / all.length };      // equivalent atoms can be drawn unlike
      const js = el === 1 ? couplings(mol, a, name) : new Map(), [split, why] = el === 6 ? ['', ''] : found.mobile ? ['s', 'broad singlet: this H changes places with those of other molecules, so it neither splits nor is split'] : splitting(js);
      const at = +found.at.toFixed(2), hs = hydrogens(holder).length, notes = [found.note];
      if (found.shared && /[ct]$/.test(name.get(a))) notes.push('The two H of this =CH₂ have signals of their own: they lie on different sides of the C=C. They also split each other by 1 to 3 Hz, which is not shown.');
      if (atoms.some((x) => slow.has(x))) notes.push('The C–N bond of an amide turns slowly, so at room temperature this is often seen as two signals.');
      signals.push({
        key: `${nucleus}${a.i}`, nucleus, at, range: found.range || [at + spread, at - spread], of: found.of, type: holder.el === 6 ? (hs ? `CH${SUB[hs]}` : 'C') : `${EL[holder.el].sym}H${SUB[hs]}`,
        count: atoms.length, atoms, holders: el === 1 ? [...new Set(atoms.map((h) => neighbours(h)[0]))] : atoms, split, why, js: [...js].sort((p, q) => q[0] - p[0]), lines: linesOf(js), broad: !!found.mobile, note: notes.filter(Boolean).join(' '),
      });
    }
    out[nucleus] = { signals: signals.sort((p, q) => q.at - p.at || p.atoms[0].i - q.atoms[0].i), missing: [...missing].sort() };
  }
  return (d.nmr = out);
}

/** What the tables say nothing about, in words, or ''. The page tells it, so that no one takes the spectrum for whole. */
export function nmrMissing(mol, nucleus) {
  const list = read(mol)[nucleus].missing, has = (el) => mol.atoms.some((a) => a.el === el), split = [has(9) && 'F', has(15) && 'P'].filter(Boolean).join(' and ');
  const words = [];
  if (list.length) words.push(nucleus === 'C' ? 'Some carbons here are not in the tables, and so not shown.' : `Not in the tables, and so not shown: ${list.join(', ')}.`);
  if (split && read(mol)[nucleus].signals.length) words.push(`${split} split${split.includes(' ') ? '' : 's'} the signals of atoms nearby too, which is not shown.`);
  if (mol.atoms.some((a) => perceive(mol).atom[a.i].radical) && read(mol)[nucleus].signals.length) words.push('An unpaired electron moves and broadens the signals of atoms nearby, which is not shown.');
  return words.join(' ');
}

/** Why there is no spectrum at all, in words, or ''. */
export function nmrNone(mol, nucleus) {
  if (read(mol)[nucleus].signals.length) return '';
  const what = nucleus === 'H' ? 'hydrogen' : 'carbon';
  return mol.atoms.some((a) => a.el === (nucleus === 'H' ? 1 : 6)) ? `The tables of typical shifts have nothing on the ${what} of this molecule.` : `There is no ${what} in this molecule, so it has no ${NUCLEI[nucleus].sign} spectrum.`;
}

/** A shift with the decimals an estimate deserves. */
export const shiftText = (s) => (Math.abs(s.at) < 0.05 ? 0 : s.at).toFixed(NUCLEI[s.nucleus].places).replace(/^-0$/, '0').replace('-', '−');
/** '3H, t' or 'CH₃, 2 C'. */
export const signalText = (s) => (s.nucleus === 'H' ? `${s.count}H, ${s.broad ? 'broad s' : s.split}` : `${s.type}${s.count > 1 ? `, ${s.count} equivalent` : ''}`);

// ---- the drawing

const HZ = { page: 0.42, paper: 0.7 };                // pixels to a hertz: wider than on the scale of the shifts, where a triplet would look like one line
const INK = { paper: { line: '#111111', soft: '#5b6270', grid: '#dddddd' }, page: { line: 'var(--ink)', soft: 'var(--soft)', grid: 'var(--line)' } };

/** Where the parts of the chart are, in pixels: { left, right, top, bottom, x(ppm), zones: [[[from, to]…]…] }. A signal's zones are where a
 *  press means it: around each of its lines, up to halfway to the next line, since the lines of two signals can stand in between each other.
 *  Of several lines in one place the first has it. What lies outside the chart stands at its end. */
export function layNmr(signals, nucleus, { width, height, top = 20, left = 10, right = 10, foot = 18, hz = HZ.page }) {
  const { from, to } = NUCLEI[nucleus], x = (at) => left + (from - Math.max(to, Math.min(from, at))) / (from - to) * (width - left - right);
  const zones = signals.map(() => []), all = signals.flatMap((s, k) => s.lines.map(([at]) => ({ k, at: x(s.at) + at * hz }))).sort((p, q) => p.at - q.at || p.k - q.k), own = [];
  for (const line of all) if (!own.length || line.at - own[own.length - 1].at >= 0.5) own.push(line);
  own.forEach(({ k, at }, m) => {
    const from = Math.max(0, at - 18, m ? (own[m - 1].at + at) / 2 : 0), end = Math.min(width, at + 18, m < own.length - 1 ? (own[m + 1].at + at) / 2 : width), last = zones[k][zones[k].length - 1];
    if (last && from - last[1] < 0.01) last[1] = end; else zones[k].push([from, end]);
  });
  return { left, right: width - right, top, bottom: height - foot, x, zones };
}

/** How high a signal is, 0 to 1. Not to scale: beside the nine H of a tert-butyl group a single H would not be seen. */
function heights(signals) {
  const most = Math.max(1, ...signals.map((s) => s.count));
  return signals.map((s) => {
    if (s.nucleus === 'C') return Math.min(1, (s.type === 'C' ? 0.42 : 0.8) * (1 + 0.12 * (s.count - 1)));
    const whole = s.lines.reduce((sum, [, high]) => sum + high, 0);
    return Math.max(0.16, Math.sqrt(s.count / most) * (s.broad ? 0.42 : whole ** -0.4));
  });
}

/** The curve of some of the signals: { points: [[x, y]…], tops: the highest point of each signal }. */
function trace(signals, lay, hz, high, from = lay.left, to = lay.right) {
  const thin = hz === HZ.page ? 0.55 : 0.8, peaks = signals.flatMap((s, k) => s.lines.map(([at, h]) => ({ x: lay.x(s.at) + at * hz, h: h * high[k], w: s.broad ? 5 : thin })));
  const xs = new Set([from, to]);
  for (let x = from; x <= to; x += 1.5) xs.add(x);
  for (const p of peaks) for (const d of [0, 0.4, 0.8, 1.3, 2, 3, 4.5]) for (const x of [p.x - d * p.w, p.x + d * p.w]) if (x >= from && x <= to) xs.add(x);
  const value = (x) => Math.min(1, Math.max(0, ...peaks.map((p) => p.h / (1 + ((x - p.x) / p.w) ** 2))));
  return [...xs].sort((p, q) => p - q).map((x) => [x, lay.bottom - 1 - value(x) * (lay.bottom - 1 - lay.top)]);
}
const path = (points) => `M${points.map(([x, y]) => `${x.toFixed(2)} ${n1(y)}`).join('L')}`;

// The place often begins with the kind of carbon: it is then told once.
const rowText = (s) => s.nucleus === 'C' && s.count === 1 && s.of.startsWith(s.type) && !/^[A-Z=]/.test(s.of.slice(s.type.length)) ? `${shiftText(s)}  ${s.of}` : `${shiftText(s)}  ${signalText(s)}${s.js.length ? ` (J about ${s.js.map(([j]) => j).join(', ')} Hz)` : ''}, ${s.of}`;

/** A long name is cut, so that what the chart is stays in sight. */
function heading(title, rest, room, size) {
  const letters = [...title];
  if (!title) return rest;
  if (widthOf(`${title}: ${rest}`, size) <= room) return `${title}: ${rest}`;
  while (letters.length && widthOf(`${letters.join('')}…: ${rest}`, size) > room) letters.pop();
  return `${letters.join('').trim()}…: ${rest}`;
}

/** The spectrum as the text of an SVG file, on white, with the shift over each signal and all of them listed under it. `page`: for
 *  Vesper's own page instead, `width` by `height` pixels in its colours, each signal to be pressed (data-key) and the one with the key `on`
 *  marked. `missing`: what the tables have nothing on, told in the file. */
export function nmrSvg(signals, nucleus, { title = '', page = false, width = 960, height = page ? 190 : 400, on = null, missing = '' } = {}) {
  const hue = INK[page ? 'page' : 'paper'], small = page ? 11 : 13, { sign, from, to } = NUCLEI[nucleus], what = `estimated ${sign} NMR spectrum`, name = `${title ? `${title}: ` : ''}${what}`;
  const lay = layNmr(signals, nucleus, page ? { width, height } : { width, height, top: 100, left: 30, right: 30, foot: 50, hz: HZ.paper }), { left, right, top, bottom, x, zones } = lay, hz = HZ[page ? 'page' : 'paper'], high = heights(signals);
  const step = nucleus === 'H' ? (page && width < 430 ? 2 : 1) : page && width < 430 ? 40 : 20, ticks = [];
  for (let t = to; t <= from; t += step) ticks.push(t);
  const text = (tx, ty, words, more = '') => `<text x="${n1(tx)}" y="${n1(ty)}"${more}>${esc(words)}</text>`;
  const frame = `<path d="${ticks.map((t) => `M${n1(x(t))} ${top}V${bottom}`).join('')}" fill="none" stroke="${hue.grid}" stroke-width="1"/>
<path d="M${left} ${bottom}H${right}${ticks.map((t) => `M${n1(x(t))} ${bottom}v4`).join('')}" fill="none" stroke="${hue.soft}" stroke-width="1"/>`;
  const curve = `<path class="curve" d="${path(trace(signals, lay, hz, high))}" fill="none" stroke="${hue.line}" stroke-width="${page ? 1.3 : 1.4}" stroke-linejoin="round"/>`;
  const open = (h, inner) => `<svg xmlns="http://www.w3.org/2000/svg" width="${n1(width)}" height="${n1(h)}" viewBox="0 0 ${n1(width)} ${n1(h)}" role="img"${page ? ` aria-label="${esc(name)}"` : ''}>${inner}
</svg>
`;
  const font = `font-family="Arial, Helvetica, sans-serif" font-size="${small}"`;
  if (page) {
    const k = signals.findIndex((s) => s.key === on), lit = signals[k], wide = lit && Math.max(9, ...lit.lines.map(([at]) => Math.abs(at) * hz + 5), lit.broad ? 16 : 0);
    const span = lit && [Math.max(left, x(lit.at) - wide), Math.min(right, x(lit.at) + wide)];
    // how many H or C each signal stands for, over it where there is room; the lit one goes first
    const taken = [], over = (s) => { const n = s === lit ? s.count : signals.filter((o) => shiftText(o) === shiftText(s)).reduce((sum, o) => sum + o.count, 0); return nucleus === 'H' ? `${n}H` : n > 1 ? `${n}C` : ''; };
    const labels = [...signals.keys()].sort((p, q) => (q === k) - (p === k)).map((m) => {
      const words = over(signals[m]), half = widthOf(words, small) / 2 + 2, at = Math.max(half, Math.min(width - half, x(signals[m].at)));
      if (!words || taken.some(([a, z]) => at - half < z && at + half > a)) return '';
      taken.push([at - half, at + half]);
      return text(at, top - 7, words, ` text-anchor="middle"${m === k ? ' class="mark" fill="var(--accent)" font-weight="700"' : ''}`);
    }).join('');
    return open(height, `
${span ? `<rect class="range" x="${n1(span[0])}" y="${top - 2}" width="${n1(span[1] - span[0])}" height="${n1(bottom - top + 2)}" rx="3" fill="var(--accent)" opacity="0.16"/>` : ''}${frame}
${curve}
${lit ? `<path class="lit" d="${path(trace([lit], lay, hz, [high[k]], ...span))}" fill="none" stroke="var(--accent)" stroke-width="2.2" stroke-linejoin="round"/>` : ''}
<g fill="${hue.soft}" ${font}>${labels}
${ticks.map((t) => text(x(t), height - 3, t === to ? 'ppm' : t, t === to ? ' text-anchor="end" dx="8"' : t === from ? ' text-anchor="start" dx="-8"' : ' text-anchor="middle"')).join('')}</g>
${signals.map((s, m) => (zones[m].length ? `<g class="band" data-act="signal" data-key="${s.key}"><title>${esc(`${shiftText(s)} ppm: ${signalText(s)}, ${s.of}`)}</title>${zones[m].map(([a, z]) => `<rect x="${a.toFixed(2)}" y="0" width="${(z - a).toFixed(2)}" height="${n1(bottom)}" fill="transparent"/>`).join('')}</g>` : '')).join('\n')}`);
  }
  // a shift over each signal, stepping aside where they would meet
  const marks = signals.map((s, k) => ({ words: shiftText(s), x: x(s.at), at: x(s.at), y: bottom - 1 - high[k] * (bottom - 1 - top) })), gap = Math.min(15, (right - left) / Math.max(1, marks.length - 1));
  for (let n = 1; n < marks.length; n++) marks[n].at = Math.max(marks[n].at, marks[n - 1].at + gap);
  for (let n = marks.length - 1, end = right; n >= 0; n--) { marks[n].at = Math.min(marks[n].at, end); end = marks[n].at - gap; }
  const rows = signals.map(rowText), widest = Math.max(0, ...rows.map((r) => widthOf(r, small))), columns = widest * 2 + 30 < right - left ? 2 : 1, per = Math.ceil(rows.length / columns);
  const list = height + 20, last = [...(missing ? [missing] : []), `${nucleus === 'H' ? 'The splitting is drawn wider than it is, and heights are not to scale: the numbers of H are those in the list.' : 'Without coupling to H. Heights are not to scale.'}`, 'Drawn by Vesper from typical shifts of each kind of atom. Not measured, and not calculated for this molecule.'], tall = list + per * 19 + 17 * last.length + 6;
  return open(tall, `
<title>${esc(name)}</title>
<rect width="${n1(width)}" height="${n1(tall)}" fill="#ffffff"/>
${frame}
<path class="leaders" d="${marks.map((m) => `M${n1(m.at)} ${top - 24}L${n1(m.x)} ${top - 8}V${n1(Math.max(top - 8, m.y - 4))}`).join('')}" fill="none" stroke="#b9bec8" stroke-width="0.8"/>
${curve}
<g fill="${hue.line}" ${font}>
${text(left, 22, heading(title, what, right - left, 17), ' font-size="17"')}
${marks.map((m) => text(0, 0, m.words, ` class="shift" transform="translate(${n1(m.at + 4.5)} ${top - 27}) rotate(-90)" font-size="12"`)).join('\n')}
${ticks.map((t) => text(x(t), bottom + 18, t, ' text-anchor="middle"')).join('')}
${text((left + right) / 2, bottom + 38, 'Chemical shift δ (ppm)', ' text-anchor="middle"')}
${rows.map((r, k) => text(left + Math.floor(k / per) * (right - left + 10) / 2, list + (k % per) * 19, r, ' class="row"')).join('\n')}
${last.map((words, k) => text(left, tall - 12 - 17 * (last.length - 1 - k), words, ` class="foot" font-size="12" fill="${hue.soft}"`)).join('\n')}
</g>`);
}
