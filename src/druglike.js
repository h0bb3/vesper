// The physical and chemical profile a medicinal chemist looks at first: molar mass, an estimated LogP by atom
// contributions (Wildman–Crippen), the topological polar surface area by Ertl's table (TPSA), the bonds that can
// turn, the share of sp³ carbons, and from those Lipinski's Rule of 5 and Veber's rules. Nothing here is measured:
// LogP and TPSA are estimates from the bonds as drawn, and the page, the file and the tool say so.
import { neighbours, other, hydrogens, heavyNeighbours } from './molecule.js';
import { perceive, molarMass, hBondCounts } from './chem.js';
import { widthOf, n1, esc } from './skeletal.js';
import { EL } from './periodic.js';

const HETERO = [7, 8, 15, 16, 9, 17, 35, 53];
const carbon = (a) => a.el === 6;
const heavy = (a) => a.el !== 1;
const orderTo = (a, b) => a.bonds.find((x) => other(x, a) === b)?.order || 0;
const isOxo = (o) => o.el === 8 && o.bonds.length === 1 && o.bonds[0].order === 2;
/** The carbon of a C=O that this atom hangs on. */
const onCarbonyl = (a) => neighbours(a).some((c) => carbon(c) && neighbours(c).some((o) => o !== a && isOxo(o)));

// ---- the polar surface area (Ertl, J. Med. Chem. 2000, 43, 3714)

/** One row of Ertl's table: the element, how many hydrogens, the charge, whether it is aromatic, how many single,
 *  double, triple and aromatic bonds to heavy atoms it has, whether it sits in a three-membered ring, and its area in Å². */
const TPSA_TABLE = [
  // nitrogen
  [7, 0, 0, false, { s: 3 }, 3.24], [7, 0, 0, false, { s: 3, ring3: true }, 3.01],
  [7, 0, 0, false, { s: 1, d: 1 }, 12.36], [7, 0, 0, false, { t: 1 }, 23.79],
  [7, 0, 0, false, { s: 1, d: 2 }, 11.68], [7, 0, 0, false, { d: 1, t: 1 }, 13.60],
  [7, 1, 0, false, { s: 2 }, 12.03], [7, 1, 0, false, { s: 2, ring3: true }, 21.94],
  [7, 1, 0, false, { d: 1 }, 23.85], [7, 2, 0, false, { s: 1 }, 26.02],
  [7, 0, 1, false, { s: 4 }, 0], [7, 0, 1, false, { s: 2, d: 1 }, 3.01], [7, 0, 1, false, { s: 1, t: 1 }, 4.36],
  [7, 1, 1, false, { s: 3 }, 4.44], [7, 1, 1, false, { s: 1, d: 1 }, 13.97],
  [7, 2, 1, false, { s: 2 }, 16.61], [7, 2, 1, false, { d: 1 }, 25.59], [7, 3, 1, false, { s: 1 }, 27.64],
  [7, 0, 0, true, { a: 2 }, 12.89], [7, 0, 0, true, { a: 3 }, 4.41],
  [7, 0, 0, true, { a: 2, s: 1 }, 4.93], [7, 0, 0, true, { a: 2, d: 1 }, 8.39], [7, 1, 0, true, { a: 2 }, 15.79],
  [7, 0, 1, true, { a: 3 }, 4.10], [7, 0, 1, true, { a: 2, s: 1 }, 3.88], [7, 1, 1, true, { a: 2 }, 14.14],
  // oxygen
  [8, 0, 0, false, { s: 2 }, 9.23], [8, 0, 0, false, { s: 2, ring3: true }, 12.53],
  [8, 0, 0, false, { d: 1 }, 17.07], [8, 1, 0, false, { s: 1 }, 20.23], [8, 0, -1, false, { s: 1 }, 23.06],
  [8, 0, 0, true, { a: 2 }, 13.14],
  // sulfur
  [16, 0, 0, false, { s: 2 }, 25.30], [16, 0, 0, false, { d: 1 }, 32.09],
  [16, 0, 0, false, { s: 2, d: 1 }, 19.21], [16, 0, 0, false, { s: 2, d: 2 }, 8.38],
  [16, 1, 0, false, { s: 1 }, 38.80], [16, 0, 0, true, { a: 2 }, 28.24], [16, 0, 0, true, { a: 2, d: 1 }, 21.70],
  // phosphorus
  [15, 0, 0, false, { s: 3 }, 13.59], [15, 0, 0, false, { s: 1, d: 1 }, 34.14],
  [15, 0, 0, false, { s: 3, d: 1 }, 9.81], [15, 1, 0, false, { s: 2, d: 1 }, 23.47],
];

/** A nitro group drawn with a charge (N⁺ with O⁻, as Vesper and PubChem draw it) counts as the pentavalent N(=O)=O
 *  of Ertl's table: so does PubChem's own TPSA, and nitrobenzene comes out at its published 45.8 Å². */
const nitro = (mol) => {
  const out = new Map();
  for (const n of mol.atoms) {
    if (n.el !== 7 || n.q !== 1 || n.bonds.length !== 3) continue;
    const os = neighbours(n).filter((o) => o.el === 8 && o.bonds.length === 1);
    if (os.length !== 2 || !os.some((o) => o.q === -1)) continue;
    out.set(n, 11.68);
    for (const o of os) out.set(o, 17.07);
  }
  return out;
};

/** The topological polar surface area: { total (N and O only, the value that is usually quoted and that Veber's rule
 *  uses), atoms: [atom…] that give it, sulfur: what S and P would add, withSP, missing: ['N with …'…] not in the table }. */
export function tpsa(mol) {
  const d = perceive(mol), special = nitro(mol), atoms = [], missing = [];
  let total = 0, sulfur = 0;
  for (const a of mol.atoms) {
    if (![7, 8, 15, 16].includes(a.el)) continue;
    let area = special.get(a);
    if (area === undefined) {
      const bonds = { s: 0, d: 0, t: 0, a: 0 };
      for (const b of a.bonds) {
        if (other(b, a).el === 1) continue;
        if (d.bond.get(b).aromatic) bonds.a++;
        else bonds[['', 's', 'd', 't'][b.order]]++;
      }
      const ring3 = d.atom[a.i].rings.some((r) => d.rings[r].atoms.length === 3);
      const h = hydrogens(a).length, aromatic = d.atom[a.i].aromatic;
      const fits = ([el, nh, q, arom, want]) => el === a.el && nh === h && q === a.q && arom === aromatic
        && (want.s || 0) === bonds.s && (want.d || 0) === bonds.d && (want.t || 0) === bonds.t && (want.a || 0) === bonds.a;
      // The table has its own row for an N in a three-membered ring. Where it has none, as for S, the ordinary row holds.
      const row = (ring3 && TPSA_TABLE.find((r) => fits(r) && r[4].ring3)) || TPSA_TABLE.find((r) => fits(r) && !r[4].ring3);
      if (!row) { missing.push(`${EL[a.el].sym}${h ? `H${h > 1 ? SUBS[h] : ''}` : ''}${a.q ? (a.q > 0 ? '⁺' : '⁻') : ''} with ${bondWords(bonds)}`); continue; }
      area = row[5];
    }
    if (a.el === 7 || a.el === 8) { total += area; atoms.push(a); } else sulfur += area;
  }
  return { total: round(total, 2), atoms, sulfur: round(sulfur, 2), withSP: round(total + sulfur, 2), missing };
}

const bondWords = (b) => [[b.s, 'single'], [b.d, 'double'], [b.t, 'triple'], [b.a, 'aromatic']].filter(([n]) => n).map(([n, word]) => `${n} ${word}`).join(' and ') || 'no bond to a heavy atom';
const SUBS = '₀₁₂₃₄₅₆₇₈₉';

// ---- the estimated LogP (Wildman and Crippen, J. Chem. Inf. Comput. Sci. 1999, 39, 868)

/** What each atom type adds to log P. The names are those of the paper. */
const LOGP = {
  C1: 0.1441, C2: 0, C3: -0.2035, C4: -0.2051, C5: -0.2783, C6: 0.1551, C7: 0.0017, C8: 0.08452, C9: -0.1444,
  C10: -0.0516, C11: 0.1193, C12: -0.0967, C14: 0, C15: 0.245, C16: 0.198, C17: 0, C18: 0.1581, C19: 0.2955,
  C20: 0.2713, C21: 0.136, C22: 0.4619, C23: 0.5437, C24: 0.1893, C25: -0.8186, C26: 0.264, CS: 0.08129,
  H1: 0.123, H2: -0.2677, H3: 0.2142, H4: 0.298, HS: 0.1125,
  N1: -1.019, N2: -0.7096, N3: -1.027, N4: -0.5188, N5: 0.08387, N6: 0.1836, N7: -0.3187, N8: -0.4458,
  N9: 0.01508, N10: -1.95, N11: -0.3239, N12: -1.119, N13: -0.3396, N14: 0.2887, NS: -0.4806,
  O1: 0.1552, O2: -0.2893, O3: -0.0684, O4: -0.4195, O5: 0.0335, O6: -0.3339, O7: -1.189, O8: 0.1788,
  O9: -0.1526, O10: 0.1129, O11: 0.4833, O12: -1.326, OS: -0.1188,
  F: 0.4202, Cl: 0.6895, Br: 0.8456, I: 0.8857, Hal: -2.996, P: 0.8612, S1: 0.6482, S2: -0.0024, S3: 0.6237,
};

/** Which type of the paper an atom is. The types are tried as the paper has them: the first that fits wins. */
export function logPType(mol, a) {
  const d = perceive(mol), info = d.atom[a.i], near = neighbours(a), hs = hydrogens(a).length;
  const aromaticNear = near.filter((x) => d.atom[x.i].aromatic);
  const multiple = a.bonds.filter((b) => other(b, a).el !== 1);
  const highest = Math.max(0, ...multiple.map((b) => (d.bond.get(b).aromatic ? 1 : b.order)));
  if (a.el === 1) {
    const to = near[0];
    if (!to) return 'HS';
    if (to.el === 6 || to.el === 1) return 'H1';
    if (to.el === 8) {
      const on = neighbours(to).filter((x) => x !== a);
      if (on.some((x) => x.el === 7)) return 'H3';                            // [#1]O[#7]
      const enol = (x) => x.el === 6 && neighbours(x).some((y) => orderTo(x, y) === 2 && [6, 7, 8, 16].includes(y.el));
      if (on.some(enol) || on.some((x) => x.el === 8 || x.el === 16)) return 'H4';    // [#1]OC=[#6,#7,O,S], [#1]O[O,S]
      return 'H2';
    }
    if (to.el === 7) return 'H3';                                             // [#1][#7]
    return 'H2';                                                              // [#1][!C;!N;!O]
  }
  if (a.el === 6) {
    if (info.aromatic) {
      if (hs) return 'C18';
      const out = near.filter((x) => !d.atom[x.i].aromatic || !d.bond.get(a.bonds.find((b) => other(b, a) === x)).aromatic);
      const x = out[0];
      if (!x) return 'C19';
      if (orderTo(a, x) > 1) return 'C25';
      if (d.atom[x.i].aromatic) return 'C20';
      return { 6: 'C21', 7: 'C22', 8: 'C23', 16: 'C24', 9: 'C14', 17: 'C15', 35: 'C16', 53: 'C17' }[x.el] || 'CS';
    }
    if (highest <= 1 && a.bonds.length - hs <= 4) {         // sp³, methane included
      if (near.some((x) => HETERO.includes(x.el) && !d.atom[x.i].aromatic)) return heavyNeighbours(a).length >= 3 ? 'C4' : 'C3';
      if (aromaticNear.length) return hs >= 3 ? (aromaticNear.some(carbon) ? 'C8' : 'C9') : hs === 2 ? 'C10' : hs === 1 ? 'C11' : 'C12';
      if (near.every((x) => x.el === 6 || x.el === 1)) return heavyNeighbours(a).length >= 3 ? 'C2' : 'C1';
      return 'CS';
    }
    if (highest === 3) return 'C7';
    if (highest === 2) {
      const to = multiple.filter((b) => b.order === 2).map((b) => other(b, a));
      if (to.some((x) => x.el !== 6)) return 'C5';
      return aromaticNear.length ? 'C26' : 'C6';
    }
    return 'CS';
  }
  if (a.el === 7) {
    if (info.aromatic) return a.q > 0 ? 'N12' : 'N11';
    if (a.q) {
      if (a.q > 0 && hs) return 'N10';                                        // [NH3,NH2,NH;+]
      if (a.q < 0) return 'N14';                                              // [N;-,-2,-3]
      const double = near.filter((x) => orderTo(a, x) === 2), heavy = heavyNeighbours(a).length;
      if (heavy === 4 && !double.length) return 'N13';                        // [NH0;+](A)(A)(A)A
      if (double.length === 1 && heavy === 3) return 'N13';                   // [NH0;+](=A)(A)A, the nitro N
      if (double.length === 2 && double.some((x) => x.el === 6) && double.some((x) => x.el === 7)) return 'N13';  // (=[#6])=[#7]
      if (highest === 3) return 'N14';                                        // [N;+]#[A;!#1]
      if (double.length === 2 && double.every((x) => x.el === 7)) return 'N14';   // the middle N of an azide
      return 'NS';
    }
    if (highest === 3) return 'N9';
    if (highest === 2) return hs ? 'N5' : 'N6';
    const aryl = aromaticNear.length > 0;
    if (hs >= 2) return aryl ? 'N3' : 'N1';
    if (hs === 1) return aryl ? 'N4' : 'N2';
    return aryl ? 'N8' : 'N7';
  }
  if (a.el === 8) {
    if (info.aromatic) return 'O1';                                           // [o]
    if (hs) return 'O2';                                                      // [OH,OH2]
    const to = near.find((x) => orderTo(a, x) === 2);
    if (!to) {
      if (a.q >= 0) return heavyNeighbours(a).length >= 2 ? (aromaticNear.length ? 'O4' : 'O3') : 'OS';   // an ether has two
      if (onCarbonyl(a)) return 'O12';                                        // [O-]C(=O)
      const only = near[0];
      if (!only) return 'OS';
      if (only.el === 7) return 'O5';                                         // [OX1;-][#7], the nitro O⁻
      if (only.el === 16) return 'O6';                                        // [OX1;-][#16]
      return 'O7';                                                            // [OX1;-][!#1;!N;!S]
    }
    if (to.el === 7 || to.el === 8) return 'O5';                              // [O]=[#7,#8]
    if (to.el === 16) return a.q || to.q ? 'OS' : 'O6';                       // [O;-0]=[#16;-0]
    if (to.el !== 6) return 'OS';                                             // O=P falls through to [#8]
    if (d.atom[to.i].aromatic) return 'O8';                                   // [O]=c
    const on = neighbours(to).filter((x) => x !== a && x.el !== 1), ch = hydrogens(to).length > 0;
    const soft = (x) => x.el === 6 && !d.atom[x.i].aromatic, aryl = (x) => d.atom[x.i].aromatic;
    const pair = (one, two) => on.some((x) => one(x) && on.some((y) => y !== x && two(y)));
    const heavy2 = (x) => !aryl(x);
    if (ch && on.some(soft)) return 'O9';                                     // [O]=[CH]C
    if (pair(soft, heavy2)) return 'O9';                                      // [O]=C(C)([A;!#1])
    if (ch && on.some((x) => (x.el === 7 || x.el === 8) && !aryl(x))) return 'O9';   // [O]=[CH][N,O], the N aliphatic
    if (!on.length) return 'O9';                                              // [O]=[CH2]
    if (on.length === 1 && on[0].el === 8 && orderTo(to, on[0]) === 2) return 'O9';  // [O]=[CX2]=O, carbon dioxide
    if (ch && on.some((x) => x.el === 6 && aryl(x))) return 'O10';            // [O]=[CH]c
    if (pair((x) => x.el === 6, aryl)) return 'O10';                          // [O]=C([C,c])[a;!#1]
    if (pair((x) => x.el === 6 && aryl(x), heavy2)) return 'O10';             // [O]=C(c)[A;!#1]
    if (pair((x) => x.el !== 6, (x) => x.el !== 6)) return 'O11';             // [O]=C([!#1;!#6])[!#1;!#6]
    return 'OS';
  }
  if (a.el === 16) {
    if (info.aromatic) return 'S3';                                           // [s;a]
    return a.q || near.some((x) => orderTo(a, x) === 2 && [7, 8, 15, 16].includes(x.el)) ? 'S2' : 'S1';
  }
  if (a.el === 15) return 'P';
  if ([9, 17, 35, 53].includes(a.el)) return a.q ? 'Hal' : EL[a.el].sym;     // [#9,#17,#35,#53;-] and [#53;+]
  return null;
}

/** The estimated LogP by atom contributions: { value, types: Map atom → the name of its type, missing: [elements with no
 *  contribution in the paper…] }. The error of the method itself is about 0.7 log units, more for acids and large molecules. */
export function logP(mol) {
  const types = new Map(), missing = new Set();
  let value = 0;
  for (const a of mol.atoms) {
    const type = logPType(mol, a);
    if (!type || LOGP[type] === undefined) { missing.add(EL[a.el].name); continue; }
    types.set(a, type);
    value += LOGP[type];
  }
  return { value: round(value, 2), types, missing: [...missing] };
}

// ---- bonds that can turn, and how saturated the carbons are

/** The rotatable bonds: single bonds outside rings between two heavy atoms that each carry another heavy atom, and that
 *  are not part of a triple bond. The C–N of an amide is left out, as PubChem and RDKit leave it out: the bond has a
 *  double-bond character of its own and does not turn freely. { count, bonds: [bond…], atoms, amides: how many were
 *  left out for that reason }. */
export function rotatableBonds(mol) {
  const d = perceive(mol), bonds = [], atoms = new Set();
  let amides = 0;
  for (const b of mol.bonds) {
    if (b.order !== 1 || d.bond.get(b).ring) continue;
    const { a, b: z } = b;
    if (!heavy(a) || !heavy(z)) continue;
    if (heavyNeighbours(a).length < 2 || heavyNeighbours(z).length < 2) continue;
    if ([a, z].some((x) => x.bonds.some((o) => o.order === 3))) continue;
    const n = a.el === 7 ? a : z.el === 7 ? z : null, c = n && other(b, n);
    if (n && c && carbon(c) && neighbours(c).some(isOxo)) { amides++; continue; }   // an amide C–N: left out
    bonds.push(b);
    atoms.add(a); atoms.add(z);
  }
  return { count: bonds.length, bonds, atoms: [...atoms], amides };
}

/** The share of carbons with four single bonds: { value, sp3, carbons }. Null value when there is no carbon. */
export function fractionCsp3(mol) {
  const d = perceive(mol), cs = mol.atoms.filter(carbon);
  const sp3 = cs.filter((a) => !d.atom[a.i].aromatic && a.bonds.every((b) => b.order === 1) && a.bonds.length === 4).length;
  return { value: cs.length ? round(sp3 / cs.length, 3) : null, sp3, carbons: cs.length };
}

// ---- the profile, Lipinski and Veber

const round = (x, places) => +x.toFixed(places);

/** Why there is no profile, or ''. */
export function drugNone(mol) {
  if (!mol.atoms.length) return 'There is nothing on the table.';
  if (mol.pieces().length > 1) return 'These are several molecules or ions. The rules are for one molecule at a time: open one to see its profile.';
  return '';
}

/** The whole profile of the molecule on the table:
 *    mass, logp, tpsa, rotatable, fsp3, donors, acceptors
 *    lipinski  { rules: [{ name, value, limit, ok }…], violations, pass }
 *    veber     { rules: […], pass }
 *    marks     [{ key, name, says, atoms, bonds }…] what can be lit in 3D
 *    axes      the six axes of the radar: [{ key, name, value, text, from, to, low, high, at }…]
 *  Kept with the bonds: nothing here depends on the shape. */
export function drugProfile(mol) {
  const d = perceive(mol);
  if (d.drug) return d.drug;
  const polar = tpsa(mol), lp = logP(mol), rot = rotatableBonds(mol), sat = fractionCsp3(mol);
  const mass = molarMass(mol), hb = hBondCounts(mol);
  const rule = (name, value, limit, ok, text) => ({ name, value, limit, ok, text: text || String(value) });
  const lipinski = {
    rules: [
      rule('Molar mass', round(mass, 1), '≤ 500', mass <= 500, `${mass.toFixed(1)} g/mol`),
      rule('LogP', lp.value, '≤ 5', lp.value <= 5, lp.value.toFixed(2)),
      rule('H-bond donors', hb.donors, '≤ 5', hb.donors <= 5),
      rule('H-bond acceptors', hb.acceptors, '≤ 10', hb.acceptors <= 10),
    ],
  };
  lipinski.violations = lipinski.rules.filter((r) => !r.ok).length;
  lipinski.pass = lipinski.violations <= 1;
  const veber = {
    rules: [
      rule('Polar surface', polar.total, '≤ 140 Å²', polar.total <= 140, `${polar.total.toFixed(1)} Å²`),
      rule('Rotatable bonds', rot.count, '≤ 10', rot.count <= 10),
    ],
  };
  veber.violations = veber.rules.filter((r) => !r.ok).length;
  veber.pass = !veber.violations;
  const { gives, takes } = hbondAtoms(mol);
  const marks = [
    { key: 'tpsa', name: 'Polar surface', says: `${polar.total.toFixed(1)} Å² from ${plural(polar.atoms.length, 'nitrogen and oxygen atom')}${polar.sulfur ? `, or ${polar.withSP.toFixed(1)} Å² counting S and P` : ''}`, atoms: polar.atoms, bonds: [] },
    { key: 'rot', name: 'Rotatable bonds', says: rot.count ? `${plural(rot.count, 'single bond')} outside rings turn${rot.amides ? `; ${plural(rot.amides, 'amide C–N')} does not` : ''}` : 'No bond outside a ring can turn here', atoms: rot.atoms, bonds: rot.bonds },
    { key: 'hbd', name: 'H-bond donors', says: `${plural(hb.donors, 'hydrogen')} on N, O or F`, atoms: gives.flatMap((h) => [h, ...neighbours(h)]), bonds: gives.flatMap((h) => h.bonds) },
    { key: 'hba', name: 'H-bond acceptors', says: `${plural(hb.acceptors, 'N, O or F atom')} with a free lone pair`, atoms: takes, bonds: [] },
  ].filter((m) => m.atoms.length);
  const axes = [
    axis('size', 'Size', mass, 150, 500, 0, 900, `${mass.toFixed(0)} g/mol`),
    axis('lipo', 'Lipophilicity', lp.value, -0.7, 5, -3, 8, `LogP ${lp.value.toFixed(2)}`),
    axis('polar', 'Polarity', polar.total, 20, 130, 0, 220, `TPSA ${polar.total.toFixed(0)} Å²`),
    axis('satu', 'Saturation', sat.value == null ? 0 : sat.value, 0.25, 1, 0, 1, sat.value == null ? 'no carbon' : `Fsp³ ${sat.value.toFixed(2)}`),
    axis('flex', 'Flexibility', rot.count, 0, 9, 0, 16, plural(rot.count, 'rotatable bond')),
    axis('hbond', 'H-bonding', hb.donors + hb.acceptors, 0, 12, 0, 20, `${hb.donors} donors, ${hb.acceptors} acceptors`),
  ];
  return (d.drug = {
    mass: round(mass, 3), logp: lp.value, logpMissing: lp.missing, tpsa: polar, rotatable: rot, fsp3: sat,
    donors: hb.donors, acceptors: hb.acceptors, lipinski, veber, marks, axes,
  });
}

const plural = (n, word) => `${n} ${word}${n === 1 ? '' : 's'}`;

/** One axis of the radar: where the value lies between `from` and `to` (the favourable range) on a scale from `low` to `high`. */
function axis(key, name, value, from, to, low, high, text) {
  const at = (v) => Math.max(0, Math.min(1, (v - low) / (high - low)));
  return { key, name, value, text, from, to, low, high, at: at(value), band: [at(from), at(to)], ok: value >= from && value <= to };
}

/** The H that can give a hydrogen bond and the atoms that can take one, as src/chem.js counts them. */
function hbondAtoms(mol) {
  const can = (a) => a.el === 7 || a.el === 8 || a.el === 9;
  const d = perceive(mol);
  hBondCounts(mol);                               // fills d.bonders
  const { gives, takes } = d.bonders || { gives: [], takes: [] };
  return { gives: gives.filter((h) => can(neighbours(h)[0])), takes };
}

/** What is worth saying about the numbers of this molecule, in sentences. */
export function drugNotes(mol) {
  const out = [], p = drugProfile(mol), d = perceive(mol);
  if (p.tpsa.missing.length) out.push(`Ertl's table has no area for ${p.tpsa.missing.join(', ')}: ${p.tpsa.missing.length === 1 ? 'that atom is' : 'those atoms are'} not counted.`);
  if (p.logpMissing.length) out.push(`Wildman and Crippen give no contribution for ${p.logpMissing.join(', ')}, so the LogP is low by what ${p.logpMissing.length === 1 ? 'that element' : 'those elements'} would add.`);
  if (mol.atoms.reduce((n, a) => n + (a.q || 0), 0) !== 0 && mol.pieces().length === 1) out.push('This is an ion: both rules were set on neutral molecules, and a charge changes how a molecule crosses a membrane.');
  if (!mol.atoms.some(carbon)) out.push('This is not an organic molecule, and the rules were set on drug candidates.');
  if (p.rotatable.amides) out.push(`${plural(p.rotatable.amides, 'amide C–N')} ${p.rotatable.amides === 1 ? 'is' : 'are'} left out of the bonds that turn, as PubChem leaves ${p.rotatable.amides === 1 ? 'it' : 'them'} out: the bond has a double-bond character of its own.`);
  if (d.rings.some((r) => r.aromatic && r.atoms.some((a) => neighbours(a).some(isOxo)))) out.push('A ring with a C=O in it (caffeine, uracil) is taken as aromatic here, which can put its TPSA a few Å² above the published value.');
  return out.join(' ');
}

// ---- the bioavailability radar

const INK = {
  paper: { line: '#111111', soft: '#5b6270', grid: '#dddddd', zone: '#2f9e7a', shape: '#5a48d6', over: '#c0392b' },
  page: { line: 'var(--ink)', soft: 'var(--soft)', grid: 'var(--line)', zone: 'var(--dipole)', shape: 'var(--accent)', over: 'var(--over)' },
};

/** Where each axis points and how far, for a drawing `width` × `height`. `room`: what is kept outside the ring for the
 *  labels, which stand `LABEL` beyond it: a drawing with two lines of label needs more. */
const LABEL = 12;
export function layRadar(axes, { width = 960, height = 420, top = 0, room = 24 } = {}) {
  const cx = width / 2, cy = top + (height - top) / 2;
  const radius = Math.max(20, Math.min((height - top) / 2 - LABEL - room, width / 2 - 74));
  const at = (k, r) => {
    const angle = -Math.PI / 2 + (2 * Math.PI * k) / Math.max(1, axes.length);
    return [cx + Math.cos(angle) * radius * r, cy + Math.sin(angle) * radius * r];
  };
  /** Where axis k lies at a share r of the way out; `out` instead puts it that many pixels beyond the ring. */
  const point = (k, r, out = 0) => (out ? at(k, (radius + out) / radius) : at(k, r));
  /** The corners of the sector around axis k, out to `out` pixels beyond the ring: a tap zone the whole axis answers to. */
  const sector = (k, out = LABEL + 8) => {
    const step = (2 * Math.PI) / Math.max(1, axes.length), far = radius + out;
    const angle = -Math.PI / 2 + step * k;
    return [[cx, cy], ...[-0.5, 0, 0.5].map((h) => [cx + Math.cos(angle + step * h) * far, cy + Math.sin(angle + step * h) * far])];
  };
  return { cx, cy, radius, point, sector };
}

/** The mark in 3D that an axis of the radar stands for, where there is one: tapping the axis lights those atoms. */
export const AXIS_MARK = { polar: ['tpsa'], flex: ['rot'], hbond: ['hbd', 'hba'] };

/** The mark an axis of the radar lights in 3D, or null: the first of AXIS_MARK that this molecule has. */
export function axisMark(profile, key) {
  return (AXIS_MARK[key] || []).find((m) => (profile.marks || []).some((x) => x.key === m)) || null;
}

const path = (points) => `M${points.map(([x, y]) => `${n1(x)} ${n1(y)}`).join('L')}Z`;

/** The bioavailability radar: six axes, the favourable zone shaded, and the molecule's own shape on top.
 *  `page`: small, in the colours of the page, with a tap area for each axis. Otherwise a file on white, with the numbers listed. */
export function drugSvg(profile, { title = '', page = false, width = 960, height = page ? 200 : 460, on = null, notes = '' } = {}) {
  const { axes, lipinski, veber } = profile;
  const hue = INK[page ? 'page' : 'paper'], small = page ? 10 : 13;
  const what = 'estimated drug-likeness profile', name = `${title ? `${title}: ` : ''}${what}`;
  const head = page ? 0 : 84;
  const lay = layRadar(axes, { width, height: page ? height : head + 360, top: head, room: page ? 12 : 34 });
  const { point } = lay;
  const text = (tx, ty, words, more = '') => `<text x="${n1(tx)}" y="${n1(ty)}"${more}>${esc(words)}</text>`;
  const font = `font-family="Arial, Helvetica, sans-serif" font-size="${small}"`;
  const rings = [0.25, 0.5, 0.75, 1].map((r) => `<path d="${path(axes.map((a, k) => point(k, r)))}" fill="none" stroke="${hue.grid}" stroke-width="1"/>`).join('');
  const spokes = `<path d="${axes.map((a, k) => { const [x, y] = point(k, 1); return `M${n1(lay.cx)} ${n1(lay.cy)}L${n1(x)} ${n1(y)}`; }).join('')}" fill="none" stroke="${hue.grid}" stroke-width="1"/>`;
  const zone = `<path d="${path(axes.map((a, k) => point(k, a.band[1])))}${path(axes.map((a, k) => point(k, a.band[0])).reverse())}" fill="${hue.zone}" fill-rule="evenodd" opacity="0.16"/>
<path d="${path(axes.map((a, k) => point(k, a.band[1])))}" fill="none" stroke="${hue.zone}" stroke-width="1" stroke-dasharray="3 3"/>`;
  const shape = `<path class="curve" d="${path(axes.map((a, k) => point(k, a.at)))}" fill="${hue.shape}" fill-opacity="0.22" stroke="${hue.shape}" stroke-width="${page ? 1.8 : 2}" stroke-linejoin="round"/>`;
  const dots = axes.map((a, k) => { const [x, y] = point(k, a.at), lit = on && axisMark(profile, a.key) === on; return `<circle cx="${n1(x)}" cy="${n1(y)}" r="${lit ? 4.5 : 2.8}" fill="${hue.shape}"/>`; }).join('');
  const labels = axes.map((a, k) => {
    const [x, y] = point(k, 0, LABEL), mid = Math.abs(x - lay.cx) < 2;
    const anchor = mid ? 'middle' : x > lay.cx ? 'start' : 'end';
    return text(x, y + (y < lay.cy ? -1 : 8), a.name, ` text-anchor="${anchor}" fill="${a.ok ? hue.soft : hue.over}"`);
  }).join('');
  const open = (h, inner) => `<svg xmlns="http://www.w3.org/2000/svg" width="${n1(width)}" height="${n1(h)}" viewBox="0 0 ${n1(width)} ${n1(h)}" role="img"${page ? ` aria-label="${esc(name)}"` : ''}>${inner}
</svg>
`;
  if (page) {
    // only the three axes that have atoms to light in 3D can be tapped; the others say what they are
    const zones = axes.map((a, k) => {
      const mark = axisMark(profile, a.key);
      // the whole sector answers, not a dot: the label, the corner of the ring and the molecule's own point are all in it
      const [lx, ly] = point(k, 0, LABEL), w = widthOf(a.name, small) + 12, mid = Math.abs(lx - lay.cx) < 2;
      const left = mid ? lx - w / 2 : lx > lay.cx ? lx - 6 : lx - w + 6, base = ly + (ly < lay.cy ? -1 : 8);
      const at = `<path d="${path(lay.sector(k))}" fill="transparent"/>`
        + `<rect x="${n1(left)}" y="${n1(base - small - 4)}" width="${n1(w)}" height="${n1(small + 10)}" fill="transparent"/>`;
      return `<g${mark ? ` class="band" data-act="drug" data-key="${esc(mark)}"` : ''}><title>${esc(`${a.name}: ${a.text}`)}</title>${at}</g>`;
    }).join('');
    return open(height, `
${rings}${spokes}
${zone}
${shape}${dots}
<g ${font}>${labels}</g>
${zones}`);
  }
  const wrap = (words, size, space = width - 60) => { const out = ['']; for (const w of words.split(' ')) { const now = out[out.length - 1]; if (now && widthOf(`${now} ${w}`, size) > space) out.push(`   ${w}`); else out[out.length - 1] = now ? `${now} ${w}` : w; } return out; };
  const rows = [...lipinski.rules, ...veber.rules].map((r) => `${r.name}: ${r.text} (${r.limit}) ${r.ok ? 'ok' : 'over the limit'}`);
  const says = [`Lipinski's Rule of 5: ${lipinski.violations ? `${plural(lipinski.violations, 'violation')}` : 'no violation'}`, `Veber: ${veber.pass ? 'both rules met' : `${plural(veber.violations, 'rule')} not met`}`,
    `Fraction Csp³ ${profile.fsp3.value == null ? '—' : profile.fsp3.value.toFixed(2)}`];
  const foot = [...(notes ? wrap(notes, 12) : []), ...wrap('Drawn by Vesper. LogP is estimated by the atom contributions of Wildman and Crippen, the polar surface area by Ertl\'s table; neither is measured. The shaded zone is the range that oral drugs usually fall in.', 12)];
  const list = head + 360 + 10, tall = list + (rows.length + says.length) * 19 + foot.length * 17 + 20;
  return open(tall, `
<title>${esc(name)}</title>
<rect width="${n1(width)}" height="${n1(tall)}" fill="#ffffff"/>
${rings}${spokes}
${zone}
${shape}${dots}
<g fill="${hue.line}" ${font}>
${text(30, 26, heading(title, what, width - 60, 17), ' font-size="17"')}
${text(30, 50, `${profile.mass.toFixed(2)} g/mol · LogP ${profile.logp.toFixed(2)} · TPSA ${profile.tpsa.total.toFixed(1)} Å² · ${plural(profile.rotatable.count, 'rotatable bond')}`, ' font-size="13" fill="' + hue.soft + '"')}
${labels}
${axes.map((a, k) => { const [x, y] = point(k, 0, LABEL); return text(x, y + (y < lay.cy ? 13 : 22), a.text, ` text-anchor="${Math.abs(x - lay.cx) < 2 ? 'middle' : x > lay.cx ? 'start' : 'end'}" font-size="11" fill="${hue.soft}"`); }).join('\n')}
${says.map((r, k) => text(30, list + k * 19, r, ' class="says"')).join('\n')}
${rows.map((r, k) => text(30, list + (says.length + k) * 19, r, ' class="row"')).join('\n')}
${foot.map((words, k) => text(30, tall - 12 - 17 * (foot.length - 1 - k), words, ` class="foot" font-size="12" fill="${hue.soft}"`)).join('\n')}
</g>`);
}

/** The title, cut to the room there is. */
function heading(title, what, room, size) {
  if (!title) return what[0].toUpperCase() + what.slice(1);
  const letters = [...title];
  if (letters.length < 300 && widthOf(`${title}: ${what}`, size) <= room) return `${title}: ${what}`;
  while (letters.length && widthOf(`${letters.join('')}…: ${what}`, size) > room) letters.pop();
  return `${letters.join('')}…: ${what}`;
}

/** The profile in a line, for the card and the panel. */
export const drugWords = (mol) => {
  const p = drugProfile(mol);
  return `${p.lipinski.violations ? `${plural(p.lipinski.violations, 'Lipinski violation')}` : 'No Lipinski violation'}, ${p.veber.pass ? 'Veber met' : 'Veber not met'}`;
};
