// A small rule-based force field, in the manner of DREIDING (Mayo, Olafson, Goddard 1990): springs for
// bonds and angles, a cosine term for each rotation about a bond, a term that keeps sp2 atoms flat, and
// Lennard-Jones contacts between atoms three or more bonds apart. Atoms with five or more electron
// domains (PCl5, SF4, XeF4 ...) take their angles from the shape VSEPR gives them, with the small
// distortions that lone pairs are measured to cause.
//
// It is here to give sensible shapes quickly, and energies good for comparing conformers of one
// molecule. There are no charges in it, so no hydrogen bonds. Energies are kcal/mol inside; KJ converts.
import { perceive } from './chem.js';
import { EL, period } from './periodic.js';
import { other } from './molecule.js';

export const KJ = 4.184;
const RAD = Math.PI / 180;

// ---- bond lengths
// Covalent radii for the organic core, by what kind of bond the atom is making.
const R_SINGLE = { 6: { 4: 0.77, 3: 0.735, 2: 0.69 }, 7: { 4: 0.702, 3: 0.70, 2: 0.70 }, 8: 0.66, 16: 1.04, 9: 0.611, 17: 0.997, 35: 1.167, 53: 1.36 };
const R_DOUBLE = { 6: { 3: 0.67, 2: 0.64 }, 7: 0.615, 8: 0.56, 16: 0.94 };
const R_TRIPLE = { 6: 0.602, 7: 0.556, 8: 0.528 };
const R_AROMATIC = { 6: 0.70, 7: 0.65, 8: 0.66, 16: 1.02 };
const C_H = { 4: 1.09, 3: 1.08, 2: 1.06 };

// Measured lengths for pairs where adding radii is off, mostly because the bond is polar. Keys: symbols in ABC order.
const SINGLE = {
  'H-H': 0.74, 'F-H': 0.92, 'Cl-H': 1.27, 'Br-H': 1.41, 'H-I': 1.61, 'H-O': 0.96, 'H-N': 1.01, 'H-S': 1.34, 'H-P': 1.42,
  'H-Si': 1.48, 'B-H': 1.19, 'Be-H': 1.33, 'Al-H': 1.58, 'H-Se': 1.46, 'As-H': 1.52, 'Ge-H': 1.53, 'H-Te': 1.66,
  'H-Sb': 1.71, 'H-Sn': 1.71,
  'B-F': 1.31, 'B-O': 1.37, 'B-Cl': 1.74, 'B-C': 1.57, 'B-N': 1.42, 'B-Br': 1.89, 'B-B': 1.70,
  'C-Si': 1.87, 'C-P': 1.84, 'C-Se': 1.95, 'Al-C': 1.96,
  'F-P': 1.56, 'O-P': 1.60, 'Cl-P': 2.04, 'Br-P': 2.22, 'N-P': 1.68, 'P-P': 2.21, 'P-S': 2.10,
  'F-S': 1.58, 'O-S': 1.60, 'Cl-S': 2.05, 'S-S': 2.05, 'N-S': 1.67, 'Br-S': 2.24,
  'F-Si': 1.56, 'O-Si': 1.63, 'Cl-Si': 2.02, 'N-Si': 1.74, 'Si-Si': 2.34,
  'F-Xe': 1.98, 'F-Kr': 1.88, 'O-Xe': 1.90,
  'Cl-F': 1.65, 'Br-F': 1.76, 'F-I': 1.86, 'Cl-I': 2.32, 'I-I': 2.67, 'Br-Br': 2.28, 'Cl-Cl': 1.99, 'F-F': 1.42,
  'Br-Cl': 2.14, 'Br-I': 2.47, 'Cl-O': 1.70, 'Br-O': 1.80, 'I-O': 1.99,
  'N-O': 1.40, 'N-N': 1.45, 'O-O': 1.47, 'F-N': 1.37, 'F-O': 1.41, 'Cl-N': 1.76,
  'Be-Cl': 1.80, 'Be-F': 1.37, 'Al-Cl': 2.07, 'Al-F': 1.65,
  'As-F': 1.71, 'As-Cl': 2.16, 'F-Se': 1.69, 'F-Te': 1.82, 'F-Sb': 1.88, 'Cl-Sb': 2.33, 'Cl-Sn': 2.31, 'Cl-Ge': 2.11,
};
const DOUBLE = {
  'O-P': 1.48, 'O-S': 1.44, 'C-S': 1.61, 'N-O': 1.21, 'N-N': 1.25, 'O-O': 1.21, 'O-Xe': 1.76, 'Cl-O': 1.42,
  'N-S': 1.52, 'P-S': 1.93, 'O-Se': 1.61, 'C-P': 1.67, 'O-Si': 1.51, 'I-O': 1.80, 'Br-O': 1.60, 'S-S': 1.89, 'N-P': 1.57,
};
const TRIPLE = { 'N-N': 1.10, 'C-P': 1.54, 'N-O': 1.06 };

const pairKey = (a, b) => [EL[a.el].sym, EL[b.el].sym].sort().join('-');
const pick = (table, el, sn) => (typeof table[el] === 'object' ? table[el][Math.min(4, Math.max(2, sn))] ?? table[el][3] : table[el]);
const hasPi = (atom) => atom.bonds.some((b) => b.order > 1);
const hasPiToHetero = (atom) => atom.bonds.some((b) => b.order > 1 && [7, 8, 16].includes(other(b, atom).el));

/** The length a bond would like to have, in angstrom. */
export function idealBondLength(mol, bond) {
  const d = perceive(mol);
  const { a, b, order } = bond;
  const ia = d.atom[a.i], ib = d.atom[b.i];
  const key = pairKey(a, b);
  if (a.el === 1 || b.el === 1) {
    const x = a.el === 1 ? b : a;
    if (x.el === 6) return C_H[Math.min(4, Math.max(2, d.atom[x.i].sn))] ?? 1.09;
    return SINGLE[key] ?? EL[a.el].r1 + EL[b.el].r1;
  }
  if (d.bond.get(bond).aromatic && R_AROMATIC[a.el] && R_AROMATIC[b.el]) return R_AROMATIC[a.el] + R_AROMATIC[b.el] - 0.01;
  const exact = (order === 1 ? SINGLE : order === 2 ? DOUBLE : TRIPLE)[key];
  if (exact) return exact;
  const table = order === 1 ? R_SINGLE : order === 2 ? R_DOUBLE : R_TRIPLE;
  if (table[a.el] && table[b.el]) {
    let r = pick(table, a.el, ia.sn) + pick(table, b.el, ib.sn) - 0.01;
    if (order === 1) {
      // a lone pair shared with the neighbour's pi bond shortens the bond between them: amides, esters, anilines
      for (const [x, ix, y] of [[a, ia, b], [b, ib, a]]) {
        if (ix.conj && (hasPi(y) || d.atom[y.i].aromatic)) r -= hasPiToHetero(y) ? (x.el === 7 ? 0.07 : 0.045) : 0.025;
      }
    }
    return r;
  }
  // anything else: Pyykko's radii for the bond order, or Pauling's shortening of the single bond
  const ea = EL[a.el], eb = EL[b.el];
  if (order === 2 && ea.r2 && eb.r2) return ea.r2 + eb.r2;
  if (order === 3 && ea.r3 && eb.r3) return ea.r3 + eb.r3;
  return (SINGLE[key] ?? ea.r1 + eb.r1) - (order === 2 ? 0.21 : order === 3 ? 0.34 : 0);
}

// ---- angles
const LP1 = { 7: [106.7, 110.5], 15: [93.5, 99], 33: [92, 97], 51: [91.6, 95] };            // [H-X-H, otherwise]
const LP2 = { 8: [104.5, 108.5, 111.5], 16: [92.1, 96.5, 99.5], 34: [91, 95.5, 98], 52: [90.3, 94, 96] };   // by how many heavy partners

/** The angle i-j-k an atom j would like, in degrees, for atoms with up to four electron domains. */
export function idealAngle(mol, i, j, k) {
  const info = perceive(mol).atom[j.i];
  const sn = info.sn, lp = info.lpShape;
  const heavy = (i.el !== 1) + (k.el !== 1);
  if (sn <= 2) return 180;
  if (sn === 3) {
    if (!lp) return 120;
    if (info.conj && info.sigma === 2) return info.inRing ? 110 : heavy === 2 ? 116 : 109;      // esters, phenols, furan
    return 118;
  }
  if (!lp) return 109.471;
  if (lp === 1) { const t = LP1[j.el]; return t ? t[heavy ? 1 : 0] : period(j.el) <= 2 ? 107 : 96; }
  if (lp === 2) { const t = LP2[j.el]; return t ? t[heavy] : period(j.el) <= 2 ? 105 : 94; }
  return 100;
}

// ---- contacts: Lennard-Jones distance of the minimum (angstrom) and depth (kcal/mol), per element
const LJ = {
  1: [3.195, 0.0152], 5: [4.02, 0.095], 6: [3.8983, 0.0951], 7: [3.6621, 0.0774], 8: [3.4046, 0.0957], 9: [3.472, 0.0725],
  13: [4.39, 0.31], 14: [4.27, 0.31], 15: [4.15, 0.32], 16: [4.03, 0.344], 17: [3.9503, 0.2833],
  31: [4.39, 0.4], 32: [4.27, 0.4], 33: [4.15, 0.41], 34: [4.03, 0.43], 35: [3.95, 0.37],
  49: [4.59, 0.55], 50: [4.47, 0.55], 51: [4.35, 0.55], 52: [4.23, 0.57], 53: [4.15, 0.51],
};
const lj = (el) => LJ[el] || [2.2 * EL[el].vdw, 0.2];

const K_BOND = 700, K_ANGLE = 100, K_FLAT = 50, CUTOFF2 = 81;
/** How much room a lone pair and a double bond take, next to a single bond: for placing new atoms. */
export const W_PAIR = 1.45, W_DOUBLE = 1.15;

// ---- shapes with five to seven electron domains: where the bonds point, lone pairs left out.
// The lone pairs take the equatorial places of a trigonal bipyramid and opposite places of an octahedron,
// and push the bonds a little their way: SF4 173 and 102 degrees, ClF3 87.5, BrF5 85.
const polar = (tilt, turn) => [Math.sin(tilt * RAD) * Math.cos(turn * RAD), Math.sin(tilt * RAD) * Math.sin(turn * RAD), Math.cos(tilt * RAD)];
const ring5 = [0, 72, 144, 216, 288].map((t) => polar(90, t));
const TEMPLATES = {
  '5,0': [polar(0, 0), polar(180, 0), polar(90, 0), polar(90, 120), polar(90, 240)],
  '4,1': [polar(3.5, 0), polar(176.5, 0), polar(90, 50.8), polar(90, -50.8)],
  '3,2': [polar(2.5, 0), polar(177.5, 0), polar(90, 0)],
  '2,3': [polar(0, 0), polar(180, 0)],
  '6,0': [polar(0, 0), polar(180, 0), polar(90, 0), polar(90, 90), polar(90, 180), polar(90, 270)],
  '5,1': [polar(0, 0), polar(85, 0), polar(85, 90), polar(85, 180), polar(85, 270)],
  '4,2': [polar(90, 0), polar(90, 90), polar(90, 180), polar(90, 270)],
  '3,3': [polar(90, 0), polar(90, 90), polar(90, 270)],
  '2,4': [polar(0, 0), polar(180, 0)],
  '7,0': [polar(0, 0), polar(180, 0), ...ring5],
  '6,1': [polar(0, 0), polar(180, 0), polar(90, 0), polar(90, 90), polar(90, 180), polar(90, 270)],
  '5,2': ring5,
};

/** For an atom with five or more domains: the angle each pair of its neighbours should make (degrees),
 *  as a function of their places in the list. The neighbours are matched to the places of the shape
 *  so that the angles they make now change the least. */
function shapeAngles(units, key) {
  const places = TEMPLATES[key];
  if (!places || places.length !== units.length) return null;
  const n = units.length;
  const want = places.map((p) => places.map((q) => Math.acos(Math.max(-1, Math.min(1, p[0] * q[0] + p[1] * q[1] + p[2] * q[2])))));
  const have = units.map((p) => units.map((q) => Math.acos(Math.max(-1, Math.min(1, p[0] * q[0] + p[1] * q[1] + p[2] * q[2])))));
  let best = null, low = Infinity;
  const at = [], used = Array(n).fill(false);
  const walk = (k, cost) => {
    if (cost >= low) return;
    if (k === n) { low = cost; best = at.slice(); return; }
    for (let v = 0; v < n; v++) {
      if (used[v]) continue;
      let more = 0;
      for (let j = 0; j < k; j++) more += (have[k][j] - want[v][at[j]]) ** 2;
      used[v] = true; at[k] = v;
      walk(k + 1, cost + more);
      used[v] = false;
    }
  };
  walk(0, 0);
  return (i, j) => want[best[i]][best[j]] / RAD;
}

export class ForceField {
  constructor(mol) {
    this.mol = mol;
    const d = perceive(mol), atoms = mol.atoms, n = atoms.length;
    const B = [], A = [], T = [], F = [], P = [];
    this.n = n;
    this.x = new Float64Array(3 * n);
    this.g = new Float64Array(3 * n);
    this.v = new Float64Array(3 * n);

    for (const bond of mol.bonds) B.push(bond.a.i, bond.b.i, K_BOND * (d.bond.get(bond).aromatic ? 1.5 : bond.order), idealBondLength(mol, bond));

    for (const j of atoms) {
      const info = d.atom[j.i];
      const nb = j.bonds.map((b) => other(b, j));
      let shaped = null;
      if (info.sn >= 5 && info.sigma >= 2) {
        shaped = shapeAngles(nb.map((x) => unit([x.p[0] - j.p[0], x.p[1] - j.p[1], x.p[2] - j.p[2]])), `${info.sigma},${info.lpShape}`);
        if (!shaped) continue;
      }
      for (let p = 0; p < nb.length; p++) {
        for (let q = p + 1; q < nb.length; q++) {
          const t0 = shaped ? shaped(p, q) : idealAngle(mol, nb[p], j, nb[q]);
          const three = d.atom[j.i].rings.some((r) => d.rings[r].atoms.length === 3 && d.rings[r].atoms.includes(nb[p]) && d.rings[r].atoms.includes(nb[q]));
          const k = K_ANGLE * (three ? 0.23 : 1);
          if (t0 > 179) A.push(nb[p].i, j.i, nb[q].i, k, -1, 1);
          else A.push(nb[p].i, j.i, nb[q].i, k / Math.sin(t0 * RAD) ** 2, Math.cos(t0 * RAD), 0);
        }
      }
      if (info.sn === 3 && info.sigma === 3) {
        const r = j.bonds.map((b) => idealBondLength(mol, b));
        F.push(j.i, nb[0].i, nb[1].i, nb[2].i, K_FLAT / (r[0] * r[1] * r[2]) ** 2);
      }
    }

    for (const bond of mol.bonds) {
      const term = torsionType(d, bond);
      if (!term) continue;
      const { a: j, b: k } = bond;
      const ends = [], far = [];
      for (const b of j.bonds) if (b !== bond) ends.push(other(b, j));
      for (const b of k.bonds) if (b !== bond) far.push(other(b, k));
      const count = ends.length * far.length;
      if (!count) continue;
      for (const i of ends) for (const l of far) if (i !== l) T.push(i.i, j.i, k.i, l.i, term[0] / 2 / count, term[1], term[2] * RAD);
    }

    // contacts: every pair of atoms three bonds apart (at half strength) or more. A hydrogen on N, O or F
    // is left out, as DREIDING leaves it: its electron cloud is drawn into the bond.
    const polar = (a) => a.el === 1 && a.bonds.length === 1 && [7, 8, 9].includes(other(a.bonds[0], a).el);
    const steps = atoms.map((a) => {
      const seen = new Map([[a.i, 0]]);
      let edge = [a];
      for (let depth = 1; depth <= 3; depth++) {
        const next = [];
        for (const x of edge) for (const bd of x.bonds) { const y = other(bd, x); if (!seen.has(y.i)) { seen.set(y.i, depth); next.push(y); } }
        edge = next;
      }
      return seen;
    });
    for (let i = 0; i < n; i++) {
      const [ri, di] = lj(atoms[i].el), pi = polar(atoms[i]);
      for (let j = i + 1; j < n; j++) {
        const apart = steps[i].get(j);
        if (apart !== undefined && apart < 3) continue;
        const [rj, dj] = lj(atoms[j].el);
        const depth = pi || polar(atoms[j]) ? 1e-4 : Math.sqrt(di * dj);
        P.push(i, j, (ri + rj) / 2, depth * (apart === 3 ? 0.5 : 1));
      }
    }
    this.B = B; this.A = A; this.T = T; this.F = F; this.P = P;
    this.pins = [];          // { i, t: [x, y, z], k }: springs holding atoms at points (dragging)
    this.twist = null;       // { i, j, k, l, phi, kk }: a spring holding one dihedral (turning a bond)
    this.parts = {};
    this.load();
    this.reset();
  }

  /** Takes the atoms' positions. */
  load() {
    const x = this.x;
    for (const a of this.mol.atoms) { x[3 * a.i] = a.p[0]; x[3 * a.i + 1] = a.p[1]; x[3 * a.i + 2] = a.p[2]; }
  }

  /** Gives the atoms their new positions. */
  sync() {
    const x = this.x;
    for (const a of this.mol.atoms) { a.p[0] = x[3 * a.i]; a.p[1] = x[3 * a.i + 1]; a.p[2] = x[3 * a.i + 2]; }
  }

  reset() {
    this.v.fill(0);
    this.dt = 0.01;
    this.alpha = 0.1;
    this.uphill = 0;
    this.fmax = Infinity;
  }

  /** Energy in kcal/mol at the present positions, and its gradient in this.g. this.parts has the shares. */
  energy() {
    const x = this.x, g = this.g;
    g.fill(0);
    let eb = 0, ea = 0, et = 0, ef = 0, ev = 0, er = 0;

    const B = this.B;
    for (let t = 0; t < B.length; t += 4) {
      const i = 3 * B[t], j = 3 * B[t + 1];
      const dx = x[i] - x[j], dy = x[i + 1] - x[j + 1], dz = x[i + 2] - x[j + 2];
      const r = Math.sqrt(dx * dx + dy * dy + dz * dz) || 1e-9, dr = r - B[t + 3], f = B[t + 2] * dr / r;
      eb += 0.5 * B[t + 2] * dr * dr;
      g[i] += f * dx; g[i + 1] += f * dy; g[i + 2] += f * dz;
      g[j] -= f * dx; g[j + 1] -= f * dy; g[j + 2] -= f * dz;
    }

    const A = this.A;
    for (let t = 0; t < A.length; t += 6) {
      const i = 3 * A[t], j = 3 * A[t + 1], k = 3 * A[t + 2];
      let ax = x[i] - x[j], ay = x[i + 1] - x[j + 1], az = x[i + 2] - x[j + 2];
      let bx = x[k] - x[j], by = x[k + 1] - x[j + 1], bz = x[k + 2] - x[j + 2];
      const la = Math.sqrt(ax * ax + ay * ay + az * az) || 1e-9, lb = Math.sqrt(bx * bx + by * by + bz * bz) || 1e-9;
      ax /= la; ay /= la; az /= la; bx /= lb; by /= lb; bz /= lb;
      const c = ax * bx + ay * by + az * bz;
      let dc;
      if (A[t + 5]) { ea += A[t + 3] * (1 + c); dc = A[t + 3]; }
      else { const u = c - A[t + 4]; ea += 0.5 * A[t + 3] * u * u; dc = A[t + 3] * u; }
      const gix = dc * (bx - c * ax) / la, giy = dc * (by - c * ay) / la, giz = dc * (bz - c * az) / la;
      const gkx = dc * (ax - c * bx) / lb, gky = dc * (ay - c * by) / lb, gkz = dc * (az - c * bz) / lb;
      g[i] += gix; g[i + 1] += giy; g[i + 2] += giz;
      g[k] += gkx; g[k + 1] += gky; g[k + 2] += gkz;
      g[j] -= gix + gkx; g[j + 1] -= giy + gky; g[j + 2] -= giz + gkz;
    }

    const T = this.T;
    for (let t = 0; t < T.length; t += 7) {
      const phi = this.dihedral(T[t], T[t + 1], T[t + 2], T[t + 3]);
      if (phi === null) continue;
      const arg = T[t + 5] * (phi - T[t + 6]);
      et += T[t + 4] * (1 - Math.cos(arg));
      this.pushDihedral(T[t + 4] * T[t + 5] * Math.sin(arg));
    }

    const F = this.F;
    for (let t = 0; t < F.length; t += 5) {
      const c = 3 * F[t], i = 3 * F[t + 1], j = 3 * F[t + 2], k = 3 * F[t + 3];
      const ax = x[i] - x[c], ay = x[i + 1] - x[c + 1], az = x[i + 2] - x[c + 2];
      const bx = x[j] - x[c], by = x[j + 1] - x[c + 1], bz = x[j + 2] - x[c + 2];
      const dx = x[k] - x[c], dy = x[k + 1] - x[c + 1], dz = x[k + 2] - x[c + 2];
      const bdx = by * dz - bz * dy, bdy = bz * dx - bx * dz, bdz = bx * dy - by * dx;      // b x d
      const dax = dy * az - dz * ay, day = dz * ax - dx * az, daz = dx * ay - dy * ax;      // d x a
      const abx = ay * bz - az * by, aby = az * bx - ax * bz, abz = ax * by - ay * bx;      // a x b
      const vol = ax * bdx + ay * bdy + az * bdz, s = F[t + 4] * vol;
      ef += 0.5 * s * vol;
      g[i] += s * bdx; g[i + 1] += s * bdy; g[i + 2] += s * bdz;
      g[j] += s * dax; g[j + 1] += s * day; g[j + 2] += s * daz;
      g[k] += s * abx; g[k + 1] += s * aby; g[k + 2] += s * abz;
      g[c] -= s * (bdx + dax + abx); g[c + 1] -= s * (bdy + day + aby); g[c + 2] -= s * (bdz + daz + abz);
    }

    const P = this.P;
    for (let t = 0; t < P.length; t += 4) {
      const i = 3 * P[t], j = 3 * P[t + 1];
      const dx = x[i] - x[j], dy = x[i + 1] - x[j + 1], dz = x[i + 2] - x[j + 2];
      const r2 = dx * dx + dy * dy + dz * dz;
      if (r2 > CUTOFF2) continue;
      const R = P[t + 2], D0 = P[t + 3], r = Math.sqrt(r2) || 1e-9, rc = 0.6 * R;
      let e, de;          // de: dE/dr
      if (r < rc) {       // very close: carry on in a straight line, so that overlapping atoms part without flying off
        const s6 = (R / rc) ** 6, slope = 12 * D0 / rc * (s6 - s6 * s6);
        e = D0 * (s6 * s6 - 2 * s6) + slope * (r - rc);
        de = slope;
      } else {
        const s6 = (R * R / r2) ** 3;
        e = D0 * (s6 * s6 - 2 * s6);
        de = 12 * D0 / r * (s6 - s6 * s6);
      }
      ev += e;
      const f = de / r;
      g[i] += f * dx; g[i + 1] += f * dy; g[i + 2] += f * dz;
      g[j] -= f * dx; g[j + 1] -= f * dy; g[j + 2] -= f * dz;
    }

    for (const pin of this.pins) {
      const i = 3 * pin.i;
      const dx = x[i] - pin.t[0], dy = x[i + 1] - pin.t[1], dz = x[i + 2] - pin.t[2];
      er += 0.5 * pin.k * (dx * dx + dy * dy + dz * dz);
      g[i] += pin.k * dx; g[i + 1] += pin.k * dy; g[i + 2] += pin.k * dz;
    }
    if (this.twist) {
      const w = this.twist, phi = this.dihedral(w.i, w.j, w.k, w.l);
      if (phi !== null) {
        let diff = phi - w.phi;
        diff -= 2 * Math.PI * Math.round(diff / (2 * Math.PI));
        er += 0.5 * w.kk * diff * diff;
        this.pushDihedral(w.kk * diff);
      }
    }

    this.parts = { bonds: eb, angles: ea, torsions: et + ef, contacts: ev, held: er };
    return eb + ea + et + ef + ev + er;
  }

  /** The dihedral i-j-k-l (radians); what pushDihedral needs is kept for the call that follows. */
  dihedral(i, j, k, l) {
    const x = this.x, w = this._w || (this._w = { A: [0, 0, 0], B: [0, 0, 0] });
    i *= 3; j *= 3; k *= 3; l *= 3;
    const fx = x[i] - x[j], fy = x[i + 1] - x[j + 1], fz = x[i + 2] - x[j + 2];
    const gx = x[j] - x[k], gy = x[j + 1] - x[k + 1], gz = x[j + 2] - x[k + 2];
    const hx = x[l] - x[k], hy = x[l + 1] - x[k + 1], hz = x[l + 2] - x[k + 2];
    const ax = fy * gz - fz * gy, ay = fz * gx - fx * gz, az = fx * gy - fy * gx;      // A = F x G
    const bx = hy * gz - hz * gy, by = hz * gx - hx * gz, bz = hx * gy - hy * gx;      // B = H x G
    const a2 = ax * ax + ay * ay + az * az, b2 = bx * bx + by * by + bz * bz, gl = Math.sqrt(gx * gx + gy * gy + gz * gz);
    if (a2 < 1e-8 || b2 < 1e-8 || gl < 1e-6) return null;
    w.i = i; w.j = j; w.k = k; w.l = l;
    w.A[0] = ax; w.A[1] = ay; w.A[2] = az; w.B[0] = bx; w.B[1] = by; w.B[2] = bz;
    w.a2 = a2; w.b2 = b2; w.gl = gl;
    w.fg = fx * gx + fy * gy + fz * gz;
    w.hg = hx * gx + hy * gy + hz * gz;
    return Math.atan2(-gl * (fx * bx + fy * by + fz * bz), ax * bx + ay * by + az * bz);
  }

  /** Adds dE/dphi times the gradient of the last dihedral to this.g (Blondel and Karplus 1996). */
  pushDihedral(dE) {
    const w = this._w, g = this.g, { A, B, a2, b2, gl, fg, hg } = w;
    const ci = -gl / a2, cl = gl / b2, sa = fg / (a2 * gl), sb = hg / (b2 * gl);
    for (let c = 0; c < 3; c++) {
      const di = ci * A[c], dl = cl * B[c], mid = sa * A[c] - sb * B[c];
      g[w.i + c] += dE * di;
      g[w.l + c] += dE * dl;
      g[w.j + c] += dE * (-di + mid);
      g[w.k + c] += dE * (-dl - mid);
    }
  }

  /** Some steps downhill (FIRE: Bitzek et al. 2006). Returns the energy before the last step. */
  step(count = 1) {
    const x = this.x, g = this.g, v = this.v, m = x.length;
    let e = 0;
    for (let s = 0; s < count; s++) {
      e = this.energy();
      let power = 0, vv = 0, gg = 0, fmax = 0;
      for (let i = 0; i < m; i++) { power -= g[i] * v[i]; vv += v[i] * v[i]; gg += g[i] * g[i]; }
      for (let i = 0; i < m; i += 3) fmax = Math.max(fmax, g[i] * g[i] + g[i + 1] * g[i + 1] + g[i + 2] * g[i + 2]);
      this.fmax = Math.sqrt(fmax);
      if (power > 0) {
        const mix = this.alpha * Math.sqrt(vv / (gg || 1));
        for (let i = 0; i < m; i++) v[i] = (1 - this.alpha) * v[i] - mix * g[i];
        if (++this.uphill > 5) { this.dt = Math.min(this.dt * 1.1, 0.04); this.alpha *= 0.99; }
      } else {
        v.fill(0);
        this.dt *= 0.5;
        this.alpha = 0.1;
        this.uphill = 0;
      }
      let big = 0;
      for (let i = 0; i < m; i++) { v[i] -= this.dt * g[i]; big = Math.max(big, Math.abs(v[i])); }
      const cap = big * this.dt > 0.12 ? 0.12 / (big * this.dt) : 1;      // no atom moves more than about 0.12 A a step
      if (cap < 1) for (let i = 0; i < m; i++) v[i] *= cap;
      for (let i = 0; i < m; i++) x[i] += this.dt * v[i];
    }
    return e;
  }

  get settled() {
    return this.fmax < 0.05;
  }

  /** Goes downhill until nothing pushes any more, or the steps run out. Returns the energy. */
  minimize(maxSteps = 2000) {
    this.reset();
    for (let s = 0; s < maxSteps; s += 20) {
      this.step(20);
      if (this.settled) break;
    }
    return this.energy();
  }
}

/** Which rotation term a bond gets: [barrier kcal/mol, periodicity, phase in degrees], or null. */
function torsionType(d, bond) {
  const ia = d.atom[bond.a.i], ib = d.atom[bond.b.i];
  if (ia.sigma < 2 || ib.sigma < 2 || ia.sn > 4 || ib.sn > 4 || ia.sn < 3 || ib.sn < 3) return null;
  if (d.bond.get(bond).aromatic) return [25, 2, 180];
  if (bond.order === 2) return [45, 2, 180];
  if (bond.order === 3) return null;
  if (ia.sn === 4 && ib.sn === 4) {
    const chalcogen = (el) => el === 8 || el === 16 || el === 34;
    return chalcogen(bond.a.el) && chalcogen(bond.b.el) ? [2, 2, 90] : [2.4, 3, 180];
  }
  if (ia.sn === 3 && ib.sn === 3) {
    // two flat atoms joined by a single bond: stiff when a lone pair is shared across it (amides, esters)
    for (const [x, ix, y] of [[bond.a, ia, bond.b], [bond.b, ib, bond.a]]) {
      if (ix.conj && hasPiToHetero(y)) return [x.el === 7 ? 20 : 10, 2, 180];
    }
    return [5, 2, 180];
  }
  return [1, 6, 0];
}

const unit = (v) => { const l = Math.hypot(v[0], v[1], v[2]) || 1; return [v[0] / l, v[1] / l, v[2] / l]; };

/** New directions around an atom that already has bonds along `fixed` (unit vectors, with weights), one
 *  for each weight in `added`: as far from those and from each other as they can get, which is what
 *  VSEPR asks for. A lone pair weighs more than a bond, so it ends up where there is most room. */
export function spread(fixed, weights, added) {
  const count = added.length;
  if (!count) return [];
  // start from the points of a fixed, even set that are farthest from what is there
  const seeds = [];
  for (let i = 0; i < 40; i++) {
    const y = 1 - (2 * (i + 0.5)) / 40, r = Math.sqrt(1 - y * y), t = i * 2.399963;
    seeds.push([r * Math.cos(t), y, r * Math.sin(t)]);
  }
  const taken = fixed.map((u) => u.slice());
  const free = [];
  for (let k = 0; k < count; k++) {
    let best = seeds[0], score = -Infinity;
    for (const s of seeds) {
      let nearest = Infinity;
      for (const t of taken) nearest = Math.min(nearest, (s[0] - t[0]) ** 2 + (s[1] - t[1]) ** 2 + (s[2] - t[2]) ** 2);
      if (nearest > score) { score = nearest; best = s; }
    }
    free.push(best.slice());
    taken.push(best);
  }
  const all = [...fixed, ...free], w = [...weights, ...added];
  for (let it = 0; it < 300; it++) {
    const rate = 0.05;
    for (let p = fixed.length; p < all.length; p++) {
      const push = [0, 0, 0];
      for (let q = 0; q < all.length; q++) {
        if (q === p) continue;
        const dx = all[p][0] - all[q][0], dy = all[p][1] - all[q][1], dz = all[p][2] - all[q][2];
        const s2 = dx * dx + dy * dy + dz * dz + 1e-4, f = w[p] * w[q] / (s2 * s2 * s2);
        push[0] += f * dx; push[1] += f * dy; push[2] += f * dz;
      }
      const along = push[0] * all[p][0] + push[1] * all[p][1] + push[2] * all[p][2];
      const tx = push[0] - along * all[p][0], ty = push[1] - along * all[p][1], tz = push[2] - along * all[p][2];
      const tl = Math.hypot(tx, ty, tz);
      const stepLen = Math.min(rate * tl, 0.2) / (tl || 1);
      all[p] = unit([all[p][0] + tx * stepLen, all[p][1] + ty * stepLen, all[p][2] + tz * stepLen]);
    }
  }
  return all.slice(fixed.length);
}
