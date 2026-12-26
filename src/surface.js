// A smooth surface around the molecule, a little outside its van der Waals radii, coloured by the electrostatic
// potential there: the sum of charge over distance, from the charges that polarity() in chem.js gives the atoms.
import { EL } from './periodic.js';
import { polarity } from './chem.js';

const OUT = 0.2;          // angstrom outside the van der Waals radius: the surface never cuts a space-filling atom
const TIGHT = 2.6;        // how closely it follows the atoms: lower melts them together more
const REACH = 1 + 7 / TIGHT;      // beyond this many squared radii an atom adds less than 0.001 to the field
const FULL = 0.075;       // e per angstrom at which the colour is three quarters of the way to pure red or blue
const MOST = 1.2e6;       // points in the grid, at most

/** Floats per corner: place, normal, and the potential from -1 (red) through 0 to 1 (blue). */
export const CORNER = 7;

/** How far from an atom of this element the surface lies, at least. */
export const surfaceRadius = (el) => EL[el].vdw + OUT;

/** From -1 to 1. The same for every molecule, so that two of them can be compared; an ion comes near the ends. */
const shade = (v) => Math.tanh(v / FULL * 0.973);

/** How far apart the points of the grid lie: wider in a large molecule, and while the atoms move. */
export function spacing(count, moving = false) {
  const h = 0.25 + 0.25 * Math.min(1, Math.max(0, count - 20) / 230) + 0.2 * Math.min(1, Math.max(0, count - 250) / 750);
  return moving ? h * 1.6 : h;
}

/** { data, index } of the surface as triangles, their front outwards; null when there are no atoms. */
export function surface(mol, { moving = false } = {}) {
  const n = mol.atoms.length;
  if (!n) return null;
  const at = new Float64Array(n * 5);                // x, y, z, 1 / R², charge
  const lo = [Infinity, Infinity, Infinity], hi = [-Infinity, -Infinity, -Infinity], { charges } = polarity(mol);
  mol.atoms.forEach((a, i) => {
    const R = surfaceRadius(a.el);
    at.set([...a.p, 1 / (R * R), charges[i]], i * 5);
    for (let k = 0; k < 3; k++) { lo[k] = Math.min(lo[k], a.p[k] - R * 1.4); hi[k] = Math.max(hi[k], a.p[k] + R * 1.4); }
  });
  let h = spacing(n, moving);
  const size = () => lo.map((x, k) => Math.ceil((hi[k] - x) / h) + 3);
  let [nx, ny, nz] = size();
  while (nx * ny * nz > MOST) { h *= Math.max(1.02, Math.cbrt(nx * ny * nz / MOST)); [nx, ny, nz] = size(); }
  const [ox, oy, oz] = lo.map((x) => x - h), sy = nx, sz = nx * ny;

  // the field on the grid: 1 at the radius of an atom alone, more inside, and the atoms' shares add up
  const field = new Float32Array(nx * ny * nz);
  for (let i = 0; i < n * 5; i += 5) {
    const x = at[i] - ox, y = at[i + 1] - oy, z = at[i + 2] - oz, k = at[i + 3], r2 = REACH / k, r = Math.sqrt(r2);
    for (let c = Math.max(0, Math.ceil((z - r) / h)), cEnd = Math.min(nz - 1, Math.floor((z + r) / h)); c <= cEnd; c++) {
      const dz = c * h - z, ry2 = r2 - dz * dz, ry = Math.sqrt(Math.max(0, ry2));
      for (let b = Math.max(0, Math.ceil((y - ry) / h)), bEnd = Math.min(ny - 1, Math.floor((y + ry) / h)); b <= bEnd; b++) {
        const dy = b * h - y, d2 = dz * dz + dy * dy, rx = Math.sqrt(Math.max(0, r2 - d2)), row = b * sy + c * sz;
        for (let a = Math.max(0, Math.ceil((x - rx) / h)), aEnd = Math.min(nx - 1, Math.floor((x + rx) / h)); a <= aEnd; a++) {
          const dx = a * h - x;
          field[row + a] += Math.exp(TIGHT * (1 - (d2 + dx * dx) * k));
        }
      }
    }
  }

  // one corner in each cell that the surface passes through ("surface nets"), in the middle of where it cuts the cell's edges
  const cell = new Int32Array(field.length).fill(-1), corners = [];
  const STEP = [0, 1, sy, sy + 1, sz, sz + 1, sz + sy, sz + sy + 1];
  const EDGES = [[0, 1], [2, 3], [4, 5], [6, 7], [0, 2], [1, 3], [4, 6], [5, 7], [0, 4], [1, 5], [2, 6], [3, 7]];
  for (let c = 0; c < nz - 1; c++) for (let b = 0; b < ny - 1; b++) for (let a = 0, p = b * sy + c * sz; a < nx - 1; a++, p++) {
    let inside = 0;
    for (let s = 0; s < 8; s++) if (field[p + STEP[s]] >= 1) inside++;
    if (!inside || inside === 8) continue;
    let x = 0, y = 0, z = 0, cuts = 0;
    for (const [s, t] of EDGES) {
      const f = field[p + STEP[s]], g = field[p + STEP[t]];
      if ((f >= 1) === (g >= 1)) continue;
      const u = (1 - f) / (g - f);
      x += (s & 1) + u * ((t & 1) - (s & 1)); y += (s >> 1 & 1) + u * ((t >> 1 & 1) - (s >> 1 & 1)); z += (s >> 2) + u * ((t >> 2) - (s >> 2));
      cuts++;
    }
    cell[p] = corners.length / 3;
    corners.push(ox + (a + x / cuts) * h, oy + (b + y / cuts) * h, oz + (c + z / cuts) * h);
  }

  // and a square of four such corners around each edge of the grid that the surface cuts
  const index = [];
  for (let c = 1; c < nz - 1; c++) for (let b = 1; b < ny - 1; b++) for (let a = 1, p = b * sy + c * sz + 1; a < nx - 1; a++, p++) {
    const inside = field[p] >= 1;
    for (const [e, u, v] of [[1, sy, sz], [sy, sz, 1], [sz, 1, sy]]) {
      if ((field[p + e] >= 1) === inside) continue;
      const q = [cell[p - u - v], cell[p - v], cell[p], cell[p - u]];
      if (inside) index.push(q[0], q[1], q[2], q[0], q[2], q[3]);
      else index.push(q[0], q[2], q[1], q[0], q[3], q[2]);
    }
  }

  // each corner is moved onto the surface itself, so that the grid leaves no trace, and gets its normal and its potential
  const count = corners.length / 3, data = new Float32Array(count * CORNER), rounds = moving ? 1 : 2;
  for (let i = 0; i < count; i++) {
    let x = corners[i * 3], y = corners[i * 3 + 1], z = corners[i * 3 + 2];
    for (let round = 0; ; round++) {
      let f = 1e-12, gx = 0, gy = 0, gz = 0, v = 0;
      for (let j = 0; j < n * 5; j += 5) {
        const dx = x - at[j], dy = y - at[j + 1], dz = z - at[j + 2], d2 = dx * dx + dy * dy + dz * dz, k = at[j + 3];
        if (round === rounds) v += at[j + 4] / Math.sqrt(d2);
        if (d2 * k > REACH) continue;
        const e = Math.exp(TIGHT * (1 - d2 * k)), w = e * k;
        f += e; gx += w * dx; gy += w * dy; gz += w * dz;
      }
      const g = Math.hypot(gx, gy, gz) || 1e-12;
      if (round === rounds) { data.set([x, y, z, gx / g, gy / g, gz / g, shade(v)], i * CORNER); break; }
      const far = Math.max(-h, Math.min(h, f * Math.log(f) / (2 * TIGHT * g)));
      x += gx / g * far; y += gy / g * far; z += gz / g * far;
    }
  }
  return { data, index: new Uint32Array(index), h };
}

/** Keeps the surface of a molecule and makes it anew only when the atoms have moved or changed. */
export class Skin {
  constructor() { this.now = null; this.late = false; this.key = null; this.cost = 0; this.done = 0; }

  /** The surface as the molecule is now. While the atoms move it is coarser, and one that takes long to make is allowed
   *  to lag behind (`late`: ask again soon), so that half of the time is left for everything else. */
  of(mol, moving) {
    const key = [mol.version, moving ? 1 : 0, ...mol.atoms.flatMap((a) => a.p)], old = this.key;
    this.late = false;
    if (old && old.length === key.length && key.every((x, i) => x === old[i] || (i === 1 && x))) return this.now;      // a fine one will do for a coarse
    const t0 = performance.now();
    if (moving && old && old[0] === mol.version && this.cost > 8 && t0 - this.done < this.cost) { this.late = true; return this.now; }
    this.now = surface(mol, { moving });
    this.key = key;
    this.done = performance.now();
    this.cost = this.done - t0;
    return this.now;
  }

  clear() { this.key = this.now = null; this.late = false; }
}
