// A smooth surface around the molecule, a little outside its van der Waals radii, coloured by the electrostatic
// potential there: the sum of charge over distance, from the charges that polarity() in chem.js gives the atoms.
import { EL } from './periodic.js';
import { polarity } from './chem.js';

const OUT = 0.2;          // angstrom outside the van der Waals radius: the surface never cuts a space-filling atom
const TIGHT = 2.6;        // how closely it follows the atoms: lower melts them together more
const REACH = 1 + 7 / TIGHT;      // beyond this many squared radii an atom adds less than 0.001 to the field
const FULL = 0.075;       // e per angstrom at which the colour is three quarters of the way to pure red or blue
const EDGES = [[0, 1], [2, 3], [4, 5], [6, 7], [0, 2], [1, 3], [4, 6], [5, 7], [0, 4], [1, 5], [2, 6], [3, 7]];      // of a cell, between its corners

/** Floats per corner: place, normal, and the potential from -1 (red) through 0 to 1 (blue). */
export const CORNER = 7;

/** How far from an atom of this element the surface lies, at least. */
export const surfaceRadius = (el) => EL[el].vdw + OUT;

/** From -1 to 1. The same for every molecule, so that two of them can be compared; an ion comes near the ends. */
const shade = (v) => Math.tanh(v / FULL * 0.973);

/** How far apart the points of the grid lie: wider in a large molecule, and while the atoms move. Never so wide that a triangle would cut an atom. */
export function spacing(count, moving = false) {
  const h = 0.25 + 0.25 * Math.min(1, Math.max(0, count - 20) / 230) + 0.15 * Math.min(1, Math.max(0, count - 250) / 750);
  return moving ? Math.min(0.8, h * 1.6) : h;
}

const SIDE = 8, ROW = SIDE + 1, LAYER = ROW * ROW;      // cells along a block of the grid, and points: a block has the first points of the next one too
const WIDE = 2 ** 16;                                 // cells to each side of the first atom that a key has room for
const keyOf = (x, y, z) => ((x + WIDE) * 2 * WIDE + y + WIDE) * 2 * WIDE + z + WIDE;      // below 2^51: exact

/** { data, index, h } of the surface as triangles, their front outwards; null when there are no atoms. */
export function surface(mol, { moving = false } = {}) {
  const n = mol.atoms.length;
  if (!n) return null;
  const { charges } = polarity(mol), h = spacing(n, moving), o = mol.atoms[0].p;
  const at = new Float64Array(n * 5);                // x, y, z from the first atom, 1 / R², charge
  // Only the blocks of the grid that an atom reaches are looked at, each with the atoms that reach it: a long chain, or pieces
  // far apart, would need a huge box around all of it.
  const blocks = new Map();
  mol.atoms.forEach((a, i) => {
    const R = surfaceRadius(a.el), p = a.p.map((x, k) => x - o[k]), r = R * Math.sqrt(REACH) + h, size = SIDE * h;
    at.set([...p, 1 / (R * R), charges[i]], i * 5);
    const [from, to] = [-r, r].map((d) => p.map((x) => Math.floor((x + d) / size)));
    for (let z = from[2]; z <= to[2]; z++) for (let y = from[1]; y <= to[1]; y++) for (let x = from[0]; x <= to[0]; x++) {
      const key = keyOf(x, y, z), block = blocks.get(key);
      if (block) block.near.push(i * 5); else blocks.set(key, { x: x * SIDE, y: y * SIDE, z: z * SIDE, near: [i * 5] });
    }
  });

  const field = new Float32Array(ROW * LAYER), STEP = [0, 1, ROW, ROW + 1, LAYER, LAYER + 1, LAYER + ROW, LAYER + ROW + 1];
  const cells = new Map(), data = [], cuts = [], rounds = moving ? 1 : 2;
  for (const block of blocks.values()) {
    const { near } = block;
    let charge = null;
    // the field on the grid: 1 at the radius of an atom alone, more inside, and the atoms' shares add up
    field.fill(0);
    for (const i of near) {
      const x = at[i] / h - block.x, y = at[i + 1] / h - block.y, z = at[i + 2] / h - block.z, k = at[i + 3] * h * h, r2 = REACH / k, r = Math.sqrt(r2);
      for (let c = Math.max(0, Math.ceil(z - r)), cEnd = Math.min(SIDE, Math.floor(z + r)); c <= cEnd; c++) {
        const dz = c - z, ry = Math.sqrt(Math.max(0, r2 - dz * dz));
        for (let b = Math.max(0, Math.ceil(y - ry)), bEnd = Math.min(SIDE, Math.floor(y + ry)); b <= bEnd; b++) {
          const dy = b - y, d2 = dz * dz + dy * dy, rx = Math.sqrt(Math.max(0, r2 - d2)), row = b * ROW + c * LAYER;
          for (let a = Math.max(0, Math.ceil(x - rx)), aEnd = Math.min(SIDE, Math.floor(x + rx)); a <= aEnd; a++) {
            const dx = a - x;
            field[row + a] += Math.exp(TIGHT * (1 - (d2 + dx * dx) * k));
          }
        }
      }
    }

    // one corner in each cell that the surface passes through ("surface nets"), in the middle of where it cuts the cell's edges
    for (let c = 0; c < SIDE; c++) for (let b = 0; b < SIDE; b++) for (let a = 0, p = b * ROW + c * LAYER; a < SIDE; a++, p++) {
      let inside = 0;
      for (let s = 0; s < 8; s++) if (field[p + STEP[s]] >= 1) inside++;
      if (!inside || inside === 8) continue;
      let x = 0, y = 0, z = 0, count = 0;
      for (const [s, t] of EDGES) {
        const f = field[p + STEP[s]], g = field[p + STEP[t]];
        if ((f >= 1) === (g >= 1)) continue;
        const u = (1 - f) / (g - f);
        x += (s & 1) + u * ((t & 1) - (s & 1)); y += (s >> 1 & 1) + u * ((t >> 1 & 1) - (s >> 1 & 1)); z += (s >> 2) + u * ((t >> 2) - (s >> 2));
        count++;
      }
      const ix = block.x + a, iy = block.y + b, iz = block.z + c, first = field[p] >= 1;
      cells.set(keyOf(ix, iy, iz), data.length / CORNER);
      for (let axis = 0; axis < 3; axis++) if ((field[p + STEP[1 << axis]] >= 1) !== first) cuts.push(ix, iy, iz, axis, first ? 1 : 0);
      corner((ix + x / count) * h, (iy + y / count) * h, (iz + z / count) * h, near, charge || (charge = chargesFrom([block.x, block.y, block.z].map((q) => (q + SIDE / 2) * h))));
    }
  }

  /** The charges as seen from a block: those close by one at a time, and the potential of all the others together as a polynomial
   *  around its middle (a Taylor series to the second order). It is off by at most a hundredth or two of the scale of colours. */
  function chargesFrom(middle) {
    const close = [], far = new Float64Array(10), limit = (SIDE * h * 0.866 * 3.4) ** 2;
    for (let j = 0; j < at.length; j += 5) {
      const x = at[j] - middle[0], y = at[j + 1] - middle[1], z = at[j + 2] - middle[2], d2 = x * x + y * y + z * z;
      if (d2 < limit) { close.push(j); continue; }
      const v = at[j + 4] / Math.sqrt(d2), g = v / d2, k = 1.5 * g / d2;
      far[0] += v; far[1] += g * x; far[2] += g * y; far[3] += g * z;
      far[4] += k * x * x - g / 2; far[5] += k * y * y - g / 2; far[6] += k * z * z - g / 2;
      far[7] += 2 * k * x * y; far[8] += 2 * k * x * z; far[9] += 2 * k * y * z;
    }
    return { middle, close, far };
  }

  /** Moves a corner onto the surface itself, so that the grid leaves no trace, and gives it its normal and its potential. */
  function corner(x, y, z, near, { middle, close, far }) {
    let nx = 0, ny = 0, nz = 0;
    for (let round = 0; round <= rounds; round++) {
      let f = 1e-12, gx = 0, gy = 0, gz = 0;
      for (const j of near) {
        const dx = x - at[j], dy = y - at[j + 1], dz = z - at[j + 2], d2 = dx * dx + dy * dy + dz * dz, k = at[j + 3];
        if (d2 * k > REACH) continue;
        const e = Math.exp(TIGHT * (1 - d2 * k)), w = e * k;
        f += e; gx += w * dx; gy += w * dy; gz += w * dz;
      }
      const g = Math.hypot(gx, gy, gz) || 1e-12;
      nx = gx / g; ny = gy / g; nz = gz / g;
      if (round === rounds) break;
      const step = Math.max(-h, Math.min(h, f * Math.log(f) / (2 * TIGHT * g)));
      x += nx * step; y += ny * step; z += nz * step;
    }
    const a = x - middle[0], b = y - middle[1], c = z - middle[2];
    let v = far[0] + a * far[1] + b * far[2] + c * far[3] + a * a * far[4] + b * b * far[5] + c * c * far[6] + a * b * far[7] + a * c * far[8] + b * c * far[9];
    for (const j of close) {
      const dx = x - at[j], dy = y - at[j + 1], dz = z - at[j + 2];
      v += at[j + 4] / Math.sqrt(dx * dx + dy * dy + dz * dz);
    }
    data.push(x + o[0], y + o[1], z + o[2], nx, ny, nz, shade(v));
  }

  // and a square of four such corners around each edge of the grid that the surface cuts
  const index = new Uint32Array(cuts.length / 5 * 6);
  for (let i = 0, k = 0; i < cuts.length; i += 5) {
    const [x, y, z, axis, inside] = [cuts[i], cuts[i + 1], cuts[i + 2], cuts[i + 3], cuts[i + 4]];
    const [u, v] = [[[0, 1, 0], [0, 0, 1]], [[0, 0, 1], [1, 0, 0]], [[1, 0, 0], [0, 1, 0]]][axis];
    const at4 = (s, t) => cells.get(keyOf(x - s * u[0] - t * v[0], y - s * u[1] - t * v[1], z - s * u[2] - t * v[2]));
    const q = [at4(1, 1), at4(0, 1), at4(0, 0), at4(1, 0)];
    for (const c of inside ? [0, 1, 2, 0, 2, 3] : [0, 2, 1, 0, 3, 2]) index[k++] = q[c];
  }
  return { data: new Float32Array(data), index, h };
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
