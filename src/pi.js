// The π electrons of a conjugated system, by the method of Pariser, Parr and Pople (PPP) with the repulsions of Mataga and Nishimoto
// and the other numbers set by hand against some sixty measured dyes and rings: one p
// orbital on each atom, a self-consistent field, and singly excited states mixed with each other. It is the smallest calculation that tells
// azulene from naphthalene and a carotene from a diene. src/uvvis.js uses it where no rule of the textbook reaches.

/** What a p orbital holds on to: [ionisation energy, repulsion of two electrons in it (eV), charge of the core]. */
export const ORBITAL = {
  C: [11.16, 11.13, 1],
  N: [14.0, 12.34, 1],                               // =N–, and N⁻
  'N:': [25.8, 16.76, 2],                             // a lone pair shared, as in aniline; and =N⁺<
  'n:': [24.5, 16.76, 2],                             // the same in an aromatic ring, as in pyrrole
  O: [18.8, 15.23, 1],                               // =O, and O⁻
  'O:': [32.2, 18.60, 2],                            // a lone pair shared, as in phenol, furan
  S: [12.70, 9.74, 1],
  'S:': [24.4, 11.90, 2],
};
// the pull between neighbours, −(a + b·bond order) eV, and their distance, c − 0.18·bond order Å
export const LINK = { CC: [1.93, 0.55, 1.517], CN: [1.65, 0.53, 1.451], CO: [1.86, 0.56, 1.410], CS: [1.25, 0.50, 1.80], NN: [1.60, 0.53, 1.42], NO: [1.84, 0.56, 1.38], NS: [1.30, 0.50, 1.75], other: [1.30, 0.50, 1.75] };
const APART = [0, 0, 2.42, 3.4, 4.6, 5.7, 6.9];       // Å between atoms two, three … bonds apart: from the bonds alone, so that a trembling shape changes nothing
export const TUNED = [-0.6, 1.18];                     // eV, and a factor: from the calculated energy to the measured one
const ACTIVE = 9;                                     // so many filled and so many empty orbitals take part in the excited states

/** Eigenvalues and vectors of a symmetric matrix (Jacobi), from low to high: { values, vectors: [[…of the lowest]…] }. */
export function eigen(matrix) {
  const n = matrix.length, a = matrix.map((r) => Float64Array.from(r)), v = a.map((_, i) => Float64Array.from({ length: n }, (_, k) => +(i === k)));
  for (let sweep = 0; sweep < 30; sweep++) {
    let off = 0;
    for (let p = 0; p < n; p++) for (let q = p + 1; q < n; q++) off += a[p][q] ** 2;
    if (off < 1e-14) break;
    for (let p = 0; p < n; p++) {
      for (let q = p + 1; q < n; q++) {
        if (Math.abs(a[p][q]) < 1e-12) continue;
        const theta = (a[q][q] - a[p][p]) / (2 * a[p][q]), t = (theta < 0 ? -1 : 1) / (Math.abs(theta) + Math.hypot(theta, 1)), c = 1 / Math.hypot(t, 1), s = t * c;
        for (let k = 0; k < n; k++) { const x = a[k][p], y = a[k][q]; a[k][p] = c * x - s * y; a[k][q] = s * x + c * y; }
        for (let k = 0; k < n; k++) { const x = a[p][k], y = a[q][k]; a[p][k] = c * x - s * y; a[q][k] = s * x + c * y; }
        for (let k = 0; k < n; k++) { const x = v[p][k], y = v[q][k]; v[p][k] = c * x - s * y; v[q][k] = s * x + c * y; }      // the rows of v are the vectors
      }
    }
  }
  const order = [...a.keys()].sort((i, j) => a[i][i] - a[j][j]);
  return { values: order.map((i) => a[i][i]), vectors: order.map((i) => v[i]) };
}

/** Flat places for the atoms, from the bonds alone, so that a twisted or mirrored shape gives the same answer: distances counted in bonds,
 *  as in a chain drawn in zigzag and in rings of six, laid out in the plane that keeps them best. */
function lay(near, steps) {
  const n = near.length, ways = (i, j) => (steps[i][j] < 2 ? 1 : near[j].reduce((s, k) => s + (steps[i][k] === steps[i][j] - 1 ? ways(i, k) : 0), 0));
  const far = steps.map((r, i) => r.map((d, j) => (d < 3 ? [0, 1.4, 2.42][d] : d === 3 ? (ways(i, j) > 1 ? 2.8 : 3.7) : d * 1.22) ** 2));
  const mean = far.map((r) => r.reduce((s, x) => s + x, 0) / n), all = mean.reduce((s, x) => s + x, 0) / n;
  const { values, vectors } = eigen(far.map((r, i) => r.map((x, j) => (mean[i] + mean[j] - all - x) / 2)));
  return near.map((_, i) => [n - 1, n - 2].map((k) => (k < 0 ? 0 : vectors[k][i] * Math.sqrt(Math.max(0, values[k])))));
}

/** The excited states of a π system: [{ nm, f: how strongly it takes up light, on: [how much each atom takes part…] }…], from the lowest.
 *    nodes  [{ kind: a key of ORBITAL, n: its electrons, eased: eV by which alkyl groups on it loosen them }…]
 *    links  [[i, j]…]
 *  null when an electron is left alone, or nothing can be excited. */
export function excitations(nodes, links) {
  const n = nodes.length, electrons = nodes.reduce((s, a) => s + a.n, 0), filled = electrons / 2;
  if (electrons % 2 || !filled || filled >= n) return null;
  const own = nodes.map((a) => { const [hold, repels, core] = ORBITAL[a.kind]; return [hold - (a.eased || 0), repels, core]; }), near = nodes.map(() => []);
  for (const [i, j] of links) { near[i].push(j); near[j].push(i); }
  const steps = nodes.map((_, i) => { const d = Array(n).fill(Infinity), todo = [i]; d[i] = 0; for (const x of todo) for (const y of near[x]) if (d[y] === Infinity) { d[y] = d[x] + 1; todo.push(y); } return d; });
  const repel = (i, j, r) => 14.397 / (r + 28.794 / (own[i][1] + own[j][1]));
  const G = nodes.map((_, i) => nodes.map((_, j) => (i === j ? own[i][1] : repel(i, j, APART[steps[i][j]] || steps[i][j] * 1.15))));
  const link = links.map(([i, j]) => LINK[[nodes[i], nodes[j]].map((a) => a.kind[0].toUpperCase()).sort().join('')] || LINK.other);
  const at = lay(near, steps);
  let P = nodes.map((a, i) => nodes.map((_, j) => (i === j ? a.n : 0))), F, orbitals;
  for (const [i, j] of links) P[i][j] = P[j][i] = 0.6;
  let basis = null;
  for (let round = 0; round < 80; round++) {
    links.forEach(([i, j], k) => { G[i][j] = G[j][i] = repel(i, j, link[k][2] - 0.18 * P[i][j]); });
    F = nodes.map((_, i) => nodes.map((_, j) => (i === j ? -own[i][0] + P[i][i] * G[i][i] / 2 + nodes.reduce((s, _, k) => (k === i ? s : s + (P[k][k] - own[k][2]) * G[i][k]), 0) : -P[i][j] * G[i][j] / 2)));
    links.forEach(([i, j], k) => { const b = link[k][0] + link[k][1] * P[i][j]; F[i][j] -= b; F[j][i] -= b; });
    // in the orbitals of the round before the matrix is nearly diagonal, and a few turns are enough
    if (basis) {
      const half = basis.map((c) => F.map((r) => { let s = 0; for (let k = 0; k < n; k++) s += r[k] * c[k]; return s; }));
      const inner = eigen(basis.map((c, i) => basis.map((_, j) => { let s = 0; for (let k = 0; k < n; k++) s += c[k] * half[j][k]; return s; })));
      orbitals = { values: inner.values, vectors: inner.vectors.map((u) => { const c = new Float64Array(n); u.forEach((x, m) => { for (let k = 0; k < n; k++) c[k] += x * basis[m][k]; }); return c; }) };
    } else orbitals = eigen(F);
    basis = orbitals.vectors;
    let change = 0;
    const next = P.map((r, i) => r.map((old, j) => { let s = 0; for (let k = 0; k < filled; k++) s += 2 * basis[k][i] * basis[k][j]; change = Math.max(change, Math.abs(s - old)); return round ? 0.4 * old + 0.6 * s : s; }));
    P = next;
    if (change < 1e-5) break;
  }
  const { values: e, vectors: c } = orbitals, pairs = [];
  for (let i = Math.max(0, filled - ACTIVE); i < filled; i++) for (let a = filled; a < Math.min(n, filled + ACTIVE); a++) pairs.push([i, a]);
  const field = (d) => G.map((r) => { let s = 0; for (let k = 0; k < n; k++) s += r[k] * d[k]; return s; });
  const both = new Map(), product = (i, j) => { const key = i < j ? i * n + j : j * n + i; if (!both.has(key)) { const d = c[i].map((x, k) => x * c[j][k]); both.set(key, [d, field(d)]); } return both.get(key); };
  const dot = (p, q) => { let s = 0; for (let k = 0; k < n; k++) s += p[k] * q[k]; return s; };
  const mixed = eigen(pairs.map(([i, a], p) => pairs.map(([j, b], q) => (p === q ? e[a] - e[i] : 0) + 2 * dot(product(i, a)[0], product(j, b)[1]) - dot(product(i, j)[0], product(a, b)[1]))));
  return mixed.values.map((ev, s) => {
    const u = mixed.vectors[s], move = [0, 0], on = Array(n).fill(0);
    pairs.forEach(([i, a], p) => {
      const d = product(i, a)[0];
      for (let k = 0; k < n; k++) { for (let x = 0; x < 2; x++) move[x] += Math.SQRT2 * u[p] * d[k] * at[k][x]; on[k] += u[p] ** 2 * (c[i][k] ** 2 + c[a][k] ** 2) / 2; }
    });
    const seen = TUNED[0] + TUNED[1] * ev;
    return { nm: 1239.84 / Math.max(0.5, seen), f: 0.0875 * seen * move.reduce((m, x) => m + x * x, 0), on };
  });
}
