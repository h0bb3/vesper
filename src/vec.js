// Small vector, quaternion and matrix helpers. Vectors are plain arrays [x, y, z]; matrices are
// column-major Float32Array(16), as WebGL wants them; quaternions are [x, y, z, w].

export const add = (a, b) => [a[0] + b[0], a[1] + b[1], a[2] + b[2]];
export const sub = (a, b) => [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
export const scale = (a, s) => [a[0] * s, a[1] * s, a[2] * s];
export const addScaled = (a, b, s) => [a[0] + b[0] * s, a[1] + b[1] * s, a[2] + b[2] * s];
export const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
export const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
export const len = (a) => Math.hypot(a[0], a[1], a[2]);
export const dist = (a, b) => Math.hypot(a[0] - b[0], a[1] - b[1], a[2] - b[2]);
export const lerp = (a, b, t) => [a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t, a[2] + (b[2] - a[2]) * t];

export function norm(a) {
  const l = len(a);
  return l > 1e-12 ? [a[0] / l, a[1] / l, a[2] / l] : [1, 0, 0];
}

/** Some unit vector at a right angle to a. */
export function perpendicular(a) {
  const u = norm(a);
  const other = Math.abs(u[0]) < 0.8 ? [1, 0, 0] : [0, 1, 0];
  return norm(cross(u, other));
}

/** The direction in which points spread the most, and the one across it in which they then do: [long, second], unit vectors. */
export function spreadAxes(points) {
  const c = scale(points.reduce(add, [0, 0, 0]), 1 / points.length), m = [[0, 0, 0], [0, 0, 0], [0, 0, 0]];
  for (const p of points) {
    const d = sub(p, c);
    for (let i = 0; i < 3; i++) for (let j = 0; j < 3; j++) m[i][j] += d[i] * d[j];
  }
  // by repeated multiplication; `not`: directions already taken
  const spread = (not) => {
    let v = [0.61, 0.53, 0.59];
    for (let k = 0; k < 80; k++) {
      for (const n of not) v = addScaled(v, n, -dot(v, n));
      const w = m.map((row) => dot(row, v)), l = len(w);
      if (l < 1e-9) break;
      v = scale(w, 1 / l);
    }
    for (const n of not) v = addScaled(v, n, -dot(v, n));
    return len(v) > 1e-6 ? norm(v) : perpendicular(not[0]);
  };
  const long = spread([]);
  return [long, spread([long])];
}

/** v turned by angle (radians) about the unit axis k (right-handed). */
export function rotate(v, k, angle) {
  const c = Math.cos(angle), s = Math.sin(angle), d = dot(k, v) * (1 - c);
  const x = cross(k, v);
  return [v[0] * c + x[0] * s + k[0] * d, v[1] * c + x[1] * s + k[1] * d, v[2] * c + x[2] * s + k[2] * d];
}

/** The point p turned by angle about the line through origin along the unit axis. */
export const rotateAbout = (p, origin, axis, angle) => add(origin, rotate(sub(p, origin), axis, angle));

/** Angle a-b-c at b, in radians. */
export function angle(a, b, c) {
  const u = norm(sub(a, b)), v = norm(sub(c, b));
  return Math.acos(Math.max(-1, Math.min(1, dot(u, v))));
}

/** Dihedral a-b-c-d in radians, in (-pi, pi]; 0 is eclipsed (cis), pi is anti. Positive: d turns clockwise
 *  from a, looking from b to c. */
export function dihedral(a, b, c, d) {
  const b1 = sub(b, a), b2 = sub(c, b), b3 = sub(d, c);
  const n1 = cross(b1, b2), n2 = cross(b2, b3);
  return Math.atan2(len(b2) * dot(b1, n2), dot(n1, n2));
}

// ---- quaternions
export const qIdentity = () => [0, 0, 0, 1];

export function qFromAxis(axis, angle) {
  const s = Math.sin(angle / 2);
  return [axis[0] * s, axis[1] * s, axis[2] * s, Math.cos(angle / 2)];
}

/** a then... as rotations: (a * b) applied to v is a(b(v)). */
export function qMul(a, b) {
  return [
    a[3] * b[0] + a[0] * b[3] + a[1] * b[2] - a[2] * b[1],
    a[3] * b[1] - a[0] * b[2] + a[1] * b[3] + a[2] * b[0],
    a[3] * b[2] + a[0] * b[1] - a[1] * b[0] + a[2] * b[3],
    a[3] * b[3] - a[0] * b[0] - a[1] * b[1] - a[2] * b[2],
  ];
}

export function qNorm(q) {
  const l = Math.hypot(q[0], q[1], q[2], q[3]) || 1;
  return [q[0] / l, q[1] / l, q[2] / l, q[3] / l];
}

export const qConj = (q) => [-q[0], -q[1], -q[2], q[3]];

export function qRotate(q, v) {
  const u = [q[0], q[1], q[2]], t = scale(cross(u, v), 2);
  return add(add(v, scale(t, q[3])), cross(u, t));
}

export function qSlerp(a, b, t) {
  let d = a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + a[3] * b[3];
  if (d < 0) { b = b.map((x) => -x); d = -d; }
  if (d > 0.9995) return qNorm(a.map((x, i) => x + (b[i] - x) * t));
  const th = Math.acos(d), s = Math.sin(th);
  const wa = Math.sin((1 - t) * th) / s, wb = Math.sin(t * th) / s;
  return a.map((x, i) => x * wa + b[i] * wb);
}

/** The rotation whose rows are the unit vectors right, up, back: it takes world vectors to view space. */
export function qFromBasis(right, up, back) {
  const m00 = right[0], m01 = right[1], m02 = right[2];
  const m10 = up[0], m11 = up[1], m12 = up[2];
  const m20 = back[0], m21 = back[1], m22 = back[2];
  const tr = m00 + m11 + m22;
  let q;
  if (tr > 0) {
    const s = Math.sqrt(tr + 1) * 2;
    q = [(m21 - m12) / s, (m02 - m20) / s, (m10 - m01) / s, s / 4];
  } else if (m00 > m11 && m00 > m22) {
    const s = Math.sqrt(1 + m00 - m11 - m22) * 2;
    q = [s / 4, (m01 + m10) / s, (m02 + m20) / s, (m21 - m12) / s];
  } else if (m11 > m22) {
    const s = Math.sqrt(1 + m11 - m00 - m22) * 2;
    q = [(m01 + m10) / s, s / 4, (m12 + m21) / s, (m02 - m20) / s];
  } else {
    const s = Math.sqrt(1 + m22 - m00 - m11) * 2;
    q = [(m02 + m20) / s, (m12 + m21) / s, s / 4, (m10 - m01) / s];
  }
  return qNorm(q);
}

/** Rotation matrix (column-major 4x4) of a quaternion. */
export function mFromQuat(q) {
  const [x, y, z, w] = q;
  return new Float32Array([
    1 - 2 * (y * y + z * z), 2 * (x * y + z * w), 2 * (x * z - y * w), 0,
    2 * (x * y - z * w), 1 - 2 * (x * x + z * z), 2 * (y * z + x * w), 0,
    2 * (x * z + y * w), 2 * (y * z - x * w), 1 - 2 * (x * x + y * y), 0,
    0, 0, 0, 1,
  ]);
}

export function mMul(a, b) {
  const o = new Float32Array(16);
  for (let c = 0; c < 4; c++) {
    for (let r = 0; r < 4; r++) {
      o[c * 4 + r] = a[r] * b[c * 4] + a[4 + r] * b[c * 4 + 1] + a[8 + r] * b[c * 4 + 2] + a[12 + r] * b[c * 4 + 3];
    }
  }
  return o;
}

export function mTranslate(v) {
  return new Float32Array([1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, v[0], v[1], v[2], 1]);
}

/** Perspective with the picture's centre moved by (sx, sy) in clip units: room for the toolbars. */
export function mPerspective(fovY, aspect, near, far, sx = 0, sy = 0) {
  const f = 1 / Math.tan(fovY / 2);
  return new Float32Array([
    f / aspect, 0, 0, 0,
    0, f, 0, 0,
    -sx, -sy, (far + near) / (near - far), -1,
    0, 0, (2 * far * near) / (near - far), 0,
  ]);
}

export function mApply(m, p) {
  const x = m[0] * p[0] + m[4] * p[1] + m[8] * p[2] + m[12];
  const y = m[1] * p[0] + m[5] * p[1] + m[9] * p[2] + m[13];
  const z = m[2] * p[0] + m[6] * p[1] + m[10] * p[2] + m[14];
  const w = m[3] * p[0] + m[7] * p[1] + m[11] * p[2] + m[15];
  return [x, y, z, w];
}
