// The camera, the list of shapes to draw for a molecule, finding what is under a finger, and the flat
// layer of labels on top.
import { EL } from './periodic.js';
import { perceive } from './chem.js';
import { other, neighbours } from './molecule.js';
import { STRIDE } from './renderer.js';
import { lonePairs } from './shape.js';
import * as V from './vec.js';

export class Camera {
  constructor() {
    this.target = [0, 0, 0];
    this.q = V.qNorm(V.qMul(V.qFromAxis([1, 0, 0], 0.32), V.qFromAxis([0, 1, 0], -0.5)));
    this.dist = 14;
    this.fov = 30 * Math.PI / 180;
    this.w = 1; this.h = 1;
    this.inset = { top: 0, right: 0, bottom: 0, left: 0 };       // what the toolbars cover, in pixels
  }

  get f() { return 1 / Math.tan(this.fov / 2); }
  get shift() { return [(this.inset.left - this.inset.right) / this.w, (this.inset.bottom - this.inset.top) / this.h]; }

  view() {
    return V.mMul(V.mTranslate([0, 0, -this.dist]), V.mMul(V.mFromQuat(this.q), V.mTranslate(V.scale(this.target, -1))));
  }

  proj() {
    const [sx, sy] = this.shift;
    return V.mPerspective(this.fov, this.w / this.h, Math.max(0.2, this.dist * 0.04), this.dist * 4 + 200, sx, sy);
  }

  toView(p) {
    const r = V.qRotate(this.q, V.sub(p, this.target));
    return [r[0], r[1], r[2] - this.dist];
  }

  fromView(v) {
    return V.add(this.target, V.qRotate(V.qConj(this.q), [v[0], v[1], v[2] + this.dist]));
  }

  /** Where a point lands on the screen: { x, y, depth, scale: pixels per angstrom there }, or null behind the eye. */
  project(p) {
    const v = this.toView(p), d = -v[2];
    if (d < 0.05) return null;
    const [sx, sy] = this.shift, f = this.f;
    const nx = f / (this.w / this.h) * v[0] / d + sx, ny = f * v[1] / d + sy;
    return { x: (nx * 0.5 + 0.5) * this.w, y: (0.5 - ny * 0.5) * this.h, depth: d, scale: f / d * this.h / 2 };
  }

  /** The point under screen position (x, y) at a given depth in front of the eye. */
  pointAt(x, y, depth) {
    const [sx, sy] = this.shift, f = this.f;
    const nx = x / this.w * 2 - 1, ny = 1 - y / this.h * 2;
    return this.fromView([(nx - sx) * (this.w / this.h) / f * depth, (ny - sy) / f * depth, -depth]);
  }

  depthOf(p) { return -this.toView(p)[2]; }

  /** World directions of the screen's right, up, and towards the eye. */
  axes() {
    const inv = V.qConj(this.q);
    return { right: V.qRotate(inv, [1, 0, 0]), up: V.qRotate(inv, [0, 1, 0]), back: V.qRotate(inv, [0, 0, 1]) };
  }

  rotate(dx, dy) {
    const l = Math.hypot(dx, dy);
    if (l < 1e-6) return;
    this.q = V.qNorm(V.qMul(V.qFromAxis([dy / l, dx / l, 0], l * 3.4 / Math.min(this.w, this.h)), this.q));
  }

  roll(a) { this.q = V.qNorm(V.qMul(V.qFromAxis([0, 0, 1], a), this.q)); }

  /** Closer or farther, keeping what is under (x, y) where it is. */
  zoom(factor, x, y) {
    const before = this.pointAt(x, y, this.dist);
    this.dist = Math.max(1.5, Math.min(600, this.dist * factor));
    const after = this.pointAt(x, y, this.dist);
    this.target = V.add(this.target, V.sub(before, after));
  }

  pan(dx, dy) {
    const { right, up } = this.axes(), s = this.f / this.dist * this.h / 2;
    this.target = V.add(this.target, V.add(V.scale(right, -dx / s), V.scale(up, dy / s)));
  }

  /** The distance from which a ball of this radius just fits the part of the screen that is free. */
  distanceFor(radius) {
    const t = Math.tan(this.fov / 2);
    const fw = Math.max(0.2, (this.w - this.inset.left - this.inset.right) / this.w);
    const fh = Math.max(0.2, (this.h - this.inset.top - this.inset.bottom) / this.h);
    const narrow = Math.min(t * fh, t * (this.w / this.h) * fw);
    return Math.max(4, radius / Math.sin(Math.atan(narrow)) * 1.1);
  }

  state() { return { target: this.target.slice(), q: this.q.slice(), dist: this.dist }; }

  set(s) { this.target = s.target.slice(); this.q = s.q.slice(); this.dist = s.dist; }

  static mix(a, b, t) {
    return { target: V.lerp(a.target, b.target, t), q: V.qSlerp(a.q, b.q, t), dist: a.dist + (b.dist - a.dist) * t };
  }
}

// ---- what to draw

const SIZES = {
  ball: { rod: 0.105, double: [0.075, 0.115], triple: [0.058, 0.165] },
  stick: { rod: 0.15, double: [0.085, 0.125], triple: [0.066, 0.175] },
};

/** The drawn radius of an atom in a style. */
export function atomRadius(atom, style) {
  if (style === 'fill') return EL[atom.el].vdw;
  if (style === 'stick') return SIZES.stick.rod;
  return Math.max(0.29, 0.25 * EL[atom.el].vdw);
}

export class Scene {
  constructor() {
    this.balls = new Float32Array(STRIDE * 256); this.ballCount = 0;
    this.rods = new Float32Array(STRIDE * 512); this.rodCount = 0;
    this.glassBalls = new Float32Array(STRIDE * 64); this.glassBallCount = 0;
    this.glassRods = new Float32Array(STRIDE * 16); this.glassRodCount = 0;
    this.atoms = [];      // { atom, r }: what is drawn, for picking and labels
    this.bonds = [];      // { bond, r }
    this.pairs = [];      // { at: [x, y, z] } tips of the lone pairs, for nothing but tests
  }

  room(name, count) {
    if ((count + 1) * STRIDE > this[name].length) {
      const bigger = new Float32Array(this[name].length * 2);
      bigger.set(this[name]);
      this[name] = bigger;
    }
  }

  put(name, c0, c1, c2, at, color, alpha, edge, width) {
    const counter = name.slice(0, -1) + 'Count', count = this[counter];
    this.room(name, count);
    const d = this[name], o = count * STRIDE;
    d[o] = c0[0]; d[o + 1] = c1[0]; d[o + 2] = c2[0]; d[o + 3] = at[0];
    d[o + 4] = c0[1]; d[o + 5] = c1[1]; d[o + 6] = c2[1]; d[o + 7] = at[1];
    d[o + 8] = c0[2]; d[o + 9] = c1[2]; d[o + 10] = c2[2]; d[o + 11] = at[2];
    d[o + 12] = color[0]; d[o + 13] = color[1]; d[o + 14] = color[2]; d[o + 15] = alpha;
    d[o + 16] = edge[0]; d[o + 17] = edge[1]; d[o + 18] = edge[2]; d[o + 19] = width;
    this[counter] = count + 1;
  }

  ball(p, r, color, edge, width, glass = 0) {
    this.put(glass ? 'glassBalls' : 'balls', [r, 0, 0], [0, r, 0], [0, 0, r], p, color, glass || 1, edge, width);
  }

  /** A ball stretched along a direction. */
  lobe(p, dir, long, wide, color, alpha) {
    const e1 = V.perpendicular(dir), e2 = V.cross(e1, dir);
    this.put('glassBalls', V.scale(e1, wide), V.scale(dir, long), V.scale(e2, wide), p, color, alpha, color, 0);
  }

  rod(p0, p1, r, color, edge, width, glass = 0) {
    const axis = V.sub(p1, p0), n = V.norm(axis), e1 = V.perpendicular(n), e2 = V.cross(e1, n);
    this.put(glass ? 'glassRods' : 'rods', V.scale(e1, r), axis, V.scale(e2, r), p0, color, glass || 1, edge, width);
  }

  /** opts: { style: 'ball' | 'fill' | 'stick', pairs, hydrogens, selected: Set, hover, marked: Set of bonds,
   *          ghost: { from, to, el }, theme: { edge, accent, pair, dot } } */
  build(mol, opts) {
    this.ballCount = this.rodCount = this.glassBallCount = this.glassRodCount = 0;
    this.atoms = []; this.bonds = []; this.pairs = [];
    const { style, theme } = opts, sizes = SIZES[style === 'stick' ? 'stick' : 'ball'];
    const hidden = (a) => !opts.hydrogens && a.el === 1 && a.bonds.length === 1 && other(a.bonds[0], a).el === 6;
    const outline = (thing) => (opts.selected?.has(thing) || opts.marked?.has(thing) ? [theme.accent, 3.2] : opts.hover === thing ? [theme.accent, 2.2] : [theme.edge, 1.1]);

    for (const a of mol.atoms) {
      if (hidden(a)) continue;
      const r = atomRadius(a, style), [edge, width] = outline(a);
      this.ball(a.p, r, EL[a.el].color, edge, width);
      this.atoms.push({ atom: a, r });
    }
    if (style !== 'fill') {
      for (const bond of mol.bonds) {
        const { a, b } = bond;
        if (hidden(a) || hidden(b)) continue;
        const [edge, width] = outline(bond);
        const axis = V.sub(b.p, a.p), length = V.len(axis), n = V.scale(axis, 1 / (length || 1));
        const ra = atomRadius(a, style), rb = atomRadius(b, style);
        const mid = V.addScaled(a.p, n, style === 'stick' ? length / 2 : Math.min(length, Math.max(0, ra + (length - ra - rb) / 2)));
        let lines = [[0, sizes.rod]];
        if (bond.order === 2) lines = [[-sizes.double[1], sizes.double[0]], [sizes.double[1], sizes.double[0]]];
        if (bond.order === 3) lines = [[-sizes.triple[1], sizes.triple[0]], [0, sizes.triple[0]], [sizes.triple[1], sizes.triple[0]]];
        let side = [0, 0, 0];
        if (bond.order > 1) {
          // side by side in the plane of the atoms around the bond, as in a drawn structure
          const ref = neighbours(a).find((x) => x !== b) || neighbours(b).find((x) => x !== a);
          const v = ref ? V.sub(ref.p, a.p) : V.perpendicular(n);
          const flat = V.addScaled(v, n, -V.dot(v, n));
          side = V.len(flat) > 1e-3 ? V.norm(flat) : V.perpendicular(n);
        }
        for (const [off, r] of lines) {
          const s = V.scale(side, off);
          this.rod(V.add(a.p, s), V.add(mid, s), r, EL[a.el].color, edge, width);
          this.rod(V.add(mid, s), V.add(b.p, s), r, EL[b.el].color, edge, width);
        }
        this.bonds.push({ bond, r: bond.order === 1 ? sizes.rod : bond.order === 2 ? sizes.double[1] + sizes.double[0] : sizes.triple[1] + sizes.triple[0] });
      }
      if (opts.pairs) {
        for (const a of mol.atoms) {
          if (a.el === 1) continue;
          const ra = atomRadius(a, style);
          for (const { dir, kind } of lonePairs(mol, a)) {
            const side = V.perpendicular(dir);
            if (kind === 'p') {
              for (const s of [1, -1]) {
                const d = V.scale(dir, s);
                this.lobe(V.addScaled(a.p, d, ra + 0.12), d, 0.27, 0.15, theme.pair, 0.34);
                this.ball(V.addScaled(a.p, d, ra + 0.2), 0.045, theme.dot, theme.dot, 0);
              }
              this.pairs.push({ atom: a, at: V.addScaled(a.p, dir, ra + 0.3), kind });
              continue;
            }
            const small = kind === 'single';
            this.lobe(V.addScaled(a.p, dir, ra + 0.1), dir, small ? 0.24 : 0.32, small ? 0.13 : 0.18, theme.pair, 0.46);
            const tip = V.addScaled(a.p, dir, ra + (small ? 0.16 : 0.22));
            if (small) this.ball(tip, 0.048, theme.dot, theme.dot, 0);
            else for (const s of [1, -1]) this.ball(V.addScaled(tip, side, s * 0.075), 0.048, theme.dot, theme.dot, 0);
            this.pairs.push({ atom: a, at: V.addScaled(a.p, dir, ra + 0.42), kind });
          }
        }
      }
    }
    if (opts.ghost) {
      const { from, to, el } = opts.ghost;
      this.rod(from, to, sizes.rod * 0.9, theme.accent, theme.accent, 0, 0.5);
      if (el) this.ball(to, Math.max(0.29, 0.25 * EL[el].vdw), EL[el].color, theme.accent, 0, 0.6);
    }
    return this;
  }
}

/** What is at screen position (x, y): { atom } or { bond } or null. `slack`: how far off, in pixels, still counts. */
export function pick(camera, scene, x, y, slack = 6, skip = null) {
  let inside = null, depth = Infinity, close = null, miss = slack;
  const spots = new Map();
  for (const { atom, r } of scene.atoms) {
    const s = camera.project(atom.p);
    if (!s) continue;
    const R = r * s.scale, d = Math.hypot(x - s.x, y - s.y);
    spots.set(atom, { s, R });
    if (atom === skip) continue;
    if (d <= R) {
      const front = s.depth - Math.sqrt(R * R - d * d) / s.scale;
      if (front < depth) { depth = front; inside = { atom }; }
    } else if (d - R - 3 < miss) { miss = d - R - 3; close = { atom }; }
  }
  for (const { bond, r } of scene.bonds) {
    const A = spots.get(bond.a), B = spots.get(bond.b);
    if (!A || !B) continue;
    const ux = B.s.x - A.s.x, uy = B.s.y - A.s.y, l2 = ux * ux + uy * uy;
    if (l2 < 1) continue;
    const t = Math.max(0, Math.min(1, ((x - A.s.x) * ux + (y - A.s.y) * uy) / l2));
    const px = A.s.x + ux * t, py = A.s.y + uy * t;
    if (Math.hypot(px - A.s.x, py - A.s.y) < A.R || Math.hypot(px - B.s.x, py - B.s.y) < B.R) continue;   // that part is the atom's
    const d = Math.hypot(x - px, y - py), scale = A.s.scale + (B.s.scale - A.s.scale) * t, R = r * scale;
    const at = A.s.depth + (B.s.depth - A.s.depth) * t;
    if (d <= R) { if (at - r < depth) { depth = at - r; inside = { bond }; } }
    else if (d - R < miss) { miss = d - R; close = { bond }; }
  }
  return inside || close;
}

/** The flat layer: element symbols, charges, R and S, measurements.
 *  opts: { labels: 'none' | 'hetero' | 'all', stereo: Map atom or bond to text, measure: [atom…], theme, ratio } */
export function drawOverlay(ctx, camera, scene, opts) {
  const { theme } = opts;
  ctx.setTransform(opts.ratio, 0, 0, opts.ratio, 0, 0);
  ctx.clearRect(0, 0, camera.w, camera.h);
  const spots = scene.atoms.map(({ atom, r }) => ({ atom, r, s: camera.project(atom.p) })).filter((t) => t.s);
  const covered = (t) => spots.some((o) => o !== t && o.s.depth < t.s.depth - 0.05 && Math.hypot(o.s.x - t.s.x, o.s.y - t.s.y) < o.r * o.s.scale * 0.9);
  ctx.textAlign = 'center';
  ctx.textBaseline = 'middle';
  ctx.lineJoin = 'round';

  if (opts.measure && opts.measure.length > 1) {
    const pts = opts.measure.map((a) => camera.project(a.p)).filter(Boolean);
    if (pts.length === opts.measure.length) {
      ctx.strokeStyle = theme.accentCss;
      ctx.lineWidth = 2;
      ctx.setLineDash([5, 5]);
      ctx.beginPath();
      pts.forEach((p, i) => (i ? ctx.lineTo(p.x, p.y) : ctx.moveTo(p.x, p.y)));
      ctx.stroke();
      ctx.setLineDash([]);
    }
  }

  for (const t of spots) {
    const { atom, s } = t, R = t.r * s.scale;
    const symbol = opts.labels === 'all' || (opts.labels === 'hetero' && atom.el !== 6 && atom.el !== 1);
    const mark = opts.stereo?.get(atom);
    if (!symbol && !atom.q && !mark) continue;
    if (covered(t)) continue;
    if (symbol) {
      const c = EL[atom.el].color, light = 0.299 * c[0] + 0.587 * c[1] + 0.114 * c[2] > 0.55;
      ctx.font = `600 ${Math.max(9, Math.min(22, R * 0.95))}px system-ui, sans-serif`;
      ctx.fillStyle = light ? 'rgba(20,22,30,0.92)' : 'rgba(255,255,255,0.96)';
      ctx.fillText(EL[atom.el].sym, s.x, s.y + 0.5);
    }
    if (atom.q) badge(ctx, (Math.abs(atom.q) > 1 ? Math.abs(atom.q) : '') + (atom.q > 0 ? '+' : '−'), s.x + R * 0.8 + 5, s.y - R * 0.8 - 5, atom.q > 0 ? theme.plus : theme.minus, '#fff');
    if (mark) badge(ctx, mark, s.x + R * 0.8 + 6, s.y + R * 0.8 + 6, theme.badge, theme.badgeText);
  }
  if (opts.stereo) {
    for (const { bond } of scene.bonds) {
      const mark = opts.stereo.get(bond);
      if (!mark) continue;
      const m = camera.project(V.lerp(bond.a.p, bond.b.p, 0.5));
      if (m) badge(ctx, mark, m.x, m.y - 16, theme.badge, theme.badgeText);
    }
  }
}

function badge(ctx, text, x, y, fill, ink) {
  ctx.font = '700 12px system-ui, sans-serif';
  const w = Math.max(18, ctx.measureText(text).width + 9);
  ctx.fillStyle = fill;
  ctx.beginPath();
  ctx.roundRect(x - w / 2, y - 9, w, 18, 9);
  ctx.fill();
  ctx.fillStyle = ink;
  ctx.fillText(text, x, y + 0.5);
}

export { perceive };
