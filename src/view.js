// The camera, the list of shapes to draw for a molecule, finding what is under a finger, and the flat
// layer of labels on top.
import { EL } from './periodic.js';
import { hydrogenBonds, perceive, polarity } from './chem.js';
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

/** Whether this is one of the hydrogens that the setting "Hydrogens on carbon" hides. */
export const hiddenHydrogen = (a) => a.el === 1 && a.bonds.length === 1 && other(a.bonds[0], a).el === 6;

/** Which way the rods of a double or triple bond lie side by side: in the plane of the atoms around the bond, as in a drawn structure. */
export function bondSide({ a, b }) {
  const n = V.norm(V.sub(b.p, a.p)), ref = neighbours(a).find((x) => x !== b) || neighbours(b).find((x) => x !== a);
  const v = ref ? V.sub(ref.p, a.p) : V.perpendicular(n), flat = V.addScaled(v, n, -V.dot(v, n));
  return V.len(flat) > 1e-3 ? V.norm(flat) : V.perpendicular(n);
}

/** Where the arrow of the dipole goes: { from, to, dir, marks } of a molecule, from and to null when it has none.
 *  It runs through the middle of the molecule and out on both sides, so that its head and tail are clear of the atoms on its way.
 *  Its length says nothing of how strong the dipole is. */
export function dipoleArrow(mol, style) {
  const { dir, marks } = polarity(mol);
  if (!dir) return { from: null, to: null, dir, marks };
  const c = mol.centroid();
  let lo = 0, hi = 0;
  for (const a of mol.atoms) {
    const d = V.sub(a.p, c), along = V.dot(d, dir), r = atomRadius(a, style), off = V.len(V.addScaled(d, dir, -along));
    if (off > r + HEAD.wide) continue;                         // beside the arrow
    lo = Math.min(lo, along - r); hi = Math.max(hi, along + r);
  }
  return { from: V.addScaled(c, dir, lo - 0.55), to: V.addScaled(c, dir, hi + HEAD.long + 0.3), dir, marks };
}

/** Where the elements of symmetry go: { axes: [{ kind, from, to, wide }…], planes: [{ kind, u, v }…], centre: { kind } or null, middle, points }.
 *  `list`: the { kind, item } to show. `reach(atom)`: how far an atom is drawn from its middle. The elements stand out of the molecule, a plane
 *  as a rectangle that is as long and wide as the molecule asks for (u and v run from the middle to its sides). `points`: the outermost ones. */
export function symmetryShapes(mol, { middle, kinds }, list, reach) {
  const main = kinds.find((k) => k.what === 'axis')?.items[0].dir;
  const far = (dir, more, least = 1.3) => Math.max(least, ...mol.atoms.map((a) => Math.abs(V.dot(V.sub(a.p, middle), dir)) + reach(a))) + more;
  const axes = [], planes = [], points = [];
  let centre = null;
  for (const { kind, item: { dir } } of list) {
    if (kind.what === 'centre') centre = { kind };
    else if (kind.what === 'plane') {
      const flat = mol.atoms.map((a) => { const d = V.sub(a.p, middle); return V.addScaled(d, dir, -V.dot(d, dir)); }).filter((p) => V.len(p) > 0.1);
      let u = main && Math.abs(V.dot(main, dir)) < 0.1 ? main : flat.length ? V.spreadAxes([...flat, ...flat.map((p) => V.scale(p, -1))])[0] : V.perpendicular(dir);
      u = V.norm(V.addScaled(u, dir, -V.dot(u, dir)));
      const w = V.cross(dir, u), plane = { kind, dir, u: V.scale(u, far(u, 0.2)), v: V.scale(w, far(w, 0.2)) };
      planes.push(plane);
      for (const s of [1, -1]) for (const t of [1, -1]) points.push(V.addScaled(V.addScaled(middle, plane.u, s), plane.v, t));
    } else {
      const long = far(dir, dir === main ? 0.8 : 0.5, 1.6), axis = { kind, wide: dir === main ? AXIS * 1.7 : AXIS, from: V.addScaled(middle, dir, -long), to: V.addScaled(middle, dir, long) };
      axes.push(axis);
      points.push(axis.from, axis.to);
    }
  }
  return { axes, planes, centre, middle, points };
}

const AXIS = 0.032, FRAME = 0.018;
const GLOW = { wide: 0.12, alpha: 0.38 };
const DIM = 0.78;                                       // how far the atoms that have left a fragment fade into the background
const DASH = { wide: 0.07, long: 0.17, gap: 0.19, veil: 0.4 };
const HEAD = { long: 0.5, wide: 0.2 }, SHAFT = 0.065, VEIL = 0.5;

export class Scene {
  constructor() {
    this.balls = new Float32Array(STRIDE * 256); this.ballCount = 0;
    this.rods = new Float32Array(STRIDE * 512); this.rodCount = 0;
    this.cones = new Float32Array(STRIDE * 2); this.coneCount = 0;
    this.veilRods = new Float32Array(STRIDE * 64); this.veilRodCount = 0;     // the arrow and the hydrogen bonds once more, faint, where atoms hide them
    this.veilCones = new Float32Array(STRIDE * 2); this.veilConeCount = 0;
    this.glassBalls = new Float32Array(STRIDE * 64); this.glassBallCount = 0;
    this.glassRods = new Float32Array(STRIDE * 16); this.glassRodCount = 0;
    this.veilBalls = new Float32Array(STRIDE * 2); this.veilBallCount = 0;
    this.sheets = new Float32Array(STRIDE * 16); this.sheetCount = 0;         // mirror planes
    this.symmetry = null; // what symmetryShapes gives, when elements of symmetry are shown
    this.signs = [];      // { text, x, y }: their symbols that drawOverlay wrote
    this.atoms = [];      // { atom, r }: what is drawn, for picking and labels
    this.bonds = [];      // { bond, r }
    this.pairs = [];      // { at: [x, y, z] } tips of the lone pairs, for nothing but tests
    this.dipole = null;   // what dipoleArrow gives, when it is shown
    this.hbonds = [];     // what hydrogenBonds gives, when they are shown
    this.dashed = [];     // { bond, from, to }: where the dashes of each run
    this.lit = new Set(); // opts.lit, for the tests
    this.dim = new Set(); // opts.dim, also for labels
    this.ranks = [];      // { atom, text, x, y }: the CIP priorities, or ax and eq, that drawOverlay wrote
    this.marks = [];      // { atom, text, x, y }: the δ+ and δ− that drawOverlay wrote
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

  rod(p0, p1, r, color, edge, width, glass = 0, name = glass ? 'glassRods' : 'rods') {
    const axis = V.sub(p1, p0), n = V.norm(axis), e1 = V.perpendicular(n), e2 = V.cross(e1, n);
    this.put(name, V.scale(e1, r), axis, V.scale(e2, r), p0, color, glass || 1, edge, width);
  }

  /** The arrow of a dipole, with the bar across its positive end turned to be seen: `back` points to the eye. */
  arrow({ from, to, dir }, back, color, edge) {
    const neck = V.addScaled(to, dir, -HEAD.long), side = V.cross(dir, back), bar = V.len(side) > 1e-3 ? V.norm(side) : V.perpendicular(dir);
    this.rod(from, neck, SHAFT, color, edge, 1.1);
    this.rod(from, neck, SHAFT, color, edge, 0, VEIL, 'veilRods');
    const e1 = V.perpendicular(dir), e2 = V.cross(e1, dir);
    this.put('cones', V.scale(e1, HEAD.wide), V.scale(dir, HEAD.long), V.scale(e2, HEAD.wide), neck, color, 1, edge, 1.1);
    this.put('veilCones', V.scale(e1, HEAD.wide), V.scale(dir, HEAD.long), V.scale(e2, HEAD.wide), neck, color, VEIL, edge, 0);
    const at = V.addScaled(from, dir, 0.2);
    this.rod(V.addScaled(at, bar, -0.2), V.addScaled(at, bar, 0.2), SHAFT, color, edge, 1.1);
    this.rod(V.addScaled(at, bar, -0.2), V.addScaled(at, bar, 0.2), SHAFT, color, edge, 0, VEIL, 'veilRods');
  }

  /** A hydrogen bond: dashes from the hydrogen to the atom that takes it. Space-filling atoms touch or overlap there and would hide them,
   *  so in that style they run from middle to middle and are seen through the atoms, dark at the edge to stand out from any colour. */
  dashes(bond, style, color, edge) {
    const { h, a, length } = bond;
    const fill = style === 'fill', wide = DASH.wide * (fill ? 1.4 : 1), dir = V.scale(V.sub(a.p, h.p), 1 / length);
    const from = fill ? 0.2 : atomRadius(h, style) + 0.05, room = length - from - (fill ? 0.2 : atomRadius(a, style) + 0.05);
    const n = Math.max(2, Math.round((room + DASH.gap) / (DASH.long + DASH.gap))), long = (room + DASH.gap) / n - DASH.gap;
    this.dashed.push({ bond, from: V.addScaled(h.p, dir, from), to: V.addScaled(h.p, dir, from + room) });
    for (let k = 0; k < n; k++) {
      const at = from + k * (long + DASH.gap), p = V.addScaled(h.p, dir, at), q = V.addScaled(h.p, dir, at + long);
      this.rod(p, q, wide, color, edge, 0.5);
      if (fill) this.rod(V.addScaled(p, dir, -0.03), V.addScaled(q, dir, 0.03), wide + 0.03, edge, edge, 0, 0.9, 'veilRods');
      this.rod(p, q, wide, color, edge, 0, fill ? 1 : DASH.veil, 'veilRods');
    }
  }

  /** Axes as rods, planes as see-through rectangles in a frame, the centre as a ball. Atoms in front let axes and centre through faintly. */
  elements({ axes, planes, centre, middle }, theme) {
    const alpha = Math.max(0.1, 0.3 / Math.sqrt(planes.length || 1));
    for (const { dir, u, v } of planes) {
      this.put('sheets', u, dir, v, middle, theme.plane, alpha, theme.plane, 0);
      const corners = [[1, 1], [1, -1], [-1, -1], [-1, 1]].map(([s, t]) => V.addScaled(V.addScaled(middle, u, s), v, t));
      corners.forEach((p, k) => this.rod(p, corners[(k + 1) % 4], FRAME, theme.plane, theme.plane, 0));
    }
    for (const { from, to, wide } of axes) {
      this.rod(from, to, wide, theme.axis, theme.edge, 0.8);
      this.rod(from, to, wide, theme.axis, theme.edge, 0, VEIL, 'veilRods');
    }
    if (centre) {
      this.ball(middle, 0.13, theme.centre, theme.edge, 1.1);
      this.put('veilBalls', [0.13, 0, 0], [0, 0.13, 0], [0, 0, 0.13], middle, theme.centre, 0.9, theme.edge, 0);
    }
  }

  /** opts: { style: 'ball' | 'fill' | 'stick', pairs, polarity, hbonds, back: towards the eye, hydrogens, selected: Set, hover, marked: Set of bonds,
   *          lit: Set of atoms and bonds that stand in a glow of the accent colour, tint: Map of those of them that have another colour, shown: Set of atoms that are drawn also when their kind is hidden, dim: Set of atoms that fade into the background with their bonds, ghost: { from, to, el }, symmetry: what symmetryShapes gives,
   *          theme: { edge, accent, pair, dot, dipole, hbond, axis, plane, centre, top, bottom } } */
  build(mol, opts) {
    this.ballCount = this.rodCount = this.coneCount = this.veilRodCount = this.veilConeCount = this.veilBallCount = this.sheetCount = this.glassBallCount = this.glassRodCount = 0;
    this.atoms = []; this.bonds = []; this.pairs = []; this.lit = opts.lit || new Set(); this.dim = opts.dim || new Set();
    this.dipole = opts.polarity && mol.atoms.length ? dipoleArrow(mol, opts.style) : null;
    this.hbonds = opts.hbonds ? hydrogenBonds(mol) : []; this.dashed = [];
    const { style, theme } = opts, sizes = SIZES[style === 'stick' ? 'stick' : 'ball'];
    const hidden = (a) => !opts.hydrogens && hiddenHydrogen(a) && !this.dim.has(a) && !opts.shown?.has(a);      // an H that has left, or has a priority of its own, is shown, or nothing would be seen of it
    const light = (thing) => opts.tint?.get(thing) || theme.accent;
    const back = this.dim.size ? V.lerp(theme.top, theme.bottom, 0.5) : null, fade = (c, off) => (off ? V.lerp(c, back, DIM) : c);
    const outline = (thing) => (opts.selected?.has(thing) || opts.marked?.has(thing) || this.lit.has(thing) ? [light(thing), 3.2] : opts.hover === thing ? [theme.accent, 2.2] : [theme.edge, 1.1]);

    for (const a of mol.atoms) {
      if (hidden(a)) continue;
      const r = atomRadius(a, style), [edge, width] = outline(a), off = this.dim.has(a);
      this.ball(a.p, r, fade(EL[a.el].color, off), fade(edge, off), width);
      if (this.lit.has(a)) this.ball(a.p, r + GLOW.wide, light(a), light(a), 0, GLOW.alpha);
      this.atoms.push({ atom: a, r });
    }
    if (style !== 'fill') {
      for (const bond of mol.bonds) {
        const { a, b } = bond;
        if (hidden(a) || hidden(b)) continue;
        const off = this.dim.has(a) || this.dim.has(b), [line, width] = outline(bond), edge = fade(line, off);
        const axis = V.sub(b.p, a.p), length = V.len(axis), n = V.scale(axis, 1 / (length || 1));
        const ra = atomRadius(a, style), rb = atomRadius(b, style);
        const mid = V.addScaled(a.p, n, style === 'stick' ? length / 2 : Math.min(length, Math.max(0, ra + (length - ra - rb) / 2)));
        let lines = [[0, sizes.rod]];
        if (bond.order === 2) lines = [[-sizes.double[1], sizes.double[0]], [sizes.double[1], sizes.double[0]]];
        if (bond.order === 3) lines = [[-sizes.triple[1], sizes.triple[0]], [0, sizes.triple[0]], [sizes.triple[1], sizes.triple[0]]];
        const side = bond.order > 1 ? bondSide(bond) : [0, 0, 0];
        for (const [aside, r] of lines) {
          const s = V.scale(side, aside);
          this.rod(V.add(a.p, s), V.add(mid, s), r, fade(EL[a.el].color, off), edge, width);
          this.rod(V.add(mid, s), V.add(b.p, s), r, fade(EL[b.el].color, off), edge, width);
        }
        const thick = bond.order === 1 ? sizes.rod : bond.order === 2 ? sizes.double[1] + sizes.double[0] : sizes.triple[1] + sizes.triple[0];
        if (this.lit.has(bond)) this.rod(a.p, b.p, thick + GLOW.wide * 0.6, light(bond), light(bond), 0, GLOW.alpha);
        this.bonds.push({ bond, r: thick });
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
    for (const bond of this.hbonds) this.dashes(bond, style, theme.hbond, theme.edge);
    this.symmetry = opts.symmetry || null;
    if (this.symmetry) this.elements(this.symmetry, theme);
    if (this.dipole?.dir) this.arrow(this.dipole, opts.back, theme.dipole, theme.edge);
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

/** The hydrogen bond whose dashes are at (x, y), or null. Those of space-filling atoms are seen through the atoms; else an atom or bond goes first. */
export function pickDashes(camera, scene, x, y, slack, style) {
  if (style !== 'fill' && pick(camera, scene, x, y, 0)) return null;
  let best = null, miss = slack;
  for (const { bond, from, to } of scene.dashed) {
    const a = camera.project(from), b = camera.project(to);
    if (!a || !b) continue;
    const ux = b.x - a.x, uy = b.y - a.y, t = Math.max(0, Math.min(1, ((x - a.x) * ux + (y - a.y) * uy) / (ux * ux + uy * uy || 1)));
    const d = Math.hypot(x - a.x - ux * t, y - a.y - uy * t) - DASH.wide * a.scale;
    if (d < miss) { miss = d; best = bond; }
  }
  return best;
}

/** The flat layer: element symbols, charges, δ+ and δ− (when the scene has a dipole), R and S, measurements.
 *  opts: { labels: 'none' | 'hetero' | 'all', stereo: Map atom or bond to text, measure: [atom…], ranks: { from: a point, list: [{ atom, text, tone }…] } CIP priorities, or the places of the groups on a ring, group: the point group to name in the corner, theme, ratio } */
export function drawOverlay(ctx, camera, scene, opts) {
  const { theme } = opts;
  ctx.setTransform(opts.ratio, 0, 0, opts.ratio, 0, 0);
  ctx.clearRect(0, 0, camera.w, camera.h);
  const spots = scene.atoms.map(({ atom, r }) => ({ atom, r, s: camera.project(atom.p) })).filter((t) => t.s);
  const badges = [];                                 // where they are: δ+ and δ− keep clear of them
  const label = (text, x, y, fill, ink) => { badge(ctx, text, x, y, fill, ink); badges.push({ x, y }); };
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
    if (atom.q) label((Math.abs(atom.q) > 1 ? Math.abs(atom.q) : '') + (atom.q > 0 ? '+' : '−'), s.x + R * 0.8 + 5, s.y - R * 0.8 - 5, atom.q > 0 ? theme.plus : theme.minus, '#fff');
    if (mark) label(mark, s.x + R * 0.8 + 6, s.y + R * 0.8 + 6, theme.badge, theme.badgeText);
  }
  if (opts.stereo) {
    for (const { bond } of scene.bonds) {
      const mark = opts.stereo.get(bond);
      if (!mark) continue;
      const m = camera.project(V.lerp(bond.a.p, bond.b.p, 0.5));
      if (m) label(mark, m.x, m.y - 16, theme.badge, theme.badgeText);
    }
  }
  scene.ranks = [];
  if (opts.ranks) {                                  // on the far side from the centre, also of an atom that something hides: 4 is behind the centre when all is as it should be
    const c = camera.project(opts.ranks.from);
    for (const { atom, text, tone } of opts.ranks.list) {
      const s = camera.project(atom.p);
      if (!s || !c) continue;
      const dx = s.x - c.x, dy = s.y - c.y, l = Math.hypot(dx, dy), [ux, uy] = l > 6 ? [dx / l, dy / l] : [-0.8, -0.6];
      const R = (scene.atoms.find((t) => t.atom === atom)?.r || 0) * s.scale + 12, x = s.x + ux * R, y = s.y + uy * R;
      label(text, x, y, theme.cipCss[tone], theme.badgeText);
      scene.ranks.push({ atom, text, x, y });
    }
  }
  scene.signs = [];
  if (scene.symmetry) signs(ctx, camera, scene, badges, theme);
  if (opts.group) {
    const x = camera.inset.left + 16, y = camera.inset.top + 18, [letter, ...rest] = opts.group;
    symbol(ctx, letter, rest.join(''), x + symbol(ctx, 'Symmetry ', '', x, y, 15, theme.softCss, theme.halo), y, 19, theme.inkCss, theme.halo);
    ctx.textAlign = 'center';
  }
  scene.marks = [];
  if (scene.dipole) deltas(ctx, camera, scene, spots.filter((t) => scene.dipole.marks.has(t.atom) && !covered(t)), spots, badges, theme);
}

/** Writes a symbol with a small figure or letter low after it, from x on; returns how wide it is. */
function symbol(ctx, letter, sub, x, y, size, ink, halo) {
  ctx.textAlign = 'left';
  ctx.lineWidth = 3.5; ctx.strokeStyle = halo; ctx.fillStyle = ink;
  let at = x;
  for (const [text, px, down] of [[letter, size, 0], [sub, size * 0.72, size * 0.28]]) {
    ctx.font = `650 ${px}px system-ui, sans-serif`;
    ctx.strokeText(text, at, y + down); ctx.fillText(text, at, y + down);
    at += ctx.measureText(text).width;
  }
  return at - x;
}

/** The symbols of the elements of symmetry: at an end of its axis, a corner of its plane, beside the centre. Where there is no room, none. */
function signs(ctx, camera, scene, badges, theme) {
  const { axes, planes, centre, middle } = scene.symmetry, { inset } = camera;
  const alone = axes.length + planes.length + !!centre === 1;
  const write = ({ letter, sub }, places, ink) => {
    for (const [k, p] of [...places, ...(alone ? places : [])].entries()) {      // one by itself gets its symbol, over an atom if need be
      const s = camera.project(p);
      if (!s || s.x < inset.left + 14 || s.x > camera.w - inset.right - 14 || s.y < inset.top + 10 || s.y > camera.h - inset.bottom - 10) continue;
      if ([...scene.signs, ...badges].some((m) => Math.hypot(s.x - m.x, s.y - m.y) < 24)) continue;
      if (k < places.length && scene.atoms.some(({ atom, r }) => { const a = camera.project(atom.p); return a && Math.hypot(s.x - a.x, s.y - a.y) < r * a.scale + 6; })) continue;
      symbol(ctx, letter, sub, s.x - 9, s.y, 15, ink, theme.halo);
      scene.signs.push({ text: letter + sub, x: s.x, y: s.y });
      return;
    }
  };
  const out = (p, more) => { const d = V.sub(p, middle); return V.addScaled(p, V.norm(d), more); };
  if (centre) { const { right, up } = camera.axes(), away = 26 / (camera.project(middle)?.scale || 26); write(centre.kind, [[0.8, 0.8], [-0.8, 0.8], [0.8, -0.8], [-0.8, -0.8]].map(([a, b]) => V.addScaled(V.addScaled(middle, right, a * away), up, b * away)), theme.centreCss); }
  for (const { kind, from, to } of axes) write(kind, [out(to, 0.25), out(from, 0.25)], theme.axisCss);
  for (const { kind, u, v } of planes) write(kind, [[1, 1], [1, -1], [-1, 1], [-1, -1]].map(([s, t]) => V.addScaled(V.addScaled(middle, u, s * 0.93), v, t * 0.93)), theme.planeCss);
  ctx.textAlign = 'center';
}

/** δ+ and δ− beside their atoms: away from the bonds, or the nearest place around the atom that is free. */
function deltas(ctx, camera, scene, list, spots, badges, theme) {
  const { from, to, marks } = scene.dipole, where = new Map(spots.map((t) => [t.atom, t]));
  const a = from && camera.project(from), b = from && camera.project(to);
  const fromArrow = (x, y) => {
    if (!a || !b) return Infinity;
    const ux = b.x - a.x, uy = b.y - a.y, t = Math.max(0, Math.min(1, ((x - a.x) * ux + (y - a.y) * uy) / (ux * ux + uy * uy || 1)));
    return Math.hypot(x - a.x - ux * t, y - a.y - uy * t) - HEAD.wide * a.scale;
  };
  ctx.font = '650 14px system-ui, sans-serif';
  ctx.lineWidth = 3.5;
  ctx.strokeStyle = theme.halo;
  for (const t of list) {
    const { atom, s } = t, R = t.r * s.scale + 11;
    let ux = 0, uy = 0;
    for (const n of neighbours(atom)) {
      const o = where.get(n);
      if (!o) continue;
      const l = Math.hypot(s.x - o.s.x, s.y - o.s.y) || 1;
      ux += (s.x - o.s.x) / l; uy += (s.y - o.s.y) / l;
    }
    const out = Math.hypot(ux, uy) > 0.15 ? Math.atan2(uy, ux) : -Math.PI * 0.75;
    let best = null;
    for (const turn of [0, 0.6, -0.6, 1.2, -1.2, 1.8, -1.8, 2.4, -2.4, Math.PI]) {
      const x = s.x + R * Math.cos(out + turn), y = s.y + R * Math.sin(out + turn);
      const room = Math.min(fromArrow(x, y) - 9,
        ...spots.map((o) => (o === t ? Infinity : Math.hypot(x - o.s.x, y - o.s.y) - o.r * o.s.scale - 8)),
        ...[...scene.marks, ...scene.signs, ...badges].map((m) => Math.hypot(x - m.x, y - m.y) - 19));
      if (!best || room > best.room) best = { x, y, room };
      if (room >= 0) break;
    }
    const plus = marks.get(atom) > 0, text = plus ? 'δ+' : 'δ−';
    ctx.strokeText(text, best.x, best.y);
    ctx.fillStyle = plus ? theme.plus : theme.minus;
    ctx.fillText(text, best.x, best.y);
    scene.marks.push({ atom, text, x: best.x, y: best.y });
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
