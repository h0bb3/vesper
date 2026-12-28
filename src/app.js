// The page: what a tap or a drag does with each tool, the panels, undo, saving, and the loop that draws.
import { Molecule, neighbours, other } from './molecule.js';
import { perceive, formula, formulaText, functionalGroups, GROUP_KINDS, hBondCounts, hydrogenBonds, missingHydrogens, molarMass, polarityWords } from './chem.js';
import { ForceField, KJ } from './forcefield.js';
import * as build from './builder.js';
import { EL, tableCell } from './periodic.js';
import { Renderer } from './renderer.js';
import { Camera, Scene, pick, pickDashes, drawOverlay, dipoleArrow, symmetryShapes } from './view.js';
import { stereoLabels, isOwnMirror, siteGroups, siteView, siteWhys, siteWords, stereoDetails, stereoSites, stereoSvg } from './stereo.js';
import { chairWords, flipRing, groupWords, isBoat, kindNote, PLACES, ringConformations, ringSvg, ringView, toneOf } from './rings.js';
import { parseMol, records, writeMol, writeSdf, writeXyz, pack, unpack, toSmiles } from './formats.js';
import { skeletalSvg } from './skeletal.js';
import { newman, newmanSvg, conformation, angleText, reference, along } from './newman.js';
import { irBands, irMissing, irNone, irSvg, strengthText } from './ir.js';
import { nmrMissing, nmrNone, nmrSignals, nmrSvg, shiftText, signalText, NUCLEI } from './nmr.js';
import { heightText, lossText, massSpectrum, msNone, msNotes, msSvg, mzText, nitrogenRule, peakText } from './ms.js';
import { howText, lightText, strengthText as uvStrength, uvNone, uvNotes, uvSvg, uvVis } from './uvvis.js';
import { drugNone, drugNotes, drugProfile, drugSvg } from './druglike.js';
import { acidSites, acidNone, acidSvg, applyPh, formAt, formText, isAt, isoelectric, lostAt, pkaText, shareText, LOW, HIGH } from './acidbase.js';
import { binaryStl, MM } from './stl.js';
import { Skin, surfaceRadius } from './surface.js';
import { symmetry, symmetryWords, kindWords } from './symmetry.js';
import * as V from './vec.js';

const ICON = {
  build: '<circle cx="9" cy="14.5" r="5"/><path d="M18 3.5v7M14.5 7h7"/>',
  erase: '<path d="M4.5 15.5 13 7a2 2 0 0 1 2.8 0l3.2 3.2a2 2 0 0 1 0 2.8L13 19H8z"/><path d="m9.5 10.5 5 5M13 19h7"/>',
  move: '<path d="M12 3v18M3 12h18M12 3 9.5 5.5M12 3l2.5 2.5M12 21l-2.5-2.5M12 21l2.5-2.5M3 12l2.5-2.5M3 12l2.5 2.5M21 12l-2.5-2.5M21 12l-2.5 2.5"/>',
  twist: '<path d="M3 12h18"/><path d="M7.5 8a6.5 6.5 0 0 1 9 0M16.5 16a6.5 6.5 0 0 1-9 0"/><path d="M16.8 4.6V8h-3.4M7.2 19.4V16h3.4"/>',
  inspect: '<path d="M3.5 15 15 3.5l5.5 5.5L9 20.5z"/><path d="m7 11.5 2 2M10 8.5l2 2M13 5.5l2 2"/>',
  undo: '<path d="M8 5.5 3.5 10 8 14.5"/><path d="M3.5 10H14a5.5 5.5 0 0 1 0 11h-3"/>',
  redo: '<path d="M16 5.5 20.5 10 16 14.5"/><path d="M20.5 10H10a5.5 5.5 0 0 0 0 11h3"/>',
  menu: '<path d="M4 7h16M4 12h16M4 17h16"/>',
  tidy: '<path d="m10 3 1.8 5.2L17 10l-5.2 1.8L10 17l-1.8-5.2L3 10l5.2-1.8z"/><path d="m18 15 .9 2.1L21 18l-2.1.9L18 21l-.9-2.1L15 18l2.1-.9z"/>',
  fit: '<path d="M4 9V4h5M20 9V4h-5M4 15v5h5M20 15v5h-5"/>',
  look: '<path d="M2 12s3.6-7 10-7 10 7 10 7-3.6 7-10 7S2 12 2 12z"/><circle cx="12" cy="12" r="3"/>',
  close: '<path d="M6 6l12 12M18 6 6 18"/>',
  plus: '<path d="M12 5v14M5 12h14"/>',
  book: '<path d="M5 4h10a3 3 0 0 1 3 3v13H8a3 3 0 0 1-3-3z"/><path d="M5 17a3 3 0 0 1 3-3h10"/>',
  search: '<circle cx="11" cy="11" r="6.5"/><path d="m16 16 4.5 4.5"/>',
  file: '<path d="M6 3h8l4 4v14H6z"/><path d="M14 3v4h4"/>',
  save: '<path d="M5 4h11l3 3v13H5z"/><path d="M8 4v5h7V4M8 20v-6h8v6"/>',
  link: '<path d="M10 14a4 4 0 0 0 5.7 0l3-3a4 4 0 0 0-5.7-5.7l-1 1"/><path d="M14 10a4 4 0 0 0-5.7 0l-3 3a4 4 0 0 0 5.7 5.7l1-1"/>',
  down: '<path d="M12 4v11M7.5 10.5 12 15l4.5-4.5M5 20h14"/>',
  cube: '<path d="M12 3.5 19.4 7.75v8.5L12 20.5l-7.4-4.25v-8.5z"/><path d="M4.6 7.75 12 12l7.4-4.25M12 12v8.5"/>',
  hexagon: '<path d="M12 3.5 19.4 7.75v8.5L12 20.5l-7.4-4.25v-8.5z"/><path d="M12 6.8 16.5 9.4M16.5 14.6 12 17.2M7.4 9.4v5.2"/>',
  image: '<rect x="3.5" y="5" width="17" height="14" rx="2"/><circle cx="9" cy="10" r="1.6"/><path d="m5 17 5-4.5 3.5 3 2.5-2 3.5 3.5"/>',
  info: '<circle cx="12" cy="12" r="8.5"/><path d="M12 11v5.5M12 7.6v.2"/>',
  agent: '<rect x="4.5" y="8" width="15" height="11" rx="3"/><path d="M12 8V4.5M2.5 12.5v3M21.5 12.5v3"/><circle cx="12" cy="3.6" r=".9"/><path d="M9.3 12.4v1.6M14.7 12.4v1.6"/>',
  atom: '<circle cx="12" cy="12" r="2.2"/><ellipse cx="12" cy="12" rx="9" ry="4"/><ellipse cx="12" cy="12" rx="9" ry="4" transform="rotate(60 12 12)"/><ellipse cx="12" cy="12" rx="9" ry="4" transform="rotate(120 12 12)"/>',
  mirror: '<path d="M12 3v3M12 10.5v3M12 18v3"/><path d="M8.5 6.5v11h-6zM15.5 6.5v11h6z"/>',
  bin: '<path d="M5 7h14M10 7V4h4v3M7 7l1 13h8l1-13"/>',
  table: '<path d="M3 5h4.5v5h9V5H21v14H3z"/><path d="M3 14.5h18M9 10v9M15 10v9"/>',
};
const icon = (name) => `<svg class="i" viewBox="0 0 24 24" aria-hidden="true">${ICON[name]}</svg>`;
const $ = (sel, root = document) => root.querySelector(sel);
const esc = (s) => String(s).replace(/[&<>"]/g, (c) => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' }[c]));
const DEG = 180 / Math.PI;

const store = {
  get(key, fallback) {
    try { const v = localStorage.getItem('vesper.' + key); return v == null ? fallback : JSON.parse(v); } catch (e) { return fallback; }
  },
  set(key, value) {
    try { localStorage.setItem('vesper.' + key, JSON.stringify(value)); return true; } catch (e) { return false; }      // full, or private mode
  },
};

const settings = Object.assign({ style: 'ball', labels: 'hetero', pairs: false, polarity: false, surface: false, hbonds: false, symmetry: false, hydrogens: true, stereo: true, autoH: true, theme: 'auto' }, store.get('settings', {}));
build.settings.autoH = settings.autoH;

const state = {
  mol: new Molecule(), name: '', tool: 'build', element: 6, group: null,
  selected: [], twist: null, hover: null, ghost: null,
  groups: null,                                       // the card of functional groups, of symmetry, of the infrared, an NMR, the mass or the UV–Vis spectrum or of acids and bases: see showGroups, showElement, showBand, showSignal, showPeak, showUv, showStereo, showRing and showAcid
  history: [], at: -1, ff: null, relax: null, fly: null, welcome: false,
  centre: [0, 0, 0], radius: 2, room: 0, insetTo: null,
};

const glCanvas = $('#gl'), overCanvas = $('#over'), octx = overCanvas.getContext('2d');
let renderer;
try {
  renderer = new Renderer(glCanvas);
} catch (e) {
  document.body.insertAdjacentHTML('beforeend', '<p class="plain">Vesper draws with WebGL2, which this browser does not offer. A current Chrome, Firefox, Safari or Edge will run it.</p>');
  throw e;
}
const camera = new Camera(), scene = new Scene(), skin = new Skin();
let theme = {}, ratio = 1;

function readTheme() {
  const css = getComputedStyle(document.documentElement);
  const text = (name) => css.getPropertyValue(name).trim();
  const rgb = (name) => { const h = text(name).replace('#', ''); return [0, 2, 4].map((i) => parseInt(h.slice(i, i + 2), 16) / 255); };
  theme = {
    top: rgb('--bg-top'), bottom: rgb('--bg-bottom'), fog: rgb('--fog'), edge: rgb('--edge'), accent: rgb('--accent'), pair: rgb('--pair'), dot: rgb('--dot'), dipole: rgb('--dipole'), hbond: rgb('--hbond'), axis: rgb('--axis'), plane: rgb('--plane'), centre: rgb('--centre'),
    cip: [1, 2, 3, 4].map((k) => rgb(`--cip${k}`)), cipCss: [1, 2, 3, 4].map((k) => text(`--cip${k}`)),
    axisCss: text('--axis'), planeCss: text('--plane'), centreCss: text('--centre'),
    accentCss: text('--accent'), softCss: text('--soft'), inkCss: text('--ink'), plus: text('--plus'), minus: text('--minus'), badge: text('--badge'), badgeText: text('--badge-ink'), halo: text('--fog'),
  };
}

const darkDevice = matchMedia('(prefers-color-scheme: dark)');
/** Light or dark, as chosen or as the device asks: the root says which to the styles, the browser's own bar follows,
 *  and what WebGL draws with is read anew. */
function applyTheme() {
  const dark = settings.theme === 'auto' ? darkDevice.matches : settings.theme === 'dark';
  document.documentElement.dataset.theme = dark ? 'dark' : 'light';
  $('meta[name="theme-color"]').content = dark ? '#10122b' : '#f4f2ec';
  readTheme();
}

function layout() {
  const w = window.innerWidth, h = window.innerHeight;
  ratio = Math.min(window.devicePixelRatio || 1, 2);
  renderer.resize(w, h, ratio);
  overCanvas.width = Math.round(w * ratio); overCanvas.height = Math.round(h * ratio);
  camera.w = w; camera.h = h;
  state.room = 0;
  state.insetTo = null;
  camera.inset.top = $('#top').offsetHeight + 6;
  Object.assign(camera.inset, freeRoom());
  drawCurve();
  redraw();
}

/** How much of the screen the bars and the card take, below and at the sides. While a tool stays the same the part
    below only grows, so that the molecule does not shift under the finger from one tap to the next. */
function freeRoom() {
  const card = $('#card'), w = window.innerWidth, h = window.innerHeight;
  const beside = !card.hidden && getComputedStyle(card).position === 'fixed';      // on a low, wide screen (style.css)
  const tops = [...(beside ? [] : [card]), $('#scale'), $('#hint'), $('#strip'), $('#tools')].map((e) => e.getBoundingClientRect()).filter((r) => r.height).map((r) => r.top);
  state.room = Math.max(state.room, h - Math.min(...tops) + 6);
  const bottom = Math.min(state.room, h * 0.72), side = w - $('#side').getBoundingClientRect().left + 6;
  return {
    bottom,
    left: beside ? card.getBoundingClientRect().right + 6 : 0,
    right: beside || ((settings.surface || shownElements().length) && w - 2 * side < h - bottom - camera.inset.top) ? side : 0,      // the surface, or an axis or plane, would reach in under the buttons on a narrow screen
  };
}

// ---- the loop

let raf = 0;
function redraw() {
  if (!raf) raf = requestAnimationFrame(frame);
}

function frame(now) {
  raf = 0;
  let more = false;
  if (state.relax) more = relaxStep() || more;
  if (state.twist && state.twist.scan && !state.twist.scan.done) more = scanStep() || more;
  if (state.fly) more = flyStep(now) || more;
  if (state.insetTo != null) {
    const to = state.insetTo, at = camera.inset, sides = Object.keys(to);
    if (matchMedia('(prefers-reduced-motion: reduce)').matches || sides.every((k) => Math.abs(to[k] - at[k]) < 0.5)) {
      Object.assign(at, to);
      state.insetTo = null;
      keepInView();
    } else {
      for (const k of sides) at[k] += (to[k] - at[k]) * 0.3;
      more = true;
    }
  }
  draw();
  if (more || skin.late) redraw();
}

function draw() {
  const site = litStereo(), ring = !site && litRing(), ranks = site ? ranksOf(site) : ring ? placesOf(ring) : null;
  const lit = litGroup() || litBand() || litSignal() || litPeak() || litUv() || litDrug() || litSite() || ranks;
  scene.build(state.mol, {
    style: settings.style, pairs: settings.pairs, polarity: settings.polarity, hbonds: settings.hbonds, back: camera.axes().back, hydrogens: settings.hydrogens, theme,
    selected: new Set(state.selected), marked: new Set(state.twist ? [state.twist.bond] : []), lit: new Set(lit ? [...lit.atoms, ...lit.bonds] : []), tint: ranks?.tint, shown: new Set(ranks?.places ? ranks.atoms : ranks?.list.map((x) => x.atom)), dim: new Set(lit?.gone || []), hover: state.hover, ghost: state.ghost, symmetry: elementShapes(),
  });
  if (settings.surface) scene.skin = skin.of(state.mol, !!state.relax || curveHeld || gesture?.kind === 'twist');
  else { skin.clear(); scene.skin = null; }
  let near = Infinity, far = -Infinity;
  for (const { atom, r } of scene.atoms) { const d = camera.depthOf(atom.p); near = Math.min(near, d - r); far = Math.max(far, d + r); }
  if (!scene.atoms.length) { near = camera.dist; far = near + 1; }
  renderer.draw({
    view: camera.view(), proj: camera.proj(), pixel: 2 * Math.tan(camera.fov / 2) / camera.h, depth: [near, Math.max(far, near + 9)],
    top: theme.top, bottom: theme.bottom, fog: theme.fog,
    balls: scene.balls, ballCount: scene.ballCount, rods: scene.rods, rodCount: scene.rodCount, cones: scene.cones, coneCount: scene.coneCount,
    veilRods: scene.veilRods, veilRodCount: scene.veilRodCount, veilCones: scene.veilCones, veilConeCount: scene.veilConeCount,
    veilBalls: scene.veilBalls, veilBallCount: scene.veilBallCount, sheets: scene.sheets, sheetCount: scene.sheetCount,
    glassBalls: scene.glassBalls, glassBallCount: scene.glassBallCount, glassRods: scene.glassRods, glassRodCount: scene.glassRodCount, skin: scene.skin, skinDense: settings.style === 'fill' ? 0.6 : 0.38,      // space-filling atoms would outshine a clear one
  });
  drawOverlay(octx, camera, scene, {
    labels: settings.labels, stereo: settings.stereo && !ring ? stereoLabels(state.mol) : null, theme, ratio, ranks, group: settings.symmetry && !state.welcome && state.mol.atoms.length ? symmetry(state.mol).name : null,
    measure: state.tool === 'inspect' ? state.selected : state.twist ? [state.twist.i, state.twist.j, state.twist.k, state.twist.l] : null,
  });
}

function bounds() {
  const atoms = state.mol.atoms;
  if (!atoms.length) { state.centre = [0, 0, 0]; state.radius = 2; return; }
  state.centre = state.mol.centroid();
  state.radius = Math.max(...atoms.map((a) => V.dist(a.p, state.centre) + drawnAround(a)), ...drawnEnds().map((p) => V.dist(p, state.centre)));
}

/** How far what is drawn reaches from the middle of an atom. The surface bulges a little more between atoms. */
const drawnAround = (a) => (settings.surface ? surfaceRadius(a.el) + 0.15 : settings.style === 'fill' ? EL[a.el].vdw : 0.6);

/** The ends of the dipole's arrow, of axes and of mirror planes, when they are shown: they reach outside the atoms and must fit on the screen too. */
function drawnEnds() {
  const arrow = settings.polarity && state.mol.atoms.length ? dipoleArrow(state.mol, settings.style) : null;
  return [...(arrow?.dir ? [arrow.from, arrow.to] : []), ...(elementShapes()?.points || [])];
}

/** From how far the whole molecule shows. A small molecule is not blown up to fill the screen. */
const fitDistance = () => camera.distanceFor(Math.max(3.2, state.radius + 0.5));

function flyTo(to, ms = 380) {
  state.fly = { from: camera.state(), to: { target: to.target || camera.target, q: to.q || camera.q, dist: to.dist || camera.dist }, t0: performance.now(), ms };
  redraw();
}

function flyStep(now) {
  const f = state.fly, t = Math.min(1, (now - f.t0) / f.ms), ease = t * t * (3 - 2 * t);
  camera.set(Camera.mix(f.from, f.to, matchMedia('(prefers-reduced-motion: reduce)').matches ? 1 : ease));
  if (t >= 1) state.fly = null;
  return t < 1;
}

/** A way of looking at the molecule that shows the most of it: its long side along the long side of the screen
    and its flat side towards the eye, then turned a little so that it reads as a solid thing. */
function bestView() {
  const atoms = state.mol.atoms;
  if (atoms.length < 3) return showArrow(camera.q);
  const [long, second] = V.spreadAxes(atoms.map((a) => a.p));
  const wide = camera.w - camera.inset.left - camera.inset.right > camera.h - camera.inset.top - camera.inset.bottom;
  const right = wide ? long : second, up = wide ? second : V.scale(long, -1);
  const q = V.qFromBasis(right, up, V.cross(right, up));
  return showArrow(V.qNorm(V.qMul(V.qMul(V.qFromAxis([1, 0, 0], 0.3), V.qFromAxis([0, 1, 0], -0.4)), q)));
}

/** The view q, turned just enough that the arrow of the dipole, when it is shown, does not point straight at the eye or away
    from it: the flat side of ammonia is the one where nothing of its arrow can be seen. */
function showArrow(q) {
  const dir = settings.polarity && state.mol.atoms.length ? dipoleArrow(state.mol, settings.style).dir : null;
  if (!dir) return q;
  const v = V.qRotate(q, dir), most = 0.5, flat = Math.hypot(v[0], v[1]);
  if (Math.abs(v[2]) <= most) return q;
  const towards = flat > 1e-3 ? Math.atan2(v[1], v[0]) : Math.PI / 2, atoms = state.mol.atoms;
  let best = null;
  for (const turn of [0, 0.4, -0.4, 0.8, -0.8]) {               // the nearest one that hides no atom behind another
    const a = towards + turn, wide = Math.sqrt(1 - most * most), to = [wide * Math.cos(a), wide * Math.sin(a), Math.sign(v[2]) * most];
    const view = V.qNorm(V.qMul(V.qFromAxis(V.norm(V.cross(v, to)), Math.acos(Math.min(1, V.dot(v, to)))), q));
    if (atoms.length > 60) return view;
    const flatly = atoms.map((x) => V.qRotate(view, x.p));
    let gap = Infinity;
    flatly.forEach((p, i) => { for (let j = 0; j < i; j++) gap = Math.min(gap, Math.hypot(p[0] - flatly[j][0], p[1] - flatly[j][1])); });
    if (!best || gap > best.gap) best = { gap, view };
    if (gap > 0.5) break;
  }
  return best.view;
}

/** Brings the molecule back into the free part of the screen when some of it has left; `all`: fit it exactly. */
function keepInView(all = false) {
  if (!state.mol.atoms.length) return;
  bounds();
  const need = fitDistance(), edge = 14, i = camera.inset;
  const reach = (a) => (settings.surface ? surfaceRadius(a.el) : 0);        // the surface is to be seen whole, not only the atoms in it
  const out = [...state.mol.atoms.map((a) => [a.p, reach(a)]), ...drawnEnds().map((p) => [p, 0])].some(([p, r]) => {
    const s = camera.project(p), far = s && Math.max(edge, r * s.scale);
    return !s || s.x < i.left + far || s.x > camera.w - i.right - far || s.y < i.top + far || s.y > camera.h - i.bottom - far;
  });
  if (all || out) flyTo({ target: state.centre.slice(), q: state.fly?.to.q, dist: all ? need : Math.max(need, camera.dist) });      // a turn under way goes on
}

// ---- settling the shape

function startRelax() {
  state.ff = new ForceField(state.mol);
  state.relax = { steps: 0 };
  $('#tidy').classList.add('busy');
  redraw();
}

function relaxStep() {
  const ff = state.ff, t0 = performance.now();
  do { ff.step(5); state.relax.steps += 5; } while (performance.now() - t0 < 7 && !(ff.settled && !ff.pins.length));
  ff.sync();
  if (state.tool === 'inspect' || state.twist || state.groups) showCard();
  if ((ff.settled && !ff.pins.length) || (state.relax.steps > 8000 && !ff.pins.length)) {
    state.relax = null;
    $('#tidy').classList.remove('busy');
    if (state.twist) { state.twist.energy = (ff.energy() - ff.parts.held) * KJ; showCard(); }
    remember();
    keepInView();
    return false;
  }
  return true;
}

// ---- history

const snapshot = () => JSON.stringify({ m: state.mol.toJSON(), name: state.name });

/** The latest step of the history takes the shape the molecule has settled into, and the page keeps it. */
function remember() {
  if (state.at >= 0) state.history[state.at] = snapshot();
  store.set('current', { m: state.mol.toJSON(), name: state.name });
}

function commit({ relax = true } = {}) {
  state.history.length = state.at + 1;
  state.history.push(snapshot());
  if (state.history.length > 200) state.history.shift();
  state.at = state.history.length - 1;
  changed(relax);
}

function changed(relax) {
  state.groups = null;
  bounds();
  if (relax) startRelax(); else { state.relax = null; $('#tidy').classList.remove('busy'); remember(); }
  refresh();
  redraw();
}

function travel(to) {
  if (to < 0 || to >= state.history.length) return;
  state.at = to;
  const s = JSON.parse(state.history[to]);
  state.mol.assign(Molecule.fromJSON(s.m));
  state.name = s.name;
  state.selected = []; state.twist = null; state.hover = null; state.relax = null; state.groups = null;
  $('#tidy').classList.remove('busy');
  bounds();
  store.set('current', { m: state.mol.toJSON(), name: state.name });
  refresh();
  keepInView();
  redraw();
}

let filesAsked = 0;                                   // goes up at each choice of a file, a molecule or a panel: a file still being read then opens no more

/** Puts a whole new molecule on the table (an example, a file, a link). */
function open(mol, name, { relax = false } = {}) {
  filesAsked++;
  if (state.welcome) { state.welcome = false; state.room = 0; store.set('seen', true); }      // the welcome speaks of methane
  state.mol.assign(mol);
  state.name = name || '';
  state.selected = []; state.twist = null; state.hover = null;
  commit({ relax });
  flyTo({ target: state.centre.slice(), q: bestView(), dist: fitDistance() });
}

/** Does one edit and keeps it, or says why it could not be done. */
function act(result) {
  if (result.ok) { state.name = ''; commit(); return true; }
  toast(result.why);
  return false;
}

// ---- words on screen

let toastTimer = 0;
function toast(text, ms = 2600) {
  const t = $('#toast');
  t.textContent = text;
  t.classList.add('on');
  clearTimeout(toastTimer);
  toastTimer = setTimeout(() => t.classList.remove('on'), ms);
  return text;
}

const COMMON = [6, 7, 8, 1, 9, 17, 35, 53, 16, 15, 5, 14];
const lower = (z) => EL[z].name.toLowerCase();

function hintText() {
  if (state.tool === 'build') {
    if (!state.mol.atoms.length) return 'Tap anywhere to put down the first atom';
    if (state.group) return `Tap a hydrogen to put ${state.group.name.toLowerCase()} in its place`;
    return `Tap an atom to make it ${lower(state.element)} · tap a bond to change it · drag from an atom to add or join`;
  }
  if (state.tool === 'erase') return 'Tap an atom or a bond to remove it';
  if (state.tool === 'move') return 'Drag an atom: the rest follows and settles';
  if (state.tool === 'twist') return state.twist ? 'Drag an atom, or along the curve, to turn the bond' : 'Tap a bond to turn the molecule around it';
  return 'Tap one atom for its details · two for a distance · three for an angle · four for a dihedral';
}

function refresh() {
  const mol = state.mol;
  $('#formula-text').textContent = mol.atoms.length ? (state.name || formulaText(mol)) : 'Nothing yet';
  $('#mass-text').textContent = mol.atoms.length ? (state.name ? formulaText(mol) : `${molarMass(mol).toFixed(2)} g/mol`) : '';
  $('#undo').disabled = state.at <= 0;
  $('#redo').disabled = state.at >= state.history.length - 1;
  for (const b of document.querySelectorAll('#tools button')) b.classList.toggle('on', b.dataset.tool === state.tool);
  const strip = $('#strip'), held = strip.contains(document.activeElement) && document.activeElement;
  if (state.tool === 'build') {
    const list = COMMON.includes(state.element) ? COMMON : [state.element, ...COMMON];
    const left = strip.firstChild ? strip.firstChild.scrollLeft : 0;
    strip.innerHTML = `<div class="els">${list.map((z) => `<button class="chip${!state.group && z === state.element ? ' on' : ''}" data-el="${z}" title="${EL[z].name}"><i class="dot" style="background:#${EL[z].hex}"></i>${EL[z].sym}</button>`).join('')}</div>`
      + `<button class="chip" data-act="table" title="All the elements" aria-label="All the elements">${icon('table')}</button>`
      + `<button class="chip wide${state.group ? ' on' : ''}" data-act="groups">${state.group ? esc(state.group.name) : 'Groups'}</button>`;
    strip.firstChild.scrollLeft = left;
    if (held) twin(held)?.focus({ preventScroll: true });
  } else strip.innerHTML = '';
  $('#hint').textContent = hintText();
  $('#scale').hidden = !settings.surface || !mol.atoms.length || state.welcome;      // the welcome needs the room
  for (const b of document.querySelectorAll('#groups [data-group]')) {      // the open panel, when undo puts the marking out behind it
    const on = litGroup()?.name === b.dataset.group;
    b.classList.toggle('on', on);
    b.setAttribute('aria-pressed', on);
  }
  for (const b of document.querySelectorAll('#symmetry [data-element]')) {
    const on = litKind()?.key === b.dataset.element;
    b.classList.toggle('on', on);
    b.setAttribute('aria-pressed', on);
  }
  for (const b of document.querySelectorAll('#ir button[data-key]')) {
    const on = litBand()?.key === b.dataset.key;
    b.classList.toggle('on', on);
    b.setAttribute('aria-pressed', on);
  }
  for (const b of document.querySelectorAll('#nmr button[data-key]')) {
    const on = litSignal()?.key === b.dataset.key;
    b.classList.toggle('on', on);
    b.setAttribute('aria-pressed', on);
  }
  for (const b of document.querySelectorAll('#ms button[data-key]')) {
    const on = litPeak()?.key === b.dataset.key;
    b.classList.toggle('on', on);
    b.setAttribute('aria-pressed', on);
  }
  for (const b of document.querySelectorAll('#uv button[data-key]')) {
    const on = litUv()?.key === b.dataset.key;
    b.classList.toggle('on', on);
    b.setAttribute('aria-pressed', on);
  }
  for (const b of document.querySelectorAll('#drug button[data-key]')) {
    const on = litDrug()?.key === b.dataset.key;
    b.classList.toggle('on', on);
    b.setAttribute('aria-pressed', on);
  }
  for (const b of document.querySelectorAll('#stereo button[data-key]')) {
    const on = litStereo()?.key === b.dataset.key;
    b.classList.toggle('on', on);
    b.setAttribute('aria-pressed', on);
  }
  for (const b of document.querySelectorAll('#rings .bands button')) {
    const on = litRing()?.key === b.dataset.key;
    b.classList.toggle('on', on);
    b.setAttribute('aria-pressed', on);
  }
  for (const b of document.querySelectorAll('#acid button[data-site]')) {
    const on = litSite()?.key === b.dataset.site;
    b.classList.toggle('on', on);
    b.setAttribute('aria-pressed', on);
  }
  showCard();
  layoutSoon();
}

let layoutTimer = 0;
function layoutSoon() {
  clearTimeout(layoutTimer);
  layoutTimer = setTimeout(() => {
    layoutTimer = 0;
    const room = freeRoom();
    if (Object.keys(room).some((k) => Math.abs(room[k] - camera.inset[k]) > 2)) { state.insetTo = room; redraw(); }
  }, 30);
}

const plural = (n, word) => `${n} ${word}${n === 1 ? '' : 's'}`;
const symbols = (atoms) => atoms.map((a) => EL[a.el].sym).join('–');
const BOND_WORD = ['', 'single', 'double', 'triple'];

function cardHtml() {
  const mol = state.mol;
  if (state.welcome) {
    return `<h3>Welcome to Vesper</h3>
      <p>This is methane. Build from it as you would with a model kit:</p>
      <p><b>Tap a hydrogen</b> to turn it into the atom picked below.<br><b>Tap a bond</b> to make it double, then triple.<br><b>Drag from an atom</b> to another to join them, or outwards to add one.<br><b>Drag the background</b> to turn the molecule; pinch or scroll to zoom.</p>
      <div class="row"><button class="btn main" data-act="welcome-done">Start building</button><button class="btn" data-act="examples">See examples</button></div>`;
  }
  if (openGroups()?.symmetry) return symmetryCard();
  if (openGroups()?.ir) return bandCard();
  if (openGroups()?.nmr) return signalCard();
  if (openGroups()?.ms) return peakCard();
  if (openGroups()?.uv) return uvCard();
  if (openGroups()?.drug) return drugCard();
  if (openGroups()?.acid) return acidCard();
  if (openGroups()?.stereo) return stereoCard();
  if (openGroups()?.ring) return ringCard();
  if (openGroups()) {
    const lit = litGroup();
    return `<div class="head"><h3>Functional groups</h3><button class="icon" data-act="groups-close" aria-label="Close" title="Close">${icon('close')}</button></div>
      <div class="row">${groupChips(state.groups.kinds)}</div>
      <p>${lit ? `<b>${lit.name}</b>: ${GROUP_KINDS[lit.name]}` : 'Tap a group to see where it is'}</p>`;
  }
  if (state.tool === 'twist' && state.twist) {
    const tw = state.twist, phi = V.dihedral(tw.i.p, tw.j.p, tw.k.p, tw.l.p) * DEG, seen = newman(mol, tw.j, tw.k, tw), words = conformation(seen);
    const floor = tw.scan && tw.scan.done ? tw.scan.low : null;
    const rel = floor != null && tw.energy != null ? Math.max(0, tw.energy - floor) : null;
    return `<div class="turn"><div id="newman" data-part>${newmanSvg(seen, { page: true })}</div>
      <div data-part><div class="big">${angleText(phi)} <small>dihedral <span>${symbols([tw.i, tw.j, tw.k, tw.l])}</span></small></div>
      ${words ? `<p><b>${words[0].toUpperCase()}${words.slice(1)}</b></p>` : ''}
      <p>${rel == null ? 'Working out the energy of a full turn…' : `<b>${rel.toFixed(1)} kJ/mol</b> above the lowest point of the turn`}</p></div>
      <canvas id="curve" aria-label="Energy against the angle of the turn"></canvas></div>
      <div class="row"><button class="btn" data-act="newman" title="Look along the bond in 3D">Look along</button><button class="btn" data-act="lowest" title="Go to the lowest point of the turn"${floor == null ? ' disabled' : ''}>Lowest</button><button class="btn" data-act="newman-svg" title="Save the Newman projection as an SVG file">Save SVG</button></div>`;
  }
  if (state.tool !== 'inspect' || !state.selected.length) return '';
  const s = state.selected;
  if (s.length === 1) {
    const a = s[0], d = perceive(mol).atom[a.i], el = EL[a.el], mark = stereoLabels(mol).get(a);
    const lines = [];
    if (d.sigma >= 2 && d.shape) lines.push(`<p><b>${d.shape}</b> · ${d.axe}${d.hyb ? ` · <b>${d.hyb}</b>` : ''}${d.lpShape && d.electronGeometry ? ` <span>(electron domains: ${d.electronGeometry})</span>` : ''}</p>`);
    else if (d.hyb) lines.push(`<p><b>${d.hyb}</b> hybridised</p>`);
    if (d.known) lines.push(`<p>${d.sigma} ${d.sigma === 1 ? 'neighbour' : 'neighbours'} · ${d.lp} lone ${d.lp === 1 ? 'pair' : 'pairs'}${d.conj ? ', one of them shared with the π bond next to it' : ''}${d.radical ? ' · 1 unpaired electron' : ''}</p>`);
    if (mark) lines.push(`<p>Stereocentre: <b>${mark}</b></p>`);
    if (d.over) lines.push('<p><b>More bonds than this atom has electrons for</b></p>');
    return `<h3><i class="dot" style="background:#${el.hex}"></i>${el.name} <small style="font-weight:500;color:var(--soft)">${el.sym} · ${el.mass.toFixed(3)} u</small></h3>${lines.join('')}
      <div class="row"><span>Formal charge</span><span class="step"><button data-act="charge-down" aria-label="One lower">−</button><output>${a.q > 0 ? '+' + a.q : a.q < 0 ? '−' + -a.q : '0'}</output><button data-act="charge-up" aria-label="One higher">+</button></span></div>`;
  }
  if (s.length === 2) {
    const bond = mol.bondBetween(s[0], s[1]), mark = bond && stereoLabels(mol).get(bond);
    const held = !bond && hydrogenBonds(mol).some(({ h, a }) => s.includes(h) && s.includes(a));
    return `<div class="big">${V.dist(s[0].p, s[1].p).toFixed(3)} Å <small>${held ? symbols(s).replace('–', '···') : symbols(s)} ${bond ? `${BOND_WORD[bond.order]} bond${mark ? ` · ${mark}` : ''}` : held ? 'hydrogen bond' : 'distance'}</small></div>`;
  }
  if (s.length === 3) return `<div class="big">${(V.angle(s[0].p, s[1].p, s[2].p) * DEG).toFixed(1)}° <small>angle ${symbols(s)}</small></div>`;
  return `<div class="big">${(V.dihedral(s[0].p, s[1].p, s[2].p, s[3].p) * DEG).toFixed(1)}° <small>dihedral ${symbols(s)}</small></div>`;
}

let shownCard = '';
function showCard() {
  const html = cardHtml(), card = $('#card');
  if (html !== shownCard) {
    // while a bond turns, or the pH is drawn along, only the drawing and the numbers change: the curve or the slider must stay the
    // same element under the finger, and the buttons keep the focus and a press that has begun
    const fresh = document.createElement('div'), held = ['#curve', '.ph-slide'].find((s) => $(s, card));
    if (held) fresh.innerHTML = html;
    if (held && $(held, fresh)) renewParts(card, fresh);
    else card.innerHTML = html;
    shownCard = html;
    card.hidden = !html;
    if (!html) state.room = 0;
  }
  if (state.twist && state.tool === 'twist') drawCurve();
}

/** Takes over what differs in the parts marked data-part, and which buttons can be pressed. */
function renewParts(root, fresh) {
  const parts = fresh.querySelectorAll('[data-part]'), buttons = fresh.querySelectorAll('.btn[data-act]');
  root.querySelectorAll('.btn[data-act]').forEach((b, n) => { b.disabled = buttons[n].disabled; });
  root.querySelectorAll('[data-part]').forEach((e, n) => { if (e.innerHTML !== parts[n].innerHTML) e.innerHTML = parts[n].innerHTML; });
}

// ---- functional groups

/** The functional groups by kind: [{ name, count, atoms, bonds }…]. */
function groupKinds(mol) {
  const kinds = new Map();
  for (const g of functionalGroups(mol)) {
    const k = kinds.get(g.name) || { name: g.name, count: 0, atoms: [], bonds: [] };
    k.count++; k.atoms.push(...g.atoms); k.bonds.push(...g.bonds);
    kinds.set(g.name, k);
  }
  return [...kinds.values()];
}

/** The card of functional groups, of symmetry, of the infrared, an NMR, the mass or the UV–Vis spectrum, of stereochemistry, of ring conformations or of acids and bases, while it is up and the bonds are still those it was made for. */
const openGroups = () => (state.groups && state.groups.version === state.mol.version ? state.groups : null);
const litGroup = () => openGroups()?.kinds?.find((k) => k.name === state.groups.on) || null;

const groupChips = (kinds) => kinds.map((k) => {
  const on = litGroup()?.name === k.name;
  return `<button class="chip${on ? ' on' : ''}" data-act="group" data-group="${k.name}" aria-pressed="${on}">${k.name}${k.count > 1 ? ` <small>×${k.count}</small>` : ''}</button>`;
}).join('');

/** Lights up the groups of one kind in the molecule, or none when they are lit already. The panel would cover the molecule,
 *  so the kinds stand on the card meanwhile. An edit, another molecule, another tool or the card's Close puts them out. */
function showGroups(name) {
  const on = litGroup()?.name === name ? null : name;
  if (state.welcome) { state.welcome = false; state.room = 0; store.set('seen', true); }
  state.selected = []; state.twist = null;
  state.groups = { version: state.mol.version, kinds: groupKinds(state.mol), on };
  refresh();
  redraw();
  $(`#card [data-group="${name}"]`)?.focus({ preventScroll: true });
}

function closeGroups() {
  const held = $('#card').contains(document.activeElement);
  state.groups = null;
  refresh();
  redraw();
  if (held) $('#formula').focus({ preventScroll: true });
}

// ---- symmetry

/** The kind of elements that is lit from the panel or the card. The shape may have lost it since, by moving. */
const litKind = () => (openGroups()?.symmetry && symmetry(state.mol).kinds.find((k) => k.key === state.groups.on)) || null;
/** Which one of a kind is lit, or null for all of them. */
const litOne = (kind) => (kind.count === kind.items.length && kind.items[state.groups.one] ? state.groups.one : null);

/** The axes, planes and centre that are drawn: [{ kind, item }…]. What is lit goes before the switch, which shows all but
 *  the improper axes: they lie along others. */
function shownElements() {
  if (!state.mol.atoms.length || state.welcome) return [];
  const lit = litKind(), each = (k) => k.items.map((item) => ({ kind: k, item }));
  if (lit) return litOne(lit) == null ? each(lit) : [each(lit)[state.groups.one]];
  return settings.symmetry ? symmetry(state.mol).kinds.filter((k) => k.what !== 'improper').flatMap(each) : [];
}

function elementShapes() {
  const list = shownElements();
  return list.length ? symmetryShapes(state.mol, symmetry(state.mol), list, drawnAround) : null;
}

const symbolHtml = (letter, sub) => `${letter}${sub === '' ? '' : `<sub>${sub}</sub>`}`;
const groupHtml = (found) => symbolHtml(found.group[0], found.group.slice(1).join(''));
const kindChips = (found) => found.kinds.map((k) => {
  const on = litKind()?.key === k.key;
  return `<button class="chip${on ? ' on' : ''}" data-act="element" data-element="${k.key}" aria-pressed="${on}" title="${kindWords(k, found.group).name}"><span>${symbolHtml(k.letter, k.sub)}</span>${k.count > 1 ? ` <small>×${k.count === Infinity ? '∞' : k.count}</small>` : ''}</button>`;
}).join('');

function symmetryCard() {
  const found = symmetry(state.mol), lit = litKind(), words = lit && kindWords(lit, found.group), one = lit && litOne(lit);
  return `<div class="head"><h3><span>Symmetry: ${groupHtml(found)}</span></h3><button class="icon" data-act="groups-close" aria-label="Close" title="Close">${icon('close')}</button></div>
    ${found.kinds.length ? `<div class="row">${kindChips(found)}</div>` : ''}
    <p>${lit ? `<b>${symbolHtml(lit.letter, lit.sub)} ${words.name}</b>: ${words.does}${lit.count === Infinity ? '. There are infinitely many: two are drawn' : ''}` : found.kinds.length ? 'Tap one to see it' : 'This shape has no axis, plane or centre'}</p>
    ${lit && lit.count > 1 && lit.count < Infinity ? `<div class="row"><span class="step"><button data-act="element-back" aria-label="The one before">‹</button><output>${one == null ? `All ${lit.count}` : `${one + 1} of ${lit.count}`}</output><button data-act="element-next" aria-label="The next one">›</button></span></div>` : ''}`;
}

/** Lights up one kind of axis or plane, or the centre, alone in the molecule, or none when it is lit already. */
function showElement(key) {
  const on = litKind()?.key === key ? null : key;
  if (state.welcome) { state.welcome = false; state.room = 0; store.set('seen', true); }
  state.selected = []; state.twist = null;
  state.groups = { version: state.mol.version, symmetry: true, on, one: null };
  seeElement();
  $(`#card [data-element="${key}"]`)?.focus({ preventScroll: true });
}

/** From all of a kind to its first, its second ... and to all again. */
function stepElement(by) {
  const kind = litKind();
  if (!kind) return;
  const n = kind.count + 1, at = ((litOne(kind) ?? -1) + 1 + by + n) % n;
  state.groups.one = at ? at - 1 : null;
  seeElement();
  $(`#card [data-act=element-${by > 0 ? 'next' : 'back'}]`)?.focus({ preventScroll: true });
}

/** Draws what is lit, and turns the view a little when a single plane would be seen from its edge, or an axis from its end. */
function seeElement() {
  refresh();
  keepInView();
  const shown = shownElements(), dir = litKind() && shown.length === 1 && shown[0].item.dir;
  if (dir) {
    const q = state.fly?.to.q || camera.q, v = V.qRotate(q, dir), z = Math.abs(v[2]), to = shown[0].kind.what === 'plane' ? Math.max(z, 0.4) : Math.min(z, 0.7);
    if (Math.abs(to - z) > 0.01) {
      const flat = Math.hypot(v[0], v[1]), wide = Math.sqrt(1 - to * to), side = flat > 1e-3 ? [v[0] / flat, v[1] / flat] : [0, 1];
      const goal = [side[0] * wide, side[1] * wide, (v[2] < 0 ? -1 : 1) * to];
      const turned = V.qNorm(V.qMul(V.qFromAxis(V.norm(V.cross(v, goal)), Math.acos(Math.min(1, V.dot(v, goal)))), q));
      if (state.fly) state.fly.to.q = turned; else flyTo({ q: turned });
    }
  }
  redraw();
}

// ---- the infrared spectrum

let wantDilute = false;                               // the spectrum of a dilute solution, not of the pure compound: chosen in the panel
const keysOf = (more) => irBands(state.mol, more).map((b) => b.key).join();
/** Whether there is a choice: a molecule without O–H and N–H has one spectrum, and is not called dilute. */
const sampleMatters = () => keysOf({ dilute: false }) !== keysOf({ dilute: true });
const isDilute = () => wantDilute && sampleMatters();
const bands = () => irBands(state.mol, { dilute: isDilute() });
const litBand = () => (openGroups()?.ir && bands().find((b) => b.key === state.groups.on)) || null;
const lowScreen = matchMedia('(max-height: 500px) and (min-width: 560px)');      // where the card stands beside the molecule (style.css)
const smallPhone = matchMedia('(max-height: 700px) and (max-width: 559px)');      // where the chart on a card is as low as there
const peaksText = (b) => b.peaks.slice().sort((p, q) => q - p).join(' and ');

/** How wide a chart is on the card or in the panel. */
const chartWidth = (place) => (place !== 'card' ? Math.min(620, innerWidth) - 36 : lowScreen.matches ? Math.min(350, innerWidth * 0.46) - 24 : Math.min(560, innerWidth - 16) - 28);

/** The chart, drawn for the width it has on the card or in the panel, so that its letters keep their size. */
function irChart(place) {
  const low = lowScreen.matches || smallPhone.matches, card = place === 'card';
  const width = chartWidth(place);
  return irSvg(bands(), { page: true, width, height: !card ? 190 : low ? 104 : 132, on: litBand()?.key, title: state.name || formulaText(state.mol), dilute: isDilute() });
}

/** The window has another size: only the charts are drawn again, so that the focus stays where it is. */
function redrawIr() {
  const inCard = openGroups()?.ir && $('#card .ir'), inPanel = !$('#sheet').hidden && $('#ir .ir');
  if (inCard) { inCard.innerHTML = irChart('card'); shownCard = cardHtml(); }
  if (inPanel && panelAt === state.at) inPanel.innerHTML = irChart('panel');
  if (openGroups()?.nmr) { $('#card .ir').innerHTML = nmrChart('card'); shownCard = cardHtml(); }
  if (!$('#sheet').hidden && $('#nmr .ir') && panelAt === state.at) $('#nmr .ir').innerHTML = nmrChart('panel');
  if (openGroups()?.ms) { $('#card .ir').innerHTML = msChart('card'); shownCard = cardHtml(); }
  if (!$('#sheet').hidden && $('#ms .ir') && panelAt === state.at) $('#ms .ir').innerHTML = msChart('panel');
  if (openGroups()?.uv) { $('#card .ir').innerHTML = uvChart('card'); shownCard = cardHtml(); }
  if (!$('#sheet').hidden && $('#uv .ir') && panelAt === state.at) $('#uv .ir').innerHTML = uvChart('panel');
  if (openGroups()?.drug) { $('#card .ir').innerHTML = drugChart('card'); shownCard = cardHtml(); }
  if (!$('#sheet').hidden && $('#drug .ir') && panelAt === state.at) $('#drug .ir').innerHTML = drugChart('panel');
  renewAcid();
}
let panelAt = -1;                                     // the step of the history that the open panel is about

function bandCard() {
  const list = bands(), lit = litBand(), at = lit ? list.indexOf(lit) : -1;
  return `<div class="head"><h3>Infrared spectrum${isDilute() ? ' <small>dilute</small>' : ''}</h3><span class="step"><button data-act="band-back" aria-label="The band before">‹</button><output>${lit ? `${at + 1} of ${list.length}` : plural(list.length, 'band')}</output><button data-act="band-next" aria-label="The next band">›</button></span><button class="icon" data-act="groups-close" aria-label="Close" title="Close">${icon('close')}</button></div>
    <div class="ir">${irChart('card')}</div>
    <p>${lit ? `<b>${peaksText(lit)} cm⁻¹: ${lit.name}</b>, ${lit.of}${lit.count > 1 ? ` <span>×${lit.count}</span>` : ''}. ${strengthText(lit)[0].toUpperCase()}${strengthText(lit).slice(1)}, usually at ${lit.from}–${lit.to}.` : 'Tap a dip to see which bonds take up the light'}</p>
    ${lit?.note ? `<p>${lit.note}</p>` : ''}`;
}

/** Lights up the atoms and bonds behind one band, or none when they are lit already. The spectrum stands on the card. */
function showBand(key) {
  const on = litBand()?.key === key ? null : key;
  if (state.welcome) { state.welcome = false; state.room = 0; store.set('seen', true); }
  state.selected = []; state.twist = null;
  state.groups = { version: state.mol.version, ir: true, on };
  refresh();
  redraw();
  $('#card [data-act=band-next]')?.focus({ preventScroll: true });
}

function stepBand(by) {
  const list = bands(), at = list.indexOf(litBand()), to = at < 0 ? (by > 0 ? 0 : list.length - 1) : (at + by + list.length) % list.length;
  if (list[to].key !== litBand()?.key) showBand(list[to].key);
  $(`#card [data-act=band-${by > 0 ? 'next' : 'back'}]`)?.focus({ preventScroll: true });
}

/** The part of the panel about the molecule that holds its spectrum. */
function irPart(mol) {
  const list = bands(), none = irNone(mol, list), missing = irMissing(mol, list), differs = sampleMatters();
  if (none) return `<p class="note">${none}</p>`;
  return `${differs ? seg('sample', [['pure', 'Pure compound'], ['dilute', 'Dilute solution']], isDilute() ? 'dilute' : 'pure') : ''}
    <div class="ir">${irChart('panel')}</div>
    <p class="note">Tap a dip or a row to see its bonds in 3D.</p>
    <div class="bands">${list.map((b) => `<button data-act="band" data-key="${esc(b.key)}" aria-pressed="${litBand()?.key === b.key}"${litBand()?.key === b.key ? ' class="on"' : ''}><b>${b.at}</b><span>${b.name}<small>${b.of}${b.count > 1 ? ` ×${b.count}` : ''} · ${strengthText(b)}</small></span></button>`).join('')}</div>
    <div class="row"><button class="btn" data-act="ir-svg">${icon('down')}Save IR SVG</button></div>
    <p class="note">Estimated: each kind of bond is put where it usually absorbs, in cm⁻¹. A measured spectrum has more bands, most of them below 1500 cm⁻¹${missing.length ? `. Not in the table, and so not shown here: ${missing.join(', ')}` : ''}.${differs ? ' In a pure compound O–H and N–H groups are hydrogen-bonded to their neighbours; in a dilute solution most are free.' : ''}</p>`;
}

// ---- the NMR spectra

let nucleus = 'H';                                    // which of the two: chosen in the panel
const signals = () => nmrSignals(state.mol, nucleus);
/** The signal that is lit. With the H on carbon hidden the carbons that carry them stand in for them. */
function litSignal() {
  const s = openGroups()?.nmr && signals().find((x) => x.key === state.groups.on);
  return s ? { ...s, atoms: settings.hydrogens ? s.atoms : [...s.atoms, ...s.holders.filter((a) => a.el === 6)], bonds: [] } : null;
}
const shiftOf = (s) => `δ ${shiftText(s)} ppm`;

function nmrChart(place) {
  return nmrSvg(signals(), nucleus, { page: true, width: chartWidth(place), height: place !== 'card' ? 190 : lowScreen.matches || smallPhone.matches ? 100 : 132, on: litSignal()?.key, title: state.name || formulaText(state.mol) });
}

function signalCard() {
  const list = signals(), lit = litSignal(), at = lit ? list.findIndex((s) => s.key === lit.key) : -1;
  return `<div class="head"><h3>${NUCLEI[nucleus].sign} NMR</h3><span class="step"><button data-act="signal-back" aria-label="The signal before">‹</button><output>${lit ? `${at + 1} of ${list.length}` : plural(list.length, 'signal')}</output><button data-act="signal-next" aria-label="The next signal">›</button></span><button class="icon" data-act="groups-close" aria-label="Close" title="Close">${icon('close')}</button></div>
    <div class="ir">${nmrChart('card')}</div>
    <p>${lit ? `<b>${shiftOf(lit)}: ${signalText(lit)}</b>. ${lit.of}${lit.broad ? `, anywhere from ${lit.range[1]} to ${lit.range[0]}` : ''}` : `Tap a signal to see which ${nucleus === 'H' ? 'H' : 'C'} it comes from`}</p>
    ${lit?.why ? `<p>${lit.why[0].toUpperCase()}${lit.why.slice(1)}</p>` : ''}${lit?.note ? `<p>${lit.note}</p>` : ''}`;
}

/** Lights up the atoms behind one signal, or none when they are lit already. The spectrum stands on the card. */
function showSignal(key) {
  const on = litSignal()?.key === key ? null : key;
  if (state.welcome) { state.welcome = false; state.room = 0; store.set('seen', true); }
  state.selected = []; state.twist = null;
  state.groups = { version: state.mol.version, nmr: true, on };
  refresh();
  redraw();
  $('#card [data-act=signal-next]')?.focus({ preventScroll: true });
}

function stepSignal(by) {
  const list = signals(), at = list.findIndex((s) => s.key === litSignal()?.key), to = at < 0 ? (by > 0 ? 0 : list.length - 1) : (at + by + list.length) % list.length;
  if (to !== at) showSignal(list[to].key);
  $(`#card [data-act=signal-${by > 0 ? 'next' : 'back'}]`)?.focus({ preventScroll: true });
}

/** The part of the panel about the molecule that holds its NMR spectra. */
function nmrPart(mol) {
  const list = signals(), none = nmrNone(mol, nucleus), missing = nmrMissing(mol, nucleus), H = nucleus === 'H', lit = litSignal()?.key;
  return `${seg('nucleus', [['H', '¹H'], ['C', '¹³C']], nucleus)}
    ${none ? `<p class="note">${none}</p>` : `<div class="ir">${nmrChart('panel')}</div>
    <p class="note">Tap a signal or a row to see its atoms in 3D.</p>
    <div class="bands">${list.map((s) => `<button data-act="signal" data-key="${s.key}" aria-pressed="${lit === s.key}"${lit === s.key ? ' class="on"' : ''}><b>${shiftText(s)}</b><span>${signalText(s)}<small>${s.of}</small></span></button>`).join('')}</div>
    <div class="row"><button class="btn" data-act="nmr-svg">${icon('down')}Save NMR SVG</button></div>
    <p class="note">Estimated: each kind of ${H ? 'H' : 'C'} is put where it usually lies, in ppm from TMS, moved by what hangs next to it. ${H ? 'Often right within 0.3 ppm for H on carbon; O–H and N–H can lie anywhere in a wide range. s, d, t, q: one, two, three, four lines, by the n + 1 rule; dd: a doublet of doublets; m: a multiplet. The splitting is drawn wider than it is, and heights are not to scale. The two H of a CH₂ with four single bonds are counted as equivalent, also beside a stereocentre, where a measured spectrum may tell them apart. Only H on neighbouring carbons are counted as splitting each other.' : 'Often right within 5 to 10 ppm. Without coupling to H, as it is usually measured: one line for each kind of carbon. A C without H gives a lower line.'}${missing ? ` ${missing}` : ''}</p>`}`;
}

// ---- the mass spectrum

let wantIon = false;                                  // the isotopes of the molecular ion enlarged, not the whole spectrum: chosen in the panel, or by what is lit
const peaks = () => massSpectrum(state.mol).peaks;
/** An ion on the table has no fragments: there is only its isotope pattern. */
const msView = () => (wantIon || massSpectrum(state.mol).charge ? 'ion' : 'all');
/** The peak that is lit, with the bonds that hold its atoms together. An isotope peak lights only the atoms that can be the heavier isotope. */
function litPeak() {
  const p = openGroups()?.ms && peaks().find((x) => x.key === state.groups.on);
  if (!p) return null;
  const on = new Set(p.atoms);
  return { ...p, bonds: p.off ? [] : state.mol.bonds.filter((b) => on.has(b.a) && on.has(b.b)) };
}

function msChart(place) {
  return msSvg(massSpectrum(state.mol), { page: true, view: msView(), width: chartWidth(place), height: place !== 'card' ? 190 : lowScreen.matches || smallPhone.matches ? 100 : 132, on: litPeak()?.key, title: state.name || formulaText(state.mol) });
}

function peakCard() {
  const list = peaks(), lit = litPeak(), at = lit ? list.findIndex((p) => p.key === lit.key) : -1;
  return `<div class="head"><h3>Mass spectrum</h3><span class="step"><button data-act="peak-back" aria-label="The peak before">‹</button><output>${lit ? `${at + 1} of ${list.length}` : plural(list.length, 'peak')}</output><button data-act="peak-next" aria-label="The next peak">›</button></span><button class="icon" data-act="groups-close" aria-label="Close" title="Close">${icon('close')}</button></div>
    <div class="ir">${msChart('card')}</div>
    <p>${lit ? `<b>m/z ${mzText(lit)}: ${lit.name}</b>${lit.off === null ? `, ${lossText(lit)}` : `, ${lit.how}`}. ${lit.off ? `${heightText(lit.ofM)} % of M` : `${heightText(lit.height)} %`}` : 'Tap a line to see which atoms it is made of'}</p>
    ${lit ? `<p>${lit.why}${lit.gone.length ? ' What has left is faint.' : ''}</p>` : ''}`;
}

/** Lights up the atoms of one peak and lets those that have left fade, or puts it out when it is lit already. The spectrum stands on the
 *  card, and shows the part where the peak can be seen: isotope peaks are a few pixels from M, and often low, in the whole spectrum. */
function showPeak(key) {
  const on = litPeak()?.key === key ? null : key, p = on && peaks().find((x) => x.key === on);
  if (state.welcome) { state.welcome = false; state.room = 0; store.set('seen', true); }
  if (p && p.key !== 'M') wantIon = p.off !== null;
  state.selected = []; state.twist = null;
  state.groups = { version: state.mol.version, ms: true, on };
  refresh();
  redraw();
  $('#card [data-act=peak-next]')?.focus({ preventScroll: true });
}

function stepPeak(by) {
  const list = peaks(), at = list.findIndex((p) => p.key === litPeak()?.key), to = at < 0 ? (by > 0 ? 0 : list.length - 1) : (at + by + list.length) % list.length;
  if (to !== at) showPeak(list[to].key);
  $(`#card [data-act=peak-${by > 0 ? 'next' : 'back'}]`)?.focus({ preventScroll: true });
}

/** The part of the panel about the molecule that holds its mass spectrum. */
function msPart(mol) {
  const none = msNone(mol), lit = litPeak()?.key;
  if (none) return `<p class="note">${none}</p>`;
  const { mono, nominal, charge } = massSpectrum(mol), notes = msNotes(mol);
  return `<dl class="facts"><dt>Monoisotopic mass</dt><dd>${mono.toFixed(4)}</dd><dt>Nominal mass</dt><dd>${nominal}</dd><dt>Nitrogen rule</dt><dd>${nitrogenRule(mol)}</dd></dl>
    ${charge ? '' : seg('ms-view', [['all', 'Whole spectrum'], ['ion', 'Isotopes of M']], msView())}
    <div class="ir">${msChart('panel')}</div>
    <p class="note">Tap a line or a row to see its atoms in 3D.</p>
    <div class="bands">${peaks().map((p) => `<button data-act="peak" data-key="${p.key}" aria-pressed="${lit === p.key}"${lit === p.key ? ' class="on"' : ''}><b>${mzText(p)}</b><span>${p.name}<small>${peakText(p)}</small></span></button>`).join('')}</div>
    <div class="row"><button class="btn" data-act="ms-svg">${icon('down')}Save MS SVG</button></div>
    <p class="note">Masses and isotope patterns are calculated from the isotopes found in nature.${charge ? '' : ' Estimated: which fragments form by electron impact (EI, 70 eV), and how high every peak is, follows general rules. A measured spectrum has more peaks, and other heights.'}${notes ? ` ${notes}` : ''}</p>`;
}

// ---- the UV–Vis spectrum

const litUv = () => (openGroups()?.uv && uvVis(state.mol).bands.find((b) => b.key === state.groups.on)) || null;
const uvChart = (place) => uvSvg(uvVis(state.mol), { page: true, width: chartWidth(place), height: place !== 'card' ? 190 : lowScreen.matches || smallPhone.matches ? 104 : 136, on: litUv()?.key, title: state.name || formulaText(state.mol) });
/** The colour as a small square and a word. */
function colourChip() {
  const { colour } = uvVis(state.mol);
  return colour ? `<span class="hue"><i style="background:${colour.css}"></i>${colour.name}</span>` : 'cannot be told here';
}

function uvCard() {
  const list = uvVis(state.mol).bands, lit = litUv(), at = lit ? list.indexOf(lit) : -1;
  return `<div class="head"><h3>UV–Vis spectrum</h3><span class="step"><button data-act="uv-back" aria-label="The band before">‹</button><output>${lit ? `${at + 1} of ${list.length}` : plural(list.length, 'band')}</output><button data-act="uv-next" aria-label="The next band">›</button></span><button class="icon" data-act="groups-close" aria-label="Close" title="Close">${icon('close')}</button></div>
    <div class="ir">${uvChart('card')}</div>
    <p>${lit ? `<b>${lit.at} nm: ${lit.type}</b>, ${lit.of}${lit.count > 1 ? ` <span>×${lit.count}</span>` : ''}. ${uvStrength(lit)[0].toUpperCase()}${uvStrength(lit).slice(1)} (log ε ${lit.log.toFixed(1)}), ${lightText(lit)}, ${howText(lit)}` : `Tap a band to see which atoms take up the light. Estimated colour: ${colourChip()}`}</p>
    ${lit?.sum ? `<p>${lit.sum} = ${lit.at} nm</p>` : lit?.note ? `<p>${lit.note}</p>` : ''}`;
}

/** Lights up the conjugated system or chromophore behind one band, or none when it is lit already. The spectrum stands on the card. */
function showUv(key) {
  const on = litUv()?.key === key ? null : key;
  if (state.welcome) { state.welcome = false; state.room = 0; store.set('seen', true); }
  state.selected = []; state.twist = null;
  state.groups = { version: state.mol.version, uv: true, on };
  refresh();
  redraw();
  $('#card [data-act=uv-next]')?.focus({ preventScroll: true });
}

function stepUv(by) {
  const list = uvVis(state.mol).bands, at = list.indexOf(litUv()), to = at < 0 ? (by > 0 ? 0 : list.length - 1) : (at + by + list.length) % list.length;
  if (to !== at) showUv(list[to].key);
  $(`#card [data-act=uv-${by > 0 ? 'next' : 'back'}]`)?.focus({ preventScroll: true });
}

/** The part of the panel about the molecule that holds its UV–Vis spectrum. */
function uvPart(mol) {
  const none = uvNone(mol), { bands: list } = uvVis(mol), notes = uvNotes(mol), lit = litUv()?.key;
  if (none) return `<p class="note">${none}</p>`;
  return `<dl class="facts"><dt>Estimated colour</dt><dd>${colourChip()}</dd></dl>
    <div class="ir">${uvChart('panel')}</div>
    <p class="note">Tap a band or a row to see its atoms in 3D.</p>
    <div class="bands">${list.map((b) => `<button data-act="uv" data-key="${esc(b.key)}" aria-pressed="${lit === b.key}"${lit === b.key ? ' class="on"' : ''}><b>${b.at}</b><span>${b.type}<small>${b.of}${b.count > 1 ? ` ×${b.count}` : ''} · ${uvStrength(b)}, log ε ${b.log.toFixed(1)}${b.how === 'calculated' ? ' · calculated' : ''}</small></span></button>`).join('')}</div>
    <div class="row"><button class="btn" data-act="uv-svg">${icon('down')}Save UV–Vis SVG</button></div>
    <p class="note">Estimated: λmax in nm from the conjugation and the rules of textbooks, and the colour from what is left of white light. log ε says how strongly a band absorbs: each step up is ten times as much. A solvent, a pH or a twisted shape moves bands, and those under 200 nm are not shown.${notes ? ` ${notes}` : ''}</p>`;
}

// ---- drug-likeness and properties

const litDrug = () => (openGroups()?.drug && drugProfile(state.mol).marks.find((m) => m.key === state.groups.on)) || null;
const drugChart = (place) => drugSvg(drugProfile(state.mol), { page: true, width: chartWidth(place), height: place !== 'card' ? 240 : lowScreen.matches || smallPhone.matches ? 132 : 184, on: litDrug()?.key, title: state.name || formulaText(state.mol) });

/** Lipinski and Veber as a line of words. */
function ruleWords(p) {
  const over = [...p.lipinski.rules, ...p.veber.rules].filter((r) => !r.ok).map((r) => r.name.toLowerCase());
  return `<b>${p.lipinski.violations ? plural(p.lipinski.violations, 'Lipinski violation') : 'Lipinski: no violation'}</b> · ${p.veber.pass ? 'Veber: both rules met' : 'Veber: not met'}${over.length ? ` <span>(over: ${over.join(', ')})</span>` : ''}`;
}

function drugCard() {
  const p = drugProfile(state.mol), list = p.marks, lit = litDrug(), at = lit ? list.indexOf(lit) : -1;
  return `<div class="head"><h3>Drug-likeness</h3>${list.length ? `<span class="step"><button data-act="drug-back" aria-label="The mark before">‹</button><output>${lit ? `${at + 1} of ${list.length}` : plural(list.length, 'mark')}</output><button data-act="drug-next" aria-label="The next mark">›</button></span>` : ''}<button class="icon" data-act="groups-close" aria-label="Close" title="Close">${icon('close')}</button></div>
    <div class="ir">${drugChart('card')}</div>
    <p>${lit ? `<b>${lit.name}</b>: ${lit.says}` : `${p.mass.toFixed(1)} g/mol · LogP ${p.logp.toFixed(2)} · TPSA ${p.tpsa.total.toFixed(1)} Å²`}</p>
    <p>${lit ? ruleWords(p) : list.length ? 'Tap a tile or an axis to see those atoms in 3D.' : ruleWords(p)}</p>`;
}

/** Lights up the polar atoms, the bonds that turn or the atoms that give and take hydrogen bonds, or puts them out. */
function showDrug(key) {
  const on = litDrug()?.key === key ? null : key;
  if (state.welcome) { state.welcome = false; state.room = 0; store.set('seen', true); }
  state.selected = []; state.twist = null;
  state.groups = { version: state.mol.version, drug: true, on };
  refresh();
  redraw();
  $('#card [data-act=drug-next]')?.focus({ preventScroll: true });
}

function stepDrug(by) {
  const list = drugProfile(state.mol).marks, at = list.indexOf(litDrug()), to = at < 0 ? (by > 0 ? 0 : list.length - 1) : (at + by + list.length) % list.length;
  if (list.length && to !== at) showDrug(list[to].key);
  $(`#card [data-act=drug-${by > 0 ? 'next' : 'back'}]`)?.focus({ preventScroll: true });
}

/** The part of the panel about the molecule that holds the drug-likeness profile. */
function drugPart(mol) {
  const none = drugNone(mol);
  if (none) return `<p class="note">${none}</p>`;
  const p = drugProfile(mol), notes = drugNotes(mol), lit = litDrug()?.key;
  const guess = ['LogP', 'Polar surface'];          // the two that are estimated: say so beside the number, not only at the foot
  const row = (r) => `<dt>${r.name}${guess.includes(r.name) ? ' <small>estimated</small>' : ''}</dt><dd>${r.text} <small${r.ok ? '' : ' class="over"'}>${r.limit}: ${r.ok ? 'ok' : 'over the limit'}</small></dd>`;
  return `<dl class="facts">${p.lipinski.rules.map(row).join('')}${p.veber.rules.map(row).join('')}
    <dt>Fraction Csp³</dt><dd>${p.fsp3.value == null ? 'no carbon' : `${p.fsp3.value.toFixed(2)} <small>${p.fsp3.sp3} of ${p.fsp3.carbons} carbons have four single bonds</small>`}</dd>
    <dt>Rules</dt><dd>${ruleWords(p)}<small>Lipinski's Rule of 5 allows one violation; Veber's two rules are about the polar surface and the bonds that turn.</small></dd></dl>
    <div class="ir">${drugChart('panel')}</div>
    ${p.marks.length ? `<p class="note">Tap a tile to see those atoms in 3D.</p>
    <div class="bands">${p.marks.map((m) => `<button data-act="drug" data-key="${esc(m.key)}" aria-pressed="${lit === m.key}"${lit === m.key ? ' class="on"' : ''}><b>${m.key === 'tpsa' ? p.tpsa.total.toFixed(0) : m.key === 'rot' ? p.rotatable.count : m.key === 'hbd' ? p.donors : p.acceptors}</b><span>${m.name}<small>${m.says}</small></span></button>`).join('')}</div>` : ''}
    <div class="row"><button class="btn" data-act="drug-svg">${icon('down')}Save profile SVG</button></div>
    <p class="note">Estimated: LogP by the atom contributions of Wildman and Crippen, the polar surface area (TPSA) by Ertl's table of areas for N and O. Neither is measured; LogP is usually within one log unit. The shaded zone of the radar is where oral drugs mostly fall. Donors and acceptors are counted as elsewhere in Vesper: H on N, O or F, and N, O and F with a free lone pair.${notes ? ` ${notes}` : ''}</p>`;
}

// ---- stereochemistry

const litStereo = () => (openGroups()?.stereo && state.groups.on && stereoSites(state.mol).find((x) => x.key === state.groups.on)) || null;

/** What a site lights up in 3D, each group in the colour of its priority: at a centre all four, at a double bond the higher one at each end. */
function ranksOf(site) {
  const atoms = [], bonds = [], tint = new Map(), list = [], { mol } = state;
  const group = (from, b, tone, glow) => {
    if (!b.atom) return;
    list.push({ atom: b.atom, text: String(b.rank), tone });
    if (!glow) return;
    const mine = new Set(b.atoms), own = [mol.bondBetween(from, b.atom), ...mol.bonds.filter((x) => mine.has(x.a) && mine.has(x.b))];
    atoms.push(...b.atoms); bonds.push(...own);
    for (const x of [...b.atoms, ...own]) tint.set(x, theme.cip[tone]);
  };
  if (site.atom) {
    atoms.push(site.atom);
    for (const b of site.branches) group(site.atom, b, b.rank - 1, true);
    return { atoms, bonds, tint, from: site.atom.p, list };
  }
  atoms.push(site.bond.a, site.bond.b); bonds.push(site.bond);
  for (const { atom, high, low } of site.ends) { group(atom, high, 0, true); group(atom, low, 3, false); }
  return { atoms, bonds, tint, from: V.lerp(site.bond.a.p, site.bond.b.p, 0.5), list };
}

const stereoChart = (site) => `<div class="ir cip">${stereoSvg(site, { page: true, title: state.name || formulaText(state.mol) })}</div>`;
const ranked = (rank, tone, text) => `<span class="ranked"><span class="rank t${tone}">${rank}</span>${esc(text)}</span>`;
const siteRanks = (site) => (site.atom ? site.branches.map((b) => ranked(b.rank, b.rank - 1, b.text)).join(' ') : site.ends.map((e) => ranked(1, 0, e.high.text) + ranked(2, 3, e.low.text)).join(' '));
const whyText = (site) => siteWhys(site).map(([which, why]) => `<b>${esc(which)}</b>: ${esc(why.replace(' > ', '\u00a0>\u00a0'))}`).join('. ');

function stereoCard() {
  const list = stereoSites(state.mol), lit = litStereo(), at = lit ? list.findIndex((x) => x.key === lit.key) : -1;
  return `<div class="head"><h3>Stereo<span class="long">chemistry</span></h3>${list.length ? `<span class="step"><button data-act="stereo-back" aria-label="The one before">‹</button><output>${lit ? `${at + 1} of ${list.length}` : plural(list.length, 'site')}</output><button data-act="stereo-next" aria-label="The next one">›</button></span>` : ''}<button class="icon" data-act="groups-close" aria-label="Close" title="Close">${icon('close')}</button></div>
    ${lit ? `${stereoChart(lit)}
    <p><b>${siteWords(lit)}</b>${lit.atom ? '<span class="long">, with 4 pointing away</span>' : ''}</p>
    <p>${whyText(lit)}.</p>
    <div class="row"><button class="btn" data-act="stereo-look" title="Turn the molecule as the figure shows it">Turn to view</button><button class="btn" data-act="stereo-svg" title="Save the figure with the priorities as an SVG file">Save SVG</button></div>` : '<p>Step through the stereocentres and double bonds to see their priorities.</p>'}`;
}

/** Lights up the groups round one centre or double bond by their priorities and turns the molecule so that its label can be read off,
 *  or puts them out. */
function showStereo(key) {
  const on = litStereo()?.key === key ? null : key;
  if (state.welcome) { state.welcome = false; state.room = 0; store.set('seen', true); }
  state.selected = []; state.twist = null;
  state.groups = { version: state.mol.version, stereo: true, on };
  refresh();
  if (on) faceStereo();
  redraw();
  $('#card [data-act=stereo-next]')?.focus({ preventScroll: true });
}

/** Turns the molecule as the figure shows it, with all of it in the room that the card leaves. */
function faceStereo() {
  const site = litStereo();
  if (site) face(siteView(site));
}

/** Turns the molecule so that `right`, `up` and `back` (towards the eye) of a figure are those of the screen. */
function face({ right, up, back }) {
  const was = { ...camera.inset };
  bounds();
  Object.assign(camera.inset, freeRoom());            // the card has just come up: the view is on its way there
  const dist = fitDistance();
  Object.assign(camera.inset, was);
  flyTo({ target: state.centre.slice(), q: V.qFromBasis(right, up, back), dist }, 500);
}

function stepStereo(by) {
  const list = stereoSites(state.mol), on = litStereo()?.key, at = list.findIndex((x) => x.key === on), to = at < 0 ? (by > 0 ? 0 : list.length - 1) : (at + by + list.length) % list.length;
  if (list.length && to !== at) showStereo(list[to].key);
  $(`#card [data-act=stereo-${by > 0 ? 'next' : 'back'}]`)?.focus({ preventScroll: true });
}

/** The part of the panel about the molecule that explains R and S, E and Z. */
function stereoPart({ kind, why, sites, open }) {
  const lit = litStereo()?.key, shown = sites.find((x) => x.key === lit) || sites[0];
  return `<dl class="facts"><dt>As a whole</dt><dd>${kind || 'Cannot be told'}<small>${why[0].toUpperCase()}${why.slice(1)}.</small></dd></dl>
    ${shown ? `${stereoChart(shown)}
    <p class="note"><b>${siteWords(shown)}</b>${shown.atom ? ', with 4 pointing away' : ''}. Tap a row to turn the molecule that way and see its groups in 3D.</p>
    <div class="bands">${sites.map((x) => `<button data-act="stereo" data-key="${x.key}" aria-pressed="${lit === x.key}"${lit === x.key ? ' class="on"' : ''}><b>${x.label}</b><span>${siteRanks(x)}<small>${x.atom ? `At ${EL[x.atom.el].sym}` : `${EL[x.bond.a.el].sym}=${EL[x.bond.b.el].sym}`}. ${siteWhys(x).map(([which, says]) => `${esc(which)}: ${esc(says)}`).join('. ')}.</small></span></button>`).join('')}</div>
    <div class="row"><button class="btn" data-act="stereo-svg">${icon('down')}Save diagram SVG</button></div>` : ''}
    <p class="note">Priorities by the first Cahn–Ingold–Prelog rule: the higher atomic number goes first, and a tie is settled sphere by sphere outwards. An atom at a double or triple bond counts once for each. Where that rule does not decide, no label is given.${open ? ` ${open}.` : ''}</p>`;
}

// ---- ring conformations

const litRing = () => (openGroups()?.ring && state.groups.on && ringConformations(state.mol).find((r) => r.key === state.groups.on)) || null;

/** What a ring lights up in 3D: each group in the colour of its place, and the groups that are not hydrogen with the place written at them. */
function placesOf(ring) {
  const { mol } = state, atoms = [], bonds = [], tint = new Map(), list = [];
  for (const g of ring.groups) {
    if (g.place === 'in plane') continue;
    const mine = new Set(g.atoms), own = [g.bond, ...mol.bonds.filter((x) => mine.has(x.a) && mine.has(x.b))];
    atoms.push(...g.atoms); bonds.push(...own);
    for (const x of [...g.atoms, ...own]) tint.set(x, theme.cip[toneOf(g.place)]);
    if (g.text !== 'H') list.push({ atom: g.atom, text: { axial: 'ax', equatorial: 'eq', isoclinal: 'iso' }[g.place], tone: toneOf(g.place) });
  }
  return { atoms, bonds, tint, from: ring.centre, list, places: true };
}

const ringChart = (ring) => `<div class="ir cip chair">${ringSvg(ring, { page: true, title: state.name || formulaText(state.mol) })}</div>`;
const placeLines = (ring) => PLACES.map((p) => [p, groupWords(ring, p)]).filter(([, t]) => t).map(([p, t]) => `<span class="place t${toneOf(p)}">${p[0].toUpperCase()}${p.slice(1)}</span> ${esc(t)}`);
const flipButton = (ring) => `<button class="btn main" data-act="ring-flip" data-key="${ring.key}"${ring.held ? ' disabled' : ''} title="${isBoat(ring) ? 'Settle the ring in a chair' : 'Turn the ring over: axial becomes equatorial'}">${isBoat(ring) ? 'Flip to chair' : 'Flip ring'}</button>`;
const chairFile = (ring) => (ring.kind === 'Chair' ? 'Save chair SVG' : 'Save ring SVG');

function ringCard() {
  const list = ringConformations(state.mol), lit = litRing(), at = lit ? list.findIndex((r) => r.key === lit.key) : -1;
  return `<div class="head"><h3>${lit ? lit.kind : 'Rings'}</h3>${list.length > 1 || !lit ? `<span class="step"><button data-act="ring-back" aria-label="The ring before">‹</button><output>${lit ? `${at + 1} of ${list.length}` : plural(list.length, 'ring')}</output><button data-act="ring-next" aria-label="The next ring">›</button></span>` : ''}<button class="icon" data-act="groups-close" aria-label="Close" title="Close">${icon('close')}</button></div>
    ${lit ? `${ringChart(lit)}
    <p>${placeLines(lit).join('<br>')}</p>
    ${chairWords(lit) || kindNote(lit) ? `<p>${esc(chairWords(lit) || kindNote(lit)).replace(/ by A‑values\.$/, '<span class="by"> by A‑values</span>.')}</p>` : ''}
    <div class="row">${flipButton(lit)}<button class="btn" data-act="ring-look" title="Turn the molecule as the drawing shows the ring" aria-label="Turn to view"><span>Turn<span class="long"> to view</span></span></button><button class="btn" data-act="ring-svg" data-key="${lit.key}" title="Save the drawing with its groups as an SVG file" aria-label="${chairFile(lit)}"><span>${chairFile(lit).replace(/ (\w+) /, '<span class="long"> $1</span> ')}</span></button></div>` : '<p>Step through the rings to see their shape.</p>'}`;
}

/** Lights up what is axial and equatorial on one ring and turns the molecule as the drawing shows it, or puts it out. */
function showRing(key) {
  const on = litRing()?.key === key ? null : key;
  if (state.welcome) { state.welcome = false; state.room = 0; store.set('seen', true); }
  state.selected = []; state.twist = null;
  state.groups = { version: state.mol.version, ring: true, on };
  refresh();
  if (on) faceRing();
  redraw();
  $('#card [data-act=ring-flip]:not(:disabled), #card [data-act=ring-look]')?.focus({ preventScroll: true });
}

const faceRing = () => { const ring = litRing(); if (ring) face(ringView(ring)); };

function stepRing(by) {
  const list = ringConformations(state.mol), at = list.findIndex((r) => r.key === litRing()?.key), to = at < 0 ? (by > 0 ? 0 : list.length - 1) : (at + by + list.length) % list.length;
  if (list.length && to !== at) showRing(list[to].key);
  $(`#card [data-act=ring-${by > 0 ? 'next' : 'back'}]`)?.focus({ preventScroll: true });
}

/** Flips a ring as one step to undo, and leaves its card up. Returns why not, or ''. */
function flip(index) {
  const { mol } = state, key = ringConformations(mol)[index]?.key;
  remember();                                         // undo brings back what was seen, also in the middle of settling
  const r = flipRing(mol, index);
  if (!r.ok) return toast(r.why, 5000);
  gesture = null; state.ghost = null; state.hover = null; state.selected = []; state.twist = null;
  commit();
  state.groups = { version: mol.version, ring: true, on: key };
  refresh();
  faceRing();
  return '';
}

function flipLit(key) {
  flip(ringConformations(state.mol).findIndex((r) => r.key === key));
  $('#card [data-act=ring-flip]')?.focus({ preventScroll: true });
}

/** The part of the panel about the molecule that tells of its rings. */
function ringPart(list) {
  const lit = litRing()?.key, shown = list.find((r) => r.key === lit) || list[0], says = [chairWords(shown), kindNote(shown)].filter(Boolean).map(esc).join(' ');
  return `${ringChart(shown)}
    <p class="note"><b>${list.length > 1 ? `Ring ${list.indexOf(shown) + 1}: ${shown.kind.toLowerCase()}` : shown.kind}</b>. ${says}${says ? ' ' : ''}Tap ${list.length > 1 ? 'a' : 'the'} ring to see its groups in 3D.</p>
    <div class="bands">${list.map((r, k) => `<button data-act="ring" data-key="${r.key}" aria-pressed="${lit === r.key}"${lit === r.key ? ' class="on"' : ''}><b>${k + 1}</b><span>${r.kind}<small>${placeLines(r).join('<br>')}</small></span></button>`).join('')}</div>
    <div class="row">${flipButton(shown)}<button class="btn" data-act="ring-svg" data-key="${shown.key}">${icon('down')}${chairFile(shown)}</button></div>
    <p class="note">The shape is read from the puckering of the ring as it is now (Cremer and Pople: Q ${shown.Q.toFixed(2)} Å, θ ${shown.theta.toFixed(0)}°, φ ${shown.phi.toFixed(0)}°). An A‑value is how much lower a cyclohexane with one group is when the group is equatorial. The comparison adds them up from a table: an estimate, which does not count groups that touch each other, solvent or hydrogen bonds.</p>`;
}

// ---- acids and bases

let ph = 7.4, phForms = false;                        // the pH chosen in the panel or on the card, and whether the chart shows the forms or the net charge
const PH = [[2, 'Acidic'], [7.4, 'Physiological'], [12, 'Basic']];
const litSite = () => (openGroups()?.acid && acidSites(state.mol).find((s) => s.at === state.groups.on)) || null;
const phText = () => String(+ph.toFixed(2));

function acidChart(place) {
  const low = lowScreen.matches, card = place === 'card';
  const width = chartWidth(place);
  return acidSvg(state.mol, { ph, width, height: !card ? 170 : low ? 76 : 120, on: litSite()?.key, forms: phForms, title: state.name || formulaText(state.mol) });
}

const phSlider = () => `<input type="range" class="ph-slide" min="${LOW}" max="${HIGH}" step="0.1" value="${ph}" aria-label="pH" aria-valuetext="pH ${phText()}">`;
const phButtons = (long) => PH.map(([v, word]) => `<button class="btn" data-act="ph-set" data-value="${v}">${long ? `<span>${word}<br>pH ${v}</span>` : v}</button>`).join('');
const phApply = () => { const done = isAt(state.mol, ph); return `<button class="btn main" data-act="ph-apply"${done ? ' disabled' : ''}><span data-part>${done ? 'This form is in 3D' : `Apply pH ${phText()} to 3D`}</span></button>`; };
const phWords = () => { const t = formText(formAt(state.mol, ph)); return `<b>pH ${phText()}</b>: ${t.startsWith('zwitterion') ? `<b>zwitterion</b>${t.slice(10)}` : t}`; };

function acidCard() {
  const lit = litSite();
  return `<div class="head"><h3>Acid–base and pH</h3><button class="icon" data-act="groups-close" aria-label="Close" title="Close">${icon('close')}</button></div>
    <div class="row sites" data-part>${acidSites(state.mol).map((s) => `<button class="chip${s === lit ? ' on' : ''}" data-act="site" data-site="${s.key}" aria-pressed="${s === lit}">${s.name} <small>${pkaText(s)}</small></button>`).join('')}</div>
    <div class="ir"><div data-part>${acidChart('card')}</div>${phSlider()}</div>
    <p data-part>${phWords()}${lit ? `<br><b>${lit.name}</b>, pK<sub>a</sub> about ${pkaText(lit)}: ${shareText(lit, ph)}` : ''}</p>
    <div class="row ph-row">${phButtons(false)}${phApply()}</div>`;
}

/** The part of the panel about the molecule that is about acids and bases. */
function acidPart(mol) {
  const none = acidNone(mol), pi = isoelectric(mol);
  if (none) return `<p class="note">${none}</p>`;
  return `${seg('ph-chart', [['net', 'Net charge'], ['forms', 'Share of each form']], phForms ? 'forms' : 'net')}
    <div class="ir"><div data-part>${acidChart('panel')}</div>${phSlider()}</div>
    <p data-part>${phWords()}</p>
    <div class="row presets">${phButtons(true)}</div>
    <div class="row">${phApply()}</div>
    <div class="bands" data-part>${acidSites(mol).map((s) => `<button data-act="site" data-site="${s.key}" aria-pressed="${litSite() === s}"${litSite() === s ? ' class="on"' : ''}><b>${s.pkas.map((p) => pkaText({ pkas: [p] })).join('<br>')}</b><span>${s.name}<small>at pH ${phText()}: ${shareText(s, ph)}</small></span></button>`).join('')}</div>
    <p class="note">Tap a group to see it in 3D. ${pi == null ? '' : `Isoelectric point, where the net charge is zero on average: about pH ${pi.toFixed(1)}. `}The numbers are pK<sub>a</sub> values: at that pH half of the groups have lost their H⁺. They are estimated from a table of typical values in water, not calculated for this molecule, and can be off by one or more. Alcohols and amides keep their H⁺ (pK<sub>a</sub> about 16) and are not listed.</p>`;
}

/** Shows the pH that is chosen now, in the open panel and on the card. The slider under the finger stays the same element. */
function renewAcid() {
  const panel = !$('#sheet').hidden && $('#acid .ph-slide') && panelAt === state.at && $('#acid');
  if (panel) {
    const fresh = document.createElement('div');
    fresh.innerHTML = acidPart(state.mol);
    renewParts(panel, fresh);
  }
  if (openGroups()?.acid) showCard();
  for (const s of document.querySelectorAll('.ph-slide')) { if (+s.value !== ph) s.value = ph; s.setAttribute('aria-valuetext', `pH ${phText()}`); }
}

/** Chooses a pH, to two decimals: an agent may ask for one between the steps of the slider. */
function setPh(value) {
  ph = Math.max(LOW, Math.min(HIGH, Math.round(value * 100) / 100));
  if (!$('#sheet').hidden && $('#acid') && panelAt !== state.at) {      // Ctrl+Z has brought up another one behind the panel
    sheets.about();
    $('#acid .ph-slide')?.focus();
  }
  renewAcid();
  return ph;
}

/** What the panel and the card have in common. True when it was one of these. */
function acidAct(what, b, e) {
  if (what === 'ph-set') setPh(+b.dataset.value);
  else if (what === 'ph-at') { const r = b.getBoundingClientRect(); setPh(Math.round((LOW + (e.clientX - r.left) / r.width * (HIGH - LOW)) * 10) / 10); }
  else return false;
  return true;
}
document.addEventListener('input', (e) => { if (e.target.matches('.ph-slide')) setPh(+e.target.value); });

/** Puts up the card of acids and bases, with one group lit, or none when it is lit already or not given. */
function showAcid(key) {
  const site = acidSites(state.mol).find((s) => s.key === key), on = site && litSite() !== site ? site.at : null;
  if (state.welcome) { state.welcome = false; state.room = 0; store.set('seen', true); }
  state.selected = []; state.twist = null;
  state.groups = { version: state.mol.version, acid: true, on };
  refresh();
  redraw();
  if (key != null) $(`#card [data-site="${key}"]`)?.focus({ preventScroll: true });
}

/** Gives the molecule the form it mostly has at the chosen pH, as one step to undo, and puts up the card. Returns how many H⁺ moved. */
function usePh() {
  const on = litSite()?.at, moved = isAt(state.mol, ph) ? 0 : (remember(), applyPh(state.mol, ph));
  if (moved) {
    gesture = null; state.ghost = null; state.hover = null; state.selected = []; state.twist = null;
    if (state.name) state.name = `${state.name.replace(/, pH [\d.]+$/, '')}, pH ${phText()}`;      // no longer the form that has the name alone
    commit();
  }
  showAcid();
  state.groups.on = acidSites(state.mol).some((s) => s.at === on) ? on : null;
  refresh();
  return moved;
}

// ---- turning a bond

/** Starts turning the molecule around a bond; returns the words for why not when it cannot be. */
function chooseTwist(bond) {
  const mol = state.mol;
  if (perceive(mol).bond.get(bond).ring) return toast('That bond is part of a ring: it cannot turn on its own');
  const side = (start) => {
    const seen = new Set([start]);
    for (const todo = [start]; todo.length;) {
      const x = todo.pop();
      for (const b of x.bonds) if (b !== bond && !seen.has(other(b, x))) { seen.add(other(b, x)); todo.push(other(b, x)); }
    }
    return [...seen];
  };
  const A = side(bond.a), B = side(bond.b);
  if (A.length < 2 || B.length < 2) return toast('Nothing turns here: pick a bond with atoms on both of its ends');
  const [j, k, sideJ, sideK] = A.length <= B.length ? [bond.b, bond.a, B, A] : [bond.a, bond.b, A, B];      // the k side is the smaller
  const tw = { bond, j, k, i: reference(j, k), l: reference(k, j), sideJ, sideK, scan: null, energy: null };
  if (along(tw.i, j, k) || along(tw.l, k, j)) return toast('Nothing changes by turning this bond: one of its ends is linear');
  // which way the dihedral goes when the k side turns right-handedly about j to k
  const axis = V.norm(V.sub(k.p, j.p));
  const before = V.dihedral(tw.i.p, j.p, k.p, tw.l.p), after = V.dihedral(tw.i.p, j.p, k.p, V.rotateAbout(tw.l.p, k.p, axis, 0.05));
  tw.sense = Math.sin(after - before) > 0 ? 1 : -1;
  state.groups = null;
  tw.ff = new ForceField(mol);
  tw.energy = tw.ff.energy() * KJ;
  state.twist = tw;
  startScan();
  refresh();
  redraw();
  return '';
}

/** Turns one side of the chosen bond by an angle (radians, right-handed about j to k). */
function twistBy(angle, side = state.twist.sideK) {
  const tw = state.twist, axis = V.norm(V.sub(tw.k.p, tw.j.p));
  for (const a of side) if (a !== tw.j && a !== tw.k) a.p = V.rotateAbout(a.p, tw.k.p, axis, angle);
  tw.ff.twist = null;
  tw.ff.load();
  tw.energy = tw.ff.energy() * KJ;
  state.relax = null;
  $('#tidy').classList.remove('busy');
}

function twistTo(phi) {
  const tw = state.twist, now = V.dihedral(tw.i.p, tw.j.p, tw.k.p, tw.l.p);
  twistBy(Math.atan2(Math.sin(phi - now), Math.cos(phi - now)) * tw.sense);
}

/** Lets everything else settle while the chosen dihedral is held where it is. */
function settleHeld() {
  const tw = state.twist;
  tw.ff.twist = { i: tw.i.i, j: tw.j.i, k: tw.k.i, l: tw.l.i, phi: V.dihedral(tw.i.p, tw.j.p, tw.k.p, tw.l.p), kk: 300 };
  tw.ff.load();
  tw.ff.reset();
  state.ff = tw.ff;
  state.relax = { steps: 0 };
  redraw();
}

/** The energy all the way round, on a copy: turned ten degrees at a time, the rest settled each time. */
function startScan() {
  const tw = state.twist, copy = state.mol.clone();
  tw.scan = { copy, ff: new ForceField(copy), points: [], n: 0, done: false, start: V.dihedral(tw.i.p, tw.j.p, tw.k.p, tw.l.p), low: null };
}

function scanStep() {
  const tw = state.twist, s = tw.scan, step = 10 / DEG;
  const at = (a) => s.copy.atoms[a.i];
  const j = at(tw.j), k = at(tw.k), axis = V.norm(V.sub(k.p, j.p));
  if (s.n) for (const a of tw.sideK) if (a !== tw.k) at(a).p = V.rotateAbout(at(a).p, k.p, axis, step * tw.sense);
  const phi = s.start + s.n * step;
  s.ff.twist = { i: tw.i.i, j: tw.j.i, k: tw.k.i, l: tw.l.i, phi, kk: 300 };
  s.ff.load();
  s.ff.minimize(s.n ? 300 : 1200);
  s.ff.sync();
  const e = (s.ff.energy() - s.ff.parts.held) * KJ;
  s.points.push({ phi: Math.atan2(Math.sin(phi), Math.cos(phi)) * DEG, e });
  if (++s.n >= 36) {
    s.done = true;
    s.low = Math.min(...s.points.map((p) => p.e));
    s.points.sort((p, q) => p.phi - q.phi);
  }
  showCard();
  return !s.done;
}

function drawCurve() {
  const cv = $('#curve'), tw = state.twist;
  if (!cv || !tw) return;
  const w = cv.clientWidth, h = cv.clientHeight;
  if (cv.width !== Math.round(w * ratio) || cv.height !== Math.round(h * ratio)) { cv.width = Math.round(w * ratio); cv.height = Math.round(h * ratio); }
  const c = cv.getContext('2d');
  c.setTransform(ratio, 0, 0, ratio, 0, 0);
  c.clearRect(0, 0, w, h);
  const pad = 6, base = h - 16, X = (phi) => pad + (phi + 180) / 360 * (w - 2 * pad);
  c.font = '11px system-ui, sans-serif';
  c.fillStyle = theme.softCss;
  c.textBaseline = 'alphabetic';
  for (const t of [-180, -120, -60, 0, 60, 120, 180]) {
    c.textAlign = t === -180 ? 'left' : t === 180 ? 'right' : 'center';
    c.fillText(`${t}°`, X(t), h - 3);
  }
  const pts = tw.scan ? tw.scan.points.slice().sort((p, q) => p.phi - q.phi) : [];
  if (pts.length > 1) {
    const low = Math.min(...pts.map((p) => p.e)), high = Math.max(...pts.map((p) => p.e)), span = Math.max(2, high - low);
    const Y = (e) => base - 4 - (e - low) / span * (base - 22);
    const all = tw.scan.done ? [{ phi: pts[pts.length - 1].phi - 360, e: pts[pts.length - 1].e }, ...pts, { phi: pts[0].phi + 360, e: pts[0].e }] : pts;
    c.beginPath();
    all.forEach((p, i) => (i ? c.lineTo(X(p.phi), Y(p.e)) : c.moveTo(X(p.phi), Y(p.e))));
    c.save();
    c.beginPath(); c.rect(pad, 0, w - 2 * pad, base); c.clip();
    c.beginPath();
    all.forEach((p, i) => (i ? c.lineTo(X(p.phi), Y(p.e)) : c.moveTo(X(p.phi), Y(p.e))));
    c.strokeStyle = theme.accentCss; c.lineWidth = 2; c.lineJoin = 'round';
    c.stroke();
    c.lineTo(X(all[all.length - 1].phi), base); c.lineTo(X(all[0].phi), base); c.closePath();
    c.globalAlpha = 0.14; c.fillStyle = theme.accentCss; c.fill();
    c.restore();
    c.fillStyle = theme.softCss; c.textAlign = 'left'; c.textBaseline = 'top';
    c.fillText(`up to ${(high - low).toFixed(1)} kJ/mol`, pad + 2, 3);
    const now = V.dihedral(tw.i.p, tw.j.p, tw.k.p, tw.l.p) * DEG;
    if (tw.scan.done && tw.energy != null) {
      c.beginPath(); c.arc(X(now), Math.max(8, Y(Math.max(low, tw.energy))), 5.5, 0, 2 * Math.PI);
      c.fillStyle = theme.accentCss; c.fill();
      c.lineWidth = 2; c.strokeStyle = '#fff'; c.stroke();
    }
  }
}

function goToLowest() {
  const best = state.twist.scan.points.reduce((p, q) => (q.e < p.e ? q : p));
  twistTo(best.phi / DEG);
  settleHeld();
}

/** Turns the view so that atom j covers atom k, with i up: as the Newman projection on the card. */
function lookAlong({ i, j, k }) {
  const back = V.norm(V.sub(j.p, k.p));
  let up = V.norm(V.sub(i.p, j.p));
  up = V.addScaled(up, back, -V.dot(up, back));
  up = V.len(up) < 0.05 ? V.perpendicular(back) : V.norm(up);
  flyTo({ target: V.lerp(j.p, k.p, 0.5), q: V.qFromBasis(V.cross(up, back), up, back) }, 500);
}

// ---- taps and drags on the molecule

const pointers = new Map();
let gesture = null, curveHeld = false;
const where = (e) => ({ x: e.clientX, y: e.clientY });
const groupNow = () => state.group;

function tap(hit, at, slack) {
  const mol = state.mol;
  if (state.welcome) { state.welcome = false; state.room = 0; store.set('seen', true); refresh(); }
  if (state.tool === 'build') {
    if (hit && hit.bond) return act(build.cycleBond(mol, hit.bond));
    if (!hit) {
      if (mol.atoms.length) return refresh();
      if (groupNow()) return act(build.attach(mol, null, groupNow()));
      return act(build.place(mol, state.element, [0, 0, 0]));
    }
    if (groupNow()) return act(build.attach(mol, hit.atom, groupNow()));
    if (hit.atom.el === state.element && state.element !== 1) return toast(`That is ${lower(state.element)} already: tap one of its hydrogens to grow from it`);
    return act(build.transmute(mol, hit.atom, state.element));
  }
  if (state.tool === 'erase') {
    if (hit) act(build.erase(mol, hit.atom || hit.bond));
    return;
  }
  if (state.tool === 'twist') {
    if (hit && hit.bond) return chooseTwist(hit.bond);
    if (!hit && state.twist) { state.twist = null; refresh(); redraw(); }
    return;
  }
  if (state.tool === 'inspect') {
    const held = pickDashes(camera, scene, at.x, at.y, slack, settings.style);
    if (hit || held) state.groups = null;
    if (held) state.selected = [held.h, held.a];
    else if (!hit) state.selected = [];
    else if (hit.bond) state.selected = [hit.bond.a, hit.bond.b];
    else if (state.selected.includes(hit.atom)) state.selected = state.selected.filter((a) => a !== hit.atom);
    else state.selected = [...state.selected, hit.atom].slice(-4);
    refresh();
    redraw();
  }
}

function startDrag(g, e) {
  const hit = g.hit, mol = state.mol;
  if (g.type === 'mouse' && (g.button !== 0 || g.shift)) return 'pan';
  if (hit && hit.atom && state.tool === 'build') {
    g.depth = camera.depthOf(hit.atom.p);
    return 'pull';
  }
  if (hit && hit.atom && state.tool === 'move') {
    startRelax();
    g.depth = camera.depthOf(hit.atom.p);
    g.pin = { i: hit.atom.i, t: hit.atom.p.slice(), k: 120 };
    state.ff.pins.push(g.pin);
    return 'move';
  }
  if (hit && hit.atom && state.tool === 'twist' && state.twist) {
    const tw = state.twist;
    g.side = tw.sideK.includes(hit.atom) && hit.atom !== tw.k ? tw.sideK : tw.sideJ.includes(hit.atom) && hit.atom !== tw.j ? tw.sideJ : null;
    if (g.side) { g.atom = hit.atom; return 'twist'; }
  }
  return 'rotate';
}

function drag(g, p, dx, dy) {
  if (g.kind === 'rotate') camera.rotate(dx, dy);
  else if (g.kind === 'pan') camera.pan(dx, dy);
  else if (g.kind === 'pull') {
    const to = camera.pointAt(p.x, p.y, g.depth), over = pick(camera, scene, p.x, p.y, g.type === 'mouse' ? 4 : 12, g.hit.atom);
    state.hover = over && over.atom ? over.atom : null;
    state.ghost = { from: g.hit.atom.p, to: state.hover ? state.hover.p : to, el: state.hover || groupNow() ? 0 : state.element };
  } else if (g.kind === 'move') {
    g.pin.t = camera.pointAt(p.x, p.y, g.depth);
    if (!state.relax) { state.relax = { steps: 0 }; }
  } else if (g.kind === 'twist') {
    // how the grabbed atom would move on screen for a small turn: turn by what brings it under the finger
    const tw = state.twist, axis = V.norm(V.sub(tw.k.p, tw.j.p));
    const speed = V.cross(axis, V.sub(g.atom.p, tw.k.p));
    const a = camera.project(g.atom.p), b = camera.project(V.addScaled(g.atom.p, speed, 0.02));
    if (!a || !b) return;
    const sx = (b.x - a.x) / 0.02, sy = (b.y - a.y) / 0.02, l2 = sx * sx + sy * sy;
    const turn = l2 > 4 ? (dx * sx + dy * sy) / l2 : (dx + dy) * 0.01;
    twistBy(Math.max(-0.5, Math.min(0.5, turn)), g.side);
    showCard();
  }
  redraw();
}

function endDrag(g, p) {
  const mol = state.mol;
  if (g.kind === 'pull') {
    const from = g.hit.atom, target = state.hover;
    state.ghost = null; state.hover = null;
    if (target) {
      // onto one of its own hydrogens: that hydrogen is where the new atom goes
      const own = target.el === 1 && target.bonds.length === 1 && other(target.bonds[0], target) === from;
      if (own) act(groupNow() ? build.attach(mol, target, groupNow()) : build.transmute(mol, target, state.element));
      else act(build.connect(mol, from, target));
    } else if (Math.hypot(p.x - g.start.x, p.y - g.start.y) > 26) {
      const hint = V.norm(V.sub(camera.pointAt(p.x, p.y, g.depth), from.p));
      if (groupNow()) {
        const hs = neighbours(from).filter((h) => h.el === 1 && h.bonds.length === 1);
        const best = hs.sort((a, b) => V.dot(V.sub(b.p, from.p), hint) - V.dot(V.sub(a.p, from.p), hint))[0];
        act(build.attach(mol, best || from, groupNow()));
      } else act(build.grow(mol, from, state.element, hint));
    }
  } else if (g.kind === 'move') {
    state.ff.pins.length = 0;
    state.ff.reset();
    state.relax = { steps: 0 };
    state.name = '';
    state.history.length = state.at + 1;
    state.history.push(snapshot());
    state.at = state.history.length - 1;
    refresh();
  } else if (g.kind === 'twist') settleHeld();
  redraw();
}

glCanvas.addEventListener('pointerdown', (e) => {
  glCanvas.setPointerCapture(e.pointerId);
  pointers.set(e.pointerId, where(e));
  if (pointers.size === 2) {
    if (gesture && gesture.kind !== 'wait' && gesture.kind !== 'rotate' && gesture.kind !== 'pan') { endDrag(gesture, gesture.last); }
    state.ghost = null;
    const [a, b] = [...pointers.values()];
    gesture = { kind: 'pinch', d: Math.hypot(a.x - b.x, a.y - b.y), cx: (a.x + b.x) / 2, cy: (a.y + b.y) / 2, angle: Math.atan2(b.y - a.y, b.x - a.x) };
    return;
  }
  if (pointers.size > 2) return;
  const p = where(e);
  state.fly = null;
  gesture = { kind: 'wait', start: p, last: p, type: e.pointerType, button: e.button, shift: e.shiftKey, hit: pick(camera, scene, p.x, p.y, e.pointerType === 'mouse' ? 4 : 14) };
  e.preventDefault();
});

glCanvas.addEventListener('pointermove', (e) => {
  const p = where(e);
  if (!pointers.has(e.pointerId)) {
    if (e.pointerType === 'mouse') {
      const hit = pick(camera, scene, p.x, p.y, 4), thing = hit ? hit.atom || hit.bond : null;
      if (thing !== state.hover) { state.hover = thing; glCanvas.style.cursor = thing ? 'pointer' : ''; redraw(); }
    }
    return;
  }
  pointers.set(e.pointerId, p);
  if (!gesture) return;
  if (gesture.kind === 'pinch') {
    if (pointers.size < 2) return;
    const [a, b] = [...pointers.values()];
    const d = Math.hypot(a.x - b.x, a.y - b.y), cx = (a.x + b.x) / 2, cy = (a.y + b.y) / 2, angle = Math.atan2(b.y - a.y, b.x - a.x);
    if (d > 4 && gesture.d > 4) camera.zoom(gesture.d / d, cx, cy);
    camera.pan(cx - gesture.cx, cy - gesture.cy);
    camera.roll(-Math.atan2(Math.sin(angle - gesture.angle), Math.cos(angle - gesture.angle)));
    Object.assign(gesture, { d, cx, cy, angle });
    redraw();
    return;
  }
  if (gesture.kind === 'done') return;
  if (gesture.kind === 'wait') {
    if (Math.hypot(p.x - gesture.start.x, p.y - gesture.start.y) < (gesture.type === 'mouse' ? 4 : 9)) return;
    gesture.kind = startDrag(gesture, e);
    state.hover = null;
  }
  drag(gesture, p, p.x - gesture.last.x, p.y - gesture.last.y);
  gesture.last = p;
});

function release(e) {
  if (!pointers.has(e.pointerId)) return;
  pointers.delete(e.pointerId);
  const g = gesture;
  if (!g) return;
  if (g.kind === 'pinch') { if (pointers.size < 2) gesture = pointers.size ? { kind: 'done' } : null; return; }
  if (g.kind === 'done') { if (!pointers.size) gesture = null; return; }
  gesture = null;
  if (g.kind === 'wait') { if (e.type === 'pointerup') tap(g.hit, g.start, g.type === 'mouse' ? 3 : 7); return; }
  endDrag(g, where(e));
}
glCanvas.addEventListener('pointerup', release);
glCanvas.addEventListener('pointercancel', release);
glCanvas.addEventListener('pointerleave', () => { if (state.hover && !gesture) { state.hover = null; redraw(); } });
glCanvas.addEventListener('wheel', (e) => {
  e.preventDefault();
  state.fly = null;
  camera.zoom(Math.exp(Math.max(-60, Math.min(60, e.deltaY)) * 0.0022), e.clientX, e.clientY);
  redraw();
}, { passive: false });
glCanvas.addEventListener('contextmenu', (e) => e.preventDefault());

// ---- the bars

// A tap that comes right after a flick of the finger is swallowed by the browser, which takes it for the finger
// stopping the flick. So a finger presses a button when it lifts, and the browser's own click is called off.
let pressing = null;
document.addEventListener('touchstart', (e) => {
  const t = e.touches.length === 1 ? e.touches[0] : null, b = t && e.target.closest ? e.target.closest('button') : null;
  pressing = b ? { b, x: t.clientX, y: t.clientY } : null;
}, { capture: true, passive: true });
document.addEventListener('touchend', (e) => {
  const p = pressing, t = e.changedTouches[0];
  pressing = null;
  if (!p || e.touches.length || !e.cancelable || Math.hypot(t.clientX - p.x, t.clientY - p.y) > 10) return;
  e.preventDefault();
  if (p.b.disabled || !p.b.isConnected) return;
  p.b.focus({ preventScroll: true });                 // as the browser's own press would: openSheet notes who opened it
  p.b.click();
}, { capture: true, passive: false });
document.addEventListener('touchcancel', () => { pressing = null; }, true);


function setTool(tool) {
  if (tool !== state.tool) { state.room = 0; state.groups = null; }
  state.tool = tool;
  if (tool !== 'twist') state.twist = null;
  if (tool !== 'inspect') state.selected = [];
  refresh();
  redraw();
}

$('#tools').addEventListener('click', (e) => {
  const b = e.target.closest('button[data-tool]');
  if (b) setTool(b.dataset.tool);
});

$('#strip').addEventListener('click', (e) => {
  const b = e.target.closest('button');
  if (!b) return;
  if (b.dataset.el) { state.element = +b.dataset.el; state.group = null; refresh(); }
  else if (b.dataset.act === 'table') sheets.table();
  else if (b.dataset.act === 'groups') sheets.groups();
});

$('#card').addEventListener('click', (e) => {
  const b = e.target.closest('[data-act]');
  if (!b) return;
  const what = b.dataset.act;
  if (what === 'welcome-done' || what === 'examples') {
    state.welcome = false;
    state.room = 0;
    store.set('seen', true);
    refresh();
    if (what === 'examples') sheets.examples();
  } else if (what === 'charge-up' || what === 'charge-down') {
    const a = state.selected[0];
    act(build.setCharge(state.mol, a, a.q + (what === 'charge-up' ? 1 : -1)));
  } else if (what === 'group') showGroups(b.dataset.group);
  else if (what === 'element') showElement(b.dataset.element);
  else if (what === 'element-next' || what === 'element-back') stepElement(what === 'element-next' ? 1 : -1);
  else if (what === 'band') showBand(b.dataset.key);
  else if (what === 'signal') showSignal(b.dataset.key);
  else if (what === 'peak') showPeak(b.dataset.key);
  else if (what === 'uv') showUv(b.dataset.key);
  else if (what === 'uv-next' || what === 'uv-back') stepUv(what === 'uv-next' ? 1 : -1);
  else if (what === 'stereo-next' || what === 'stereo-back') stepStereo(what === 'stereo-next' ? 1 : -1);
  else if (what === 'stereo-look') faceStereo();
  else if (what === 'stereo-svg') saveStereo(litStereo());
  else if (what === 'ring-next' || what === 'ring-back') stepRing(what === 'ring-next' ? 1 : -1);
  else if (what === 'ring-look') faceRing();
  else if (what === 'ring-flip') flipLit(b.dataset.key);
  else if (what === 'ring-svg') saveRing(b.dataset.key);
  else if (what === 'drug') showDrug(b.dataset.key);
  else if (what === 'drug-next' || what === 'drug-back') stepDrug(what === 'drug-next' ? 1 : -1);
  else if (what === 'peak-next' || what === 'peak-back') stepPeak(what === 'peak-next' ? 1 : -1);
  else if (what === 'signal-next' || what === 'signal-back') stepSignal(what === 'signal-next' ? 1 : -1);
  else if (what === 'band-next' || what === 'band-back') stepBand(what === 'band-next' ? 1 : -1);
  else if (what === 'site') showAcid(b.dataset.site);
  else if (what === 'ph-apply') { usePh(); $('#card .ph-slide').focus({ preventScroll: true }); }
  else if (acidAct(what, b, e)) return;
  else if (what === 'groups-close') closeGroups();
  else if (what === 'newman') lookAlong(state.twist);
  else if (what === 'newman-svg') saveNewman();
  else if (what === 'lowest') goToLowest();
});

// the energy curve is a slider for the angle
function curveAngle(e) {
  const r = $('#curve').getBoundingClientRect();
  return (Math.max(0, Math.min(1, (e.clientX - r.left - 6) / (r.width - 12))) * 360 - 180) / DEG;
}
$('#card').addEventListener('pointerdown', (e) => {
  if (e.target.id !== 'curve' || !state.twist) return;
  e.target.setPointerCapture(e.pointerId);
  curveHeld = true;
  twistTo(curveAngle(e));
  showCard(); redraw();
});
$('#card').addEventListener('pointermove', (e) => {
  if (!curveHeld || !state.twist) return;
  twistTo(curveAngle(e));
  showCard(); redraw();
});
for (const type of ['pointerup', 'pointercancel']) {
  $('#card').addEventListener(type, () => {
    if (!curveHeld) return;
    curveHeld = false;
    if (state.twist) settleHeld();
  });
}

$('#undo').addEventListener('click', () => travel(state.at - 1));
$('#redo').addEventListener('click', () => travel(state.at + 1));
$('#tidy').addEventListener('click', () => { if (state.mol.atoms.length) { if (state.twist) { state.twist = null; refresh(); } startRelax(); } });
$('#fit').addEventListener('click', () => keepInView(true));
$('#look').addEventListener('click', () => sheets.look());
$('#menu').addEventListener('click', () => sheets.menu());
for (const b of document.querySelectorAll('.agent')) b.addEventListener('click', () => sheets.connect());
$('#formula').addEventListener('click', () => sheets.about());

window.addEventListener('keydown', (e) => {
  const inSheet = !$('#sheet').hidden;
  if (inSheet && e.key === 'Tab' && !e.ctrlKey && !e.altKey && !e.metaKey) { e.preventDefault(); stepFocus(e.shiftKey); return; }
  if (inSheet && e.key === 'Escape' && !e.isComposing) { closeSheet(); return; }
  if (e.target.matches('input:not([type=range]), textarea')) return;
  const mod = e.ctrlKey || e.metaKey, key = e.key.toLowerCase();
  if (mod && key === 'z') { e.preventDefault(); travel(state.at + (e.shiftKey ? 1 : -1)); }
  else if (mod && key === 'y') { e.preventDefault(); travel(state.at + 1); }
  else if (e.key === 'Escape' && openGroups()) closeGroups();
  else if (e.key === 'Escape' && (state.selected.length || state.twist)) { state.selected = []; state.twist = null; refresh(); redraw(); }
});

// ---- panels

let sheetAction = null, connecting = false;           // connecting: the sheet about the agent is the one that is open
let savedSheet = null, later = '';                     // savedSheet: My molecules is open, and this draws it anew; later: a toast for when the panel closes
let opener = null;                                    // what had the focus when the first panel opened: it gets it back

/** The button that stands where b stood, after a redraw of the strip. */
const twin = (b) => (b.isConnected ? b : $(b.dataset.el ? `#strip [data-el="${b.dataset.el}"]` : `#strip [data-act="${b.dataset.act}"]`));
const controls = (root) => [...root.querySelectorAll('button, a[href], input')].filter((c) => !c.disabled && c.getClientRects().length);

/** Tab and Shift+Tab go round among the controls of the open panel. From its text they go to the first one and to Close. */
function stepFocus(back) {
  const all = controls($('#sheet')), at = all.indexOf(document.activeElement);
  const next = at < 0 ? (back ? 0 : 1) : at + (back ? -1 : 1);
  all[(next + all.length) % all.length].focus();
}

function openSheet(title, html, onAction) {
  filesAsked++;
  if ($('#sheet').hidden) opener = document.activeElement;
  connecting = false; savedSheet = null;
  $('#sheet').style.height = '';                     // My molecules sets it while its list is filtered
  $('#sheet-title').textContent = title;
  $('#sheet-body').innerHTML = html;
  sheetAction = onAction;
  $('#sheet').hidden = false;
  $('#shade').hidden = false;
  $('#sheet-body').scrollTop = 0;                    // not before: what is hidden does not scroll
  $('#sheet-body').focus({ preventScroll: true });
}

/** Draws the open panel again. The focus stays on the control in the same place. */
function redrawSheet(html) {
  const body = $('#sheet-body'), had = document.activeElement, at = controls(body).indexOf(had);
  const ours = had === document.body || body.contains(had);
  body.innerHTML = html;
  if (ours) ((at >= 0 && controls(body).slice(0, at + 1).pop()) || body).focus({ preventScroll: true });
}

function closeSheet() {
  if ($('#sheet').hidden) return;                     // an agent's command closes what is open, and often nothing is
  $('#sheet').hidden = true;
  $('#shade').hidden = true;
  sheetAction = null; connecting = false; savedSheet = null;
  ((opener !== document.body && twin(opener)) || $('#menu')).focus({ preventScroll: true });      // the welcome card is gone by now
  opener = null;
  if (later) { toast(later, 5000); later = ''; }
}

$('#shade').addEventListener('click', closeSheet);
$('#sheet-close').addEventListener('click', closeSheet);
$('#sheet-body').addEventListener('click', (e) => {
  const b = e.target.closest('[data-act]');
  if (b && sheetAction) sheetAction(b.dataset.act, b, e);
});
$('#sheet-body').addEventListener('submit', (e) => {
  e.preventDefault();
  if (sheetAction) sheetAction('submit', e.target, e);
});

const item = (act, ico, title, note = '') => `<button class="item" data-act="${act}">${icon(ico)}<span>${title}${note ? `<small>${note}</small>` : ''}</span></button>`;
const toggle = (act, title, on, note = '') => `<button class="item" role="switch" aria-checked="${on}" data-act="${act}"><span>${title}${note ? `<small>${note}</small>` : ''}</span><i class="switch"></i></button>`;
const seg = (name, options, value) => `<div class="seg">${options.map(([v, t]) => `<button data-act="${name}" data-value="${v}" aria-pressed="${v === value}" class="${v === value ? 'on' : ''}">${t}</button>`).join('')}</div>`;

function download(name, data, type) {
  const url = URL.createObjectURL(data instanceof Blob ? data : new Blob([data], { type }));
  const a = Object.assign(document.createElement('a'), { href: url, download: name });
  document.body.append(a);
  a.click();
  a.remove();
  setTimeout(() => URL.revokeObjectURL(url), 5000);
}

const fileName = () => (state.name || formulaText(state.mol)).replace(/[^\w\-₀-₉()+,. ]+/g, '').replace(/[₀-₉]/g, (d) => '₀₁₂₃₄₅₆₇₈₉'.indexOf(d)).trim() || 'molecule';

function saveFormula() {
  try { download(fileName() + '.svg', skeletalSvg(state.mol, { title: state.name || formulaText(state.mol) }), 'image/svg+xml'); } catch (e) { toast(e.message, 4000); }
}

function saveNewman() {
  const tw = state.twist;
  download(fileName() + ' Newman.svg', newmanSvg(newman(state.mol, tw.j, tw.k, tw), { title: state.name || formulaText(state.mol) }), 'image/svg+xml');
}

function saveIr() {
  download(fileName() + ' IR.svg', irSvg(bands(), { title: state.name || formulaText(state.mol), dilute: isDilute(), missing: irMissing(state.mol, bands()) }), 'image/svg+xml');
}

function saveNmr() {
  download(`${fileName()} ${nucleus === 'H' ? '1H' : '13C'} NMR.svg`, nmrSvg(signals(), nucleus, { title: state.name || formulaText(state.mol), missing: nmrMissing(state.mol, nucleus) }), 'image/svg+xml');
}

function saveMs() {
  download(`${fileName()} MS.svg`, msSvg(massSpectrum(state.mol), { title: state.name || formulaText(state.mol), notes: msNotes(state.mol) }), 'image/svg+xml');
}

function saveUv() {
  download(`${fileName()} UV-Vis.svg`, uvSvg(uvVis(state.mol), { title: state.name || formulaText(state.mol), notes: uvNotes(state.mol) }), 'image/svg+xml');
}

function saveDrug() {
  download(`${fileName()} drug-likeness.svg`, drugSvg(drugProfile(state.mol), { title: state.name || formulaText(state.mol), notes: drugNotes(state.mol) }), 'image/svg+xml');
}

function saveStereo(site) {
  if (site) download(`${fileName()} ${site.label}-${site.key.slice(1)}.svg`, stereoSvg(site, { title: state.name || formulaText(state.mol) }), 'image/svg+xml');
}

function saveRing(key) {
  const list = ringConformations(state.mol), ring = list.find((r) => r.key === key);
  if (!ring) return;
  const n = list.length > 1 ? ` ${list.findIndex((r) => r.key === ring.key) + 1}` : '';
  download(`${fileName()} ${ring.kind.toLowerCase()}${n}.svg`, ringSvg(ring, { title: state.name || formulaText(state.mol) }), 'image/svg+xml');
}

const STYLES = [['ball', 'Ball and stick'], ['fill', 'Space-filling'], ['stick', 'Sticks']];

/** The molecule for a 3D printer, as it is drawn now: its style, and whether the hydrogens on carbon are there. */
function saveSolid() {
  const { data, size, pieces } = binaryStl(state.mol, state.name || formulaText(state.mol), settings);
  download(fileName() + '.stl', data, 'model/stl');
  toast(`The model is ${size.map((v) => Math.round(v)).join(' × ')} mm${pieces > 1 ? `, in ${pieces} loose pieces` : ''}`, 5000);
}

/** A link that opens this molecule. From a copy on this computer it leads to the published page, which others can open. */
function linkTo(mol) {
  const here = /^(localhost|127\.0\.0\.1)$/.test(location.hostname) ? $('link[rel=canonical]').href : location.origin + location.pathname;
  return `${here}#m=${pack(mol)}`;
}

let library = null;
async function loadLibrary() {
  return library || (library = await import('./library.js'));
}

function saveSetting(key, value) {
  settings[key] = value;
  store.set('settings', settings);
  build.settings.autoH = settings.autoH;
  if (key === 'theme') applyTheme();
  bounds();
  if (key === 'polarity' && value) {
    keepInView();
    const q = showArrow(camera.q);
    if (q !== camera.q) { if (state.fly) state.fly.to.q = q; else flyTo({ q }); }
  }
  if (key === 'surface') {
    state.room = 0;                                   // the scale of its colours comes or goes
    refresh();
    if (value) keepInView();
  }
  if (key === 'style' && shownElements().length) keepInView();      // space-filling atoms push the planes out
  if (key === 'symmetry') {
    if (state.groups?.symmetry) state.groups = null;      // the switch is about all of them, not the one that is lit
    refresh();
    if (value) keepInView();
  }
  redraw();
}

function startAgain() {
  state.mol.assign(new Molecule());
  state.name = ''; state.selected = []; state.twist = null;
  commit({ relax: false });
  camera.set({ target: [0, 0, 0], q: camera.q, dist: 14 });
  setTool('build');
}

/** Turns the molecule into its mirror image, left for right as it is seen now, so that it keeps its place on the screen. */
function mirror() {
  const mol = state.mol, before = stereoLabels(mol), same = isOwnMirror(mol), moving = !!state.relax, held = moving && state.ff.twist;
  remember();                                         // undo brings back what was seen, also in the middle of settling or of a turn
  gesture = null;                                     // a finger still holding an atom would pull it back to where it was
  state.twist = null; state.hover = null; state.ghost = null;
  const { right } = camera.axes(), c = mol.centroid();
  for (const a of mol.atoms) a.p = V.addScaled(a.p, right, -2 * V.dot(V.sub(a.p, c), right));
  const after = stereoLabels(mol), n = mol.atoms.filter((a) => before.get(a) !== after.get(a)).length;
  if (!same) state.name = '';                         // L-alanine is D-alanine now
  commit({ relax: moving });
  if (held) state.ff.twist = { ...held, phi: -held.phi };
  const swapped = n ? `${n} stereocentre${n > 1 ? 's' : ''} swapped R ↔ S` : '';
  if (same) toast(swapped ? `${swapped}, yet it is the same molecule: achiral` : 'Achiral: the mirror image is the same molecule', 5000);
  else toast(`Mirror image: ${swapped || 'no centre here is labelled R or S'}`, 4000);
}

const openExample = (m) => open(m.build ? build.fromCentre(m.build[0], m.build[1]) : Molecule.fromJSON(m.data), m.name, { relax: true });

const bare = (file) => file.replace(/\.\w+$/, '');

/** Reads one record of a MOL or SDF file (see records). A flat drawing is lifted, but has still to settle. `unsure`: the
 *  atoms whose R or S may not be what the file says. */
function readRecord({ text, before }) {
  const { mol, name, flat, wedges } = parseMol(text, before);
  return { mol, name, flat, unsure: flat ? build.fromDrawing(mol, wedges, true) : [] };
}

/** Opens one record. Returns its unsure atoms. */
function openRecord(record, title = '') {
  const { mol, name, flat, unsure } = readRecord(record);
  open(mol, name || title, { relax: flat });
  checkHands(unsure);
  return unsure;
}

function checkHands(unsure) {
  if (unsure.length) toast('Not every R and S of the drawing could be kept: check them', 5000);
}

const SAVED_MOST = 200;                               // My molecules holds no more

/** Keeps what is on the table in the list of this browser. */
function keep(as) {
  const name = as || formulaText(state.mol);
  store.set('saved', [{ name, formula: formulaText(state.mol), data: pack(state.mol) }, ...store.get('saved', []).filter((s) => s.name !== name)].slice(0, SAVED_MOST));
  state.name = name; remember(); refresh();
}

/** Finds names and room in My molecules, as it is now, for the molecules of a file. `named`: the names the file gives. */
function placer(named) {
  const before = new Map(store.get('saved', []).map((s) => [s.name, s])), saved = new Map();
  let room = SAVED_MOST - before.size, replaced = 0;
  /** The first name, of those that `own` or else `other` leads to, that nothing in the file has and `fits` takes. */
  const nameFor = (own, other, fits) => {
    if (own && !saved.has(own)) return own;
    for (let n = own ? 2 : 1; ; n++) {
      const name = n > 1 ? `${own || other} (${n})` : other;
      if (!saved.has(name) && !named.has(name) && fits(name)) return name;
    }
  };
  return {
    saved,
    get replaced() { return replaced; },
    /** Whether one may fit, told without reading it. */
    mayFit: (own, other) => room > 0 || before.has(nameFor(own, other, () => true)),
    /** Returns the name it got, or null when the list is full. */
    put({ own, other, formula, data }) {
      // a name that the file does not give must not replace another molecule
      const name = nameFor(own, other, (n) => !before.has(n) || before.get(n).data === data), old = before.get(name);
      if (!old && room <= 0) return null;
      if (!old) room--; else if (old.data !== data) replaced++;
      saved.set(name, { name, formula, data });
      return name;
    },
    all: () => [...saved.values(), ...[...before.values()].filter((s) => !saved.has(s.name))],
  };
}

/** Puts the molecules of a file in My molecules, in the order of the file, without opening them. As with Save, one with the
 *  same name is replaced; no other is pushed out, so what does not fit is left. `title`: for those without a name.
 *  `progress` is called with the number of records done, between pauses that let the page draw. Returns what to tell the user. */
async function keepRecords(list, title, progress) {
  let since = performance.now();
  const pause = async (done) => {
    if (performance.now() - since < 30) return;
    progress(done);
    await new Promise((go) => { setTimeout(go); });
    since = performance.now();
  };
  const named = new Set(list.map((r) => r.name).filter(Boolean)), first = placer(named), read = [], check = [];
  let bad = 0, full = 0;
  for (const [i, record] of list.entries()) {
    await pause(i);
    const own = record.name, other = `${title} ${i + 1}`;
    try {
      // the file may hold thousands: of those without room it is only asked whether they can be read
      if (!first.mayFit(own, other)) { parseMol(record.text, record.before); full++; continue; }
      const { mol, flat, unsure } = readRecord(record);
      if (flat) {                                        // as startRelax does on the table
        const ff = new ForceField(mol);
        for (let steps = 0; steps < 8000 && !ff.settled; steps += 5) { ff.step(5); await pause(i); }
        ff.sync();
      }
      const one = { own, other, unsure: unsure.length > 0, formula: formulaText(mol), data: pack(mol) };
      unpack(one.data);                                  // what could not be opened again must not replace anything
      first.put(one);
      read.push(one);
    } catch (e) { bad++; }
  }
  // the list may have changed while the file was read. From here on there is no pause
  const last = placer(named);
  for (const one of read) {
    const name = last.put(one);
    if (name == null) full++; else if (one.unsure) check.push(name);
  }
  const n = last.saved.size;
  if (n && !store.set('saved', last.all())) return 'Nothing was saved: this browser has no room for it.';
  return [
    n ? `Saved ${n} molecule${n > 1 ? 's' : ''} to My molecules.` : 'Nothing was saved.',
    last.replaced && `${last.replaced} replaced ${last.replaced > 1 ? 'others' : 'another'} with the same name.`,
    bad && `${bad} could not be read.`,
    full && `${full} did not fit: My molecules holds ${SAVED_MOST}.`,
    check.length && `Not every R and S of the drawing could be kept, so check: ${check.join(', ')}.`,
  ].filter(Boolean).join(' ');
}

/** The ways to look a molecule up under Find a molecule. */
const WAYS = {
  name: { title: 'Name', word: 'name', label: 'Name of a molecule', hint: 'caffeine', ask: (pubchem, q) => pubchem.fromName(q),
    text: 'Type a name: <b>caffeine</b>, <b>L-alanine</b>, <b>sodium chloride</b>, <b>2-methylpropan-2-ol</b>.' },
  smiles: { title: 'SMILES', word: 'SMILES', label: 'SMILES of a molecule', hint: 'CC(=O)Oc1ccccc1C(=O)O', ask: (pubchem, q) => pubchem.fromSmiles(q),
    text: 'Paste a SMILES, also of a molecule that PubChem does not have. <b>CC(=O)Oc1ccccc1C(=O)O</b> is aspirin.' },
  formula: { title: 'Formula', word: 'formula', label: 'Formula of a molecule', hint: 'C2H6O or SO4 2-', ask: (pubchem, q) => pubchem.fromFormula(q),
    text: 'Type a formula: <b>C2H6O</b>, <b>NH4+</b>, <b>SO4 2-</b>. Many molecules can share one: the best known opens.' },
};

const sheets = {
  menu() {
    const empty = !state.mol.atoms.length;
    openSheet('Vesper', `<div class="list">
      ${item('new', 'plus', 'Start again', 'clears the table: undo brings it back')}
      ${item('examples', 'book', 'Examples', 'shapes, functional groups, stereochemistry, biomolecules')}
      ${item('find', 'search', 'Find a molecule', 'by name, SMILES or formula, in PubChem')}
      ${item('file', 'file', 'Open a file', 'MOL or SDF')}
      ${item('saved', 'save', 'My molecules', 'kept on this device')}
      </div><h3>This molecule</h3><div class="list">
      ${empty ? '<p>Nothing on the table yet.</p>' : `${item('link', 'link', 'Copy a link to it', 'anyone who opens the link sees this molecule')}
      ${item('mirror', 'mirror', 'Make mirror image', 'reflects it in 3D: R and S centres swap')}
      ${item('png', 'image', 'Save a picture')}
      ${item('svg', 'hexagon', 'Save 2D SVG', 'the skeletal formula, sharp at any size')}
      ${item('stl', 'cube', 'Save 3D STL', `for a 3D printer, drawn as now (${STYLES.find(([v]) => v === settings.style)[1].toLowerCase()}), ${MM} mm to an ångström`)}
      ${item('mol', 'down', 'Save as a MOL file', 'opens in Avogadro, ChemDraw, PyMOL and others')}
      ${item('xyz', 'down', 'Save as an XYZ file', 'coordinates for a calculation')}`}
      </div><h3>Building</h3><div class="list">
      ${toggle('autoH', 'Hydrogens look after themselves', settings.autoH, 'off: add and erase them by hand, for radicals and unusual valences')}
      ${mayConnect ? item('connect', 'agent', 'Connect an AI agent', 'Claude Code, Codex and others can work here') : ''}
      ${item('help', 'info', 'About and help')}
      </div>`, async (act, b) => {
      if (act === 'new') { closeSheet(); startAgain(); }
      else if (act === 'examples') sheets.examples();
      else if (act === 'find') sheets.find();
      else if (act === 'file') { closeSheet(); $('#file').click(); }
      else if (act === 'saved') sheets.saved();
      else if (act === 'connect') sheets.connect();
      else if (act === 'help') sheets.help();
      else if (act === 'autoH') { saveSetting('autoH', !settings.autoH); b.setAttribute('aria-checked', settings.autoH); }
      else if (act === 'mol') { download(fileName() + '.mol', writeMol(state.mol, state.name || formulaText(state.mol)), 'chemical/x-mdl-molfile'); closeSheet(); }
      else if (act === 'xyz') { download(fileName() + '.xyz', writeXyz(state.mol, state.name || formulaText(state.mol)), 'chemical/x-xyz'); closeSheet(); }
      else if (act === 'mirror') { closeSheet(); mirror(); }
      else if (act === 'png') { closeSheet(); savePicture(); }
      else if (act === 'svg') { closeSheet(); saveFormula(); }
      else if (act === 'stl') { closeSheet(); saveSolid(); }
      else if (act === 'link') {
        const url = linkTo(state.mol);
        closeSheet();
        try { await navigator.clipboard.writeText(url); toast('Link copied'); } catch (e) { openSheet('A link to this molecule', `<p>Copy this link:</p><div class="field"><input readonly value="${esc(url)}" onfocus="this.select()"></div>`, null); }
      }
    });
  },

  look() {
    const body = () => `<h3>Style</h3>${seg('style', STYLES, settings.style)}
      <h3>Element symbols</h3>${seg('labels', [['none', 'None'], ['hetero', 'Not C or H'], ['all', 'All']], settings.labels)}
      <h3>Show</h3><div class="list">
      ${toggle('pairs', 'Lone pairs', settings.pairs, 'the electron pairs that are not in bonds')}
      ${toggle('polarity', 'Polarity and dipole', settings.polarity, 'δ+ and δ− on atoms, an arrow from the positive side to the negative')}
      ${toggle('surface', 'Electrostatic surface', settings.surface, 'a see-through skin around the molecule: red negative, blue positive')}
      ${toggle('hbonds', 'Hydrogen bonds', settings.hbonds, `dashed lines from an H on N, O or F to another N, O or F close by${settings.hbonds && state.mol.atoms.length && !hydrogenBonds(state.mol).length ? '. <b>This shape has none</b>' : ''}`)}
      ${toggle('symmetry', 'Symmetry', settings.symmetry, `mirror planes, rotation axes and the centre of inversion${settings.symmetry && state.mol.atoms.length ? `. <b>${symmetry(state.mol).name === 'C1' ? 'This shape has none' : `This shape is ${groupHtml(symmetry(state.mol))}`}</b>` : ''}`)}
      ${toggle('stereo', 'R, S, E and Z', settings.stereo, 'labels at stereocentres and double bonds')}
      ${toggle('hydrogens', 'Hydrogens on carbon', settings.hydrogens)}
      </div>
      <h3>Light or dark</h3>${seg('theme', [['auto', 'As the device'], ['light', 'Light'], ['dark', 'Dark']], settings.theme)}`;
    openSheet('How it is drawn', body(), (act, b) => {
      if (b.dataset.value) saveSetting(act, b.dataset.value); else saveSetting(act, !settings[act]);
      redrawSheet(body());
    });
  },

  table() {
    let cells = '';
    for (let z = 1; z <= 118; z++) {
      const [row, col] = tableCell(z);
      cells += `<button data-act="el" data-z="${z}" class="${z === state.element && !state.group ? 'on' : ''}" style="grid-row:${row + (row > 7 ? 2 : 1)};grid-column:${col + 1};--c:#${EL[z].hex}" title="${EL[z].name}">${EL[z].sym}</button>`;
    }
    openSheet('The elements', `<div class="ptable-wrap"><div class="ptable">${cells}<span style="grid-row:8;grid-column:1;height:8px"></span></div></div>
      <p class="note">Main-group elements get their hydrogens and lone pairs by the octet rule (expanded from the third period on). Metals are placed as bare atoms: bond them by dragging from one atom to another.</p>`, (act, b) => {
      state.element = +b.dataset.z; state.group = null;
      closeSheet(); refresh();
    });
    // on a narrow screen the table is wider than the panel: start where the picked element is
    const on = $('.ptable .on') || $('.ptable [data-z="6"]'), wrap = $('.ptable-wrap');
    wrap.scrollLeft = on.offsetLeft - wrap.clientWidth / 2 + on.offsetWidth / 2;
  },

  async groups() {
    const lib = await loadLibrary();
    openSheet('Groups', `<p>Pick a group, then tap the hydrogen it should replace.</p><div class="tiles">
      <button class="tile" data-act="none"><b>Single atoms</b><small>back to the elements</small></button>
      ${lib.GROUPS.map((g, i) => `<button class="tile" data-act="group" data-i="${i}"><b>${esc(g.name)}</b><small>${esc(g.text)}</small></button>`).join('')}</div>`, (act, b) => {
      if (act === 'none') state.group = null;
      else { const g = lib.GROUPS[+b.dataset.i]; state.group = { name: g.name, mol: Molecule.fromJSON(g.data), at: g.at, leave: g.leave }; }
      closeSheet(); setTool('build');
    });
  },

  async examples() {
    const lib = await loadLibrary();
    openSheet('Examples', `<form class="field filter"><input type="search" name="q" autocomplete="off" autocapitalize="off" spellcheck="false" placeholder="Find an example by name" aria-label="Find an example by name" enterkeyhint="search"></form>
      <p id="filter-status" role="status"></p><button class="btn" data-act="find" hidden>Look for it in PubChem</button>
      ${lib.EXAMPLES.map((s, si) => `<section><h3>${esc(s.title)}</h3><div class="tiles">${s.items.map((m, mi) => `<button class="tile" data-act="open" data-s="${si}" data-m="${mi}"><b>${esc(m.name)}</b><small>${esc(m.note)}</small></button>`).join('')}</div></section>`).join('')}`, (act, b) => {
      if (act === 'find') return sheets.find(field.value.trim());
      if (act === 'submit') {                           // Enter opens the only one left, or goes on to the first of them
        const left = tiles.filter((t) => !t.hidden);
        if (left.length !== 1) return (left[0] || other).focus();
        b = left[0];
      }
      const m = lib.EXAMPLES[+b.dataset.s].items[+b.dataset.m];
      closeSheet();
      openExample(m);
    });
    const body = $('#sheet-body'), field = $('input', body), other = $('[data-act=find]', body), tiles = [...body.querySelectorAll('.tile')];
    field.addEventListener('input', () => {
      const words = field.value.toLowerCase().split(/\s+/).filter(Boolean);
      for (const t of tiles) { const name = $('b', t).textContent.toLowerCase(); t.hidden = !words.every((w) => name.includes(w)); }
      for (const s of body.querySelectorAll('section')) s.hidden = !$('.tile:not([hidden])', s);
      const n = tiles.filter((t) => !t.hidden).length;
      $('#filter-status').textContent = !words.length ? '' : n ? `${n} example${n > 1 ? 's' : ''}` : 'No example has that name.';
      other.hidden = n > 0;
      body.scrollTop = 0;
    });
    // with a mouse one can type at once; on a phone the keyboard would cover the list
    if (!matchMedia('(pointer: coarse)').matches) field.focus({ preventScroll: true });
  },

  /** The molecules of a file that holds several. `file`: its name. */
  records(list, file) {
    const title = bare(file);
    const MOST = 100;                                   // a file may hold thousands: each one shown has to be read
    const called = (r, i) => r.name || `Molecule ${i + 1}`;
    const drawn = [];                                   // the rows read so far: a search shows many of them again
    const row = (i) => drawn[i] || (drawn[i] = read(i));
    const read = (i) => {
      const r = list[i];
      let note, bad = false;
      try {
        const { mol, flat } = parseMol(r.text, r.before);
        note = formulaText(mol, flat ? missingHydrogens(mol) : 0);      // opening a drawing puts them in
      } catch (e) { note = e.message; bad = true; }
      return `<button class="item" data-act="open" data-i="${i}"${bad ? ' disabled' : ''}>${icon('atom')}<span>${esc(called(r, i))}<small>${i + 1} · ${esc(note)}</small></span></button>`;
    };
    const many = list.length > 10;
    openSheet('Choose a molecule', `${many ? '<form class="field filter"><input type="search" name="q" autocomplete="off" autocapitalize="off" spellcheck="false" placeholder="Find by name or number" aria-label="Find a molecule by name or number" enterkeyhint="search"></form>' : ''}
      <div class="list">${item('keep', 'save', 'Save all to My molecules', 'kept on this device')}</div><p id="keep-status" role="status"></p>
      <p id="filter-status" role="status"></p><div class="list" id="records"></div>`, async (act, b) => {
      if (act === 'keep') {
        if (keeping) return;
        keeping = true;
        const status = $('#keep-status');
        const said = await keepRecords(list, title, (n) => { status.textContent = `Saving: ${n} of ${list.length}…`; });
        keeping = false;
        status.textContent = said;
        // the panel may have been closed meanwhile, and another opened, which would cover a toast
        if (savedSheet) savedSheet(said);
        else if ($('#sheet').hidden) toast(said, 5000);
        else if (!status.isConnected) later = said;
        return;
      }
      if (act === 'submit') {                           // as in Examples: Enter opens the only one left
        b = $('button:not(:disabled)', rows);
        if (found.length !== 1 || !b) return b?.focus();
      }
      const i = +b.dataset.i;
      closeSheet();
      try { openRecord(list[i], `${title} ${i + 1}`); } catch (e) { toast(e.message, 4000); }
    });
    const body = $('#sheet-body'), field = $('input', body), rows = $('#records', body);
    let found = [], keeping = false;
    const show = () => {
      const words = field ? field.value.toLowerCase().split(/\s+/).filter(Boolean) : [];
      found = [...list.keys()].filter((i) => { const name = called(list[i], i).toLowerCase(); return words.every((w) => name.includes(w) || w === String(i + 1)); });
      const exact = found.indexOf(+words[0] - 1);        // the number itself goes first, before names that contain it
      if (words.length === 1 && exact > 0) found.unshift(...found.splice(exact, 1));
      rows.innerHTML = found.slice(0, MOST).map(row).join('');
      $('#filter-status').textContent = (!words.length ? `${file} holds ${list.length} molecules.` : found.length ? `${found.length} of ${list.length} molecules.` : 'No molecule in the file has that name or number.')
        + (found.length > MOST ? ` The first ${MOST} are shown: search for the others.` : '');
      body.scrollTop = 0;
    };
    show();
    if (!field) return;
    field.addEventListener('input', show);
    if (!matchMedia('(pointer: coarse)').matches) field.focus({ preventScroll: true });
  },

  /** Looks a molecule up in PubChem. `q`: what stands in the field from the start. */
  find(q = '') {
    let way = 'name', asked = 0;                        // asked: only the last question may open something
    openSheet('Find a molecule', `${seg('way', Object.entries(WAYS).map(([k, w]) => [k, w.title]), way)}
      <form><p id="find-text"></p>
      <div class="field"><input name="q" autocomplete="off" autocapitalize="off" autocorrect="off" spellcheck="false" value="${esc(q)}" enterkeyhint="search"><button class="btn main">Find</button></div><p id="find-status" role="status"></p></form>
      <p class="note">The answer comes from PubChem, the open database of the US National Institutes of Health. Where it has only a flat drawing, as of salts, Vesper makes the 3D shape. Metal complexes often come in loose parts, as PubChem draws them.</p>`, async (act, b) => {
      if (act === 'way') {
        way = b.dataset.value;
        asked++;
        show();
        return field.focus({ preventScroll: true });
      }
      if (act !== 'submit') return;
      const what = field.value.trim(), mine = ++asked;
      if (!what) { status.textContent = `Type a ${WAYS[way].word} first`; return; }
      status.textContent = 'Asking PubChem…';
      // the panel may have been closed meanwhile, and another opened, or something else asked for
      const wanted = () => mine === asked && field.isConnected && !$('#sheet').hidden;
      try {
        const found = await WAYS[way].ask(await import('./pubchem.js'), what);
        if (!wanted()) return;
        closeSheet();
        open(found.mol, found.name, { relax: true });
        checkHands(found.unsure);
      } catch (e) {
        if (wanted()) status.textContent = e.message;
      }
    });
    const body = $('#sheet-body'), field = $('input', body), status = $('#find-status');
    const show = () => {                                // in place: what is typed stays
      for (const b of body.querySelectorAll('[data-act=way]')) {
        b.classList.toggle('on', b.dataset.value === way);
        b.setAttribute('aria-pressed', b.dataset.value === way);
      }
      $('#find-text').innerHTML = WAYS[way].text;
      field.placeholder = WAYS[way].hint;
      field.setAttribute('aria-label', WAYS[way].label);
      status.textContent = '';
    };
    show();
    field.addEventListener('input', () => { asked++; status.textContent = ''; });      // an answer to what stood there before must not close the panel
    setTimeout(() => { if (field.isConnected) field.focus(); }, 50);
  },

  saved() {
    let list, found;                                    // what the rows are made from: what is saved may change under them
    const row = (s, i) => `<div class="item"><button class="item" style="padding:0" data-act="load" data-i="${i}">${icon('atom')}<span>${esc(s.name)}<small>${esc(s.formula)}</small></span></button><button class="x" data-act="drop" data-i="${i}" aria-label="Delete ${esc(s.name)}">${icon('bin')}</button></div>`;
    openSheet('My molecules', `<form><div class="field"><input name="name" maxlength="60" autocomplete="off" placeholder="A name for what is on the table" value="${esc(state.name)}"><button class="btn main"${state.mol.atoms.length ? '' : ' disabled'}>Save</button></div></form>
      <div class="list" id="save-file">${item('sdf', 'down', 'Save them all as an SDF file', 'opens on another device with Open a file')}</div><p id="sdf-status" role="status"></p>
      <form class="field filter" id="saved-filter"><input type="search" name="q" autocomplete="off" autocapitalize="off" autocorrect="off" spellcheck="false" placeholder="Find by name or formula" aria-label="Find a saved molecule by name or formula" enterkeyhint="search"></form>
      <p id="filter-status" role="status"></p><div class="list" id="saved"></div>`, (act, b) => {
      if (act === 'submit' && b === filter) {           // as in Examples: Enter opens the only one left
        b = $('[data-act=load]', rows);
        if (found.length !== 1) return b?.focus();
        act = 'load';
      }
      if (act === 'submit') {
        if (!state.mol.atoms.length) return;
        keep(name.value.trim());
        name.value = state.name;
        $('#sdf-status').textContent = '';
        body.focus({ preventScroll: true });            // so that a phone puts its keyboard away
        toast('Saved');
        return show();
      }
      const now = store.get('saved', []);
      if (act === 'sdf') {                              // all of them, whatever the filter shows
        const { text, left } = writeSdf(now);
        if (text) download('My molecules.sdf', text, 'chemical/x-mdl-sdfile');
        // in the panel: on a phone it covers the place of a toast
        $('#sdf-status').textContent = left.length ? `Too large or damaged, so not in the file: ${left.join(', ')}` : '';
        return;
      }
      const picked = list[+b.dataset.i], at = now.findIndex((s) => s.name === picked.name);
      if (act === 'drop') {
        const place = [...rows.children].indexOf(b.parentElement);
        if (at >= 0) now.splice(at, 1);
        store.set('saved', now);
        $('#sdf-status').textContent = '';              // it may name the one that is gone
        show();
        // on to the next one, but never to a field: on a phone that would bring the keyboard up
        const next = [...rows.querySelectorAll('[data-act=drop]')].slice(0, place + 1).pop();
        if (next) next.focus(); else body.focus({ preventScroll: true });
      } else if (act === 'load') {
        const { name, data } = now[at] || picked;
        closeSheet();
        try { open(unpack(data), name); } catch (e) { toast(e.message); }
      }
    });
    const sheet = $('#sheet'), body = $('#sheet-body'), rows = $('#saved'), filter = $('#saved-filter'), field = $('input', filter), name = $('input', body);
    // formulas are kept with small figures (H₂O, NH₄⁺) and typed with ordinary ones
    const plain = (s) => String(s).normalize('NFKC').replace(/\u2212/g, '-').toLowerCase();
    /** Draws the rows only: what is typed in the two fields stays, and so does the focus there. */
    const show = () => {
      list = store.get('saved', []);
      if (!list.length) field.value = '';               // the field goes too, and must not hide what is saved next
      const words = plain(field.value).split(/\s+/).filter(Boolean);
      // the panel keeps its height while the list gets shorter, or the field would move under one's hands
      if (!words.length) sheet.style.height = '';
      else if (!sheet.style.height) sheet.style.height = `${sheet.offsetHeight}px`;
      found = [...list.keys()].filter((i) => { const [n, f] = [list[i].name, list[i].formula].map(plain); return words.every((w) => n.includes(w) || f.includes(w)); });
      rows.innerHTML = list.length ? found.map((i) => row(list[i], i)).join('') : '<p>Nothing saved yet. Saved molecules stay in this browser on this device.</p>';
      if (!list.length && filter.contains(document.activeElement)) body.focus({ preventScroll: true });      // another tab emptied the list
      $('#save-file').hidden = filter.hidden = !list.length;
      $('#filter-status').textContent = !words.length ? '' : found.length ? `${found.length} of ${list.length} molecule${list.length > 1 ? 's' : ''}.` : 'No saved molecule has that name or formula.';
    };
    show();
    field.addEventListener('input', () => {
      show();
      const above = $('#sdf-status');                   // the field sticks to the top: from there the list starts again
      body.scrollTop = Math.min(body.scrollTop, above.offsetTop + above.offsetHeight - body.offsetTop);
    });
    savedSheet = (said) => {
      if (rows.contains(document.activeElement)) body.focus({ preventScroll: true });      // the rows move: Enter must not delete another
      show();
      $('#sdf-status').textContent = said;
    };
  },

  about() {
    const mol = state.mol;
    if (!mol.atoms.length) return sheets.menu();
    const f = formula(mol), d = perceive(mol), ff = new ForceField(mol), total = ff.energy() * KJ, parts = ff.parts;
    const share = Object.entries({ Bonds: [parts.bonds, '#5a48d6'], Angles: [parts.angles, '#e0a030'], Rotations: [parts.torsions, '#2f9e7a'], Contacts: [Math.max(0, parts.contacts), '#c9503c'] });
    const sum = share.reduce((s, [, [v]]) => s + Math.max(0, v), 0) || 1;
    const smiles = toSmiles(mol), marks = [...stereoLabels(mol).values()], at = state.at;
    const stereo = stereoDetails(mol), hands = marks.some((m) => m === 'R' || m === 'S') || stereo.kind === 'Chiral', polar = polarityWords(mol), hb = hBondCounts(mol), kinds = groupKinds(mol), sixes = ringConformations(mol);
    const sym = symmetry(mol), says = symmetryWords(sym, mol.pieces().length === 1 && !mol.atoms.reduce((s, a) => s + a.q, 0));
    let drawing;
    try { drawing = `${skeletalSvg(mol, { title: state.name || formulaText(mol), page: true })}<button class="btn" data-act="svg">${icon('down')}Save 2D SVG</button>`; } catch (e) { drawing = `<p class="note">${esc(e.message)}.</p>`; }
    const html = `<div id="skeletal">${drawing}</div>
      <dl class="facts">
      <dt>Formula</dt><dd>${f.parts.map(([s, n]) => s + (n > 1 ? `<sub>${n}</sub>` : '')).join('')}${f.charge ? `<sup>${Math.abs(f.charge) > 1 ? Math.abs(f.charge) : ''}${f.charge > 0 ? '+' : '−'}</sup>` : ''}</dd>
      <dt>Molar mass</dt><dd>${molarMass(mol).toFixed(3)} g/mol</dd>
      <dt>Atoms</dt><dd>${mol.atoms.length}, in ${mol.pieces().length === 1 ? 'one piece' : mol.pieces().length + ' pieces'}</dd>
      <dt>Rings</dt><dd>${d.rings.length ? `${d.rings.length}${d.rings.some((r) => r.aromatic) ? `, ${d.rings.filter((r) => r.aromatic).length} aromatic` : ''}` : 'none'}</dd>
      <dt>Functional groups</dt><dd id="groups">${kinds.length ? `<span class="chips">${groupChips(kinds)}</span><small>Tap one to see where it is</small>` : 'none'}</dd>
      <dt>Stereo</dt><dd>${marks.length ? marks.join(', ') : 'no labelled centres or double bonds'}</dd>
      <dt>Polarity</dt><dd id="polarity">${polar.title}<small>${polar.why}</small></dd>
      <dt>Symmetry</dt><dd id="symmetry">${groupHtml(sym)}<small>${says.is}${says.so ? ` ${says.so}` : ''}${mol.pieces().length > 1 ? ' This is for all the pieces together.' : ''}</small>${sym.kinds.length ? `<span class="chips">${kindChips(sym)}</span><small>Tap one to see it. The symmetry is that of this shape: turning a bond can change it.</small>` : ''}</dd>
      <dt>Hydrogen bonding</dt><dd id="hbonds">${plural(hb.donors, 'donor')}, ${plural(hb.acceptors, 'acceptor')}<small>${hb.bonds ? `<b>${plural(hb.bonds, 'hydrogen bond')}</b> in this shape` : 'No hydrogen bond in this shape'}. Donors are H on N, O or F; acceptors are N, O and F with a free lone pair.</small></dd>
      <dt>SMILES</dt><dd><span id="smiles">${esc(smiles)}</span></dd>
      </dl>
      <div class="row" style="display:flex;flex-wrap:wrap;gap:8px;margin:10px 4px"><button class="btn main" data-act="name">Name it with PubChem</button><button class="btn" data-act="copy">Copy SMILES</button>${hands ? '<button class="btn" data-act="mirror">Make mirror image</button>' : ''}</div>
      <p id="name-status" role="status"></p>
      ${stereo.sites.length || stereo.open || stereo.kind !== 'Achiral' ? `<h3>Stereochemistry</h3>
      <div id="stereo">${stereoPart(stereo)}</div>` : ''}
      ${sixes.length ? `<h3>Ring conformations</h3>
      <div id="rings">${ringPart(sixes)}</div>` : ''}
      <h3>Acid–base and pH</h3>
      <div id="acid">${acidPart(mol)}</div>
      <h3>Infrared spectrum</h3>
      <div id="ir">${irPart(mol)}</div>
      <h3>NMR spectrum</h3>
      <div id="nmr">${nmrPart(mol)}</div>
      <h3>Mass spectrum</h3>
      <div id="ms">${msPart(mol)}</div>
      <h3>UV–Vis spectrum</h3>
      <div id="uv">${uvPart(mol)}</div>
      <h3>Drug-likeness &amp; properties</h3>
      <div id="drug">${drugPart(mol)}</div>
      <h3>Strain in the model</h3>
      <dl class="facts"><dt>Energy</dt><dd>${total.toFixed(1)} kJ/mol</dd></dl>
      <div class="bar">${share.map(([, [v, c]]) => `<i style="width:${Math.max(0, v) / sum * 100}%;background:${c}"></i>`).join('')}</div>
      <div class="legend">${share.map(([k, [v, c]]) => `<span><i style="background:${c}"></i>${k} ${(v * KJ).toFixed(1)}</span>`).join('')}</div>
      <p class="note">From Vesper's own small force field (springs for bonds and angles, a term for each rotation, contacts between atoms; no charges). Good for comparing shapes of the same molecule, such as conformers. Not a quantum calculation.</p>`;
    panelAt = at;
    openSheet(state.name || 'This molecule', html, async (act, b, e) => {
      if (['mirror', 'group', 'element', 'svg', 'band', 'ir-svg', 'sample', 'signal', 'nmr-svg', 'nucleus', 'peak', 'ms-svg', 'ms-view', 'uv', 'uv-svg', 'drug', 'drug-svg', 'stereo', 'stereo-svg', 'ring', 'ring-flip', 'ring-svg', 'site', 'ph-apply', 'ph-set', 'ph-at', 'ph-chart'].includes(act) && at !== state.at) return sheets.about();        // Ctrl+Z has brought up another one behind the panel
      if (act === 'mirror') { closeSheet(); mirror(); }
      if (act === 'svg') saveFormula();
      if (act === 'group') { closeSheet(); showGroups(b.dataset.group); }
      if (act === 'element') { closeSheet(); showElement(b.dataset.element); }
      if (act === 'band') { closeSheet(); showBand(b.dataset.key); }
      if (act === 'ir-svg') saveIr();
      if (act === 'sample') {
        wantDilute = b.dataset.value === 'dilute';
        $('#ir').innerHTML = irPart(mol);
        $(`#ir [data-value=${b.dataset.value}]`).focus({ preventScroll: true });
        refresh(); redraw();                          // the card behind the panel may show the spectrum too
      }
      if (act === 'signal') { closeSheet(); showSignal(b.dataset.key); }
      if (act === 'nmr-svg') saveNmr();
      if (act === 'nucleus') {
        nucleus = b.dataset.value;
        if (openGroups()?.nmr) { if (nmrNone(mol, nucleus)) state.groups = null; else state.groups.on = null; }
        $('#nmr').innerHTML = nmrPart(mol);
        $(`#nmr [data-value=${nucleus}]`).focus({ preventScroll: true });
        refresh(); redraw();                          // the card behind the panel may show the other spectrum
      }
      if (act === 'peak') { closeSheet(); showPeak(b.dataset.key); }
      if (act === 'ms-svg') saveMs();
      if (act === 'ms-view') {
        wantIon = b.dataset.value === 'ion';
        if (wantIon && litPeak()?.off === null) state.groups.on = null;      // a fragment is not in that chart
        $('#ms').innerHTML = msPart(mol);
        $(`#ms [data-value=${b.dataset.value}]`).focus({ preventScroll: true });
        refresh(); redraw();                          // the card behind the panel may show the spectrum too
      }
      if (act === 'uv') { closeSheet(); showUv(b.dataset.key); }
      if (act === 'uv-svg') saveUv();
      if (act === 'drug') { closeSheet(); showDrug(b.dataset.key); }
      if (act === 'drug-svg') saveDrug();
      if (act === 'stereo') { closeSheet(); showStereo(b.dataset.key); }
      if (act === 'stereo-svg') saveStereo(litStereo() || stereoSites(mol)[0]);
      if (act === 'ring') { closeSheet(); showRing(b.dataset.key); }
      if (act === 'ring-flip') { closeSheet(); flipLit(b.dataset.key); }
      if (act === 'ring-svg') saveRing(b.dataset.key);      // the ring the panel shows, also after undo and redo behind it
      if (act === 'site') { closeSheet(); showAcid(b.dataset.site); }
      if (act === 'ph-apply') { closeSheet(); usePh(); }
      if (act === 'ph-chart') {
        phForms = b.dataset.value === 'forms';
        $('#acid').innerHTML = acidPart(mol);
        $(`#acid [data-act=ph-chart][data-value=${b.dataset.value}]`).focus({ preventScroll: true });
        renewAcid();
      }
      acidAct(act, b, e);
      if (act === 'copy') { try { await navigator.clipboard.writeText(smiles); toast('SMILES copied'); } catch (e) { toast('Select the SMILES above and copy it'); } }
      if (act === 'name') {
        const status = $('#name-status');
        status.textContent = 'Asking PubChem…';
        try {
          const { identify } = await import('./pubchem.js');
          const found = await identify(smiles);
          if (toSmiles(state.mol) !== smiles) return;      // another molecule has come up meanwhile
          if (!found) status.textContent = 'PubChem does not have this structure. It may still be a real compound, or one nobody has made.';
          else {
            status.innerHTML = `<b>${esc(found.name)}</b>${found.iupac ? `<br>IUPAC name: ${esc(found.iupac)}` : ''}<br><a href="https://pubchem.ncbi.nlm.nih.gov/compound/${found.cid}" target="_blank" rel="noopener">Its page on PubChem</a>`;
            state.name = found.name; remember(); refresh();
            if (status.isConnected) $('#sheet-title').textContent = found.name;
          }
        } catch (e) { status.textContent = e.message; }
      }
    });
  },

  async connect() {
    let bridge;
    try { bridge = await loadBridge(); } catch (e) { closeSheet(); toast('Vesper needs a connection to the net for this'); return; }
    let copied = '', failed = '';           // the button that copied last, or the text that could not be copied
    const body = () => {
      const b = bridge.state, off = b.status === 'off';
      const code = (act, text) => `<div class="code"><pre>${esc(text)}</pre><button class="btn" data-act="${act}">${copied === act ? 'Copied' : 'Copy'}</button></div>`;
      return `<p>Ask Claude Code, Codex, ChatGPT or another AI agent for a molecule, and it comes up here. You see every step, and Undo takes back what it does to the molecule.</p>
        <p class="agent-status ${b.status}" role="status"><i></i><span>${esc(agentStatus(b))}</span></p>
        <ol class="steps">
        <li><b>Copy the address of this page.</b> ${off ? 'Copying also connects it. ' : ''}Keep the page open while you work.<br><button class="btn main" data-act="copy-message">${copied === 'copy-message' ? 'Copied' : 'Copy for your agent'}</button>${failed ? `<p>The browser would not copy. Select this text and copy it:</p><div class="code"><pre>${esc(failed)}</pre></div>` : ''}</li>
        <li><b>Paste it into your agent's chat.</b> An agent that can add an MCP server does so by itself. In a chat app it tells you where the address goes.</li>
        <li><b>Ask for a molecule:</b> “show me caffeine”, “swap that methyl for a phenyl”.</li></ol>
        <h3>Or add it yourself</h3>
        <p>Claude Code, in a terminal. Then start a new session:</p>${code('copy-claude', agentCommand.claude(b))}
        <p>Codex:</p>${code('copy-codex', agentCommand.codex(b))}
        <p>The address only, for a custom connector in Claude or ChatGPT:</p>${code('copy-address', b.address)}
        <div class="row"><button class="btn${off ? ' main' : ''}" data-act="toggle">${off ? 'Connect' : 'Disconnect'}</button><button class="btn" data-act="renew">${copied === 'renew' ? 'This is the new address' : 'New address'}</button></div>
        <p class="note">On a phone Vesper has to stay on the screen: a phone stops pages in the background, and this one connects again when you come back. Whoever has the address can see and change the molecule and My molecules while this page is connected, so treat it like a password. New address makes the old one useless. What the agent asks and gets passes through vibedit.app, which keeps none of it. Names and SMILES it looks up go to PubChem.</p>`;
    };
    let shown = body();
    openSheet('Connect an AI agent', shown, async (act) => {
      const b = bridge.state;
      if (act === 'toggle') { if (b.status === 'off') bridge.connect(); else bridge.disconnect(); return; }
      if (act === 'renew') { copied = act; failed = ''; bridge.renew(); return; }
      const text = { 'copy-message': agentCommand.message, 'copy-claude': agentCommand.claude, 'copy-codex': agentCommand.codex, 'copy-address': (x) => x.address }[act](b);
      if (b.status === 'off') bridge.connect();
      try {
        await navigator.clipboard.writeText(text);
        copied = act; failed = '';
      } catch (e) { copied = ''; failed = text; }
      if (connecting) connecting();
    });
    connecting = () => {
      const now = body();
      if (now === shown) return;                                            // a text being selected stays selected
      redrawSheet(shown = now);
    };
  },

  help() {
    openSheet('About Vesper', `<p><b>Vesper is a molecular model kit.</b> You build by hand, and it keeps the chemistry straight: hydrogens fill open valences, new atoms go where VSEPR puts them, and a small force field settles the shape.</p>
      <h3>Building</h3>
      <p><b>Tap a hydrogen</b> (or any atom) to turn it into the element you picked. <b>Tap a bond</b> to step through single, double, triple. <b>Drag from an atom</b> onto another to bond them (that is how rings close), or outwards to add an atom; this is also how sulfur gets to six fluorines. <b>Groups</b> puts a whole phenyl, carboxyl or nitro group in place of a hydrogen.</p>
      <h3>Looking</h3>
      <p>One finger on the background turns the molecule, two fingers zoom, slide and roll it. With a mouse: drag, wheel, and right-drag to slide. The eye button changes the style and shows <b>lone pairs</b>, <b>R/S, E/Z</b> labels and <b>polarity</b>: δ+ and δ− on the atoms and an arrow for the dipole, whose crossed end is the positive one. The <b>electrostatic surface</b> there is red where the molecule is negative and blue where it is positive. <b>Hydrogen bonds</b> are dashed lines, within a molecule or between two: the examples have some. <b>Symmetry</b> draws the mirror planes, the rotation axes and the centre of inversion.</p>
      <h3>Learning from it</h3>
      <p><b>Measure</b>: tap one atom for its hybridisation, shape (AXE notation) and formal charge; two, three or four atoms for a distance, angle or dihedral. <b>Twist</b>: tap a bond to see the energy of a full turn around it, and drag to the conformer you want: staggered and eclipsed ethane, anti and gauche butane. The <b>Newman projection</b> beside it turns with the bond. <b>Move</b>: pull an atom and feel a ring resist. Tap the formula for the <b>2D skeletal formula</b>, the molar mass, <b>functional groups</b> (tap one to light it up in the molecule), polarity, the point group (tap an axis or a plane to see it), <b>stereochemistry</b> (why each centre is R or S and each double bond E or Z, with the molecule turned so that priority 4 points away), estimated infrared, NMR, mass and UV–Vis spectra with the colour, hydrogen bond donors and acceptors, SMILES and the name from PubChem.</p>
      <h3>With an AI agent</h3>
      <p>Claude Code, Codex, ChatGPT and other AI agents can work in Vesper: ask for a molecule and it comes up here. ${mayConnect ? 'Choose <b>Connect an AI agent</b> in the menu. ' : ''}<a href="https://github.com/h0bb3/vesper#let-an-ai-agent-drive-it" target="_blank" rel="noopener">What an agent can do</a>.</p>
      <h3>What it is not</h3>
      <p>The shapes come from rules and a simple force field, not from quantum chemistry. Bond lengths are usually within a few hundredths of an ångström and conformer energies within a few kJ/mol for ordinary organic molecules; hydrogen bonds and charges between atoms are not in the model. The dashed lines of hydrogen bonds are read from the shape alone (H to N, O or F at most 2.6 Å, the two ends at most 3.5 Å apart, at least 120° at the H): nothing pulls the atoms together, so they come out up to half an ångström longer than real ones, and a shape held by them has to be found by hand. The dipole is added up from electronegativities, formal charges, lone pairs shared with π bonds and the shape: it shows whether and which way a molecule is polar, not how strongly, and with many polar groups the direction is rough too. The electrostatic surface is made from the same charges: read it for where a molecule is negative and positive, not for how much. Other lone pairs are not counted. R and S use the first CIP rule only, which covers nearly every textbook case; where it does not decide, no label is shown. The point group is told from where the atoms lie, with some room for shapes that are not exact: an atom may be 0.06 Å off.</p>
      <h3>Privacy and source</h3>
      <p>Your molecules stay in your browser. Only when you ask for a name or look a molecule up is that sent to <a href="https://pubchem.ncbi.nlm.nih.gov/" target="_blank" rel="noopener">PubChem</a>. An AI agent you connect sees the molecule and My molecules, may look things up in PubChem, and is reached through vibedit.app, which keeps nothing. Visits are counted without cookies (GoatCounter). Vesper is free and open source (MIT): <a href="https://github.com/h0bb3/vesper" target="_blank" rel="noopener">github.com/h0bb3/vesper</a>. Element data and example structures are from PubChem.</p>
      <p class="note">Shortcuts on a keyboard: <kbd>Ctrl</kbd>+<kbd>Z</kbd> undo, <kbd>Ctrl</kbd>+<kbd>Shift</kbd>+<kbd>Z</kbd> redo, <kbd>Esc</kbd> close or deselect. A MOL or SDF file can also be dropped on the page.</p>`, null);
  },
};

// ---- an AI agent at work here

/** On this computer the page is served by tools/mcp_server.py or a test, and the relay takes the public page only. */
const mayConnect = !/^(localhost|127\.0\.0\.1)$/.test(location.hostname) || new URLSearchParams(location.search).has('bridge');

const agentCommand = {
  claude: (b) => `claude mcp add --transport http --scope user vesper ${b.address}`,
  codex: (b) => `codex mcp add vesper --url ${b.address}`,
  message: (b) => `Connect to my Vesper page (a 3D molecular model kit open in my browser), so that you can bring up and build molecules in it while I watch. It is a remote MCP server: Streamable HTTP, no sign-in, at

${b.address}

If you can add an MCP server yourself (a command such as "mcp add", or your MCP settings), add it under the name "vesper" and use its tools. If they come only with a new session, tell me to start one. If you cannot add it, tell me in a few words where to add it as a custom connector in the app I am using you in. It works while that page is open and connected.`,
};

function agentStatus(b) {
  const clock = (d) => d.toLocaleTimeString([], { hour: '2-digit', minute: '2-digit' });
  if (b.status === 'connecting') return 'Connecting…';
  if (b.status !== 'on') return b.note || 'Not connected.';
  if (b.last) return `Connected. Last command: ${b.last.name}${b.last.ok ? '' : ' (refused)'} at ${clock(b.last.at)} (${b.calls} so far).`;
  return b.seen ? `Connected. An agent looked in at ${clock(b.seen)}.` : 'Connected. Waiting for an agent.';
}

function showAgent(b) {
  for (const button of document.querySelectorAll('.agent')) {
    for (const s of ['off', 'on', 'connecting', 'retrying']) button.classList.toggle(s, b.status === s);
    button.classList.toggle('busy', b.busy > 0);
    const word = $('span', button);
    if (word) word.textContent = b.busy ? 'Agent at work' : b.status === 'on' ? 'Connected' : 'Connect';
  }
  if (connecting) connecting();
}

let agent = null, bridgeComing = null;
/** Does the commands of an agent, wherever they come from. */
async function loadAgent() {
  const [{ createAgent, listen }, tools] = await Promise.all([import('./agent.js'), fetch(new URL('./agent-tools.json', import.meta.url)).then((r) => r.json())]);
  agent = agent || createAgent({
    state, settings, camera, store, commit, travel, open, openExample, openRecord, keep, closeSheet, saveSetting, setTool, refresh, redraw,
    remember, chooseTwist, setPh, usePh, flip, twistTo, settleHeld, goToLowest, lookAlong, flyTo, bestView, fitDistance, bounds, frame, picture, linkTo, loadLibrary, toast,
    arranging: () => layoutTimer !== 0,
  }, tools);
  return { run: agent, tools, listen };
}

/** The connection to agents elsewhere (bridge.js). */
function loadBridge() {
  bridgeComing = bridgeComing || Promise.all([import('./bridge.js'), loadAgent()])
    .then(([{ createBridge }, { run, tools }]) => createBridge({ run, tools, store, onChange: showAgent }));
  bridgeComing.catch(() => { bridgeComing = null; });
  return bridgeComing;
}

/** What is on the screen, without the bars, as a canvas. */
function picture() {
  draw();
  const out = document.createElement('canvas');
  out.width = glCanvas.width; out.height = glCanvas.height;
  const c = out.getContext('2d');
  c.drawImage(glCanvas, 0, 0);
  c.drawImage(overCanvas, 0, 0);
  return out;
}

function savePicture() {
  picture().toBlob((blob) => download(fileName() + '.png', blob), 'image/png');
}

/** Opens a file the user chose or dropped: its molecule, or the choice when it holds several. */
async function openFile(file) {
  const mine = ++filesAsked;
  $('#toast').classList.remove('on');                 // what was wrong with the file before
  let text;
  try { text = await file.text(); } catch (e) { text = null; }      // a folder, or a file that is gone
  if (mine !== filesAsked) return;
  try {
    if (text == null) throw new Error('That could not be read as a file');
    const list = records(text);
    if (list.length > 1) { sheets.records(list, file.name); return; }
    closeSheet();
    openRecord(list[0] || { text }, bare(file.name));
  } catch (err) {
    closeSheet();                                     // it would cover the words
    toast(err.message, 4000);
  }
}

$('#file').addEventListener('change', (e) => {
  const file = e.target.files[0];
  e.target.value = '';
  if (file) openFile(file);
});

// ---- a file dropped on the page. Without this the browser would show the file itself, in a new tab or in place of Vesper.

let dropTimer = 0;
function showDrop(on) {
  clearTimeout(dropTimer);
  $('#drop').hidden = !on;
  // dragover comes several times a second for as long as a file is held over the page. When it stops the file is
  // gone, also where the browser forgot to say so.
  if (on) dropTimer = setTimeout(showDrop, 1500, false);
}
const holdsFiles = (e) => !!e.dataTransfer && [...e.dataTransfer.types].includes('Files');
for (const type of ['dragenter', 'dragover']) {
  window.addEventListener(type, (e) => {
    if (!holdsFiles(e)) return;
    e.preventDefault();
    e.dataTransfer.dropEffect = 'copy';
    showDrop(true);
  });
}
window.addEventListener('dragleave', (e) => { if (!e.relatedTarget) showDrop(false); });      // else only on to another element
window.addEventListener('drop', (e) => {
  showDrop(false);
  if (!holdsFiles(e)) return;
  e.preventDefault();
  const files = e.dataTransfer.files;
  if (files.length === 1) { openFile(files[0]); return; }
  filesAsked++;
  closeSheet();
  toast(files.length ? 'Drop one file at a time' : 'That could not be read as a file', 4000);
});
window.addEventListener('blur', () => showDrop(false));
window.addEventListener('keydown', (e) => { if (e.key === 'Escape') showDrop(false); }, true);

for (const b of document.querySelectorAll('#tools button')) b.querySelector('i').innerHTML = icon(b.dataset.tool);
for (const id of ['undo', 'redo', 'menu', 'tidy', 'fit', 'look']) $('#' + id).innerHTML = icon(id);
$('#sheet-close').innerHTML = icon('close');
$('#side .agent').innerHTML = icon('agent') + '<i></i>';

// ---- starting

function start() {
  applyTheme();
  layout();
  const link = /[#&]m=([\w-]+)/.exec(location.hash);
  const kept = store.get('current', null);
  let opened = false;
  if (link) {
    try { open(unpack(link[1]), ''); opened = true; } catch (e) { toast('That link could not be read'); }
    history.replaceState(null, '', location.pathname + location.search);
  }
  if (!opened && kept && kept.m && kept.m.a.length) {
    try { open(Molecule.fromJSON(kept.m), kept.name); opened = true; } catch (e) { /* start fresh */ }
  }
  if (!opened) {
    const m = new Molecule();
    build.place(m, 6, [0, 0, 0]);
    build.settle(m);
    open(m, '');
    state.welcome = !store.get('seen', false);
  }
  state.history = [snapshot()];
  state.at = 0;
  state.fly = null;
  bounds();
  camera.target = state.centre.slice();
  refresh();
  requestAnimationFrame(() => {
    layout();
    camera.q = bestView();
    camera.dist = fitDistance();
    redraw();
  });
}

/** The window has another size, or the phone was turned: what filled the free part of the screen fills it still. */
function resized() {
  const before = fitDistance();
  layout();
  const k = fitDistance() / before;
  camera.dist *= k;
  if (state.fly) { state.fly.from.dist *= k; state.fly.to.dist *= k; }
  redrawIr();
}
window.addEventListener('resize', resized);
darkDevice.addEventListener('change', () => { applyTheme(); redraw(); });
new ResizeObserver(layoutSoon).observe($('#dock'));
start();

if ('serviceWorker' in navigator && location.protocol === 'https:') {
  navigator.serviceWorker.register('./sw.js').catch(() => {});
  // What this first visit loaded came in before the worker could keep a copy, so the page keeps one itself.
  // The examples and the PubChem module follow once the page is quiet: then they are there without a connection too.
  setTimeout(() => {
    const loaded = [location.href.split('#')[0], ...performance.getEntriesByType('resource').map((r) => r.name)].filter((u) => u.startsWith(location.origin));
    caches.open('vesper-1').then((c) => c.addAll([...new Set(loaded)])).catch(() => {});
    loadLibrary().catch(() => {});
    import('./pubchem.js').catch(() => {});
  }, 3000);
}

// For the tests, and for the curious in the console.
window.vesper = {
  state, settings, camera, scene, build, perceive, formulaText, toSmiles, pack, unpack, open, setTool, redraw, stereoLabels, pick, ready: true,
  /** Nothing is moving and nothing is about to. */
  idle: () => !state.relax && !state.fly && state.insetTo == null && !layoutTimer && !raf,
};

// Commands from an AI agent: from tools/mcp_server.py when it serves the page, else over the relay if it was connected last time.
if (location.hostname === '127.0.0.1' && new URLSearchParams(location.search).has('agent')) loadAgent().then(({ run, listen }) => listen(run));
if (!mayConnect) for (const b of document.querySelectorAll('.agent')) b.hidden = true;
else if (store.get('agent.on', false)) loadBridge().then((b) => b.connect()).catch(() => {});
