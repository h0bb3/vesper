// Six-membered rings: which shape they have, what is axial and equatorial, the A-values, the flip, and the drawing.
import { test, ok, equal, near, note } from './harness.js';
import { Molecule, neighbours, other } from '../src/molecule.js';
import { fromCentre, fromDrawing, grow, settle, setBondOrder } from '../src/builder.js';
import { ForceField } from '../src/forcefield.js';
import { perceive } from '../src/chem.js';
import { EXAMPLES } from '../src/library.js';
import { parseMol } from '../src/formats.js';
import handed from './hands-data.js';
import { stereoKind, stereoLabels, corner, FLAT } from '../src/stereo.js';
import { chairWords, flipRing, groupWords, kindOf, layRing, puckering, ringConformations, ringSvg, ringView, sixRings } from '../src/rings.js';
import * as V from '../src/vec.js';

const examples = EXAMPLES.flatMap((s) => s.items);
const read = (e) => { const m = e.data ? Molecule.fromJSON(e.data) : fromCentre(...e.build); settle(m); return m; };
const example = (name) => read(examples.find((x) => x.name === name));
const kinds = (m) => ringConformations(m).map((r) => r.kind);
const words = (r) => [r.kind, groupWords(r, 'axial'), groupWords(r, 'equatorial')];
const hands = (m) => m.atoms.map((a) => { const n = a.bonds.length, v = n === 4 ? corner(neighbours(a)) : n === 3 && a.el > 14 ? corner([a, ...neighbours(a)]) : 0; return Math.abs(v) > (n === 4 ? FLAT : 0.05) ? Math.sign(v) : 0; }).join();
const labels = (m) => [...stereoLabels(m)].map(([x, t]) => (x.el ? x.i : `${x.a.i}-${x.b.i}`) + t).join();
/** A molecule from a flat drawing: [[element, x, y]…], [[a, b, order]…], and wedges [from, to, up]. An element of 0 ends as hydrogen. */
function drawn(atoms, bonds, { wedges = [], chairs = true } = {}) {
  const m = new Molecule();
  for (const [el, x, y, z = 0] of atoms) m.addAtom(el, [1.5 * x, 1.5 * y, 1.5 * z]);
  for (const [a, b, order = 1] of bonds) m.addBond(m.atoms[a], m.atoms[b], order);
  const unsure = fromDrawing(m, wedges.map(([a, b, up]) => [m.atoms[a], m.atoms[b], up]), true);
  equal(unsure.length, 0, 'every wedge is kept');
  settle(m);
  // a drawing often settles in a twist-boat: a flip makes a chair of it
  sixRings(m).forEach((_, k) => { if (chairs && kinds(m)[k].endsWith('oat')) { const was = hands(m); equal(flipRing(m, k), { ok: true }); equal([kinds(m)[k], hands(m)], ['Chair', was]); } });
  return m;
}
const hexagon = (x = 0, y = 0, el = 6) => [30, 90, 150, 210, 270, 330].map((d) => [el, x + Math.cos(d / 57.29578), y + Math.sin(d / 57.29578)]);
const round = (n = 6, from = 0) => Array.from({ length: n }, (_, k) => [from + k, from + (k + 1) % n]);
const S3 = Math.sqrt(3);
/** Decalin; both: the hydrogens at the shared bond are on the same side. */
const decalin = (cis) => drawn([...hexagon(), [6, S3 / 2 + S3 / 2, 1], [6, S3 * 1.5, 0.5], [6, S3 * 1.5, -0.5], [6, S3, -1], [1, S3 / 2, 1.3], [1, S3 / 2, -1.3]],
  [...round(), [0, 6], [6, 7], [7, 8], [8, 9], [9, 5], [0, 10], [5, 11]], { wedges: [[0, 10, true], [5, 11, cis]] });
/** Flips ring k and checks all that a flip promises; returns what the ring was and what it is. */
function flip(m, k = 0) {
  const before = ringConformations(m)[k], was = [hands(m), labels(m), m.bonds.length], z = before.z;
  equal(flipRing(m, k), { ok: true });
  const after = ringConformations(m)[k];
  equal([hands(m), labels(m), m.bonds.length], was, 'the hands stay');
  ok(after.z.reduce((s, h, j) => s + h * z[j], 0) < 0, 'the ring is turned over');
  return [before, after];
}

test('Cremer–Pople: each shape on the sphere has its name', () => {
  const make = (Q, theta, phi) => { const m = new Molecule();
    for (let j = 0; j < 6; j++) { const t = theta / 57.29578, p = phi / 57.29578;
      m.addAtom(6, [1.45 * Math.cos(j * Math.PI / 3), 1.45 * Math.sin(j * Math.PI / 3), Math.sqrt(1 / 3) * Q * Math.sin(t) * Math.cos(p + 2 * Math.PI * j / 3) + Math.sqrt(1 / 6) * Q * Math.cos(t) * (j % 2 ? -1 : 1)]); }
    return puckering(m.atoms); };
  const want = [[0, 0, 'Chair'], [180, 0, 'Chair'], [12, 77, 'Chair'], [50.8, 30, 'Half-chair'], [129.2, 210, 'Half-chair'], [54.7, 0, 'Half-chair'], [90, 0, 'Boat'], [90, 60, 'Boat'], [90, 240, 'Boat'], [90, 30, 'Twist-boat'], [90, 330, 'Twist-boat']];
  for (const [theta, phi, kind] of want) {
    const p = make(0.6, theta, phi);
    equal(kindOf(p), kind, `${theta} ${phi}`);
    near(p.Q, 0.6, 1e-6, 'Q');
    // the normal is the other way round from the z that made it, so theta and phi may come as those of the ring seen from below
    ok(Math.abs(p.theta - theta) < 0.01 || Math.abs(180 - p.theta - theta) < 0.01, `theta ${p.theta}`);
  }
  equal(kindOf(make(0.02, 40, 0)), 'Planar');
});

test('cyclohexane is a chair with six bonds of each kind, and flips', () => {
  const m = example('Cyclohexane'), [a, b] = flip(m);
  for (const r of [a, b]) {
    equal(words(r), ['Chair', '6 × H', '6 × H']);
    near(r.Q, 0.56, 0.06, 'Q');
    r.torsions.forEach((t, k) => ok(Math.abs(t) > 48 && Math.abs(t) < 62 && t * r.torsions[(k + 1) % 6] < 0, `torsion ${t}`));
    equal(chairWords(r), 'The two chairs are alike.');
  }
  for (const g of a.groups) equal(b.groups.find((x) => x.atom.i === g.atom.i).place, g.place === 'axial' ? 'equatorial' : 'axial');
  for (const g of a.groups) ok(b.groups.find((x) => x.atom.i === g.atom.i).up !== undefined);
});

test('methylcyclohexane: the methyl flips from equatorial to axial and back, and the A-value says which is lower', () => {
  const m = example('Cyclohexane');
  grow(m, m.atoms.find((a) => a.el === 6), 6);
  settle(m);
  if (groupWords(ringConformations(m)[0], 'axial').includes('CH₃')) flipRing(m, 0);
  const e = () => new ForceField(m).energy(), low = e(), [a, b] = flip(m);
  equal([words(a), words(b)], [['Chair', '6 × H', 'CH₃, 5 × H'], ['Chair', 'CH₃, 5 × H', '6 × H']]);
  near(a.chairs.gap, 1.74, 1e-9); near(b.chairs.gap, -1.74, 1e-9);
  equal([chairWords(a), chairWords(b)], ['This chair is lower by about 7.3 kJ/mol by A‑values.', 'The other chair is lower by about 7.3 kJ/mol by A‑values.']);
  ok(e() > low + 0.3, 'the force field agrees');
  flip(m);
  near(e(), low, 0.02, 'two flips lead back');
});

test('glucose, menthol and trans-1,2-dimethylcyclohexane', () => {
  let m = example('β-D-Glucose'), [a, b] = flip(m);
  equal([words(a), words(b)], [['Chair', '5 × H', 'CH₂OH, 4 × OH'], ['Chair', 'CH₂OH, 4 × OH', '5 × H']]);
  [a] = flip(example('α-D-Glucose'));
  equal(words(a), ['Chair', 'OH, 4 × H', 'CH₂OH, 3 × OH, H']);
  [a, b] = flip(example('Menthol'));
  equal([a.kind, b.kind], ['Chair', 'Chair']);
  ok(['CH₃', 'OH', 'CH(CH₃)₂'].every((t) => groupWords(a, 'equatorial').split(', ').includes(t)), groupWords(a, 'equatorial'));
  near(a.chairs.gap, 1.74 + 0.87 + 2.21, 1e-9);
  [a, b] = flip(example('trans-1,2-Dimethylcyclohexane'));
  equal([groupWords(a, 'equatorial'), groupWords(b, 'axial')], ['2 × CH₃, 4 × H', '2 × CH₃, 4 × H']);
  [a, b] = flip(example('cis-1,2-Dimethylcyclohexane'));
  equal(chairWords(a), 'By A‑values the two chairs are alike.');
});

test('aromatic rings and rings of flat atoms are not told of', () => {
  for (const name of ['Benzene', 'Naphthalene', 'Caffeine', 'Pyridine', 'Ethanol', 'Penicillin G']) equal(kinds(example(name)), [], name);
});

test('partly saturated rings: cyclohexene, 1,4-cyclohexadiene, cyclohexanone', () => {
  const ene = (...double) => { const m = example('Cyclohexane'), c = m.atoms.filter((a) => a.el === 6), r = sixRings(m)[0]; for (const k of double) setBondOrder(m, m.bondBetween(r[k], r[k + 1]), 2); settle(m); ok(c.length === 6); return m; };
  const [a, b] = flip(ene(0));
  equal([a.kind, b.kind, a.groups.filter((g) => g.place === 'in plane').length, a.chairs], ['Half-chair', 'Half-chair', 2, null]);
  const m = ene(0, 3), [r] = ringConformations(m);
  equal([r.kind, flipRing(m, 0).ok], ['Planar', false]);
  equal(new Set(r.groups.filter((g) => g.place !== 'in plane').map((g) => g.place)).size, 1);
});

test('fused rings: cis-decalin flips as a whole, trans-decalin cannot', () => {
  const cis = decalin(true), t0 = performance.now(), [a, b] = flip(cis);
  note(`cis-decalin flips in ${(performance.now() - t0).toFixed(0)} ms`);
  equal([a.kind, b.kind, kinds(cis)], ['Chair', 'Chair', ['Chair', 'Chair']]);
  const trans = decalin(false), at = JSON.stringify(trans.toJSON());
  equal(kinds(trans), ['Chair', 'Chair']);
  const r = flipRing(trans, 0);
  ok(!r.ok && r.why.includes('trans-fused'), JSON.stringify(r));
  equal(JSON.stringify(trans.toJSON()), at, 'nothing has moved');
  equal(ringConformations(trans)[0].chairs, null);
});

test('bridged rings: bicyclo[2.2.2]octane is three boats, and no ring of it flips', () => {
  const m = drawn([[6, 0, 0], [6, 0.5, 1], [6, 1.5, 1], [6, 2, 0], [6, 1.5, -0.5, 0.87], [6, 0.5, -0.5, 0.87], [6, 0.5, -0.5, -0.87], [6, 1.5, -0.5, -0.87]], [...round(), [0, 6], [6, 7], [7, 3]], { chairs: false });
  const list = ringConformations(m);
  equal(list.length, 3);
  ok(list.every((r) => r.kind === 'Boat' || r.kind === 'Twist-boat'), kinds(m).join());
  ok(list.every((r) => /bridged/.test(r.held)), list.map((r) => r.held).join());
  // the same rings, in the same order, however the bonds were made
  const back = new Molecule(); for (const a of m.atoms) back.addAtom(a.el, a.p); for (const b of [...m.bonds].reverse()) back.addBond(back.atoms[b.b.i], back.atoms[b.a.i], b.order);
  equal(ringConformations(back).map((r) => r.atoms.map((a) => a.i)), list.map((r) => r.atoms.map((a) => a.i)));
});

test('norbornane has one ring of six, a boat held by its bridge, and a longer bridge is no way round', () => {
  const m = drawn([[6, 0, 0], [6, 0.8, 0.7], [6, 1.8, 0.7], [6, 2.4, 0], [6, 1.8, -0.7], [6, 0.8, -0.7], [6, 1.2, 0, 0.8]], [...round(), [0, 6], [6, 3]], { chairs: false });
  const [r, ...more] = ringConformations(m);
  equal([more.length, r.kind], [0, 'Boat']);
  ok(/bridged/.test(r.held));
  const chain = Array.from({ length: 8 }, (_, k) => [6, Math.cos(Math.PI * k / 7) * 1.9, 0.3 + Math.sin(Math.PI * k / 7) * 1.5, 1.6]);
  const long = drawn([...[0, 60, 120, 180, 240, 300].map((d) => [6, Math.cos(d / 57.29578), Math.sin(d / 57.29578), 0]), ...chain], [...round(), [0, 6], ...Array.from({ length: 7 }, (_, k) => [6 + k, 7 + k]), [13, 3]], { chairs: false });
  ok(/bridged/.test(ringConformations(long)[0].held));
  const oxide = drawn([[6, 0, 0], [6, 0.8, 0.7], [6, 1.8, 0.7], [6, 2.4, 0], [6, 1.8, -0.7], [6, 0.8, -0.7], [6, 1.2, 0, 0.8], [8, 1.3, 1.3, 0.5]], [...round(), [0, 6], [6, 3], [1, 7], [7, 2]], { chairs: false });
  equal(sixRings(oxide).length, 1, 'norbornene oxide');
  // rings of five alone give none: bicyclo[3.3.0]octane
  equal(sixRings(drawn([[6, 0, 0.5], [6, 0, -0.5], [6, 1, -0.8], [6, 1.6, 0], [6, 1, 0.8], [6, -1, -0.8], [6, -1.6, 0], [6, -1, 0.8]], [[0, 1], [1, 2], [2, 3], [3, 4], [4, 0], [1, 5], [5, 6], [6, 7], [7, 0]])).length, 0);
});

test('a ring that perceive calls aromatic is not one of them, also with a sulfoxide in it', () => {
  const m = drawn([...hexagon(0, 0).map((a, k) => [k === 0 ? 16 : k === 3 ? 8 : 6, a[1], a[2]]), [8, 1.8, 0.9]], [[0, 1], [1, 2, 2], [2, 3], [3, 4], [4, 5, 2], [5, 0], [0, 6, 2]], { chairs: false });
  equal([perceive(m).rings[0].aromatic, sixRings(m).length], [true, 0]);
});

test('a sulfoxide in a ring fused to it keeps its hand, or the flip is refused and nothing moves', () => {
  for (const up of [true, false]) {
    const m = drawn([...hexagon(), [16, S3, 1], [6, S3 * 1.5, 0.5], [6, S3 * 1.5, -0.5], [6, S3, -1], [1, S3 / 2, 1.3], [1, S3 / 2, -1.3], [8, S3, 1.9]],
      [...round(), [0, 6], [6, 7], [7, 8], [8, 9], [9, 5], [0, 10], [5, 11], [6, 12, 2]], { wedges: [[0, 10, true], [5, 11, true], [6, 12, up]] });
    const was = [hands(m), labels(m)], at = JSON.stringify(m.toJSON());
    ok(/6[RS]/.test(was[1]), was[1]);
    for (const k of [0, 1]) {
      const x = m.clone(), r = flipRing(x, k);
      note(`${up ? 'S=O up' : 'S=O down'}, ring ${k + 1}: ${r.ok ? 'flipped' : r.why}`);
      equal([hands(x), labels(x)], was);
      if (!r.ok) equal(JSON.stringify(x.toJSON()), at);
    }
  }
});

test('phosphorus in the other ring of a cis-decalin: both rings end as chairs, from whichever ring it is flipped', () => {
  const m = drawn([...hexagon(), [6, S3, 1], [6, S3 * 1.5, 0.5], [15, S3 * 1.5, -0.5], [6, S3, -1], [1, S3 / 2, 1.3], [1, S3 / 2, -1.3], [6, S3 * 1.5 + 0.8, -1]],
    [...round(), [0, 6], [6, 7], [7, 8], [8, 9], [9, 5], [0, 10], [5, 11], [8, 12]], { wedges: [[0, 10, true], [5, 11, true]] });
  for (const k of [0, 1]) for (const twice of [false, true]) {
    const x = m.clone();
    if (twice) flipRing(x, k);
    flip(x, k);
    equal(kinds(x), ['Chair', 'Chair'], `ring ${k + 1}${twice ? ', back' : ''}`);
  }
});

test('S and P without a hand of their own never stand in the way', () => {
  for (const [to, q, ends] of [[16, 1, 2], [15, 0, 2], [15, 0, 0]]) {      // –S⁺(CH₃)₂, –P(CH₃)₂, –PH₂
    const m = example('Cyclohexane'), h = ringConformations(m)[0].groups.find((g) => g.place === 'equatorial').atom;
    grow(m, h, to);
    if (q) { for (const b of [...h.bonds]) if (other(b, h).el === 1) m.removeAtom(other(b, h)); h.q = q; for (let k = 0; k < 2; k++) { const c = m.addAtom(6, V.add(h.p, [k ? 1.6 : -1.6, 0.6, 0.8])); m.addBond(h, c); for (const d of [[1, 0, 0], [0, 1, 0], [0, 0, 1]]) m.addBond(c, m.addAtom(1, V.add(c.p, d))); } }
    else for (let k = 0; k < ends; k++) { const f = neighbours(h).find((x) => x.el === 1); grow(m, f, 6); }
    settle(m);
    equal(flipRing(m, 0), { ok: true }, `${to}, ${ends}`);
  }
  // SO₃ beside the ring, its S a little out of the plane of its O
  const m = example('Cyclohexane'), s = m.addAtom(16, [9, 0, 0.02]);
  for (const d of [0, 120, 240]) m.addBond(s, m.addAtom(8, [9 + 1.43 * Math.cos(d / 57.29578), 1.43 * Math.sin(d / 57.29578), 0]), 2);
  equal(flipRing(m, 0), { ok: true });
});

test('groups that differ by a double bond alone, and S beside an aromatic ring: the hand is kept or nothing moves', () => {
  for (const [name, text] of Object.entries(handed)) {
    const { mol: m } = parseMol(text), { kind } = stereoKind(m), was = [hands(m), labels(m), kind], at = JSON.stringify(m.toJSON()), r = flipRing(m, 0);
    note(`${name}: ${kind}, ${r.ok ? 'flipped' : r.why}`);
    const free = name.startsWith('diethyl');
    equal([free || hands(m), labels(m), stereoKind(m).kind], [free || was[0], ...was.slice(1)], name);
    if (!r.ok) equal(JSON.stringify(m.toJSON()), at);
    if (name.startsWith('diethyl')) equal(r, { ok: true });
  }
});

test('a half-chair that settles flat is not said to have flipped', () => {
  const m = example('Cyclohexane'), ring = sixRings(m)[0];
  for (const k of [0, 3]) setBondOrder(m, m.bondBetween(ring[k], ring[k + 1]), 2);
  settle(m);
  const [r] = ringConformations(m), a = r.atoms.find((x) => x.bonds.length === 4);
  for (const x of [a, ...neighbours(a).filter((y) => y.el === 1)]) x.p = V.addScaled(x.p, r.normal, 0.2);
  equal(ringConformations(m)[0].kind, 'Half-chair');
  const at = JSON.stringify(m.toJSON()), f = flipRing(m, 0);
  ok(!f.ok && /flat/.test(f.why), JSON.stringify(f));
  equal(JSON.stringify(m.toJSON()), at);
});

test('two long names on one ring are never written on each other', () => {
  let n = 0;
  for (const put of ['ester', 'isopropyl']) for (let far = 1; far < 6; far++) for (const [p, q] of [['axial', 'axial'], ['axial', 'equatorial'], ['equatorial', 'axial'], ['equatorial', 'equatorial']]) {
    const m = example('Cyclohexane'), [r] = ringConformations(m);
    const spots = [[r.atoms[0], p], [r.atoms[far], q]].map(([at, place]) => r.groups.find((g) => g.at === at && g.place === place).atom);
    for (const h of spots) { const add = (x, el) => grow(m, x, el).atom || x, c = add(h, 6); if (put === 'ester') { setBondOrder(m, m.bondBetween(c, add(c, 8)), 2); add(add(add(c, 8), 6), 6); } else { add(c, 6); add(c, 6); } }
    const { labels: list } = layRing(ringConformations(m)[0]);
    n++;
    list.forEach((a, i) => list.slice(0, i).forEach((b) => ok(a.half + b.half <= Math.abs(a.x - b.x) + 0.5 || a.tall + b.tall <= Math.abs(a.y - b.y) + 0.5, `${put} ${p} 1, ${q} ${far + 1}: ${a.group.text} on ${b.group.text}`)));
  }
  note(`${n} rings with two long groups`);
});

test('spiro rings and rings with N and O flip too', () => {
  const spiro = drawn([...hexagon(), [6, 1.9, 0.9], [6, 2.4, 0.3], [6, 1.9, -0.2], [6, 0.9, 1.4]].map((a, k) => (k === 9 ? [6, 1.6, 1.5] : a)), [...round(), [0, 8], [8, 7], [7, 6], [6, 9], [9, 0]]);
  const [a, b] = flip(spiro);
  equal([a.kind, b.kind, a.groups.filter((g) => g.ring).map((g) => g.place).sort()], ['Chair', 'Chair', ['axial', 'equatorial']]);
  const morpholine = drawn(hexagon().map((a, k) => [k === 0 ? 8 : k === 3 ? 7 : 6, a[1], a[2]]), round());
  equal(flip(morpholine).map((r) => r.kind), ['Chair', 'Chair']);
});

test('a group without an A-value is said to have none', () => {
  const m = example('Cyclohexane'), c = grow(m, m.atoms.find((a) => a.el === 6), 14);
  settle(m);
  const [r] = ringConformations(m);
  equal([r.chairs.here, r.chairs.there, r.chairs.gap, r.chairs.missing, c.ok], [null, null, null, ['SiH₃'], true], 'nor any sum of the others');
  ok(chairWords(r).includes('no A‑value for SiH₃'));
});

test('cholesterol: three rings, and trying to flip them never breaks a hand', () => {
  const m = example('Cholesterol'), list = ringConformations(m), t0 = performance.now(), out = [];
  equal(list.length, 3);
  list.forEach((_, k) => { const x = m.clone(), was = [hands(x), labels(x)], r = flipRing(x, k); out.push(`${list[k].kind}: ${r.ok ? kinds(x)[k] : r.why}`); equal([hands(x), labels(x)], was); });
  note(`cholesterol, ${(performance.now() - t0).toFixed(0)} ms: ${out.join(' | ')}`);
});

test('every example: rings flip with their hands or say why not, and nothing in a drawing lies on anything else', () => {
  let n = 0;
  for (const e of examples) {
    const m = read(e);
    ringConformations(m).forEach((_, k) => {
      const x = m.clone(), was = [hands(x), labels(x)];
      for (let turn = 0; turn < 2; turn++) {
        const r = ringConformations(x)[k], { labels: list } = layRing(r);
        n++;
        list.forEach((p, i) => list.slice(0, i).forEach((q) => ok(p.half + q.half <= Math.abs(p.x - q.x) + 0.5 || p.tall + q.tall <= Math.abs(p.y - q.y) + 0.5, `${e.name}, ring ${k + 1}: ${p.group.text} on ${q.group.text}`)));
        const xml = new DOMParser().parseFromString(ringSvg(r, { title: e.name }), 'image/svg+xml');
        ok(!xml.querySelector('parsererror'), e.name);
        const { right, up, back } = ringView(r);
        near(V.len(up), 1, 1e-6); near(V.dot(V.cross(right, up), back), 1, 1e-6, 'a turn, not a mirror');
        const f = flipRing(x, k);
        equal([hands(x), labels(x)], was, e.name);
        if (!f.ok) { ok(f.why.length > 20); break; }
      }
    });
  }
  note(`${n} rings drawn`);
});

test('the view shows the ring as the drawing does', () => {
  const m = example('β-D-Glucose'), [r] = ringConformations(m), { right, up } = ringView(r), { labels: list } = layRing(r);
  for (const { x, y, group } of list) {
    const d = V.sub(group.atom.p, r.centre), sx = V.dot(d, right), sy = -V.dot(d, up);
    ok(Math.abs(sx) < 0.7 || sx * x > 0, `${group.text}: ${sx} and ${x}`);
    ok(Math.abs(sy) < 0.7 || sy * y > 0, `${group.text}: ${sy} and ${y}`);
  }
  // as sugars are drawn: O behind to the right, CH₂OH up on its carbon
  const o = r.atoms.find((a) => a.el === 8), d = V.sub(o.p, r.centre), { back } = ringView(r);
  ok(V.dot(d, right) > 0 && V.dot(d, back) < 0);
  const g = r.groups.find((x) => x.text === 'CH₂OH');
  ok(V.dot(V.scale(r.normal, g.up), up) > 0 && g.above, 'CH₂OH up in a D sugar');
  for (const e of examples) for (const x of ringConformations(read(e))) for (const y of x.groups) equal(y.above, V.dot(V.scale(x.normal, y.up), ringView(x).up) > 0, e.name);
});
