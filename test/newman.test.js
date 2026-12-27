// The Newman projection: that it says what the shape is, as seen from the front, and that its drawing can be read at every angle.
import { test, ok, equal, near } from './harness.js';
import { Molecule, hydrogens, neighbours, other } from '../src/molecule.js';
import { fromCentre, attach, setCharge, transmute } from '../src/builder.js';
import { perceive } from '../src/chem.js';
import { EXAMPLES, GROUPS } from '../src/library.js';
import { newman, newmanSvg, layNewman, conformation, groupLabel, reference, angleText, aside } from '../src/newman.js';
import * as V from '../src/vec.js';

const all = EXAMPLES.flatMap((s) => s.items), build = (e) => (e.data ? Molecule.fromJSON(e.data) : fromCentre(...e.build));
const example = (name) => build(all.find((x) => x.name === name));
const DEG = 180 / Math.PI;
const carbons = (m) => m.atoms.filter((a) => a.el === 6);
/** Turns what hangs on k until i–j–k–l has the angle. */
function turnTo(m, j, k, degrees) {
  const bond = m.bondBetween(j, k), i = reference(j, k), l = reference(k, j), side = new Set([k]), todo = [k], axis = V.norm(V.sub(k.p, j.p));
  while (todo.length) { const x = todo.pop(); for (const b of x.bonds) if (b !== bond && !side.has(other(b, x))) { side.add(other(b, x)); todo.push(other(b, x)); } }
  const by = (a) => { for (const x of side) x.p = V.rotateAbout(x.p, k.p, axis, a); }, now = () => V.dihedral(i.p, j.p, k.p, l.p);
  const d = degrees / DEG - now();
  by(d);
  if (Math.abs(Math.sin((now() - degrees / DEG) / 2)) > 1e-6) by(-2 * d);
  near(Math.cos(now() - degrees / DEG), 1, 1e-6, 'turned');
  return newman(m, j, k);
}
const middle = (m) => { const c = carbons(m); return m.bonds.find((b) => [b.a, b.b].every((x) => c.includes(x) && neighbours(x).filter((n) => n.el !== 1).length > 1)); };
function dichloroethane() {
  const m = example('Ethane');
  for (const c of carbons(m)) transmute(m, neighbours(c).find((n) => n.el === 1), 17);
  return m;
}

test('ethane is staggered at 60° and eclipsed at 0°, with three H at each end', () => {
  const m = example('Ethane'), [j, k] = carbons(m);
  for (const [angle, want] of [[60, 'staggered'], [180, 'staggered'], [-60, 'staggered'], [0, 'eclipsed'], [120, 'eclipsed'], [30, 'skew'], [-90, 'skew']]) {
    const n = turnTo(m, j, k, angle);
    equal([conformation(n), n.front.map((s) => s.label), n.back.map((s) => s.label)], [want, ['H', 'H', 'H'], ['H', 'H', 'H']], `${angle}°`);
    near(n.front.find((s) => s.atom === n.i).angle, 0, 1e-6, 'the reference is up');
  }
});

test('butane is anti, gauche, syn and eclipsed', () => {
  const m = example('Butane'), b = middle(m);
  for (const [angle, want] of [[180, 'anti, staggered'], [60, 'gauche, staggered'], [-65, 'gauche, staggered'], [0, 'syn, eclipsed'], [120, 'eclipsed'], [-120, 'eclipsed'], [90, 'skew']]) {
    const n = turnTo(m, b.a, b.b, angle);
    equal([conformation(n), n.front.map((s) => s.label).sort()], [want, ['CH₃', 'H', 'H']], `${angle}°`);
    near(Math.cos((n.dihedral - angle) / DEG), 1, 1e-6, 'its dihedral');
  }
});

test('1,2-dichloroethane, and no anti or gauche where several groups could be meant', () => {
  const m = dichloroethane(), [j, k] = carbons(m);
  equal(['anti, staggered', 'gauche, staggered', 'syn, eclipsed'], [180, 60, 0].map((a) => conformation(turnTo(m, j, k, a))));
  equal(newman(m, j, k).front.map((s) => s.label).sort(), ['Cl', 'H', 'H']);
  transmute(m, neighbours(j).find((n) => n.el === 1), 17);
  equal(conformation(turnTo(m, j, k, 180)), 'staggered');
});

test('angles go clockwise as seen from the front, and the other end sees the same dihedral', () => {
  const m = example('Butane'), b = middle(m), n = turnTo(m, b.a, b.b, 60);
  near(n.back.find((s) => s.atom === n.l).angle, 60, 1e-6, 'the back group is clockwise from the one in front');
  near(newman(m, b.b, b.a).dihedral, 60, 1e-6, 'from behind');
  // a camera at the front atom's side, its up along i, sees the same
  const back = V.norm(V.sub(b.a.p, b.b.p)), v = V.sub(n.i.p, b.a.p), up = V.norm(V.addScaled(v, back, -V.dot(v, back))), right = V.cross(up, back);
  for (const s of n.back) { const w = V.sub(s.atom.p, b.b.p); near(Math.cos(Math.atan2(V.dot(w, right), V.dot(w, up)) - s.angle / DEG), 1, 1e-9); }
});

test('flat and linear ends get no name', () => {
  const nitrile = example('Acetonitrile'), [j, k] = carbons(nitrile), sp = [j, k].find((c) => neighbours(c).some((n) => n.el === 7)), n = newman(nitrile, sp === j ? k : j, sp);
  equal([n.dihedral, conformation(n), n.back.length, n.hidden.map((a) => a.el)], [null, '', 0, [7]]);
  ok(newmanSvg(n).includes('<circle'));
  const acid = example('Acetic acid'), c = carbons(acid);
  equal([conformation(newman(acid, c[0], c[1])), newman(acid, c[0], c[1]).dihedral != null], ['', true]);
  let why = '';
  try { newman(example('Water'), ...example('Water').atoms); } catch (e) { why = e.message; }
  ok(why, 'water has no such bond');
});

test('groups are written as in a formula', () => {
  const want = { Phenyl: 'C₆H₅', Vinyl: 'CH=CH₂', Ethynyl: 'C≡CH', Carboxyl: 'COOH', Aldehyde: 'CHO', Acetyl: 'COCH₃', Amide: 'CONH₂', 'Methyl ester': 'COOCH₃', Methoxy: 'OCH₃', Nitro: 'NO₂', Cyano: 'CN', Trifluoromethyl: 'CF₃', Cyclohexyl: 'CHR₂', Isopropyl: 'CHR₂', 'tert-Butyl': 'CR₃' };
  const got = {};
  for (const name of Object.keys(want)) {
    const g = GROUPS.find((x) => x.name === name), m = example('Ethane'), c = carbons(m)[0], before = new Set(neighbours(c));
    attach(m, neighbours(c).find((n) => n.el === 1), { mol: Molecule.fromJSON(g.data), at: g.at, leave: g.leave });
    got[name] = groupLabel(m, neighbours(c).find((n) => !before.has(n)), c);
  }
  equal(got, want);
  const ion = example('Toluene'), methyl = carbons(ion).find((a) => a.bonds.length === 4), ipso = neighbours(methyl).find((n) => n.el === 6), ortho = neighbours(ipso).find((n) => n !== methyl);
  equal(groupLabel(ion, ipso, methyl), 'C₆H₅');
  setCharge(ion, ortho, -1);
  equal([hydrogens(ortho).length, groupLabel(ion, ipso, methyl)], [0, 'CR₂'], 'a ring that has lost an H is no phenyl');
  const alanine = example('L-Alanine'), centre = carbons(alanine).find((a) => neighbours(a).some((n) => n.el === 7));
  equal(neighbours(centre).map((n) => groupLabel(alanine, n, centre)).sort(), ['CH₃', 'COOH', 'H', 'NH₂']);
});

test('in every example, at every angle, letters lie clear of each other and of the bonds, inside a drawing that keeps its size', () => {
  let drawings = 0;
  for (const e of all) {
    const m = build(e), d = perceive(m);
    for (const b of m.bonds) {
      if (d.bond.get(b).ring || b.a.bonds.length < 2 || b.b.bonds.length < 2) continue;
      const n = newman(m, b.a, b.b), first = layNewman(n);
      for (let turn = 0; turn < 360; turn += 15) {
        const what = `${e.name} ${b.a.i}–${b.b.i} +${turn}°`;
        const p = layNewman({ ...n, back: n.back.map((s) => ({ ...s, angle: s.angle + turn })) });
        drawings++;
        equal([p.w, p.h], [first.w, first.h], what);
        p.labels.forEach((s, x) => {
          ok(Math.abs(s.at[0]) + s.half <= p.w / 2 + 0.01 && Math.abs(s.at[1]) + 8 <= p.h / 2 + 0.01, `${what}: ${s.label} leaves the drawing`);
          for (const t of p.labels.slice(0, x)) ok(Math.abs(s.at[0] - t.at[0]) > s.half + t.half || Math.abs(s.at[1] - t.at[1]) > 15.9, `${what}: ${s.label} on ${t.label}`);
          for (const l of p.lines) for (let q = 0; q <= 1; q += 0.1) {
            const [u, v] = [0, 1].map((c) => l.from[c] + (l.to[c] - l.from[c]) * q);
            ok(Math.abs(u - s.at[0]) > s.half || Math.abs(v - s.at[1]) > 8, `${what}: a bond through ${s.label}`);
          }
        });
      }
    }
  }
  ok(drawings > 3000, `${drawings} drawings`);
});

test('the back is seen beside the front when eclipsed, moves on with every degree, and is where it is when staggered', () => {
  const m = example('Ethane'), [j, k] = carbons(m), behind = (a) => {
    const n = turnTo(m, j, k, a), l = layNewman(n).lines.find((x, at) => !x.front && at === n.back.findIndex((s) => s.atom === n.l));
    return Math.atan2(l.to[0], -l.to[1]) * DEG;
  };
  near(behind(0), 14, 1, 'at 0°');
  near(behind(60), 60, 0.01, 'at 60°');
  let last = behind(0);
  for (let a = 2; a <= 60; a += 2) { const now = behind(a); ok(now > last && now - last < 4, `from ${a - 2}° to ${a}°: ${last} to ${now}`); last = now; }
});

test('in every example the back changes side once at each eclipse, moves on else, and stays clear of the front', () => {
  const wrap = (d) => ((d % 360) + 540) % 360 - 180;
  for (const e of all) {
    const m = build(e), d = perceive(m);
    for (const b of m.bonds) {
      if (d.bond.get(b).ring || b.a.bonds.length < 2 || b.b.bonds.length < 2) continue;
      const n = newman(m, b.a, b.b), what = `${e.name} ${b.a.i}–${b.b.i}`;
      if (!n.front.length || !n.back.length) continue;
      let last = null, jump = -99;
      for (let t = 0; t <= 360; t += 1) {
        const back = n.back.map((s) => ({ ...s, angle: s.angle + t })), by = t + aside(n.front, back);
        for (const x of back) for (const y of n.front) ok(Math.abs(wrap(x.angle - t + by - y.angle)) >= 8, `${what} +${t}°: ${wrap(x.angle - t + by - y.angle)}° between two bonds`);
        if (last != null && !(by - last > 0 && by - last < 4)) { ok(t - jump > 20 && by - last > 0, `${what}: from ${last}° to ${by}° at ${t}°, and before that at ${jump}°`); jump = t; }
        last = by;
      }
    }
  }
});

test('the file is an SVG on white with its angle and name under it, and the page has its own colours', () => {
  const m = example('Butane'), b = middle(m), n = turnTo(m, b.a, b.b, 60);
  const parse = (t) => { const doc = new DOMParser().parseFromString(t, 'image/svg+xml'); ok(!doc.querySelector('parsererror'), 'not valid XML'); return doc; };
  const file = newmanSvg(n, { title: 'A & B' }), doc = parse(file);
  equal(doc.querySelector('title').textContent, 'A & B: Newman projection, 60.0° gauche, staggered');
  equal([doc.querySelector('rect').getAttribute('fill'), file.includes('var('), doc.querySelectorAll('.front').length, doc.querySelectorAll('.back').length], ['#ffffff', false, 3, 3]);
  equal([...doc.querySelectorAll('text')].map((t) => t.textContent).sort(), ['60.0° gauche, staggered', 'CH3', 'CH3', 'H', 'H', 'H', 'H']);
  const page = parse(newmanSvg(n, { page: true }));
  equal([page.querySelector('rect'), page.querySelectorAll('[stroke="var(--accent)"]').length, page.documentElement.getAttribute('aria-label')], [null, 2, 'Newman projection, 60.0° gauche, staggered']);
  equal([-180, -0.01, 59.96, -60].map((a) => angleText(a)), ['180.0°', '0.0°', '60.0°', '-60.0°']);
});
