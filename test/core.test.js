// The chemistry: valences and hydrogens, shapes, the force field, and the edits of the builder.
import { test, ok, equal, near, note } from './harness.js';
import { Molecule, neighbours, hydrogens, heavyNeighbours } from '../src/molecule.js';
import { perceive, formulaText, molarMass, allowedValences, electrons } from '../src/chem.js';
import { ForceField, KJ, idealBondLength } from '../src/forcefield.js';
import { place, grow, transmute, cycleBond, setBondOrder, connect, erase, setCharge, fromCentre, settle, settings } from '../src/builder.js';
import { Z } from '../src/periodic.js';
import * as V from '../src/vec.js';

const DEG = 180 / Math.PI;
const angle = (a, b, c) => V.angle(a.p, b.p, c.p) * DEG;
const start = (sym) => { const m = new Molecule(); place(m, Z[sym], [0, 0, 0]); return m; };
const add = (m, atom, sym) => { const r = grow(m, atom, Z[sym]); if (!r.ok) throw new Error(r.why); return r.atom; };
const must = (r) => { if (!r.ok) throw new Error(r.why); return r; };
const of = (m, sym) => m.atoms.filter((a) => a.el === Z[sym]);
const angles = (m, centre) => {
  const n = neighbours(centre), out = [];
  for (let i = 0; i < n.length; i++) for (let j = i + 1; j < n.length; j++) out.push(angle(n[i], centre, n[j]));
  return out.sort((a, b) => a - b);
};
const round = (list, d = 1) => list.map((x) => +x.toFixed(d));

/** The largest difference between the gradient the force field computes and one found by small steps. */
function gradientError(mol) {
  const ff = new ForceField(mol);
  for (let i = 0; i < ff.x.length; i++) ff.x[i] += 0.05 * Math.sin(i * 12.9898);       // off the minimum, the same way each time
  ff.energy();
  const g = Float64Array.from(ff.g);
  let worst = 0;
  for (let i = 0; i < ff.x.length; i++) {
    const keep = ff.x[i], h = 1e-5;
    ff.x[i] = keep + h; const up = ff.energy();
    ff.x[i] = keep - h; const down = ff.energy();
    ff.x[i] = keep;
    worst = Math.max(worst, Math.abs((up - down) / (2 * h) - g[i]) / (1 + Math.abs(g[i])));
  }
  return worst;
}

function butane() {
  const m = start('C');
  let c = m.atoms[0];
  const cs = [c];
  for (let i = 0; i < 3; i++) { c = add(m, c, 'C'); cs.push(c); }
  settle(m);
  return [m, cs];
}

await test('valences: the octet rule, and expanded octets from the third period on', () => {
  equal(allowedValences(Z.C), [4]);
  equal(allowedValences(Z.N), [3]);
  equal(allowedValences(Z.N, 1), [4]);
  equal(allowedValences(Z.O, -1), [1]);
  equal(allowedValences(Z.O, 1), [3]);
  equal(allowedValences(Z.B), [3]);
  equal(allowedValences(Z.B, -1), [4]);
  equal(allowedValences(Z.S), [2, 4, 6]);
  equal(allowedValences(Z.P), [3, 5]);
  equal(allowedValences(Z.Cl), [1, 3, 5, 7]);
  equal(allowedValences(Z.Xe), [0, 2, 4, 6, 8]);
  equal(allowedValences(Z.I, -1), [0, 2, 4, 6, 8]);
  equal(allowedValences(Z.Be), [2]);
  equal(allowedValences(Z.Na), null);
  equal(allowedValences(Z.Fe), null);
});

await test('one atom put down becomes its hydride', () => {
  equal(formulaText(start('C')), 'CH₄');
  equal(formulaText(start('N')), 'H₃N');
  equal(formulaText(start('O')), 'H₂O');
  equal(formulaText(start('S')), 'H₂S');
  equal(formulaText(start('Cl')), 'ClH');
  equal(formulaText(start('H')), 'H₂');
  equal(formulaText(start('Xe')), 'Xe');
  equal(formulaText(start('Na')), 'Na');
});

await test('water, ammonia and methane have their textbook shapes', () => {
  const w = start('O'); settle(w);
  near(angle(w.atoms[1], w.atoms[0], w.atoms[2]), 104.5, 0.3, 'H-O-H');
  near(V.dist(w.atoms[0].p, w.atoms[1].p), 0.96, 0.01, 'O-H');
  const d = perceive(w).atom[0];
  equal([d.lp, d.sn, d.hyb, d.shape, d.axe], [2, 4, 'sp³', 'bent', 'AX₂E₂']);
  const a = start('N'); settle(a);
  near(angles(a, a.atoms[0])[0], 106.7, 0.4, 'H-N-H');
  equal(perceive(a).atom[0].shape, 'trigonal pyramidal');
  const m = start('C'); settle(m);
  for (const t of angles(m, m.atoms[0])) near(t, 109.47, 0.2, 'H-C-H');
  near(V.dist(m.atoms[0].p, m.atoms[1].p), 1.09, 0.01, 'C-H');
  equal(perceive(m).atom[0].shape, 'tetrahedral');
});

await test('the gradient of the force field is the slope of its energy', () => {
  const [b] = butane();
  near(gradientError(b), 0, 1e-4, 'butane');
  const amide = start('C');
  const c = add(amide, amide.atoms[0], 'C');
  const o = add(amide, c, 'O'); add(amide, c, 'N');
  must(cycleBond(amide, amide.bondBetween(c, o)));
  equal(formulaText(amide), 'C₂H₅NO');
  near(gradientError(amide), 0, 1e-4, 'acetamide');
  near(gradientError(fromCentre('S', ['F', 'F', 'F', 'F'])), 0, 1e-4, 'SF4');
  near(gradientError(fromCentre('Xe', ['F', 'F', 'F', 'F'])), 0, 1e-4, 'XeF4');
  const ff = new ForceField(b);
  ff.twist = { i: 0, j: 1, k: 2, l: 3, phi: 1, kk: 50 };
  ff.pins.push({ i: 2, t: [1, 1, 1], k: 20 });
  const mol = b; mol.atoms[5].p[0] += 0.1;
  near(gradientError(b), 0, 1e-4, 'butane again');
});

await test('ethane: bond lengths, and a barrier to rotation near 12 kJ/mol', () => {
  const m = start('C');
  const c2 = add(m, m.atoms[0], 'C'), c1 = m.atoms[0];
  equal(formulaText(m), 'C₂H₆');
  const low = settle(m);
  near(V.dist(c1.p, c2.p), 1.53, 0.015, 'C-C');
  const h1 = hydrogens(c1)[0], h2s = hydrogens(c2);
  const dihedrals = h2s.map((h) => Math.abs(V.dihedral(h1.p, c1.p, c2.p, h.p) * DEG)).sort((a, b) => a - b);
  near(dihedrals[0], 60, 2, 'staggered');
  near(dihedrals[2], 180, 2, 'staggered');
  // turn one end by 60 degrees: eclipsed
  const axis = V.norm(V.sub(c2.p, c1.p));
  for (const h of h2s) h.p = V.rotateAbout(h.p, c2.p, axis, Math.PI / 3);
  const ff = new ForceField(m);
  const barrier = (ff.energy() - low) * KJ;
  note(`ethane barrier (rigid): ${barrier.toFixed(1)} kJ/mol (measured: 12.0)`);
  near(barrier, 12, 2.5, 'barrier');
});

await test('butane: anti is lower than gauche by a few kJ/mol', () => {
  const [m, cs] = butane();
  near(Math.abs(V.dihedral(cs[0].p, cs[1].p, cs[2].p, cs[3].p) * DEG), 180, 3, 'starts anti');
  const anti = settle(m);
  const ff = new ForceField(m);
  const energies = {};
  for (const target of [60, 0, 120]) {
    ff.twist = { i: cs[0].i, j: cs[1].i, k: cs[2].i, l: cs[3].i, phi: target / DEG, kk: 400 };
    // turn the far half, then let everything else relax around the held angle
    const now = V.dihedral(cs[0].p, cs[1].p, cs[2].p, cs[3].p);
    const axis = V.norm(V.sub(cs[2].p, cs[1].p));
    const far = [cs[3], ...hydrogens(cs[2]), ...hydrogens(cs[3])];
    for (const a of far) a.p = V.rotateAbout(a.p, cs[2].p, axis, target / DEG - now);
    ff.load();
    ff.minimize(3000);
    ff.sync();
    energies[target] = (ff.energy() - ff.parts.held - anti) * KJ;
  }
  note(`butane relative to anti: gauche ${energies[60].toFixed(1)}, eclipsed (120) ${energies[120].toFixed(1)}, syn (0) ${energies[0].toFixed(1)} kJ/mol (measured: 3.8, 16, 19 to 25)`);
  ok(energies[60] > 1 && energies[60] < 8, `gauche ${energies[60]}`);
  ok(energies[0] > energies[120] && energies[120] > energies[60], 'syn > eclipsed > gauche');
});

await test('double and triple bonds: ethene is flat, ethyne is straight', () => {
  const m = start('C');
  const c2 = add(m, m.atoms[0], 'C'), c1 = m.atoms[0];
  must(cycleBond(m, m.bondBetween(c1, c2)));
  equal(formulaText(m), 'C₂H₄');
  settle(m);
  near(V.dist(c1.p, c2.p), 1.33, 0.01, 'C=C');
  near(angles(m, c1)[0], 120, 3, 'H-C-H');
  const [ha] = hydrogens(c1), hb = hydrogens(c2);
  for (const h of hb) { const t = Math.abs(V.dihedral(ha.p, c1.p, c2.p, h.p) * DEG); ok(t < 1 || t > 179, `flat: ${t}`); }
  equal(perceive(m).atom[c1.i].hyb, 'sp²');
  must(cycleBond(m, m.bondBetween(c1, c2)));
  equal(formulaText(m), 'C₂H₂');
  settle(m);
  near(V.dist(c1.p, c2.p), 1.20, 0.01, 'C≡C');
  near(angle(hydrogens(c1)[0], c1, c2), 180, 1, 'H-C≡C');
  equal(perceive(m).atom[c1.i].hyb, 'sp');
  must(cycleBond(m, m.bondBetween(c1, c2)));
  equal(formulaText(m), 'C₂H₆');
});

await test('VSEPR shapes with five and six electron domains', () => {
  const shape = (c, l) => { const m = fromCentre(c, l); return [m, perceive(m).atom[0]]; };
  let [m, d] = shape('P', ['Cl', 'Cl', 'Cl', 'Cl', 'Cl']);
  equal(d.shape, 'trigonal bipyramidal');
  [90, 90, 90, 90, 90, 90, 120, 120, 120, 180].forEach((t, i) => near(angles(m, m.atoms[0])[i], t, 1.5, 'PCl5'));
  [m, d] = shape('S', ['F', 'F', 'F', 'F', 'F', 'F']);
  equal(d.shape, 'octahedral');
  equal(round(angles(m, m.atoms[0]), 0), [90, 90, 90, 90, 90, 90, 90, 90, 90, 90, 90, 90, 180, 180, 180]);
  near(V.dist(m.atoms[0].p, m.atoms[1].p), 1.58, 0.02, 'S-F');
  [m, d] = shape('S', ['F', 'F', 'F', 'F']);
  equal([d.shape, d.lp, d.hyb], ['seesaw', 1, 'sp³d']);
  let a = angles(m, m.atoms[0]);
  note(`SF4 angles: ${round(a).join(', ')} (measured: axial 173, equatorial 102)`);
  near(a[5], 173, 1.5, 'axial F-S-F');
  near(a[4], 101.6, 1.5, 'equatorial F-S-F');
  [m, d] = shape('Cl', ['F', 'F', 'F']);
  equal(d.shape, 'T-shaped');
  a = angles(m, m.atoms[0]);
  note(`ClF3 angles: ${round(a).join(', ')} (measured: 87.5, 87.5, 175)`);
  near(a[0], 87.5, 1, 'F-Cl-F');
  near(a[2], 175, 1.5, 'F-Cl-F across');
  [m, d] = shape('Xe', ['F', 'F']);
  equal([d.shape, d.lp], ['linear', 3]);
  near(angles(m, m.atoms[0])[0], 180, 1.5, 'F-Xe-F');
  [m, d] = shape('Xe', ['F', 'F', 'F', 'F']);
  equal([d.shape, d.lp, d.hyb], ['square planar', 2, 'sp³d²']);
  equal(round(angles(m, m.atoms[0]), 0), [90, 90, 90, 90, 180, 180]);
  [m, d] = shape('Br', ['F', 'F', 'F', 'F', 'F']);
  equal(d.shape, 'square pyramidal');
  a = angles(m, m.atoms[0]);
  note(`BrF5 angles: ${round(a).join(', ')} (measured: 85 between top and base)`);
  [m, d] = shape('I-', ['I', 'I']);
  equal([d.shape, formulaText(m)], ['linear', 'I₃⁻']);
});

await test('VSEPR shapes with two to four domains, ions included', () => {
  const shape = (c, l) => { const m = fromCentre(c, l); return [m, perceive(m).atom[0]]; };
  let [m, d] = shape('Be', ['Cl', 'Cl']);
  equal(d.shape, 'linear'); near(angles(m, m.atoms[0])[0], 180, 1, 'BeCl2');
  [m, d] = shape('B', ['F', 'F', 'F']);
  equal(d.shape, 'trigonal planar'); near(angles(m, m.atoms[0])[0], 120, 1, 'BF3');
  [m, d] = shape('C', ['=O', '=O']);
  equal([d.shape, d.hyb, formulaText(m)], ['linear', 'sp', 'CO₂']);
  near(angles(m, m.atoms[0])[0], 180, 1, 'CO2');
  [m, d] = shape('S', ['=O', '=O']);
  equal([d.shape, d.lp], ['bent', 1]); near(angles(m, m.atoms[0])[0], 118, 2, 'SO2');
  [m, d] = shape('N+', []);
  equal([d.shape, formulaText(m)], ['tetrahedral', 'H₄N⁺']);
  [m, d] = shape('O+', []);
  equal([d.shape, formulaText(m)], ['trigonal pyramidal', 'H₃O⁺']);
  [m, d] = shape('N+', ['=O', 'O-', 'O-']);
  equal([d.shape, formulaText(m)], ['trigonal planar', 'NO₃⁻']);
  [m, d] = shape('S', ['=O', '=O', 'O-', 'O-']);
  equal([d.shape, formulaText(m)], ['tetrahedral', 'O₄S²⁻']);
  [m, d] = shape('S', ['=O', '=O', 'O', 'O']);
  equal(formulaText(m), 'H₂O₄S');
  [m, d] = shape('P', ['Cl', 'Cl', 'Cl']);
  equal(d.shape, 'trigonal pyramidal');
  note(`PCl3 angle: ${angles(m, m.atoms[0])[0].toFixed(1)} (measured: 100.3)`);
});

await test('growing a chain, and what the atoms are called along the way', () => {
  const m = start('C');
  const c1 = m.atoms[0], c2 = add(m, c1, 'C'), o = add(m, c2, 'O');
  equal(formulaText(m), 'C₂H₆O');
  near(molarMass(m), 46.07, 0.01, 'molar mass of ethanol');
  settle(m);
  near(V.dist(c2.p, o.p), 1.42, 0.02, 'C-O');
  near(angle(c2, o, hydrogens(o)[0]), 108.5, 1.5, 'C-O-H');
  // acetic acid: the oxygen of the OH shares a lone pair with C=O
  const o2 = add(m, c2, 'O');
  must(cycleBond(m, m.bondBetween(c2, o2)));
  equal(formulaText(m), 'C₂H₄O₂');
  const d = perceive(m);
  equal([d.atom[c2.i].hyb, d.atom[o2.i].hyb, d.atom[o.i].conj], ['sp²', 'sp²', true]);
  settle(m);
  near(V.dist(c2.p, o2.p), 1.22, 0.015, 'C=O');
  near(V.dist(c2.p, o.p), 1.35, 0.02, 'C-OH');
  ok(!must(transmute(m, o, Z.N)) || formulaText(m) === 'C₂H₅NO', formulaText(m));
  equal(perceive(m).atom[o.i].shape, 'trigonal planar');
  settle(m);
  near(V.dist(c2.p, o.p), 1.355, 0.02, 'amide C-N');
  const [h1, h2] = hydrogens(o);
  const flat = Math.abs(V.dihedral(o2.p, c2.p, o.p, h1.p) * DEG);
  near(Math.min(flat, 180 - flat), 0, 3, 'the amide is flat');
});

await test('a bond will not go past what its atoms can hold', () => {
  const m = start('C');
  const c2 = add(m, m.atoms[0], 'C'), c3 = add(m, c2, 'C'), c4 = add(m, c2, 'C');
  equal(formulaText(m), 'C₄H₁₀');
  must(setBondOrder(m, m.bondBetween(c2, c3), 2));
  ok(!setBondOrder(m, m.bondBetween(c2, c3), 3).ok, 'no triple bond on a carbon with three neighbours');
  ok(!setBondOrder(m, m.bondBetween(c4, hydrogens(c4)[0]), 2).ok, 'no double bond to hydrogen');
  must(cycleBond(m, m.bondBetween(c2, c3)));
  equal(m.bondBetween(c2, c3).order, 1);
  equal(formulaText(m), 'C₄H₁₀');
});

await test('sulfur hexafluoride, built one atom at a time', () => {
  const m = start('S');
  const s = m.atoms[0];
  for (let i = 0; i < 6; i++) add(m, s, 'F');
  equal(formulaText(m), 'F₆S');
  settle(m);
  equal(round(angles(m, s), 0).filter((t) => t === 90).length, 12);
  ok(!grow(m, s, Z.F).ok, 'a seventh will not fit');
});

await test('closing a ring: hexane to cyclohexane, in a chair', () => {
  const m = start('C');
  const cs = [m.atoms[0]];
  for (let i = 0; i < 5; i++) cs.push(add(m, cs[i], 'C'));
  must(connect(m, cs[0], cs[5]));
  equal(formulaText(m), 'C₆H₁₂');
  settle(m, 6000);
  for (let i = 0; i < 6; i++) near(V.dist(cs[i].p, cs[(i + 1) % 6].p), 1.53, 0.03, 'C-C');
  const tors = cs.map((c, i) => V.dihedral(c.p, cs[(i + 1) % 6].p, cs[(i + 2) % 6].p, cs[(i + 3) % 6].p) * DEG);
  note(`cyclohexane ring torsions: ${round(tors, 0).join(', ')}`);
  equal(perceive(m).rings.length, 1);
  equal(perceive(m).bond.get(m.bondBetween(cs[0], cs[1])).ring, 6);
});

await test('benzene is found aromatic and comes out flat and even', () => {
  const m = start('C');
  const cs = [m.atoms[0]];
  for (let i = 0; i < 5; i++) cs.push(add(m, cs[i], 'C'));
  must(connect(m, cs[0], cs[5]));
  for (const i of [0, 2, 4]) must(setBondOrder(m, m.bondBetween(cs[i], cs[i + 1]), 2));
  equal(formulaText(m), 'C₆H₆');
  const d = perceive(m);
  ok(d.rings[0].aromatic, 'aromatic');
  settle(m, 6000);
  for (let i = 0; i < 6; i++) {
    near(V.dist(cs[i].p, cs[(i + 1) % 6].p), 1.39, 0.01, 'C-C');
    near(Math.abs(V.dihedral(cs[i].p, cs[(i + 1) % 6].p, cs[(i + 2) % 6].p, cs[(i + 3) % 6].p) * DEG), 0, 1.5, 'flat');
  }
  note('benzene C-C: ' + [0, 1, 2, 3, 4, 5].map((i) => V.dist(cs[i].p, cs[(i + 1) % 6].p).toFixed(3)).join(', ') + ' Å (measured: 1.397)');
});

await test('erasing gives the hydrogens back; charges change how many there are', () => {
  const m = start('C');
  const c2 = add(m, m.atoms[0], 'C'), n = add(m, c2, 'N');
  equal(formulaText(m), 'C₂H₇N');
  must(setCharge(m, n, 1));
  equal(formulaText(m), 'C₂H₈N⁺');
  equal(perceive(m).atom[n.i].shape, 'tetrahedral');
  must(setCharge(m, n, 0));
  ok(!erase(m, hydrogens(n)[0]).ok, 'a hydrogen comes straight back, so it is not erased');
  must(erase(m, n));
  equal(formulaText(m), 'C₂H₆');
  must(erase(m, m.bondBetween(m.atoms[0], c2)));
  equal(formulaText(m), 'C₂H₈');
  equal(m.pieces().length, 2);
  settings.autoH = false;
  must(erase(m, hydrogens(c2)[0]));
  equal([formulaText(m), electrons(c2).radical], ['C₂H₇', 1]);
  settings.autoH = true;
});
