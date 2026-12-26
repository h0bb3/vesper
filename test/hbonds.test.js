// Hydrogen bonds: who can give and take part in one, and which there are in a shape.
import { test, ok, equal, near } from './harness.js';
import { Molecule, neighbours } from '../src/molecule.js';
import { hydrogenBonds, hBondCounts } from '../src/chem.js';
import { ForceField } from '../src/forcefield.js';
import { Scene } from '../src/view.js';
import { fromCentre } from '../src/builder.js';
import { EXAMPLES } from '../src/library.js';
import { Z } from '../src/periodic.js';
import * as V from '../src/vec.js';

const example = (name) => {
  const e = EXAMPLES.flatMap((s) => s.items).find((x) => x.name === name);
  return e.data ? Molecule.fromJSON(e.data) : fromCentre(...e.build);
};
const counts = (m) => { const c = hBondCounts(m); return [c.donors, c.acceptors, c.bonds]; };
/** D–H in front of an acceptor of element `el` (a bare atom with a hydrogen behind it): H to A is `far`, and the angle at H is `angle`. */
const facing = (d, el, far, angle = 180) => {
  const m = new Molecule(), t = angle * Math.PI / 180, long = d === 'C' ? 1.09 : 0.97;
  const D = m.addAtom(Z[d], [0, 0, 0]), H = m.addAtom(1, [long, 0, 0]);
  const p = [long - far * Math.cos(t), far * Math.sin(t), 0], A = m.addAtom(Z[el], p), B = m.addAtom(1, V.add(p, [0.6, 0.75, 0]));
  m.addBond(D, H); m.addBond(A, B);
  return hydrogenBonds(m).filter((b) => b.h === H && b.a === A).length;
};

await test('hydrogen bonds: donors are H on N, O and F, acceptors N, O and F with a free lone pair', () => {
  for (const [name, donors, acceptors] of [['Methane', 0, 0], ['Benzene', 0, 0], ['Chloroform', 0, 0], ['Water', 2, 1], ['Ammonia', 3, 1], ['Ammonium', 4, 0], ['Hydronium', 3, 0],
    ['Ethanol', 1, 1], ['Diethyl ether', 0, 1], ['Acetone', 0, 1], ['Acetonitrile', 0, 1], ['Acetic acid', 1, 2], ['Acetamide', 2, 1], ['Aniline', 2, 1], ['Paracetamol', 2, 2], ['Cytosine', 3, 2], ['Pyridine', 0, 1],
    ['L-Cysteine', 3, 3], ['Aspirin', 1, 4], ['Caffeine', 0, 3], ['β-D-Glucose', 5, 6], ['Adenine', 3, 3], ['Boron trifluoride', 0, 3]]) {
    equal(counts(example(name)).slice(0, 2), [donors, acceptors], name);
  }
});

await test('hydrogen bonds: within a molecule and between two, also when the shape has settled', () => {
  for (const [name, bonds] of [['Water dimer', 1], ['Acetic acid dimer', 2], ['Salicylic acid', 1], ['Adenine–thymine pair', 2], ['Guanine–cytosine pair', 3]]) {
    const m = example(name);
    equal(hBondCounts(m).bonds, bonds, name);
    const ff = new ForceField(m);
    ff.minimize(12000); ff.sync();
    const now = hydrogenBonds(m);
    equal(now.length, bonds, name + ', settled');
    const pieces = m.pieces(), at = (a) => pieces.findIndex((p) => p.includes(a));
    for (const { d, h, a, length } of now) {
      ok(neighbours(h)[0] === d && length === V.dist(h.p, a.p) && length < 2.6, name);
      equal(at(h) === at(a), name === 'Salicylic acid', name + ': within or between');
    }
  }
  const salicylic = example('Salicylic acid'), [b] = hydrogenBonds(salicylic);
  equal([b.d.bonds.length, b.a.bonds.length], [2, 1], 'from the OH to the C=O');
  for (const name of ['Methane', 'Benzene', 'Ethanol', 'Glycine', 'Vitamin C', 'β-D-Glucose']) equal(hBondCounts(example(name)).bonds, 0, name);
});

await test('hydrogen bonds: distance and angle decide, and which atoms', () => {
  equal([facing('O', 'O', 1.9), facing('O', 'O', 2.5), facing('O', 'O', 2.61)], [1, 1, 0], 'H to A');
  equal([facing('O', 'N', 2.0, 121), facing('O', 'N', 2.0, 119)], [1, 0], 'the angle at H');
  equal([facing('N', 'F', 2), facing('F', 'O', 2), facing('C', 'O', 2), facing('S', 'O', 2), facing('O', 'S', 2), facing('O', 'Cl', 2)], [1, 1, 0, 0, 0, 0], 'the elements');
  equal(facing('O', 'O', 2.59), 0, 'O and O more than 3.5 Å apart');
  for (const x of [0, 14, -7.3]) {
    const w = new Molecule(), [d, h, a] = [[8, -0.6, 0.75], [1, 0, 0], [8, 2.6, 0]].map(([el, px, py]) => w.addAtom(el, [px + x, py, 0]));
    w.addBond(d, h); w.addBond(a, w.addAtom(1, [3.2 + x, 0.75, 0]));
    equal(hydrogenBonds(w).length, 1, `2.6 Å itself, at x = ${x}`);
  }
  const m = example('Water dimer'), O = m.atoms.filter((a) => a.el === 8);
  near(hydrogenBonds(m)[0].length, 1.953, 0.001);
  O[1].p[0] += 1; for (const h of neighbours(O[1])) h.p[0] += 1;
  equal(hydrogenBonds(m).length, 0, 'pulled apart, with the same bonds');
});

await test('hydrogen bonds: drawn as dashes between H and A in the three styles, and only when asked for', () => {
  const m = example('Acetic acid dimer'), c = [0.5, 0.5, 0.5], theme = { edge: c, accent: c, pair: c, dot: c, dipole: c, hbond: [0, 0, 1] };
  for (const style of ['ball', 'fill', 'stick']) {
    const rods = (hbonds) => { const s = new Scene().build(m, { style, hbonds, hydrogens: true, theme }); return [s.rodCount, s.veilRodCount, s.hbonds.length]; };
    const off = rods(false), on = rods(true);
    equal([off[1], off[2], on[2]], [0, 0, 2], style);
    ok(on[0] - off[0] >= 6 && on[1] >= on[0] - off[0], `${style}: at least three dashes each, also seen through atoms`);
  }
});
