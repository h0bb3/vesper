// Which molecules are polar, which way their dipole points, and which atoms are δ+ and δ−.
import { test, ok, equal, near } from './harness.js';
import { Molecule, neighbours, hydrogens } from '../src/molecule.js';
import { polarity, polarityWords } from '../src/chem.js';
import { dipoleArrow } from '../src/view.js';
import { place, transmute, setBondOrder, fromCentre, settle } from '../src/builder.js';
import { EXAMPLES } from '../src/library.js';
import { Z } from '../src/periodic.js';
import * as V from '../src/vec.js';

const example = (name) => {
  const e = EXAMPLES.flatMap((s) => s.items).find((x) => x.name === name);
  return e.data ? Molecule.fromJSON(e.data) : fromCentre(...e.build);
};
const hydride = (sym) => { const m = new Molecule(); place(m, Z[sym], [0, 0, 0]); settle(m); return m; };
const signs = (m) => { const { marks } = polarity(m); return m.atoms.map((a) => ({ 1: '+', [-1]: '-' }[marks.get(a)] || '0')).join(''); };
const raw = (atoms, bonds) => Molecule.fromJSON({ a: atoms.map(([s, x, y, z, q]) => [Z[s], x, y, z, q || 0]), b: bonds });
/** Does the dipole point from the middle of these atoms towards the middle of those? 1: exactly. */
const along = (m, from, to) => {
  const mid = (list) => V.scale(list.reduce((s, a) => V.add(s, a.p), [0, 0, 0]), 1 / list.length);
  return V.dot(polarity(m).dir, V.norm(V.sub(mid(to), mid(from))));
};
const of = (m, sym) => m.atoms.filter((a) => a.el === Z[sym]);

await test('polarity: symmetric molecules are nonpolar, though their bonds are polar', () => {
  for (const name of ['Beryllium chloride', 'Carbon dioxide', 'Boron trifluoride', 'Methane', 'Phosphorus pentachloride', 'Xenon difluoride',
    'Sulfur hexafluoride', 'Xenon tetrafluoride', 'Iodine heptafluoride', 'Ethane', 'Benzene', 'Cyclohexane']) {
    equal([polarity(example(name)).dir, polarityWords(example(name)).title], [null, 'Nonpolar (symmetric)'], name);
  }
});

await test('polarity: the dipole of water, ammonia, HCl and ethanol points from δ+ to δ−', () => {
  for (const [sym, name] of [['O', 'water'], ['N', 'ammonia'], ['Cl', 'hydrogen chloride']]) {
    const m = hydride(sym);
    equal(polarityWords(m).title, 'Polar', name);
    near(along(m, of(m, 'H'), of(m, sym)), 1, 0.001, name);
    equal(signs(m), '-' + '+'.repeat(m.atoms.length - 1), name);
  }
  const ethanol = example('Ethanol');
  equal(polarityWords(ethanol).title, 'Polar');
  ok(along(ethanol, of(ethanol, 'C'), of(ethanol, 'O')) > 0.4, 'towards the oxygen');
  near(V.len(polarity(hydride('Cl')).dipole), 1.08, 0.12, 'HCl, which the model is measured by');
});

await test('polarity: one end of a molecule against the other', () => {
  for (const name of ['Sulfur dioxide', 'Sulfur tetrafluoride', 'Chlorine trifluoride', 'Bromine pentafluoride', 'Chloroform', 'Acetone', 'Pyridine', 'Aniline']) {
    equal(polarity(example(name)).kind, 'polar', name);
  }
});

await test('polarity: cis-1,2-dichloroethene is polar, trans is not', () => {
  for (const [want, title] of [[0, 'Polar'], [Math.PI, 'Nonpolar (symmetric)']]) {
    const m = new Molecule();
    place(m, Z.C, [0, 0, 0]);
    const a = m.atoms[0];
    transmute(m, hydrogens(a)[0], Z.C);
    const b = neighbours(a).find((x) => x.el === 6);
    setBondOrder(m, m.bondBetween(a, b), 2);
    settle(m);
    const h = hydrogens(a)[0], g = hydrogens(b).find((x) => Math.abs(Math.abs(V.dihedral(h.p, a.p, b.p, x.p)) - want) < 0.3);
    transmute(m, h, Z.Cl); transmute(m, g, Z.Cl);
    settle(m);
    equal([m.atoms.length, polarityWords(m).title], [6, title]);
  }
});

await test('polarity: hydrocarbons that are not symmetric are nonpolar, and not called symmetric', () => {
  for (const name of ['Toluene', '(R)-Limonene', '(Z)-2-Butene']) equal([polarityWords(example(name)).title, signs(example(name)).replace(/0/g, '')], ['Nonpolar', ''], name);
});

await test('polarity: ions, salts and several molecules have no arrow', () => {
  for (const name of ['Ammonium', 'Nitrate', 'Sulfate', 'Triiodide']) equal([polarity(example(name)).dir, polarityWords(example(name)).title], [null, 'Charged ion'], name);
  const salt = raw([['Na', 0, 0, 0, 1], ['Cl', 3, 0, 0, -1]], []);
  equal([polarity(salt).dir, polarityWords(salt).title], [null, 'Ionic']);
  const wet = raw([['Na', 0, 0, 0, 1], ['O', 3, 0, 0, 0], ['H', 3.9, 0, 0, 0], ['H', 2.8, 0.9, 0, 0]], [[1, 2, 1], [1, 3, 1]]);
  equal(polarityWords(wet).title, 'Molecules and ions');
  const two = hydride('O');
  place(two, Z.O, [6, 0, 0]);
  equal([polarity(two).dir, polarityWords(two).title, polarity(two).marks.size], [null, 'Several molecules', 6]);
  equal(signs(example('Ammonium')), '0++++', 'the formal charge is shown already');
});

await test('polarity: formal charges count, and equal ends share them', () => {
  // ozone, bent: written O=O+–O-, and its dipole lies between the two ends all the same
  const ozone = raw([['O', 0, 0, 0, 1], ['O', 1.08, 0.67, 0, 0], ['O', -1.08, 0.67, 0, -1]], [[0, 1, 2], [0, 2, 1]]);
  near(V.dot(polarity(ozone).dir, [0, 1, 0]), 1, 0.001, 'ozone');
  const co = raw([['C', 0, 0, 0, -1], ['O', 1.13, 0, 0, 1]], [[0, 1, 3]]);
  near(polarity(co).dir[0], -1, 0.001, 'carbon monoxide: towards the carbon');
});

await test('polarity: a shared lone pair turns the dipole of aniline and pyrrole towards the ring, not that of furan', () => {
  const aniline = example('Aniline');
  ok(along(aniline, of(aniline, 'N'), of(aniline, 'C')) > 0.9, 'aniline');
  const ring = (sym) => {      // five atoms on a circle, each hydrogen outside its own
    const at = (k, r) => [r * Math.sin(k * 1.25664), r * Math.cos(k * 1.25664), 0], hs = sym === 'N' ? [0, 1, 2, 3, 4] : [1, 2, 3, 4];
    return raw([...[0, 1, 2, 3, 4].map((k) => [k ? 'C' : sym, ...at(k, 1.17)]), ...hs.map((k) => ['H', ...at(k, 2.22)])],
      [[0, 1, 1], [1, 2, 2], [2, 3, 1], [3, 4, 2], [4, 0, 1], ...hs.map((k, i) => [k, 5 + i, 1])]);
  };
  near(polarity(ring('N')).dir[1], -1, 0.001, 'pyrrole: away from N');
  near(polarity(ring('O')).dir[1], 1, 0.001, 'furan: towards O');
});

await test('polarity: the two drawings of nitrous oxide are one molecule', () => {
  const n2o = (a, c, p, q) => raw([['N', 0, 0, 0, a], ['N', 1.128, 0, 0, 1], ['O', 2.312, 0, 0, c]], [[0, 1, p], [1, 2, q]]);
  const one = polarity(n2o(0, -1, 3, 1)), two = polarity(n2o(-1, 0, 2, 2));
  near(one.dir[0], 1, 0.001, 'towards the oxygen');
  near(V.dist(one.dipole, two.dipole), 0, 1e-9);
});

await test('polarity: an N–O bond is polar', () => {
  equal(signs(raw([['O', 1.1, 0, 0], ['N', 0, 0, 0], ['Cl', -1, 1.6, 0]], [[0, 1, 2], [1, 2, 1]])), '-+0', 'nitrosyl chloride');
});

await test('polarity: single atoms and equal ones', () => {
  equal([polarityWords(hydride('Ne')).title, polarityWords(hydride('H')).title], ['Nonpolar', 'Nonpolar']);
  ok(/lone pairs/.test(polarityWords(hydride('P')).why), 'phosphine is told of its lone pair');
});

await test('the arrow of the dipole goes through the middle and out on both sides', () => {
  for (const style of ['ball', 'fill', 'stick']) {
    const m = hydride('O'), { from, to, dir } = dipoleArrow(m, style), c = m.centroid();
    near(V.len(V.cross(V.sub(c, from), dir)), 0, 1e-6, style);
    ok(V.dot(V.sub(to, m.atoms[0].p), dir) > 0.7, `${style}: past the oxygen`);
    ok(V.dot(V.sub(from, c), dir) < -0.5, `${style}: out at the back`);
  }
  equal(dipoleArrow(example('Carbon dioxide'), 'ball').to, null);
});
