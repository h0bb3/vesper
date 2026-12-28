// Drug-likeness: the polar surface area beside PubChem's, the estimated LogP beside measured values, the bonds that
// turn, the share of sp³ carbons, and Lipinski's and Veber's rules.
import { test, ok, equal, near, note } from './harness.js';
import { Molecule, hydrogens } from '../src/molecule.js';
import { wantedHydrogens } from '../src/chem.js';
import { drugProfile, drugNone, drugNotes, drugSvg, tpsa, logP, logPType, rotatableBonds, fractionCsp3 } from '../src/druglike.js';
import { fromCentre } from '../src/builder.js';
import { EXAMPLES } from '../src/library.js';
import { Z } from '../src/periodic.js';

const examples = EXAMPLES.flatMap((s) => s.items);
const example = (name) => {
  const e = examples.find((x) => x.name === name);
  if (!e) throw new Error(`no example called ${name}`);
  return e.data ? Molecule.fromJSON(e.data) : fromCentre(...e.build);
};
/** As in ms.test.js: "C C O" and "0-1 1=2", with the hydrogens filled in. */
const make = (atoms, bonds = '') => {
  const m = new Molecule();
  for (const t of atoms.split(' ')) { const [, sym, q] = /^([A-Z][a-z]?)([+-]?)$/.exec(t); m.addAtom(Z[sym], [m.atoms.length * 1.2, (m.atoms.length % 2) * 0.7, 0], { '+': 1, '-': -1 }[q] || 0); }
  for (const t of bonds.split(' ').filter(Boolean)) { const [, a, k, b] = /^(\d+)([-=#])(\d+)$/.exec(t); m.addBond(m.atoms[a], m.atoms[b], { '-': 1, '=': 2, '#': 3 }[k]); }
  for (const a of [...m.atoms]) for (let k = wantedHydrogens(a) - hydrogens(a).length; k > 0; k--) m.addBond(a, m.addAtom(1, [a.p[0], a.p[1] + (k > 1 ? 1 : -1), k]));
  return m;
};
const RING = '0=1 1-2 2=3 3-4 4=5 5-0';
const arene = (atoms = '', bonds = '') => make(`C C C C C C ${atoms}`.trim(), `${RING} ${bonds}`);

// name, TPSA as PubChem gives it, measured LogP
const ROWS = [
  ['Aspirin', 63.6, 1.19],
  ['Paracetamol', 49.3, 0.46],
  ['Caffeine', 58.4, -0.07],
  ['(S)-Ibuprofen', 37.3, 3.97],
  ['Cholesterol', 20.2, 8.7],
  ['Benzene', 0, 2.13],
  ['Phenol', 20.2, 1.46],
  ['Aniline', 26, 0.9],
  ['Ethanol', 20.2, -0.31],
  ['Acetone', 17.1, -0.24],
  ['Acetic acid', 37.3, -0.17],
  ['Nicotine', 16.1, 1.17],
  ['Vanillin', 46.5, 1.21],
  ['Naphthalene', 0, 3.3],
  ['Diethyl ether', 9.2, 0.89],
  ['Toluene', 0, 2.73],
  ['Chloroform', 0, 1.97],
  ['Menthol', 20.2, 3.4],
  ['Dopamine', 66.5, -0.98],
  ['Urea', 69.1, -2.11],
];

await test('LogP and TPSA of the examples, beside measured values', () => {
  note('name            TPSA (PubChem)   LogP (measured)');
  const polar = [], lipo = [];
  for (const [name, pub, exp] of ROWS) {
    const m = example(name), p = drugProfile(m);
    polar.push(p.tpsa.total - pub); lipo.push(p.logp - exp);
    note(`${name.padEnd(16)}${p.tpsa.total.toFixed(1).padStart(6)} (${pub})   ${p.logp.toFixed(2).padStart(6)} (${exp})`);
  }
  const mean = (v) => v.reduce((s, x) => s + Math.abs(x), 0) / v.length;
  note(`TPSA off by ${mean(polar).toFixed(1)} Å² on average, LogP by ${mean(lipo).toFixed(2)} log units`);
  ok(mean(polar) < 3, `TPSA is off by ${mean(polar).toFixed(1)} Å² on average`);
  ok(mean(lipo) < 1.1, `LogP is off by ${mean(lipo).toFixed(2)} on average`);
});


await test('TPSA: the atoms that give it, a charged nitro group, and what sulfur adds', () => {
  const m = example('Aspirin'), p = tpsa(m);
  equal([p.total, p.atoms.length, p.atoms.every((a) => a.el === 8), p.sulfur, p.missing], [63.6, 4, true, 0, []]);
  equal(tpsa(arene('N+ O O-', '0-6 6=7 6-8')).total, 45.82, 'nitrobenzene, as PubChem has it');
  const pen = tpsa(example('Penicillin G'));
  equal([pen.total, pen.sulfur, pen.withSP], [86.71, 25.3, 112.01], 'penicillin G: 112 with its sulfur, as PubChem counts it');
  equal(tpsa(example('α-D-Glucose')).total, 110.38, 'glucose: five OH and the ring O');
  equal(tpsa(make('C O', '0-1')).total, 20.23, 'methanol');
  const water = tpsa(example('Water'));
  equal([water.total, water.missing.length], [0, 1], "water is not in Ertl's table, and it is said so");
  const thiirane = tpsa(make('C C S', '0-1 1-2 2-0'));
  equal([thiirane.sulfur, thiirane.missing], [25.3, []], 'the table has no row of its own for an S in a three-membered ring: the ordinary one holds');
});

await test('LogP: the types of the paper, and what has none', () => {
  const ethanol = example('Ethanol'), lp = logP(ethanol);
  equal([...new Set([...lp.types.values()])].sort(), ['C1', 'C3', 'H1', 'H2', 'O2'], 'ethanol: the five types');
  near(lp.value, 0, 0.01, 'ethanol');
  near(logP(example('Benzene')).value, 1.6866, 0.005, 'benzene: six aromatic CH');
  near(logP(example('Methane')).value, 0.6361, 0.005, 'methane');
  const phenol = example('Phenol');
  equal(logPType(phenol, phenol.atoms.find((a) => a.el === 8)), 'O2', 'a phenol O counts as an alcohol, as the paper has it');
  equal(logP(make('Na Cl')).missing, ['Sodium'], 'sodium has no contribution of its own, and is said to have none');
  // the carbonyl types: O11 is for two heteroatoms on the carbon, not one, and a carbonyl in an aromatic ring is O8
  const aspirin = example('Aspirin'), ways = logP(aspirin).types;
  equal(aspirin.atoms.filter((a) => a.el === 8).map((a) => ways.get(a)).sort(), ['O10', 'O2', 'O4', 'O9'], 'aspirin: the ester C=O is O9, the acid C=O O10, and the ester O on the ring is an aromatic ether');
  near(logP(aspirin).value, 1.31, 0.01, 'aspirin, measured 1.19');
  const caffeine = example('Caffeine'), cways = logP(caffeine).types;
  ok(caffeine.atoms.filter((a) => a.el === 8).every((a) => cways.get(a) === 'O8'), 'caffeine: a carbonyl in an aromatic ring is O8');
  const urea = example('Urea'), uways = logP(urea).types;
  ok(urea.atoms.filter((a) => a.el === 8).every((a) => uways.get(a) === 'O11'), 'urea: two nitrogens on the carbon make it O11');
  const nitro = arene('N+ O O-', '0-6 6=7 6-8'), nways = logP(nitro).types;
  equal(nways.get(nitro.atoms.find((a) => a.el === 7)), 'N13', 'the nitro N has four bonds counted as the paper counts them');
  // the odd ones the paper has rows for: an azide is not a nitro group, and carbon dioxide is a carbonyl
  const azide = make('C N N+ N-', '0-1 1=2 2=3'), aways = logP(azide).types;
  equal(aways.get(azide.atoms[2]), 'N14', 'the middle N of an azide is N14, not N13');
  const co2 = make('C O O', '0=1 0=2'), c2ways = logP(co2).types;
  ok(co2.atoms.filter((a) => a.el === 8).every((a) => c2ways.get(a) === 'O9'), 'carbon dioxide: both oxygens are O9');
  const co = make('C O', '0#1');
  equal(logPType(co, co.atoms[1]), 'OS', 'carbon monoxide is no ether: the table has no row for it');
});

await test('Rotatable bonds: as PubChem counts them', () => {
  const count = (name) => rotatableBonds(example(name)).count;
  // every one of these is PubChem's own count: the ester bonds of aspirin are there, the amide C–N of paracetamol is not
  equal([count('Aspirin'), count('Caffeine'), count('(S)-Ibuprofen'), count('Benzene'), count('Cholesterol'), count('Sucrose')], [3, 0, 4, 0, 5, 5]);
  equal(count('Paracetamol'), 1, 'paracetamol: the ring to the N turns, the amide C–N does not');
  equal(rotatableBonds(make('C C C C', '0-1 1-2 2-3')).count, 1, 'butane: only the middle bond');
  equal(rotatableBonds(make('C C C', '0#1 1-2')).count, 0, 'propyne: nothing turns at a triple bond');
  equal(rotatableBonds(example('Cyclohexane')).count, 0, 'a ring does not turn');
  const pen = rotatableBonds(example('Penicillin G'));
  equal([pen.count, pen.amides, pen.bonds.length], [4, 1, 4], 'penicillin G: PubChem says 4, with its one amide C–N left out and told');
  ok(pen.bonds.every((b) => b.order === 1 && b.a.el !== 1 && b.b.el !== 1));
});

await test('Fraction Csp³', () => {
  equal(fractionCsp3(example('Benzene')), { value: 0, sp3: 0, carbons: 6 });
  equal(fractionCsp3(example('Cyclohexane')), { value: 1, sp3: 6, carbons: 6 });
  equal(fractionCsp3(example('Aspirin')).value, 0.111, 'only the methyl');
  equal(fractionCsp3(example('Water')).value, null, 'no carbon, no share');
});

await test('Lipinski and Veber: who passes, and what is over', () => {
  for (const name of ['Aspirin', 'Caffeine', 'Paracetamol', '(S)-Ibuprofen', 'Nicotine']) {
    const p = drugProfile(example(name));
    equal([name, p.lipinski.violations, p.veber.pass], [name, 0, true]);
  }
  const chol = drugProfile(example('Cholesterol'));
  equal([chol.lipinski.violations, chol.lipinski.pass, chol.lipinski.rules.filter((r) => !r.ok).map((r) => r.name)], [1, true, ['LogP']], 'cholesterol: too fatty, but one violation is allowed');
  const sugar = drugProfile(example('Sucrose'));
  equal([sugar.lipinski.violations, sugar.lipinski.pass, sugar.veber.pass, sugar.veber.rules[0].ok], [2, false, false, false], 'sucrose: too polar, and over 140 Å²');
  const rules = [...chol.lipinski.rules, ...chol.veber.rules].map((r) => r.name);
  equal(rules, ['Molar mass', 'LogP', 'H-bond donors', 'H-bond acceptors', 'Polar surface', 'Rotatable bonds']);
});

await test('What can be lit in 3D, and what is said about it', () => {
  const m = example('Aspirin'), p = drugProfile(m);
  equal(p.marks.map((x) => x.key), ['tpsa', 'rot', 'hbd', 'hba']);
  const mark = (key) => p.marks.find((x) => x.key === key);
  equal([mark('tpsa').atoms.length, mark('tpsa').atoms.every((a) => a.el === 8)], [4, true]);
  equal([mark('rot').bonds.length, mark('rot').atoms.length], [3, 5]);
  ok(mark('hbd').atoms.some((a) => a.el === 1) && mark('hbd').atoms.some((a) => a.el === 8), 'the H and the O it is on');
  equal(mark('hba').atoms.every((a) => a.el === 8), true);
  equal(drugProfile(example('Benzene')).marks, [], 'nothing polar, nothing to light');
  ok(/63.6 Å² from 4 nitrogen and oxygen atoms/.test(mark('tpsa').says));
});

await test('Small and odd molecules are told, not guessed at', () => {
  equal(drugNone(example('Aspirin')), '');
  ok(/several molecules or ions/.test(drugNone(example('Water dimer'))));
  ok(/nothing on the table/.test(drugNone(new Molecule())));
  ok(/not an organic molecule/.test(drugNotes(example('Water'))), 'water: the rules are for drug candidates');
  ok(/Ertl's table has no area for OH₂/.test(drugNotes(example('Water'))));
  equal(drugNotes(example('Methane')), '', 'methane is organic, and nothing is amiss');
  const methane = drugProfile(example('Methane'));
  equal([methane.lipinski.violations, methane.rotatable.count, methane.fsp3.value, methane.marks.length], [0, 0, 1, 0]);
  ok(/an ion/.test(drugNotes(example('Nitrate'))));
  ok(/amide C–N is left out/.test(drugNotes(example('Penicillin G'))), 'the one amide bond that PubChem does not count is owned up to');
  ok(/ring with a C=O in it/.test(drugNotes(example('Caffeine'))), 'where Vesper lies a few Å² above PubChem, it says so');
});

await test('The radar: six axes, the zone, and the drawing', () => {
  const p = drugProfile(example('Aspirin'));
  equal(p.axes.map((a) => a.key), ['size', 'lipo', 'polar', 'satu', 'flex', 'hbond']);
  equal(p.axes.map((a) => a.ok), [true, true, true, false, true, true], 'aspirin is barely saturated');
  ok(p.axes.every((a) => a.at >= 0 && a.at <= 1 && a.band[0] < a.band[1]));
  const page = drugSvg(p, { page: true, width: 340, height: 180, on: 'tpsa' });
  ok(page.startsWith('<svg xmlns=') && page.includes('var(--accent)'), 'the page draws it in its own colours');
  equal((page.match(/data-act="drug"/g) || []).length, 3, 'the three axes with atoms to light can be tapped');
  const file = drugSvg(p, { title: 'Aspirin', notes: drugNotes(example('Aspirin')) });
  ok(file.includes('<title>Aspirin: estimated drug-likeness profile</title>'), 'a title');
  ok(file.includes('#ffffff') && !file.includes('var('), 'on white, with no colour of the page');
  for (const words of ["Lipinski's Rule of 5: no violation", 'Veber: both rules met', 'LogP: 1.31 (≤ 5) ok', 'Rotatable bonds: 3 (≤ 10) ok', 'Fraction Csp³ 0.11']) ok(file.includes(words), words);
});
