// Acids and bases: which groups are found and with what pKa, the charge at any pH, the isoelectric point, and the molecule in the form of a pH.
import { test, ok, equal, near } from './harness.js';
import { Molecule, hydrogens } from '../src/molecule.js';
import { wantedHydrogens, formulaText, functionalGroups, perceive } from '../src/chem.js';
import { acidSites, acidNone, acidSvg, applyPh, chargeShares, formAt, formNow, formText, isAt, isoelectric, lostAt, meanCharge, shares } from '../src/acidbase.js';
import { fromCentre, moveProton, settle, settings } from '../src/builder.js';
import { toSmiles } from '../src/formats.js';
import { EXAMPLES } from '../src/library.js';
import { Z } from '../src/periodic.js';

const examples = EXAMPLES.flatMap((s) => s.items);
const open = (e) => (e.data ? Molecule.fromJSON(e.data) : fromCentre(...e.build));
const example = (name) => open(examples.find((x) => x.name === name));
/** As in groups.test.js: "C C O" and "0-1 1=2", with the hydrogens filled in. */
const make = (atoms, bonds = '') => {
  const m = new Molecule();
  for (const t of atoms.split(' ')) { const [, sym, q] = /^([A-Z][a-z]?)([+-]?)$/.exec(t); m.addAtom(Z[sym], [m.atoms.length, 0, 0], { '+': 1, '-': -1 }[q] || 0); }
  for (const t of bonds.split(' ').filter(Boolean)) { const [, a, k, b] = /^(\d+)([-=#])(\d+)$/.exec(t); m.addBond(m.atoms[a], m.atoms[b], { '-': 1, '=': 2, '#': 3 }[k]); }
  for (const a of [...m.atoms]) for (let k = wantedHydrogens(a) - hydrogens(a).length; k > 0; k--) m.addBond(a, m.addAtom(1, [a.i, 1, k]));
  return m;
};
const told = (mol) => acidSites(mol).map((s) => [s.name, ...s.pkas]);
const RING = '0=1 1-2 2=3 3-4 4=5 5-0';

await test('acids and bases: the groups of the examples and their pKa', () => {
  for (const [name, want] of Object.entries({
    'Acetic acid': [['Carboxylic acid', 4.8]], Aspirin: [['Carboxylic acid', 3.5]], '(S)-Ibuprofen': [['Carboxylic acid', 4.8]], 'Salicylic acid': [['Carboxylic acid', 3], ['Phenol', 13]],
    Methylamine: [['Amine', 10.6]], Ammonia: [['Ammonia', 9.2]], Ammonium: [['Ammonia', 9.2]], Aniline: [['Aromatic amine', 4.6]], Phenol: [['Phenol', 10]], Pyridine: [['Pyridine-type N', 5.2]],
    Glycine: [['Carboxylic acid', 2.3], ['Amine', 9.6]], 'L-Phenylalanine': [['Carboxylic acid', 2.3], ['Amine', 9.6]], 'L-Cysteine': [['Carboxylic acid', 2.3], ['Thiol', 8.3], ['Amine', 9.6]],
    'Citric acid': [['Carboxylic acid', 2.4], ['Carboxylic acid', 4.8], ['Carboxylic acid', 6.2]], 'L-Tartaric acid': [['Carboxylic acid', 3.1], ['Carboxylic acid', 4.5]],
    Adenine: [['Pyridine-type N', 4.2]], Cytosine: [['Pyridine-type N', 4.5]], Guanine: [['Imidazole-type N', 3.2]], Thymine: [['Imide', 9.7]], Caffeine: [['Imidazole-type N', 0.6]],
    'Vitamin C': [['Enediol', 4.1, 11.6]], Nicotine: [['Pyridine-type N', 3.2], ['Amine', 8.5]], 'Penicillin G': [['Carboxylic acid', 3.4]], Paracetamol: [['Phenol', 10]], Vanillin: [['Phenol', 7.8]],
    Dopamine: [['Phenol', 9.3], ['Amine', 9.8], ['Phenol', 13]], Carbonate: [['Carbonic acid', 6.4, 10.3]], Phosphate: [['Phosphate', 2.1, 7.2, 12.3]], Sulfate: [['Sulfuric acid', -3, 2]],
    Methane: [], Benzene: [], Ethanol: [], Acetamide: [], Urea: [], Acetonitrile: [], Water: [], Nitrate: [], 'Ethyl acetate': [], 'α-D-Glucose': [], Cholesterol: [],
  })) equal(told(example(name)), want, name);
});

await test('acids and bases: other groups, and what moves a pKa', () => {
  for (const [name, atoms, bonds, want] of [
    ['formic acid', 'C O O', '0=1 0-2', [['Carboxylic acid', 3.8]]],
    ['trifluoroacetic acid', 'C C O O F F F', '0-1 1=2 1-3 0-4 0-5 0-6', [['Carboxylic acid', 0.6]]],
    ['pyruvic acid', 'C C O C O O', '0-1 1=2 1-3 3=4 3-5', [['Carboxylic acid', 2.5]]],
    ['lactic acid', 'C C O C O O', '0-1 1-2 1-3 3=4 3-5', [['Carboxylic acid', 3.8]]],
    ['succinic acid', 'O C O C C C O O', '0-1 1=2 1-3 3-4 4-5 5=6 5-7', [['Carboxylic acid', 4.1], ['Carboxylic acid', 5.5]]],
    ['glutamic acid', 'N C C O O C C C O O', '0-1 1-2 2=3 2-4 1-5 5-6 6-7 7=8 7-9', [['Carboxylic acid', 2.3], ['Carboxylic acid', 4.1], ['Amine', 9.6]]],
    ['histidine', 'N C C O O C C N C N C', '0-1 1-2 2=3 2-4 1-5 5-6 6=10 10-9 9-8 8=7 7-6', [['Carboxylic acid', 2.3], ['Imidazole-type N', 6.1], ['Amine', 9.6]]],
    ['arginine side chain', 'C N C N N', '0-1 1-2 2=3 2-4', [['Guanidine', 12.5]]],
    ['acetamidine', 'C C N N', '0-1 1=2 1-3', [['Amidine', 11.5]]],
    ['imidazole', 'N C N C C', '0-1 1=2 2-3 3=4 4-0', [['Imidazole-type N', 7]]],
    ['ethylenediamine', 'N C C N', '0-1 1-2 2-3', [['Amine', 7], ['Amine', 9.9]]],
    ['ethanolamine', 'N C C O', '0-1 1-2 2-3', [['Amine', 9.7]]],
    ['methyl phosphate', 'C O P O O O', '0-1 1-2 2=3 2-4 2-5', [['Phosphate', 1.5, 6.5]]],
    ['dimethyl phosphate', 'C O P O O O C', '0-1 1-2 2=3 2-4 2-5 5-6', [['Phosphate', 1.5]]],
    ['methanesulfonic acid', 'C S O O O', '0-1 1=2 1=3 1-4', [['Sulfonic acid', -2]]],
    ['4-nitrophenol', 'C C C C C C O N+ O O-', `${RING} 0-6 3-7 7=8 7-9`, [['Phenol', 7.1]]],
    ['4-nitroaniline', 'C C C C C C N N+ O O-', `${RING} 0-6 3-7 7=8 7-9`, [['Aromatic amine', 1]]],
    ['thiophenol', 'C C C C C C S', `${RING} 0-6`, [['Thiol', 6.6]]],
    ['ethanethiol', 'C C S', '0-1 1-2', [['Thiol', 10.5]]],
    ['trimethyloctylammonium, no H to lose', 'C N+ C C C', '0-1 1-2 1-3 1-4', []],
    ['picolinic acid', 'C N C C C C C O O', '0=1 1-2 2=3 3-4 4=5 5-0 0-6 6=7 6-8', [['Carboxylic acid', 1], ['Pyridine-type N', 4.9]]],
    ['nicotinic acid', 'C C N C C C C O O', '0=1 1-2 2=3 3-4 4=5 5-0 0-6 6=7 6-8', [['Carboxylic acid', 2.1], ['Pyridine-type N', 4.9]]],
    ['nicotinamide', 'C C N C C C C O N', '0=1 1-2 2=3 3-4 4=5 5-0 0-6 6=7 6-8', [['Pyridine-type N', 3.4]]],
    ['N-phenylglycine', 'C C C C C C N C C O O', `${RING} 0-6 6-7 7-8 8=9 8-10`, [['Carboxylic acid', 3.4], ['Aromatic amine', 4.6]]],
    ['piperazine', 'N C C N C C', '0-1 1-2 2-3 3-4 4-5 5-0', [['Amine', 5.4], ['Amine', 10.3]]],
    ['diethylenetriamine', 'N C C N C C N', '0-1 1-2 2-3 3-4 4-5 5-6', [['Amine', 3.8], ['Amine', 9.9], ['Amine', 9.9]]],
    ['pyrophosphoric acid', 'P O O O O P O O O', '0=1 0-2 0-3 0-4 4-5 5=6 5-7 5-8', [['Phosphate', 0.9, 6.6], ['Phosphate', 2, 9.4]]],
    ['uric acid', 'N C O N C C C O N C O N', '0-1 1=2 1-3 3-4 4=5 5-6 6=7 6-0 5-8 8-9 9=10 9-11 11-4', [['Uric acid N–H', 5.4, 10.3]]],
    ['2,4-diaminopyrimidine', 'N C N C C C N N', '0=1 1-2 2=3 3-4 4=5 5-0 1-6 3-7', [['Pyridine-type N', 7.1]]],
    ['metformin', 'C N C C N N C N N', '0-1 1-2 1-3 3=4 3-5 5=6 6-7 6-8', [['Guanidine', 12.5]]],
    ['metformin with its H⁺', 'C N C C N+ N C N N', '0-1 1-2 1-3 3=4 3-5 5=6 6-7 6-8', [['Guanidine', 12.5]]],
    ['hydrogen chloride', 'Cl', '', [['Hydrogen chloride', -6]]], ['chloride', 'Cl-', '', [['Hydrogen chloride', -6]]],
    ['histidine with its double bond the other way', 'N C C O O C C N C N C', '0-1 1-2 2=3 2-4 1-5 5-6 6=10 10-9 9=8 8-7 7-6', [['Carboxylic acid', 2.3], ['Imidazole-type N', 6.1], ['Amine', 9.6]]],
    ['4-aminobenzoic acid', 'C C C C C C N C O O', `${RING} 0-6 3-7 7=8 7-9`, [['Aromatic amine', 2.4], ['Carboxylic acid', 4.2]]],
    ['a phenylpiperazine', 'C C C C C C N C C N C C', `${RING} 0-6 6-7 7-8 8-9 9-10 10-11 11-6`, [['Aromatic amine', 4.6], ['Amine', 8.8]]],
    ['a cysteine in a peptide', 'C C O N C C O N C S', '0-1 1=2 1-3 3-4 4-5 5=6 5-7 4-8 8-9', [['Thiol', 8.3]]],
    ['barbituric acid with two methyls', 'N C O N C O C C O C C', '0-1 1=2 1-3 3-4 4=5 4-6 6-7 7=8 7-0 6-9 6-10', [['Imide', 8], ['Imide', 12.7]]],
    ['an enamine', 'C C N', '0=1 1-2', []],
    ['methyl carbamate', 'C O C O N', '0-1 1-2 2=3 2-4', []],
  ]) equal(told(make(atoms, bonds)), want, name);
});

await test('acids and bases: what the shape and the drawing say', () => {
  const four = (side) => { const m = make('C C C C O O O O', '0-1 1=2 2-3 0=4 0-5 3=6 3-7'), at = [[-1.2, 1.2, 0], [0, 0, 0], [1.3, 0, 0], [2.5, 1.2 * side, 0]]; at.forEach((p, i) => { m.atoms[i].p = p; }); return m; };
  equal([told(four(1)), told(four(-1))], [[['Carboxylic acid', 1.9], ['Carboxylic acid', 6.2]], [['Carboxylic acid', 3], ['Carboxylic acid', 4.4]]], 'maleic and fumaric acid');
  // ascorbate with its charge on either O, and with none, comes to the same
  const vitamin = example('Vitamin C'), [site] = acidSites(vitamin);
  for (const o of site.donors) {
    const mol = vitamin.clone();
    moveProton(mol, mol.atoms[o.i], -1);
    equal([2, 7.4, 13].map((v) => { const m = mol.clone(); applyPh(m, v); return m.atoms.reduce((s, a) => s + a.q, 0); }), [0, -1, -2], `ascorbate drawn with O⁻ at atom ${o.i}`);
  }
  // a hydrochloride written as base and HCl becomes the salt
  const salt = make('C C N Cl', '0-1 1-2');
  applyPh(salt, 7.4);
  equal([salt.atoms.map((a) => a.q).filter(Boolean), formNow(salt)], [[1, -1], { net: 0, both: false, zwitterion: false }], 'ethylamine hydrochloride');
  // one pH after another finds the same groups, whatever the first did
  for (const [atoms, bonds] of [['C N C C C C C O O', '0=1 1-2 2=3 3-4 4=5 5-0 0-6 6=7 6-8'], ['C C C C C C N C C O O', `${RING} 0-6 6-7 7-8 8=9 8-10`], ['C N C C N N C N N', '0-1 1-2 1-3 3=4 3-5 5=6 6-7 6-8'],
    ['N C O N C C C O N C O N', '0-1 1=2 1-3 3-4 4=5 5-6 6=7 6-0 5-8 8-9 9=10 9-11 11-4'], ['P O O O O P O O O', '0=1 0-2 0-3 0-4 4-5 5=6 5-7 5-8'], ['N C C N C C N', '0-1 1-2 2-3 3-4 4-5 5-6'], ['C C N Cl', '0-1 1-2']]) {
    const mol = make(atoms, bonds), first = told(mol);
    for (const ph of [3, 0, 14, 7.4, 1.5, 9, 0]) {
      applyPh(mol, ph);
      equal([told(mol), isAt(mol, ph), mol.atoms.reduce((s, a) => s + a.q, 0)], [first, true, formAt(mol, ph).net], `${atoms} at pH ${ph}`);
    }
  }
});

await test('acids and bases: every example keeps its groups and pKa in all its forms, and comes back', () => {
  for (const e of examples) {
    const mol = open(e), first = told(mol), atoms = mol.atoms.filter((a) => a.el !== 1).length, q0 = mol.atoms.reduce((s, a) => s + a.q, 0);
    if (!first.length) { ok(acidNone(mol), e.name); continue; }
    equal(acidNone(mol), '', e.name);
    const total = () => mol.atoms.reduce((s, a) => s + a.q, 0), hs = () => mol.atoms.filter((a) => a.el === 1).length, free = hs() - q0;
    for (const ph of [0, 14, 7.4, 3, 10, 5, 0]) {
      applyPh(mol, ph);
      equal(told(mol), first, `${e.name} at pH ${ph}`);
      ok(isAt(mol, ph), `${e.name} is at pH ${ph}`);
      equal([total(), mol.atoms.filter((a) => a.el !== 1).length, hs() - total()], [formAt(mol, ph).net, atoms, free], `${e.name} at pH ${ph}: charge, atoms, and an H for each charge`);
      for (const a of mol.atoms) if (acidSites(mol).some((s) => s.donors.includes(a))) equal(hydrogens(a).length, wantedHydrogens(a), `${e.name} at pH ${ph}: the H of atom ${a.i}`);
      equal(applyPh(mol, ph), 0, `${e.name}: nothing more to do at pH ${ph}`);
    }
  }
});

await test('acids and bases: glycine is a cation, a zwitterion and an anion', () => {
  const mol = example('Glycine');
  equal([formText(formNow(mol)), formNow(mol).both], ['net charge 0', false], 'as it is drawn');
  equal([2, 7.4, 12].map((v) => formText(formAt(mol, v))), ['net charge +1', 'zwitterion, net charge 0', 'net charge −1'], 'forms');
  near(isoelectric(mol), 5.95, 0.01, 'isoelectric point');
  equal(applyPh(mol, 7.4), 2, 'two H⁺ move');
  settle(mol);
  equal([formulaText(mol), functionalGroups(mol).map((g) => g.name)], ['C₂H₅NO₂', ['Carboxylate', 'Ammonium']], 'zwitterion');
  const n = mol.atoms.find((a) => a.el === 7), o = mol.atoms.find((a) => a.q === -1), d = perceive(mol);
  equal([n.q, hydrogens(n).length, d.atom[n.i].lp, d.atom[n.i].shape, o.el, d.atom[o.i].lp], [1, 3, 0, 'tetrahedral', 8, 3], 'N⁺ and O⁻');
  equal(toSmiles(mol).replace(/[^+-]/g, '').split('').sort().join(''), '+-', 'SMILES has both charges');
});

await test('acids and bases: charges of larger molecules', () => {
  const lysine = () => make('N C C O O C C C C N', '0-1 1-2 2=3 2-4 1-5 5-6 6-7 7-8 8-9');
  equal(formAt(lysine(), 7.4), { net: 1, both: true, zwitterion: false }, 'lysine at 7.4');
  near(isoelectric(lysine()), 10.1, 0.01, 'pI of lysine');
  equal(formText(formAt(lysine(), 7.4)), 'net charge +1, with + and − in one molecule', 'in words');
  const betaine = make('C N+ C C C C O O', '0-1 1-2 1-3 1-4 4-5 5=6 5-7');
  equal([formAt(betaine, 1), formAt(betaine, 7)], [{ net: 1, both: false, zwitterion: false }, { net: 0, both: true, zwitterion: true }], 'an N⁺ that never changes counts');
  equal(formAt(make('C C C C C C C O O N+ O O-', `${RING} 0-6 6=7 6-8 3-9 9=10 9-11`), 7).both, false, 'the + of a nitro group does not');
  const salt = make('C C O O- Na+', '0-1 1=2 1-3');
  equal([formAt(salt, 7), isoelectric(salt)], [{ net: 0, both: false, zwitterion: false }, null], 'a salt is no zwitterion');
  equal(isoelectric(example('Acetic acid')), null, 'an acid alone has no isoelectric point');
});

await test('acids and bases: the curves', () => {
  const acid = example('Acetic acid'), [site] = acidSites(acid);
  near(meanCharge(acid, 4.8), -0.5, 1e-9, 'half at the pKa');
  equal([lostAt(site, 4.8), lostAt(site, 4.9)], [0, 1], 'the form changes above it');
  near(shares(site, 6.8)[1], 0.990, 0.001, 'two units above');
  for (const name of ['Phosphate', 'Citric acid', 'L-Cysteine', 'Dopamine']) {
    const mol = example(name);
    for (let ph = 0, was = Infinity; ph <= 14; ph += 0.5) {
      const all = [...chargeShares(mol, ph)], mean = meanCharge(mol, ph);
      near(all.reduce((s, [, x]) => s + x, 0), 1, 1e-9, `${name}: the shares make one`);
      near(all.reduce((s, [q, x]) => s + q * x, 0), mean, 1e-9, `${name}: and give the mean charge`);
      ok(mean <= was, `${name}: the charge only falls`);
      was = mean;
    }
  }
  for (const forms of [false, true]) for (const width of [326, 584]) {
    const svg = acidSvg(example('Glycine'), { ph: 7.4, width, height: 120, forms, title: '<x>' });
    equal([/NaN|undefined|Infinity/.test(svg), svg.includes('<x>'), new DOMParser().parseFromString(svg, 'image/svg+xml').querySelectorAll('.curve').length], [false, false, forms ? 3 : 1], `chart ${width}, ${forms}`);
  }
});

await test('acids and bases: also when hydrogens do not look after themselves', () => {
  settings.autoH = false;
  try {
    const mol = example('Glycine');
    applyPh(mol, 7.4);
    equal([formulaText(mol), formNow(mol).zwitterion], ['C₂H₅NO₂', true], 'zwitterion');
  } finally { settings.autoH = true; }
  equal([acidNone(example('Methane')).slice(0, 24), acidNone(example('Hydronium')).slice(0, 14)], ['No common acid or base h', 'pH is measured'], 'words when there is none');
});
