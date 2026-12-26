// Which functional groups a molecule has, which atoms and bonds are theirs, and what must not be counted twice.
import { test, ok, equal } from './harness.js';
import { Molecule, hydrogens } from '../src/molecule.js';
import { functionalGroups, GROUP_KINDS, wantedHydrogens } from '../src/chem.js';
import { fromCentre } from '../src/builder.js';
import { EXAMPLES, GROUPS } from '../src/library.js';
import { Z, EL } from '../src/periodic.js';

const example = (name) => {
  const e = EXAMPLES.flatMap((s) => s.items).find((x) => x.name === name);
  return e.data ? Molecule.fromJSON(e.data) : fromCentre(...e.build);
};
/** "Ester, Aromatic ring 2" */
const names = (mol) => {
  const n = new Map();
  for (const g of functionalGroups(mol)) n.set(g.name, (n.get(g.name) || 0) + 1);
  return [...n].map(([k, c]) => (c > 1 ? `${k} ${c}` : k)).join(', ');
};
/** A molecule from its heavy atoms ("C C O- N+") and bonds ("0-1 1=2 2#3"), with its hydrogens filled in. No shape is needed here. */
const make = (atoms, bonds = '') => {
  const m = new Molecule();
  for (const t of atoms.split(' ')) { const [, sym, q] = /^([A-Z][a-z]?)([+-]?)$/.exec(t); m.addAtom(Z[sym], [m.atoms.length, 0, 0], { '+': 1, '-': -1 }[q] || 0); }
  for (const t of bonds.split(' ').filter(Boolean)) { const [, a, k, b] = /^(\d+)([-=#])(\d+)$/.exec(t); m.addBond(m.atoms[a], m.atoms[b], { '-': 1, '=': 2, '#': 3 }[k]); }
  for (const a of [...m.atoms]) for (let k = wantedHydrogens(a) - hydrogens(a).length; k > 0; k--) m.addBond(a, m.addAtom(1, [a.i, 1, k]));
  return m;
};
/** The atoms of the groups of one kind, as "C O O H". */
const atoms = (mol, name) => functionalGroups(mol).filter((g) => g.name === name).map((g) => g.atoms.map((a) => EL[a.el].sym).join(' '));

await test('functional groups of the examples', () => {
  const want = {
    Methane: '', Ethane: '', Water: '', Ammonia: '', 'Carbon dioxide': '', Cyclohexane: '', Ammonium: '', Carbonate: '',
    Ethanol: 'Alcohol', Benzene: 'Aromatic ring', Phenol: 'Phenol, Aromatic ring', Acetone: 'Ketone', 'Acetic acid': 'Carboxylic acid',
    'Ethyl acetate': 'Ester', Acetamide: 'Amide', Methylamine: 'Amine', Acetonitrile: 'Nitrile', 'Diethyl ether': 'Ether', Aniline: 'Amine, Aromatic ring',
    Chloroform: 'Halide 3', Ethene: 'Alkene', Ethyne: 'Alkyne', Pyridine: 'Aromatic ring', Naphthalene: 'Aromatic ring 2', Urea: 'Amide',
    Aspirin: 'Carboxylic acid, Ester, Aromatic ring', Paracetamol: 'Amide, Phenol, Aromatic ring', '(S)-Ibuprofen': 'Carboxylic acid, Aromatic ring',
    Caffeine: 'Amide 2, Aromatic ring 2', 'L-Alanine': 'Carboxylic acid, Amine', 'L-Cysteine': 'Carboxylic acid, Thiol, Amine',
    Vanillin: 'Aldehyde, Phenol, Ether, Aromatic ring', 'Vitamin C': 'Ester, Alcohol 2, Enol 2, Alkene', '(R)-Carvone': 'Ketone, Alkene 2',
    Adrenaline: 'Alcohol, Phenol 2, Amine, Aromatic ring', 'β-D-Glucose': 'Alcohol 5, Ether', Nicotine: 'Amine, Aromatic ring',
    'Penicillin G': 'Carboxylic acid, Amide 2, Thioether, Aromatic ring', '(R)-Thalidomide': 'Amide 4, Aromatic ring', Phosphate: 'Phosphate',
  };
  for (const [name, groups] of Object.entries(want)) equal(names(example(name)), groups, name);
});

await test('functional groups: those that Vesper attaches are found', () => {
  const want = { Carboxyl: 'Carboxylic acid', Aldehyde: 'Aldehyde', Nitro: 'Nitro', 'Sulfonic acid': 'Sulfonic acid', Phosphate: 'Phosphate', Trifluoromethyl: 'Halide 3', Vinyl: 'Alkene', Ethynyl: 'Alkyne' };
  for (const [name, groups] of Object.entries(want)) equal(names(Molecule.fromJSON(GROUPS.find((g) => g.name === name).data)), groups, name);
});

await test('functional groups: what is one group is not told as two', () => {
  for (const [what, a, b, groups] of [
    ['acetate', 'C C O O-', '0-1 1=2 1-3', 'Carboxylate'],
    ['acetic anhydride', 'C C O O C O C', '0-1 1=2 1-3 3-4 4=5 4-6', 'Acid anhydride'],
    ['acetyl chloride', 'C C O Cl', '0-1 1=2 1-3', 'Acyl halide'],
    ['ethyl chloroformate', 'C O C O Cl', '0-1 1-2 2=3 2-4', 'Acyl halide'],
    ['carbamoyl chloride', 'N C O Cl', '0-1 1=2 1-3', 'Acyl halide'],
    ['the ion of a carbamate salt', 'N C O O-', '0-1 1=2 1-3', 'Carbamate'],
    ['a carbamate', 'C O C O N', '0-1 1-2 2=3 2-4', 'Carbamate'],
    ['carbamic acid', 'O C O N', '0-1 1=2 1-3', 'Carboxylic acid'],
    ['carbonic acid', 'O C O O', '0-1 1=2 1-3', ''],
    ['dimethyl carbonate', 'C O C O O C', '0-1 1-2 2=3 2-4 4-5', 'Ester'],
    ['a thioester', 'C C O S C', '0-1 1=2 1-3 3-4', 'Thioester'],
    ['succinimide', 'C C C O N C O', '0-1 1-2 2=3 2-4 4-5 5=6 5-0', 'Amide 2'],
    ['formaldehyde', 'C O', '0=1', 'Aldehyde'],
    ['ethylene oxide', 'C C O', '0-1 1-2 2-0', 'Ether'],
    ['dimethyl sulfone', 'C S O O C', '0-1 1=2 1=3 1-4', 'Sulfonyl'],
    ['methanesulfonamide', 'C S O O N', '0-1 1=2 1=3 1-4', 'Sulfonamide'],
    ['mesylate', 'C S O O O-', '0-1 1=2 1=3 1-4', 'Sulfonate'],
    ['methyl mesylate', 'C S O O O C', '0-1 1=2 1=3 1-4 4-5', 'Sulfonate'],
    ['dimethyl sulfate', 'C O S O O O C', '0-1 1-2 2=3 2=4 2-5 5-6', 'Sulfate'],
    ['methyl nitrate', 'C O N+ O O-', '0-1 1-2 2=3 2-4', ''],
    ['nitromethane', 'C N+ O O-', '0-1 1=2 1-3', 'Nitro'],
    ['tetramethylammonium', 'C N+ C C C', '0-1 1-2 1-3 1-4', 'Ammonium'],
    ['acetamidine', 'C C N N', '0-1 1=2 1-3', ''],
    ['thioacetamide', 'C C S N', '0-1 1=2 1-3', ''],
    ['hydrogen peroxide', 'O O', '0-1', ''],
    ['hydrogen cyanide', 'C N', '0#1', ''],
  ]) equal(names(make(a, b)), groups, what);
  equal(names(make('C O P O O O P O O O', '0-1 1-2 2=3 2-4 2-5 5-6 6=7 6-8 6-9')), 'Phosphate 2', 'a diphosphate');
});

await test('functional groups: S drawn with charges instead of S=O', () => {
  const s = (rest) => { const m = make(`C S O- O- ${rest}`, '0-1 1-2 1-3 1-4'); m.atoms[1].q = 2; m.touch(); return names(m); };
  equal([s('C'), s('N'), s('O'), s('O-')], ['Sulfonyl', 'Sulfonamide', 'Sulfonic acid', 'Sulfonate']);
});

await test('functional groups: the atoms and the bonds of each', () => {
  const aspirin = example('Aspirin');
  equal([atoms(aspirin, 'Carboxylic acid'), atoms(aspirin, 'Ester'), atoms(aspirin, 'Aromatic ring')], [['C O O H'], ['C O O'], ['C C C C C C']]);
  const [acid, ester] = functionalGroups(aspirin);
  ok(!acid.atoms.some((a) => ester.atoms.includes(a)), 'the acid and the ester are apart');
  equal(functionalGroups(aspirin).map((g) => g.bonds.length), [3, 2, 6]);
  equal([atoms(example('Ethanol'), 'Alcohol'), atoms(example('Paracetamol'), 'Amide'), atoms(example('Chloroform'), 'Halide')], [['O H'], ['C O N H'], ['Cl C', 'Cl C', 'Cl C']]);
  equal(functionalGroups(make('C C O', '0-1 1-2 2-0'))[0].bonds.length, 2, 'the C–C of an epoxide is no part of the ether');
  for (const e of EXAMPLES.flatMap((s) => s.items)) {
    const m = example(e.name);
    for (const g of functionalGroups(m)) {
      ok(GROUP_KINDS[g.name], g.name);
      ok(g.atoms.every((a) => m.atoms.includes(a)) && new Set(g.atoms).size === g.atoms.length, `${e.name}: atoms of ${g.name}`);
      ok(g.bonds.every((b) => m.bonds.includes(b) && g.atoms.includes(b.a) && g.atoms.includes(b.b)), `${e.name}: bonds of ${g.name}`);
    }
  }
});
