// The mass spectrum: masses and isotope patterns beside known ones, the fragments a student looks for, and the drawing.
import { test, ok, equal, near, note } from './harness.js';
import { Molecule, hydrogens } from '../src/molecule.js';
import { wantedHydrogens } from '../src/chem.js';
import { massSpectrum, msNone, msNotes, msSvg, layMs, nitrogenRule, monoisotopicMass, nominalMass, isotopePattern, ELECTRON, peakText, lossText } from '../src/ms.js';
import { fromCentre } from '../src/builder.js';
import { EXAMPLES } from '../src/library.js';
import { Z } from '../src/periodic.js';

const examples = EXAMPLES.flatMap((s) => s.items);
const example = (name) => {
  const e = examples.find((x) => x.name === name);
  return e.data ? Molecule.fromJSON(e.data) : fromCentre(...e.build);
};
/** As in groups.test.js: "C C O" and "0-1 1=2", with the hydrogens filled in. */
const make = (atoms, bonds = '') => {
  const m = new Molecule();
  for (const t of atoms.split(' ')) { const [, sym, q] = /^([A-Z][a-z]?)([+-]?)$/.exec(t); m.addAtom(Z[sym], [m.atoms.length, (m.atoms.length % 2) * 0.8, 0], { '+': 1, '-': -1 }[q] || 0); }
  for (const t of bonds.split(' ').filter(Boolean)) { const [, a, k, b] = /^(\d+)([-=#])(\d+)$/.exec(t); m.addBond(m.atoms[a], m.atoms[b], { '-': 1, '=': 2, '#': 3 }[k]); }
  for (const a of [...m.atoms]) for (let k = wantedHydrogens(a) - hydrogens(a).length; k > 0; k--) m.addBond(a, m.addAtom(1, [a.p[0], a.p[1] + (k > 1 ? 1 : -1), k]));
  return m;
};
const RING = '0=1 1-2 2=3 3-4 4=5 5-0';
const arene = (atoms = '', bonds = '') => make(`C C C C C C ${atoms}`.trim(), `${RING} ${bonds}`);
const M = (m) => massSpectrum(m).peaks.find((p) => p.key === 'M');
const ofM = (m, off) => massSpectrum(m).peaks.find((p) => p.off === off)?.ofM || 0;
const fragments = (m) => massSpectrum(m).peaks.filter((p) => p.off === null);
const at = (m, mz) => fragments(m).find((p) => p.mz === mz);
const base = (m) => massSpectrum(m).peaks.find((p) => p.base !== false).base;

await test('MS: monoisotopic and nominal masses', () => {
  for (const [name, mono, nominal] of [['Ethanol', 46.0419, 46], ['Chloroform', 117.9144, 118], ['Benzene', 78.047, 78], ['Aspirin', 180.0423, 180], ['Caffeine', 194.0804, 194], ['Cholesterol', 386.3549, 386], ['Penicillin G', 334.0987, 334], ['Sucrose', 342.1162, 342]]) {
    const s = massSpectrum(example(name));
    near(s.mono, mono, 0.0002, name); equal(s.nominal, nominal, name);
    near(M(example(name)).exact, mono - ELECTRON, 0.0002, `${name}: the ion lacks an electron`);
  }
  const bromobenzene = arene('Br', '0-6');
  near(massSpectrum(bromobenzene).mono, 155.9575, 0.0002);
  equal(massSpectrum(bromobenzene).nominal, 156);
});

await test('MS: isotope patterns', () => {
  // chlorine 3:1, bromine 1:1, and what follows for several of them
  const chlorobenzene = arene('Cl', '0-6'), bromobenzene = arene('Br', '0-6');
  near(ofM(chlorobenzene, 2), 32.2, 0.3, 'one Cl: about 3 to 1');
  near(ofM(bromobenzene, 2), 97.5, 0.3, 'one Br: about 1 to 1');
  near(ofM(bromobenzene, 1), 6.6, 0.1);
  const chloroform = example('Chloroform');
  near(ofM(chloroform, 2), 96, 0.3, 'three Cl: 27 : 27 : 9 : 1'); near(ofM(chloroform, 4), 30.7, 0.3); near(ofM(chloroform, 6), 3.3, 0.1);
  equal(massSpectrum(chloroform).peaks.filter((p) => [2, 4, 6].includes(p.off)).map((p) => p.how), ['with one ³⁷Cl', 'with two ³⁷Cl', 'with three ³⁷Cl']);
  const dibromomethane = make('C Br Br', '0-1 0-2');
  near(ofM(dibromomethane, 2), 194.6, 0.6, 'two Br: 1 : 2 : 1'); near(ofM(dibromomethane, 4), 94.6, 0.6);
  near(ofM(example('Caffeine'), 1), 10.3, 0.2, 'eight C, four N');
  near(ofM(example('Cholesterol'), 1), 29.8, 0.3, '27 C');
  near(ofM(make('C C S', '0-1 1-2'), 2), 4.6, 0.2, 'one S: over 4 %');
  near(ofM(make('C Si C C C', '0-1 1-2 1-3 1-4'), 1), 9.5, 0.3, 'Si has two heavier isotopes');
  near(ofM(example('Boron trifluoride'), -1), 24.8, 0.2, 'the lighter ¹⁰B');
  equal(massSpectrum(example('Boron trifluoride')).peaks[0].name, 'M−1');
  // the whole of it is one, and its mean is the mass that a balance shows
  for (const [name, mean] of [['Aspirin', 180.159], ['Chloroform', 119.37], ['Beryllium chloride', 79.91]]) {
    const p = isotopePattern(example(name).atoms);
    near(p.reduce((s, l) => s + l.p, 0), 1, 1e-6, name); near(p.reduce((s, l) => s + l.p * l.mass, 0), mean, 0.03, name);
  }
  // the lit atoms of M+1 are the carbons, of M+2 the halogen
  equal([...new Set(massSpectrum(bromobenzene).peaks.find((p) => p.key === 'M+1').atoms.map((a) => a.el))], [6]);
  equal(massSpectrum(bromobenzene).peaks.find((p) => p.key === 'M+2').atoms.map((a) => a.el), [35]);
});

await test('MS: the nitrogen rule', () => {
  equal(nitrogenRule(example('Paracetamol')), 'M is odd (151), so the number of N is odd: here 1.');
  equal(nitrogenRule(example('Caffeine')), 'M is even (194), so there is no N or an even number: here 4.');
  equal(nitrogenRule(example('Ethanol')), 'M is even (46), so there is no N or an even number: here none.');
  ok(/^Does not hold here: 30 is even with 1 N/.test(nitrogenRule((() => { const m = new Molecule(); m.addBond(m.addAtom(7, [0, 0, 0]), m.addAtom(8, [1.15, 0, 0]), 2); return m; })())), 'NO is a radical');
  // beryllium has an even valence and an odd mass, as nitrogen has the other way round
  for (const e of examples) { const m = example(e.name); if (!msNone(m) && !massSpectrum(m).charge && e.name !== 'Beryllium chloride') ok(!/^Does not/.test(nitrogenRule(m)), e.name); }
});

await test('MS: the base peaks and fragments of measured spectra', () => {
  // [m/z of the highest peak, other clear peaks] as in NIST's collection
  const salicylic = example('Salicylic acid');
  for (const [name, m, top, more] of [
    ['ethanol', example('Ethanol'), 31, [45]], ['acetone', example('Acetone'), 43, [15]], ['acetic acid', example('Acetic acid'), [43, 45], [43, 45]], ['ethyl acetate', example('Ethyl acetate'), 43, []],
    ['diethyl ether', example('Diethyl ether'), [31, 59], [31, 59, 29]], ['2-butanol', example('(R)-2-Butanol'), 45, [59]], ['methylamine', example('Methylamine'), 30, []], ['butane', example('Butane'), 43, [29]],
    ['toluene', example('Toluene'), 91, [65]], ['benzene', example('Benzene'), 78, [77, 52]], ['phenol', example('Phenol'), 94, [66, 65]], ['aniline', example('Aniline'), 93, [66]], ['pyridine', example('Pyridine'), 79, [52]],
    ['naphthalene', example('Naphthalene'), 128, [102]], ['cyclohexane', example('Cyclohexane'), 56, []], ['chloroform', example('Chloroform'), 83, [47]], ['aspirin', example('Aspirin'), 120, [138, 92, 43]], ['salicylic acid', salicylic, [92, 120], [92, 120]],
    ['paracetamol', example('Paracetamol'), 109, [43, 80]], ['caffeine', example('Caffeine'), 194, [109]], ['nicotine', example('Nicotine'), 84, [161]], ['glycine', example('Glycine'), 30, []], ['alanine', example('L-Alanine'), 44, []],
    ['limonene', example('(R)-Limonene'), 68, [121]], ['carvone', example('(R)-Carvone'), 82, []], ['vanillin', example('Vanillin'), 151, [123]], ['dopamine', example('Dopamine'), 124, [123, 30]], ['adrenaline', example('Adrenaline'), 44, []],
    ['capsaicin', example('Capsaicin'), 137, []], ['sulfur hexafluoride', example('Sulfur hexafluoride'), 127, []], ['ibuprofen', example('(S)-Ibuprofen'), [161, 163], [161, 163]],
    ['bromobenzene', arene('Br', '0-6'), 77, [51]], ['chlorobenzene', arene('Cl', '0-6'), 112, [77]], ['ethylbenzene', arene('C C', '0-6 6-7'), 91, []], ['acetophenone', arene('C O C', '0-6 6=7 6-8'), 105, [77, 43]],
    ['benzaldehyde', arene('C O', '0-6 6=7'), [105, 106], [77]], ['benzoic acid', arene('C O O', '0-6 6=7 6-8'), 105, [77]], ['nitrobenzene', arene('N+ O O-', '0-6 6=7 6-8'), 77, [93, 51]],
    ['2-butanone', make('C C O C C', '0-1 1=2 1-3 3-4'), 43, [57]], ['butanoic acid', make('C C C C O O', '0-1 1-2 2-3 3=4 3-5'), 60, []], ['butanal', make('C C C C O', '0-1 1-2 2-3 3=4'), 44, []],
    ['2-hexanone', make('C C O C C C C', '0-1 1=2 1-3 3-4 4-5 5-6'), 43, [58]], ['triethylamine', make('N C C C C C C', '0-1 1-2 0-3 3-4 0-5 5-6'), 86, []], ['tetramethylsilane', make('Si C C C C', '0-1 0-2 0-3 0-4'), 73, []],
    ['methyl salicylate', arene('O C O O C', '0-6 1-7 7=8 7-9 9-10'), 120, [92]],
  ]) {
    ok([top].flat().includes(base(m)), `${name}: the highest at ${base(m)}, not ${top}`);
    for (const mz of more) ok(mz === M(m).mz || at(m, mz), `${name}: ${mz} is there`);
  }
});

await test('MS: which atoms a fragment keeps', () => {
  const aspirin = example('Aspirin');
  equal([at(aspirin, 138).steps, at(aspirin, 120).steps, at(aspirin, 92).steps], [['C₂H₂O'], ['C₂H₂O', 'H₂O'], ['C₂H₂O', 'H₂O', 'CO']]);
  equal([at(aspirin, 120).formula, at(aspirin, 43).formula, M(aspirin).formula], ['C₇H₄O₂⁺•', 'C₂H₃O⁺', 'C₉H₈O₄⁺•']);
  const ethanol = example('Ethanol'), f = at(ethanol, 31);
  equal([f.formula, lossText(f), f.gone.map((a) => a.el).sort()], ['CH₃O⁺', 'loses CH₃• (methyl)', [1, 1, 1, 6]]);
  for (const e of examples) {
    const m = example(e.name);
    if (msNone(m)) continue;
    const s = massSpectrum(m), what = (p) => `${e.name}, ${p.mz} ${p.formula}`;
    ok(s.peaks.filter((p) => p.base !== false).length === 1 && s.peaks.every((p) => p.height <= 100.001), `${e.name}: one base peak`);
    equal(new Set(s.peaks.map((p) => p.key)).size, s.peaks.length, e.name);
    for (const p of s.peaks) ok(p.how && p.why && !/undefined|NaN|null/.test(`${p.name}${p.how}${p.why}${peakText(p)}${lossText(p)}`), what(p));
    for (const p of fragments(m)) {
      equal(new Set([...p.atoms, ...p.gone]).size, m.atoms.length, what(p)); equal(p.atoms.length + p.gone.length, m.atoms.length, what(p));
      equal([p.mz, p.lines.some(([mz]) => mz === p.mz)], [nominalMass(p.atoms), true], what(p)); near(p.exact, monoisotopicMass(p.atoms) - ELECTRON, 1e-6, what(p));
      ok(p.steps.length && p.steps.length === p.called.length && p.mz < s.nominal, what(p));
      ok(/•$/.test(p.formula) === !(p.atoms.reduce((n, a) => n + a.el, 0) % 2), `${what(p)}: a dot when an electron is alone`);
    }
  }
});

await test('MS: ions, salts, radicals and what no rule fits', () => {
  ok(/several molecules/.test(msNone(example('Water dimer'))) && !massSpectrum(example('Water dimer')).peaks.length);
  const salt = new Molecule(); salt.addAtom(11, [0, 0, 0], 1); salt.addAtom(17, [3, 0, 0], -1);
  ok(/separate ions/.test(msNone(salt)));
  const tc = new Molecule(); tc.addAtom(43, [0, 0, 0]);
  equal(msNone(tc), 'Technetium has no isotopes in nature, so there is no pattern to show.');
  ok(msNone(new Molecule()));
  const sulfate = massSpectrum(example('Sulfate'));
  equal(sulfate.peaks.map((p) => p.mz), [48, 48.5, 49]);
  near(sulfate.peaks[0].exact, (95.9517 + 2 * ELECTRON) / 2, 0.0002, 'an anion has an electron more');
  ok(/divided by 2/.test(msNotes(example('Sulfate'))) && sulfate.peaks[0].formula.endsWith('²⁻'));
  const radical = make('C'); radical.removeAtom(radical.atoms[1]);
  equal(fragments(radical), []); ok(/unpaired electron/.test(msNotes(radical)));
  ok(/hardly evaporates/.test(msNotes(example('Sucrose'))));
  equal(msNotes(example('Toluene')), '');
});

await test('MS: words and signs that go by the bonds', () => {
  const propene = make('C C C', '0-1 1=2'), why = (m, mz) => at(m, mz).why;
  equal([base(propene), at(propene, 41).how, at(propene, 27).how], [41, 'allyl cleavage', 'vinyl cation']);
  equal(fragments(make('C C N', '0-1 1=2')).filter((p) => /allyl|vinyl|C=C/.test(p.how + p.why)), []);
  ok(/^The C–Cl bond breaks/.test(why(make('C C C Cl', '0-1 1-2 1-3'), 43)));
  ok(!/aldehyde/.test(at(make('C C O Cl', '0-1 1=2 1-3'), 63)?.why || ''));
  equal(at(make('C C O O', '0-1 0-2 1-3'), 31).steps, ['CH₂OH•']);
  equal(lossText(at(arene('C O O C', '0-6 6=7 6-8 8-9'), 105)), 'loses CH₃O• (methoxy)');
  equal(at(make('C C', '0-1'), 27).steps, ['H₂', 'H•']);
  // N₂O loses the N at its end, however the atoms are numbered
  const laughing = make('N+ N O-', '0#1 0-2');
  equal(at(laughing, 30).gone.map((a) => a.i), [1]);
  const methyl = make('C'); methyl.removeAtom(methyl.atoms[1]);
  equal([M(methyl).name, M(methyl).formula], ['M⁺', 'CH₃⁺']);
  const glycine = make('N+ C C O O-', '0-1 1-2 2=3 2-4');
  ok(!at(glycine, 44) && /without the charges/.test(msNotes(glycine)));
});

await test('MS: exact masses, and heights over 100 % of M', () => {
  // one ¹³C and nothing else, not the mean with ¹⁵N
  near(massSpectrum(example('Caffeine')).peaks.find((p) => p.off === 1).exact, 195.0832, 0.0001);
  const two = massSpectrum(make('C Br Br', '0-1 0-2'));
  ok(/195\u00a0% of M/.test(peakText(two.peaks.find((p) => p.off === 2))) && /, 195 % of M/.test(msSvg(two)));
  // alone, the pattern reaches the top, also when a fragment stands higher
  for (const name of ['Sucrose', 'Glucose', 'Chloroform']) near(Math.max(...layMs(massSpectrum(example(examples.find((e) => e.name.includes(name)).name)).peaks, 'ion', { width: 330, height: 132 }).sticks.map((s) => s.height)), 100, 1e-6, name);
});

await test('MS: large molecules', () => {
  const chain = (n, atoms, bonds, step) => { const a = [], b = []; for (let i = 0; i < n; i++) { a.push(atoms); if (i) b.push(`${(i - 1) * step + (step === 3 ? 1 : 6)}-${i * step}`); b.push(bonds(i * step)); } return make(a.join(' '), b.join(' ')); };
  const vinyl = (n) => chain(n, 'C C Br', (k) => `${k}-${k + 1} ${k + 1}-${k + 2}`, 3);
  for (const n of [9, 10, 40]) {
    const s = massSpectrum(vinyl(n));
    ok(s.peaks.some((p) => p.off === null) && s.peaks.some((p) => p.key === 'M') && s.peaks.every((p) => Number.isFinite(p.height)) && !/NaN|Infinity/.test(msSvg(s)), `${n} Br`);
  }
  // –CH(COOH)–CO–CH₂– again and again: each acid can lose CO₂, in any order
  const m = chain(35, 'C C O O C O C', (k) => `${k}-${k + 1} ${k + 1}=${k + 2} ${k + 1}-${k + 3} ${k}-${k + 4} ${k + 4}=${k + 5} ${k + 4}-${k + 6}`, 7), t = performance.now();
  massSpectrum(m);
  note(`MS: ${m.atoms.length} atoms with 35 acids that lose CO₂: ${(performance.now() - t).toFixed(0)} ms`);
  ok(performance.now() - t < 5000);
});

await test('MS: the drawing', () => {
  const read = (text) => { const doc = new DOMParser().parseFromString(text, 'image/svg+xml'); ok(!doc.querySelector('parsererror'), 'it is XML'); return doc.documentElement; };
  let slow = 0;
  for (const e of examples) {
    const m = example(e.name);
    if (msNone(m)) continue;
    const t = performance.now(), s = massSpectrum(m); slow = Math.max(slow, performance.now() - t);
    const file = msSvg(s, { title: e.name, notes: msNotes(m) }), svg = read(file);
    ok(!/var\(|NaN|undefined/.test(file), e.name);
    equal(svg.querySelector('title').textContent, `${e.name}: ${s.charge ? 'isotope pattern' : 'estimated mass spectrum (EI)'}`);
    equal(svg.querySelectorAll('.row').length, s.peaks.length, `${e.name}: every peak is listed`);
    for (const view of s.charge ? ['ion'] : ['all', 'ion']) for (const [width, height] of [[580, 190], [326, 132], [326, 100]]) {
      const lit = s.peaks.find((p) => p.key === 'M').key, page = read(msSvg(s, { page: true, view, width, height, on: lit })), lay = layMs(s.peaks, view, { width, height });
      equal(page.querySelectorAll('.lit').length, 1, e.name);
      ok(lay.sticks.every((k) => k.x > lay.left && k.x < lay.right + 0.01 && lay.y(k.height) >= lay.top - 0.5), `${e.name}: inside the frame`);
      ok(lay.zones.every(([, a, b], k) => b > a && (!k || a >= lay.zones[k - 1][2] - 0.01)), `${e.name}: no press means two peaks`);
      ok(!/NaN|undefined/.test(page.outerHTML), e.name);
    }
  }
  note(`MS: the slowest example took ${slow.toFixed(0)} ms`);
  // an isotope pattern as it is seen: 3 to 1 in height
  const { sticks } = layMs(massSpectrum(arene('Cl', '0-6')).peaks, 'ion', { width: 330, height: 132 });
  equal(sticks.map((s) => s.mz).filter((mz) => mz === 112 || mz === 114), [112, 114]);
  near(sticks.find((s) => s.mz === 114).height, 32.2, 0.5);
});

await test('MS: kept until the bonds change', () => {
  const m = example('Benzene'), was = massSpectrum(m);
  ok(massSpectrum(m) === was);
  m.atoms.find((a) => a.el === 1).el = 35; m.touch();
  equal([M(m).mz, ofM(m, 2) > 90], [156, true]);
});
