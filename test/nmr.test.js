// The NMR spectra: which atoms are equivalent, where their signals lie beside measured ones, how they split, and the drawing.
import { test, ok, equal, note } from './harness.js';
import { Molecule, hydrogens, neighbours } from '../src/molecule.js';
import { wantedHydrogens } from '../src/chem.js';
import { nmrSignals, nmrMissing, nmrNone, nmrSvg, layNmr, shiftText, signalText, NUCLEI } from '../src/nmr.js';
import { fromCentre } from '../src/builder.js';
import { EXAMPLES } from '../src/library.js';
import { Z } from '../src/periodic.js';

const examples = EXAMPLES.flatMap((s) => s.items);
const example = (name) => {
  const e = examples.find((x) => x.name === name);
  return e.data ? Molecule.fromJSON(e.data) : fromCentre(...e.build);
};
/** As in groups.test.js: "C C O" and "0-1 1=2", with the hydrogens filled in. `at`: places in the plane, for the sides of a C=C. */
const make = (atoms, bonds = '', at = []) => {
  const m = new Molecule();
  for (const t of atoms.split(' ')) { const [, sym, q] = /^([A-Z][a-z]?)([+-]?)$/.exec(t); m.addAtom(Z[sym], [...(at[m.atoms.length] || [m.atoms.length, (m.atoms.length % 2) * 0.8]), 0], { '+': 1, '-': -1 }[q] || 0); }
  for (const t of bonds.split(' ').filter(Boolean)) { const [, a, k, b] = /^(\d+)([-=#])(\d+)$/.exec(t); m.addBond(m.atoms[a], m.atoms[b], { '-': 1, '=': 2, '#': 3 }[k]); }
  for (const a of [...m.atoms]) for (let k = wantedHydrogens(a) - hydrogens(a).length; k > 0; k--) m.addBond(a, m.addAtom(1, [a.p[0], a.p[1] + (k > 1 ? 1 : -1), k]));
  return m;
};
const say = (m, n = 'H') => nmrSignals(m, n).map((s) => (n === 'H' ? `${s.count}H ${s.split}` : `${s.count} ${s.type}`));
const near = (m, n = 'H') => nmrSignals(m, n).map((s) => s.at);

await test('NMR: the signals a student looks for in ¹H', () => {
  for (const [name, want] of Object.entries({
    Methane: ['4H s'], Ethane: ['6H s'], Butane: ['4H q', '6H t'], Cyclohexane: ['12H s'], Benzene: ['6H s'], Acetone: ['6H s'], Ethene: ['4H s'],
    Ethanol: ['2H q', '1H s', '3H t'], 'Acetic acid': ['1H s', '3H s'], 'Ethyl acetate': ['2H q', '3H s', '3H t'], 'Diethyl ether': ['4H q', '6H t'],
    Toluene: ['2H t', '2H d', '1H t', '3H s'], Aspirin: ['1H s', '1H d', '1H t', '1H t', '1H d', '3H s'], '(E)-2-Butene': ['2H q', '6H d'],
    Paracetamol: ['2H d', '2H d', '1H s', '1H s', '3H s'], Naphthalene: ['4H d', '4H d'], 'Citric acid': ['1H s', '2H s', '4H s', '1H s'],
  })) equal(say(example(name)), want, name);
  equal(nmrSignals(example('Ethanol'), 'H').map((s) => [s.type, s.broad, s.js]), [['CH₂', false, [[7, 3]]], ['OH', true, []], ['CH₃', false, [[7, 2]]]]);
});

await test('NMR: the kinds of carbon in ¹³C', () => {
  for (const [name, want] of Object.entries({
    Methane: ['1 CH₄'], Benzene: ['6 CH'], Ethanol: ['1 CH₂', '1 CH₃'], Acetone: ['1 C', '2 CH₃'], 'Acetic acid': ['1 C', '1 CH₃'],
    Toluene: ['1 C', '2 CH', '2 CH', '1 CH', '1 CH₃'], Naphthalene: ['2 C', '4 CH', '4 CH'], Aspirin: ['1 C', '1 C', '1 C', '1 CH', '1 CH', '1 CH', '1 C', '1 CH', '1 CH₃'],
    'L-Tartaric acid': ['2 C', '2 CH'], Caffeine: ['1 C', '1 C', '1 CH', '1 C', '1 C', '1 CH₃', '1 CH₃', '1 CH₃'],
  })) equal(say(example(name), 'C'), want, name);
});

await test('NMR: beside measured shifts', () => {
  // from textbooks' tables, in CDCl₃: [H from left to right, C from left to right], without O–H and N–H
  const off = { H: [], C: [] };
  for (const [name, h, c] of [
    ['Ethane', [0.86], [6.5]], ['Ethene', [5.4], [123]], ['Ethyne', [1.9], [72]], ['Cyclohexane', [1.43], [27]], ['Benzene', [7.36], [128.4]],
    ['Toluene', [7.25, 7.17, 7.17, 2.34], [137.9, 129.1, 128.3, 125.3, 21.4]], ['Ethanol', [3.7, 1.23], [58, 18.2]], ['Diethyl ether', [3.48, 1.21], [65.9, 15.3]],
    ['Acetone', [2.17], [206.9, 30.9]], ['Acetic acid', [2.1], [178, 20.8]], ['Ethyl acetate', [4.12, 2.04, 1.26], [171.1, 60.4, 21, 14.2]], ['Acetonitrile', [2.0], [116.4, 1.9]],
    ['Phenol', [7.24, 6.93, 6.84], [155, 129.7, 121, 115.4]], ['Aniline', [7.14, 6.74, 6.66], [146.5, 129.3, 118.5, 115.1]], ['Naphthalene', [7.84, 7.48], [133.5, 128, 125.9]],
    ['Pyridine', [8.6, 7.65, 7.26], [149.9, 135.9, 123.7]], ['Chloroform', [7.26], [77.2]], ['(R)-2-Butanol', [3.72, 1.46, 1.18, 0.93], [69.2, 32, 22.8, 9.9]],
    ['Aspirin', [8.11, 7.62, 7.35, 7.13, 2.35], [170.2, 169.8, 151.3, 134.9, 132.5, 126.2, 122.3, 124, 21]],
    ['Vanillin', [9.82, 7.43, 7.42, 7.04, 3.96], [191, 151.8, 147.2, 129.8, 127.5, 114.4, 108.9, 56.1]],
  ]) for (const [n, want] of [['H', h], ['C', c]]) {
    const got = nmrSignals(example(name), n).filter((s) => !s.broad).map((s) => s.at), sorted = want.slice().sort((p, q) => q - p);
    equal(got.length, want.length, `${name}, ${n}`);
    got.forEach((x, k) => { off[n].push(Math.abs(x - sorted[k])); ok(Math.abs(x - sorted[k]) < { H: 0.45, C: 9 }[n], `${name}, ${n}: ${x} beside ${sorted[k]}`); });
  }
  for (const [n, list] of Object.entries(off)) note(`NMR, ${NUCLEI[n].sign}: ${list.length} measured shifts, on average ${(list.reduce((s, x) => s + x, 0) / list.length).toFixed(2)} ppm off, at most ${Math.max(...list).toFixed(2)}`);
  ok(off.H.filter((x) => x <= 0.3).length > 0.85 * off.H.length, 'most H within 0.3');
});

await test('NMR: C=C, C≡C, aldehydes and others', () => {
  // vinyl acetate: CH2 with an H on either side, and the CH that sees both
  const vinyl = make('C C O C O C', '0=1 1-2 2-3 3=4 3-5', [[0, 0], [1.3, 0], [2, 1.2], [3.4, 1.2], [4, 0], [4, 2.4]]);
  for (const [h, p] of [[hydrogens(vinyl.atoms[0])[0], [-0.6, 0.9, 0]], [hydrogens(vinyl.atoms[0])[1], [-0.6, -0.9, 0]], [hydrogens(vinyl.atoms[1])[0], [1.9, -0.9, 0]]]) h.p = p;
  equal(say(vinyl), ['1H dd', '1H d', '1H d', '3H s'], 'vinyl acetate');
  const [ch, trans, cis] = nmrSignals(vinyl, 'H');
  equal([ch.js, trans.js, cis.js], [[[17, 1], [10, 1]], [[17, 1]], [[10, 1]]]);
  ok(/signals of their own/.test(trans.note) && trans.atoms[0] !== cis.atoms[0]);
  // the two methyls of (CH3)2C=CH-R lie on different sides; those of isobutene do not
  equal(say(make('C C C C O', '0-1 1-2 1=3 3-4', [[-1, 1], [0, 0], [-1, -1], [1.3, 0], [2, 1]])).filter((x) => x.startsWith('3H') || x.startsWith('6H')), ['3H s', '3H s']);
  equal(say(make('C C C C', '0-1 1-2 1=3', [[-1, 1], [0, 0], [-1, -1], [1.3, 0]])), ['2H s', '6H s']);
  const acetaldehyde = make('C C O', '0-1 1=2');
  equal([say(acetaldehyde), nmrSignals(acetaldehyde, 'H')[0].at], [['1H q', '3H d'], 9.7]);
  equal(say(make('C C C C', '0-1 1#2 2-3')), ['6H s'], 'nothing across a triple bond');
  equal(say(make('C C C', '0-1 1-2')), ['2H m', '6H t'], 'propane');
  ok(/septet.*n \+ 1 = 7/.test(nmrSignals(make('C C C Cl', '0-1 1-2 1-3'), 'H')[0].why));
  equal(say(make('C C Cl Cl', '0-1 0-2 1-3')), ['4H s'], 'equivalent neighbours do not split each other');
  // the shape alone turns Z into E: the couplings follow
  const m = example('(Z)-2-Butene'), before = near(m);
  const db = m.bonds.find((b) => b.order === 2), far = new Set([db.b]); for (const x of far) for (const b of x.bonds) for (const y of [b.a, b.b]) if (y !== db.a) far.add(y);
  const u = db.b.p.map((x, k) => x - db.a.p[k]), len = Math.hypot(...u), n = u.map((x) => x / len);
  for (const a of far) { const v = a.p.map((x, k) => x - db.a.p[k]), along = v.reduce((s, x, k) => s + x * n[k], 0); a.p = v.map((x, k) => db.a.p[k] + 2 * along * n[k] - x); }
  equal([before[0] !== near(m)[0], near(m)], [true, near(example('(E)-2-Butene'))]);
});

await test('NMR: what is not in the tables is told', () => {
  equal([nmrNone(example('Carbon dioxide'), 'H'), nmrNone(example('Water'), 'C')], ['There is no hydrogen in this molecule, so it has no ¹H spectrum.', 'There is no carbon in this molecule, so it has no ¹³C spectrum.']);
  const boron = make('C B C C', '0-1 1-2 1-3');
  ok(/nothing on the hydrogen/.test(nmrNone(boron, 'H')));
  ok(/C–H/.test(nmrMissing(boron, 'H')) && /Some carbons/.test(nmrMissing(boron, 'C')));
  ok(/^F splits/.test(nmrMissing(make('C C F', '0-1 1-2'), 'H')), 'fluorine splits its neighbours');
  equal([nmrMissing(example('Aspirin'), 'H'), nmrNone(example('Aspirin'), 'H')], ['', '']);
});

await test('NMR: ions, radicals, ketenes, amides', () => {
  const H = (m) => nmrSignals(m, 'H').map((s) => `${s.count}H ${s.at.toFixed(1)}`), C = (m) => nmrSignals(m, 'C').map((s) => `${s.count} ${s.at.toFixed(0)}`);
  const words = (m) => [...nmrSignals(m, 'H'), ...nmrSignals(m, 'C')].map((s) => s.of).join('; ');
  equal(H(make('N+ C N N', '0=1 1-2 1-3')), ['6H 7.2'], 'guanidinium: the three NH₂ are alike');
  equal(H(make('C C N N+', '0-1 1-2 1=3')).length, 2, 'acetamidinium: one kind of N–H, and the methyl');
  const ring = make('N C N+ C C', '0-1 1=2 2-3 3=4 4-0', [[0, 1.1], [1.05, 0.34], [0.65, -0.9], [-0.65, -0.9], [-1.05, 0.34]]);
  equal(say(ring), ['2H s', '1H s', '2H s'], 'imidazolium: both N and the two carbons between them are alike');
  equal([say(ring, 'C').sort()], [['1 CH', '2 CH']]);
  for (const [atoms, bonds] of [['O', ''], ['N', '']]) {
    const m = make(atoms, bonds);
    m.removeAtom(m.atoms.find((a) => a.el === 1));
    equal(nmrSignals(m, 'H'), [], `${atoms} short of an H is a radical, not water or ammonia`);
    ok(/have nothing/.test(nmrNone(m, 'H')));
  }
  const ketene = make('C C O', '0=1 1=2', [[0, 0], [1.3, 0.001], [2.46, 0]]);
  equal([H(ketene), C(ketene), /allene/.test(words(ketene))], [['2H 2.4'], ['1 195', '1 3'], false], 'ketene: two H alike');
  const allene = make('C C C C', '0=1 1=2 2-3', [[0, 0], [1.3, 0.001], [2.6, 0], [3.4, 1.2]]);
  equal(nmrSignals(allene, 'H').map((s) => s.count).sort(), [1, 2, 3], 'an allene has no sides');
  const dmf = make('C N C C O', '0-1 1-2 1-3 3=4'), notes = (m, n) => nmrSignals(m, n).map((s) => /turns slowly/.test(s.note));
  ok(/formamide/.test(words(dmf)) && !/formic/.test(words(dmf)), 'DMF is a formamide');
  equal([notes(dmf, 'H'), notes(dmf, 'C'), notes(example('Ethanol'), 'H')], [[false, true], [false, true], [false, false, false]], 'and its methyls are told of');
  const enal = make('C C C O', '0=1 1-2 2=3', [[0, 0], [1.2, 0.7], [2.4, 0], [3.5, 0.7]]), cho = nmrSignals(enal, 'H')[0];
  equal([cho.at > 9, cho.split, cho.js], [true, 'd', [[8, 1]]], 'an aldehyde beside a C=C');
  const loose = (q) => { const m = make('C'); m.addAtom(1, [4, 0, 0], q); return nmrMissing(m, 'H'); };
  equal([1, -1, 0].map((q) => /shown: (H.?)\./.exec(loose(q))[1]), ['H⁺', 'H⁻', 'H']);
  // the lines of two signals in between each other: each point goes to the nearest line
  const propene = make('C C C', '0=1 1-2', [[0, 0], [1.2, 0.7], [2.4, 0]]), list = nmrSignals(propene, 'H'), { zones, x } = layNmr(list, 'H', { width: 530, height: 132 });
  equal(list.map((s) => s.count), [1, 1, 1, 3]);
  const at = (px) => zones.findIndex((z) => z.some(([a, b]) => px >= a && px < b));
  for (const k of [1, 2]) equal(list[k].lines.map(([hz]) => at(x(list[k].at) + hz * 0.42)), list[k].lines.map(() => k), `propene: both lines of signal ${k + 1} are its own`);
});

await test('NMR: every H and C of the examples once', () => {
  for (const e of examples) {
    const m = example(e.name);
    for (const [n, el] of [['H', 1], ['C', 6]]) {
      const list = nmrSignals(m, n), seen = list.flatMap((s) => s.atoms);
      equal([new Set(seen).size, new Set(list.map((s) => s.key)).size], [seen.length, list.length], e.name);
      ok(seen.every((a) => a.el === el) && (seen.length === m.atoms.filter((a) => a.el === el).length || nmrMissing(m, n)), `${e.name}, ${n}: all are there or told`);
      for (const s of list) {
        const what = `${e.name}, ${s.at} ${s.of}`;
        ok(s.count === s.atoms.length && s.range[0] >= s.at && s.range[1] <= s.at && s.at > -5 && s.at < 220 && s.of && !/undefined|NaN/.test(`${s.of}${s.why}${signalText(s)}`), what);
        if (n === 'H') { const from = new Set(s.atoms.map((h) => neighbours(h)[0])); equal(new Set(s.holders), from, what); ok(s.lines.length && Math.max(...s.lines.map((l) => l[1])) === 1, what); }
      }
      ok(list.every((s, k) => !k || s.at <= list[k - 1].at), `${e.name}: from high to low`);
    }
  }
  const lines = (name, k) => nmrSignals(example(name), 'H')[k].lines.map(([at, h]) => [at, +h.toFixed(2)]);
  equal(lines('Ethanol', 2), [[-7, 0.5], [0, 1], [7, 0.5]], 'a triplet');
  equal(lines('Ethanol', 0), [[-10.5, 0.33], [-3.5, 1], [3.5, 1], [10.5, 0.33]], 'a quartet');
});

await test('NMR: the drawing', () => {
  const read = (text) => { const doc = new DOMParser().parseFromString(text, 'image/svg+xml'); ok(!doc.querySelector('parsererror'), 'it is XML'); return doc.documentElement; };
  for (const name of ['Aspirin', 'Ethanol', 'Benzene', 'Cholesterol', 'Palmitic acid', 'Chloroform', 'Sucrose']) for (const n of ['H', 'C']) {
    const list = nmrSignals(example(name), n), file = nmrSvg(list, n, { title: name }), svg = read(file), sign = { H: '¹H', C: '¹³C' }[n];
    ok(!/var\(|NaN|undefined/.test(file), name);
    equal(svg.querySelector('title').textContent, `${name}: estimated ${sign} NMR spectrum`);
    equal([svg.querySelectorAll('.row').length, svg.querySelectorAll('.shift').length], [list.length, list.length], `${name}: every signal is listed`);
    const line = svg.querySelector('.curve').getAttribute('d').slice(1).split('L').map((p) => p.split(' ').map(Number));
    ok(line.every(([x, y], k) => (!k || x >= line[k - 1][0]) && y >= 99 && y <= 351), `${name}: the curve stays inside the frame`);
    const page = read(nmrSvg(list, n, { page: true, width: 330, height: 130, on: list[0].key }));
    equal(page.querySelectorAll('.lit').length, 1);
    const { zones, x } = layNmr(list, n, { width: 330, height: 130 }), own = zones.filter((z) => z.length), all = own.flat().sort((p, q) => p[0] - q[0]);
    equal(page.querySelectorAll('.band').length, own.length);
    ok(list.every((s, k) => zones[k].length || list.some((o, j) => j !== k && zones[j].length && Math.abs(x(o.at) - x(s.at)) < 4)), `${name}: each can be pressed, or lies with one that can`);
    ok(all.every((z, k) => z[1] > z[0] && (!k || z[0] >= all[k - 1][1] - 0.01)), 'and no two in the same place');
  }
  const { x } = layNmr([], 'H', { width: 500, height: 100 });
  ok(x(12) < x(7) && x(7) < x(0) && x(-3) === x(0) && x(14) === x(12), 'high shifts to the left, and nothing leaves the chart');
  ok(/…: estimated ¹H NMR spectrum</.test(nmrSvg(nmrSignals(example('Ethanol'), 'H'), 'H', { title: 'x'.repeat(200) })) && /a &lt;b&gt;/.test(nmrSvg([], 'C', { title: 'a <b>' })));
  equal([shiftText({ nucleus: 'H', at: -0.02 }), shiftText({ nucleus: 'C', at: -2.3 }), shiftText({ nucleus: 'C', at: 128.5 })], ['0.0', '−2', '129']);
});
