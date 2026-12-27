// The UV–Vis spectrum: the bands of known molecules beside the rules and the measured values, the colour, and the drawing.
import { test, ok, equal, near, note } from './harness.js';
import { Molecule, hydrogens } from '../src/molecule.js';
import { wantedHydrogens } from '../src/chem.js';
import { uvVis, uvNone, uvNotes, uvSvg, layUv, absorption, piSystems, FROM, TO, VISIBLE } from '../src/uvvis.js';
import { eigen } from '../src/pi.js';
import { fromCentre } from '../src/builder.js';
import { EXAMPLES } from '../src/library.js';
import { Z } from '../src/periodic.js';

const examples = EXAMPLES.flatMap((s) => s.items);
const example = (name) => {
  const e = examples.find((x) => x.name === name);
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
/** CH₃–(CH=CH)n–CH₃ */
const polyene = (n) => make(Array(2 * n + 2).fill('C').join(' '), Array.from({ length: 2 * n + 1 }, (_, k) => `${k}${k % 2 ? '=' : '-'}${k + 1}`).join(' '));
const bands = (m) => uvVis(m).bands;
const at = (m) => bands(m).map((b) => b.at);
const colour = (m) => uvVis(m).colour?.name;

await test('UV: single bonds, water and a lone C=C have no band above 200 nm, and it is said why', () => {
  for (const name of ['Methane', 'Water', 'Ethanol', 'Ethane', 'Cyclohexane', 'Ethene', 'Ethyne', 'Diethyl ether', 'Acetonitrile', 'Menthol', 'Cholesterol', 'Sucrose', '(R)-Limonene']) {
    const m = example(name);
    equal(at(m), [], name); equal(colour(m), 'Colourless', name);
    ok(/No chromophore that absorbs above 200 nm/.test(uvNone(m)), name);
  }
  ok(/nothing on the table/.test(uvNone(new Molecule())));
  equal(uvNone(example('Acetone')), '');
});

await test('UV: the weak n→π* band of C=O', () => {
  const [b, ...more] = bands(example('Acetone'));
  equal([more.length, b.at, b.type, b.log < 2], [0, 279, 'n→π*', true]);
  equal(b.atoms.map((a) => a.el).sort(), [6, 8]); equal(b.bonds.length, 1);
  equal([at(example('Acetic acid')), at(example('Ethyl acetate')), at(example('Acetamide'))], [[204], [207], [214]]);
});

await test('UV: benzene, and what its substituents do', () => {
  equal(at(example('Benzene')), [204, 254]);
  equal(at(example('Phenol')), [211, 270]);
  equal(at(example('Aniline')), [230, 280]);
  equal(at(example('Toluene')), [207, 261]);
  equal(at(example('Naphthalene')), [221, 275, 312]);
  const push = bands(arene('N+ O O- N', '0-6 6=7 6-8 3-9')).pop();      // 4-nitroaniline: 381 nm in water
  near(push.at, 381, 6, '4-nitroaniline'); ok(push.at > at(example('Aniline'))[1] + 80);
});

await test('UV: Woodward–Fieser for dienes and enones', () => {
  equal(at(make('C C C C', '0=1 1-2 2=3')), [217], 'butadiene');
  equal(at(make('C C C C C', '0=1 1-2 2=3 3-4')), [222], 'one alkyl');
  equal(at(make('C C C C C C', '0=1 1-2 2=3 3-4 4=5')), [247], 'a third C=C');
  equal(at(make('C C C C C C', '0=1 1-2 2=3 3-4 4-5 5-0')), [263], 'both in one ring');
  const mesityl = bands(make('C C O C C C C', '0-1 1=2 1-3 3=4 4-5 4-6'));      // measured: 237
  equal([mesityl[0].at, mesityl[1].type], [239, 'n→π*']); ok(/^215 .*2 × 12/.test(mesityl[0].sum), mesityl[0].sum);
  equal(at(example('(R)-Carvone'))[0], 237);
});

await test('UV: the sums told come to the wavelength told', () => {
  const rows = [...examples.map((e) => example(e.name)), ...[2, 3, 4, 6, 8, 11].map(polyene)].flatMap(bands).filter((b) => b.sum);
  ok(rows.length > 12, `${rows.length} sums`);
  for (const b of rows) {
    const sum = b.sum.replace(/ for an? [^+−]+| for (?!an? )[^+−]+/g, ' ').replace(/\((?=[^()]*[A-Za-z])[^()]*\)/g, '').replace(/×/g, '*').replace(/−/g, '-');
    ok(/^[\d\s+*().-]+$/.test(sum), b.sum);
    near(Function(`return ${sum}`)(), b.at, 1.01, b.sum);
  }
});

await test('UV: longer conjugation, longer wavelength, until it is seen', () => {
  const list = [2, 3, 4, 5, 6, 7, 8, 9, 10, 11].map((n) => bands(polyene(n)).at(-1));
  list.forEach((b, k) => { if (k) ok(b.at > list[k - 1].at, `${k + 2} C=C: ${b.at} after ${list[k - 1].at}`); });
  equal(colour(polyene(4)), 'Colourless (UV only)');
  near(list.at(-1).at, 446, 1); equal(list.at(-1).atoms.length, 22); equal(list.at(-1).bonds.length, 21);
  ok(/yellow|orange/i.test(colour(polyene(11))), colour(polyene(11)));
});

await test('UV: known colours', () => {
  const want = [
    ['permanganate', make('Mn O O O O-', '0=1 0=2 0=3 0-4'), /purple|violet/i],
    ['iodine', make('I I', '0-1'), /purple|violet/i],
    ['bromine', make('Br Br', '0-1'), /orange|yellow|red/i],
    ['p-benzoquinone', make('C C C C C C O O', '0-1 1=2 2-3 3-4 4=5 5-0 0=6 3=7'), /pale yellow/i],
    ['4-nitrophenolate', arene('N+ O O- O-', '0-6 6=7 6-8 3-9'), /yellow/i],
    ['chlorine', make('Cl Cl', '0-1'), /pale (yellow|green)/i],
  ];
  for (const [name, m, re] of want) ok(re.test(colour(m)), `${name}: ${colour(m)}`);
  for (const e of examples) { const c = uvVis(example(e.name)).colour; ok(!c || c.seen === bands(example(e.name)).some((b) => b.at >= VISIBLE || b.tail), e.name); }
});

await test('UV: what the review found', () => {
  for (const m of [make('N- N+ O', '0=1 1=2'), make('N N+ O-', '0#1 1-2')]) equal([at(m), colour(m)], [[], 'Colourless'], 'nitrous oxide is no diazo compound');
  equal(at(make('C N+ N-', '0=1 1=2')), [420], 'diazomethane');
  const ring = '0=1 1-2 2=3 3-4 4=5 5-0';
  for (const m of [make('N+ C C C C C', ring), make('N+ C C C C C C', `${ring} 0-6`)]) equal(bands(m).map((b) => [b.at, b.type, b.of]), [[257, 'π→π*', 'pyridine, as its cation']], 'its N has no lone pair');
  equal(at(make('N C C C C C', ring)), [257, 270], 'pyridine');
  const chromate = make('Cr O O O- O-', '0=1 0=2 0-3 0-4');
  ok(/yellow/i.test(colour(chromate)) && uvVis(chromate).colour.seen, colour(chromate)); ok(!/may look/.test(uvNotes(chromate)));
  for (const [extra, no] of [['N+ O O- N', '0-6 6=7 6-8 3-9'], ['N+ O- O N', '0-6 6-7 6=8 3-9'], ['C O O-', '0-6 6=7 6-8']])
    for (const b of bands(arene(extra, no))) if (b.type === 'π→π*') { const O = b.atoms.filter((a) => a.el === 8).length; equal(O, 2, `${extra} ${b.at}: both O`); equal(b.bonds.filter((x) => [x.a, x.b].some((a) => a.el === 8)).length, 2); }
});

await test('UV: a nitro group drawn with five bonds to N is said to be outside the rules', () => {
  const m = arene('N O O', '0-6 6=7 6=8');
  ok(uvVis(m).gaps.length && /five bonds/.test(uvNone(m) || uvNotes(m))); equal(uvVis(m).colour, null);
});

await test('UV: groups that a rule has no number for, and names', () => {
  const enone = (extra, no) => bands(make(`C C O C C ${extra}`, `0-1 1=2 1-3 3=4 ${no}`))[0];
  equal([enone('N C C', '4-5 5-6 5-7').at, enone('S C', '4-5 5-6').at], [310, 300], 'a lone pair to share');
  const ammonium = enone('N+ C C C', '4-5 5-6 5-7 5-8'), sulfone = enone('S O O C', '4-5 5=6 5=7 5-8');
  equal([ammonium.at, sulfone.at], [215, 215]); ok(/N⁺ at β/.test(ammonium.note) && /SO₂/.test(sulfone.note), ammonium.note);
  const enyne = bands(make('C C C C', '0#1 1-2 2=3'))[0]; ok(/C≡C/.test(enyne.of) && /triple/.test(enyne.note), enyne.of);
  equal(at(make('C C O', '0=1 1=2')), [325], 'ketene');
  equal([arene('C O Cl', '0-6 6=7 6-8'), arene('C O S C', '0-6 6=7 6-8 8-9'), arene('N C', '0-6 6-7'), arene('N', '0-6')].map((m) => bands(m).find((b) => /benzene/.test(b.of)).of), ['CO–halogen', 'COSR', 'NHR', 'NH₂'].map((g) => `benzene ring with ${g}`));
});

await test('UV: the shape and the numbering do not change what is calculated', () => {
  const m = make('N C C C C C C C C C', '0#1 1-2 2=3 3-4 4=5 5-6 6=7 7-8 8=9'), was = JSON.stringify(bands(m).map((b) => [b.at, b.log]));
  ok(bands(m)[0].how === 'calculated');
  const data = m.toJSON(), again = Molecule.fromJSON(data);
  again.atoms.forEach((a, k) => { a.p = [Math.sin(k * 7) * 5, Math.cos(k * 3) * 5, Math.sin(k * 2) * 4]; });
  equal(JSON.stringify(bands(again).map((b) => [b.at, b.log])), was, 'another shape');
  const turned = new Molecule(), to = new Map();
  for (const a of [...m.atoms].reverse()) to.set(a, turned.addAtom(a.el, a.p.slice(), a.q));
  for (const b of m.bonds) turned.addBond(to.get(b.a), to.get(b.b), b.order);
  equal(at(turned), at(m), 'other numbers');
});

await test('UV: no colour is told where it cannot be', () => {
  const m = make('Cu O', '0-1');
  equal([uvVis(m).colour, bands(m).length], [null, 0]);
  ok(/copper/i.test(uvNone(m)), uvNone(m));
  ok(uvSvg(uvVis(m), { title: 'x' }).includes('cannot be told'));
});

await test('UV: every example: bands in order, within the chart, with atoms and bonds of its own', () => {
  let bandsSeen = 0;
  for (const e of examples) {
    const m = example(e.name), list = bands(m);
    bandsSeen += list.length;
    equal(at(m), at(m).slice().sort((p, q) => p - q), e.name);
    equal(new Set(list.map((b) => b.key)).size, list.length, `${e.name}: keys`);
    for (const b of list) {
      ok(b.at >= FROM && b.at <= TO && b.log >= 0 && b.log <= 5.5 && b.width > 0 && b.of && b.type, `${e.name} ${b.at}`);
      ok(b.atoms.length && b.atoms.every((a) => m.atoms.includes(a)) && b.bonds.every((x) => m.bonds.includes(x) && b.atoms.includes(x.a) && b.atoms.includes(x.b)), `${e.name} ${b.at}: atoms`);
    }
    ok(list.length || uvNone(m), `${e.name}: neither a band nor a word`);
  }
  note(`UV–Vis: ${bandsSeen} bands in ${examples.length} examples`);
});

await test('UV: the same bands however the atoms are numbered and the ring is drawn', () => {
  const nitrophenolate = arene('N+ O O- O-', '0-6 6=7 6-8 3-9');
  for (const [name, one] of [...['Aniline', 'Salicylic acid', 'Caffeine', 'Vanillin', 'Naphthalene', 'Paracetamol'].map((n) => [n, example(n)]), ['4-nitrophenolate', nitrophenolate]]) {
    const m = Molecule.fromJSON(one.toJSON()), turned = new Molecule(), to = new Map();
    for (const a of [...m.atoms].reverse()) to.set(a, turned.addAtom(a.el, a.p.slice(), a.q));
    for (const b of [...m.bonds].reverse()) turned.addBond(to.get(b.b), to.get(b.a), b.order);
    equal(at(turned), at(m), name);
  }
  const bisphenol = make('C C C C C C C C C C C C C C C O O', `${RING} 6=7 7-8 8=9 9-10 10=11 11-6 0-12 6-12 12-13 12-14 3-15 9-16`);
  equal(bands(bisphenol).map((b) => [b.at, b.count]), [[212, 2], [273, 2]], 'two rings alike');
  equal(bands(make('C C N+ O O-', '0=1 1-2 2=3 2-4')).filter((b) => /ring/.test(b.of)).length, 0, 'nitroethene has no ring');
  for (const no of ['0=1 1-2 2=3 3-4 4=5 5-0 5-6 6=7 7-8 8=9 9-4', '0-1 1=2 2-3 3=4 4-5 5=0 5-6 6=7 7-8 8=9 9-4'])      // cinnoline
    equal(bands(make('C C C C C C C C N N', no)).filter((b) => /N=N/.test(b.of)).length, 0, 'N=N in an aromatic ring is no azo group');
  equal(colour(make('C C N N N', '0=1 1-2 2=3 3-4 4-0')), 'Colourless (UV only)', 'a triazole');
  const other = make('C C C C C C N', '0-1 1=2 2-3 3=4 4-5 5=0 0-6');
  equal(at(other), at(example('Aniline')), 'the other Kekulé structure');
});

await test('UV: π systems end at sp³ carbon', () => {
  equal(piSystems(example('Benzene')).map((s) => s.core.length), [6]);
  equal(piSystems(make('C C C C C', '0=1 1-2 2-3 3=4')).map((s) => s.core.length), [2, 2]);
  equal(piSystems(example('Methane')).length, 0);
});

await test('UV: the curve and the layout', () => {
  const list = bands(example('Benzene'));
  near(Math.log10(absorption(list, 204)), list[0].log, 0.05); ok(absorption(list, 600) < 1e-6);
  const lay = layUv(list, { width: 350, height: 190 });
  near(lay.x(FROM), lay.left, 1e-9); near(lay.x(TO), lay.right, 1e-9); ok(lay.y(5) < lay.y(1));
  for (const e of examples) {
    const b = bands(example(e.name)), z = layUv(b, { width: 350, height: 190 }).zones.filter(Boolean).sort((p, q) => p[0] - q[0]);
    z.forEach((zone, k) => { if (k) ok(zone[0] >= z[k - 1][1] - 1e-6, `${e.name}: zones overlap`); });
  }
  const { values } = eigen([[2, 1], [1, 2]]);
  near(Math.min(...values), 1, 1e-6); near(Math.max(...values), 3, 1e-6);
});

await test('UV: the SVG file', () => {
  const text = uvSvg(uvVis(polyene(11)), { title: 'A <polyene> & more', notes: uvNotes(polyene(11)) }), doc = new DOMParser().parseFromString(text, 'image/svg+xml');
  ok(!doc.querySelector('parsererror')); ok(!text.includes('var('));
  equal(doc.querySelector('title').textContent, 'A <polyene> & more: estimated UV–Vis spectrum');
  equal([...doc.querySelectorAll('.max')].map((t) => t.textContent), ['446']);
  equal(doc.querySelectorAll('.row').length, 1); ok(doc.querySelectorAll('.rainbow rect').length > 10);
  ok(/^#[0-9a-f]{6}$/.test(doc.querySelector('.swatch').getAttribute('fill')));
  ok(/are estimated from conjugation/.test([...doc.querySelectorAll('.foot')].map((t) => t.textContent).join(' ')));
  // λmax labels never lie on each other, and long text stays in the picture
  for (const e of examples) {
    const m = example(e.name); if (!bands(m).length) continue;
    const d = new DOMParser().parseFromString(uvSvg(uvVis(m), { title: e.name.repeat(12), notes: uvNotes(m) }), 'image/svg+xml'), xs = [...d.querySelectorAll('.max')].map((t) => +t.getAttribute('x'));
    ok(!d.querySelector('parsererror'), e.name);
    xs.forEach((x, k) => { ok(x > 30 && x < 940, e.name); if (k) ok(x - xs[k - 1] >= 24, `${e.name}: ${xs}`); });
  }
});
