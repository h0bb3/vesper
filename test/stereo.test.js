// R and S, E and Z explained: the priorities and what decides them, chiral, meso or achiral, how to look at a centre, and the figure.
import { test, ok, equal, near, note } from './harness.js';
import { Molecule, neighbours } from '../src/molecule.js';
import { fromCentre } from '../src/builder.js';
import { perceive } from '../src/chem.js';
import { EXAMPLES } from '../src/library.js';
import { siteGroups, siteView, siteWhys, siteWords, stereoDetails, stereoKind, stereoLabels, stereoSites, stereoSvg, isOwnMirror } from '../src/stereo.js';
import * as V from '../src/vec.js';
import { CIP } from './cip-data.js';

const examples = EXAMPLES.flatMap((s) => s.items);
const read = (e) => (e.data ? Molecule.fromJSON(e.data) : fromCentre(...e.build));
const example = (name) => read(examples.find((x) => x.name === name));
const mirrored = (mol) => { const m = mol.clone(); for (const a of m.atoms) a.p[0] = -a.p[0]; return m; };
/** Atoms round the first one at the corners of a tetrahedron, seen with the last pointing away: the first three run clockwise. */
const CORNERS = [[0, 1.4, 0.4], [1.2, -0.7, 0.4], [-1.2, -0.7, 0.4], [0, 0, -1.4]];
/** A centre `el` with the groups, each a chain of [element, charge, order]. */
function centre(el, groups, q = 0) {
  const m = new Molecule(), c = m.addAtom(el, [0, 0, 0], q);
  groups.forEach((g, k) => { let last = c; g.forEach(([z, charge = 0, order = 1], n) => { const a = m.addAtom(z, V.scale(CORNERS[k], n + 1), charge); m.addBond(last, a, order); last = a; }); });
  return m;
}

test('L-alanine: N before COOH before CH₃ before H, with the reasons', () => {
  const m = example('L-Alanine'), { kind, sites: [s, ...more] } = stereoDetails(m);
  equal([kind, more.length, s.label, s.atom.el], ['Chiral', 0, 'S', 6]);
  equal(s.branches.map((b) => [b.rank, b.text, b.atom.el, b.atoms.length]), [[1, 'NH₂', 7, 3], [2, 'COOH', 6, 4], [3, 'CH₃', 6, 4], [4, 'H', 1, 1]]);
  equal(s.whys, ['N before C, atomic number 7 > 6', 'C(O, O, O) before C(H, H, H) in sphere 2', 'C before H, atomic number 6 > 1']);
  equal([siteWords(s), siteGroups(s)], ['S: 1 → 2 → 3 runs anticlockwise', 'NH₂ > COOH > CH₃ > H']);
  equal(stereoDetails(example('D-Alanine')).sites[0].label, 'R');
});

test('ibuprofen: the ring and the acid differ in the second sphere', () => {
  const { kind, sites } = stereoDetails(example('(S)-Ibuprofen'));
  equal([kind, sites.length, sites[0].label], ['Chiral', 1, 'S']);
  equal(sites[0].whys, ['C(O, O, O) before C(C, C, C) in sphere 2', 'C(C, C, C) before C(H, H, H) in sphere 2', 'C before H, atomic number 6 > 1']);
});

test('chiral, meso and achiral', () => {
  const kinds = { 'meso-Tartaric acid': 'Meso', 'L-Tartaric acid': 'Chiral', 'cis-1,2-Dimethylcyclohexane': 'Meso', 'trans-1,2-Dimethylcyclohexane': 'Chiral', Water: 'Achiral', '(E)-2-Butene': 'Achiral', Cholesterol: 'Chiral', Glycine: 'Achiral' };
  for (const [name, kind] of Object.entries(kinds)) equal(stereoDetails(example(name)).kind, kind, name);
  equal(stereoSites(example('meso-Tartaric acid')).map((s) => s.label).sort(), ['R', 'S']);
  equal(stereoSites(example('Water')), []);
});

test('a racemic pair is not meso, and a chiral allene has no centre', () => {
  const one = example('L-Alanine'), pair = one.clone(), far = mirrored(one);
  const to = far.atoms.map((a) => pair.addAtom(a.el, [a.p[0] + 12, a.p[1], a.p[2]], a.q));
  for (const b of far.bonds) pair.addBond(to[b.a.i], to[b.b.i], b.order);
  const got = stereoKind(pair);
  equal(got.kind, 'Achiral'); ok(got.why.includes('its mirror image beside it'), got.why);
  const m = new Molecule(), c = [-1.3, 0, 1.3].map((x) => m.addAtom(6, [x, 0, 0]));
  m.addBond(c[0], c[1], 2); m.addBond(c[1], c[2], 2);
  for (const [a, el, p] of [[0, 9, [-1.9, 0.9, 0]], [0, 1, [-1.9, -0.9, 0]], [2, 9, [1.9, 0, 0.9]], [2, 1, [1.9, 0, -0.9]]]) m.addBond(c[a], m.addAtom(el, p));
  const allene = stereoDetails(m);
  equal([allene.kind, allene.sites.length], ['Chiral', 0]); ok(allene.why.includes('no atom here can be labelled'), allene.why);
});

test('fumaric and maleic acid: the two COOH on opposite sides and on the same', () => {
  const m = new Molecule(), a = m.addAtom(6, [-0.67, 0, 0]), b = m.addAtom(6, [0.67, 0, 0]);
  m.addBond(a, b, 2);
  const acid = (from, x, y) => { const c = m.addAtom(6, [x, y, 0]); m.addBond(from, c); m.addBond(c, m.addAtom(8, [x * 1.6, y, 0]), 2); const o = m.addAtom(8, [x, y * 1.9, 0]); m.addBond(c, o); m.addBond(o, m.addAtom(1, [x * 1.4, y * 2.3, 0])); return c; };
  const one = acid(a, -1.4, 1.25), two = acid(b, 1.4, -1.25), h = [m.addAtom(1, [-1.2, -0.95, 0]), m.addAtom(1, [1.2, 0.95, 0])];
  m.addBond(a, h[0]); m.addBond(b, h[1]);
  const [s] = stereoSites(m);
  equal([s.label, siteWords(s), siteGroups(s)], ['E', 'E: the two 1s are on opposite sides', 'COOH > H and COOH > H']);
  equal(s.ends.map((e) => [e.high.atom === one || e.high.atom === two, e.high.atoms.length, e.low.atom.el, e.why]), [[true, 4, 1, 'C before H, atomic number 6 > 1'], [true, 4, 1, 'C before H, atomic number 6 > 1']]);
  equal([stereoDetails(m).kind, siteWhys(s)[0][0]], ['Achiral', 'On C, COOH before H']);
  for (const x of m.atoms) if (x === two || x === h[1] || (x.p[0] > 1 && x !== b)) x.p[1] = -x.p[1];
  m.touch();
  equal(stereoSites(m)[0].label, 'Z');
});

test('a tie in the second sphere is settled farther out, and a duplicate atom counts', () => {
  const m = centre(6, [[[8], [1]], [[6], [6], [9]], [[6], [6], [6]], [[1]]]), [s] = stereoSites(m);
  equal(s.whys[1], 'alike as far as sphere 2, then C(F) before C(C) in sphere 3');
  const v = centre(6, [[[8], [1]], [[6], [6, 0, 2]], [[6], [6]], [[1]]]), [t] = stereoSites(v);
  equal(t.whys[1], 'C(C, C) before C(C) in sphere 2');
});

test('a lone pair comes last, at a sulfoxide and at an imine', () => {
  const m = new Molecule(), s = m.addAtom(16, [0, 0, 0]);
  [[8, 2], [6, 1], [17, 1]].forEach(([z, order], k) => m.addBond(s, m.addAtom(z, CORNERS[k]), order));
  const [site] = stereoSites(m), last = site.branches[3], view = siteView(site);
  equal([last.text, last.atom, last.atoms, site.whys[2]], ['lone pair', null, [], 'a lone pair always comes last']);
  ok(view.back[2] > 0.95, `seen from the side of the three bonds: ${view.back}`);
  const n = new Molecule(), c = n.addAtom(6, [-0.6, 0, 0]), x = n.addAtom(7, [0.6, 0, 0]);
  n.addBond(c, x, 2); n.addBond(c, n.addAtom(6, [-1.3, 1.2, 0])); n.addBond(c, n.addAtom(1, [-1.2, -0.9, 0]));
  const o = n.addAtom(8, [1.3, 1.1, 0]); n.addBond(x, o); n.addBond(o, n.addAtom(1, [2.2, 1, 0]));
  const [imine] = stereoSites(n), end = imine.ends.find((e) => e.atom === x);
  equal([imine.label, end.high.text, end.low.text, end.why], ['Z', 'OH', 'lone pair', 'a lone pair always comes last']);
});

test('=O and –O⁻ of a phosphate do not make a molecule chiral', () => {
  const m = centre(15, [[[8], [6]], [[8], [6], [6]], [[8, 0, 2]], [[8, -1]]]);
  equal([isOwnMirror(m), stereoDetails(m).kind], [true, 'Achiral']);
  equal([stereoLabels(m).size, stereoSites(m)], [0, []], 'two alike: no label');
  // P=O counts as a single bond at P itself, so O–C goes before =O
  const [s] = stereoSites(centre(15, [[[8], [6]], [[8, 0, 2]], [[6]], [[1]]]));
  equal(s.whys[0], 'O(C) before O(nothing) in sphere 2');
});

test('every example: each label is explained, and the view shows the way it says', () => {
  let centres = 0, bonds = 0;
  for (const e of examples) {
    const m = read(e), marks = stereoLabels(m), sites = stereoSites(m);
    equal(sites.length, marks.size, e.name);
    for (const s of sites) {
      const { right, up, back } = siteView(s), flat = (p, from) => { const d = V.sub(p, from); return [V.dot(d, right), V.dot(d, up), V.dot(d, back)]; };
      near(V.dot(V.cross(right, up), back), 1, 1e-6, `${e.name}: a turn, not a reflection`);
      equal(s.label, marks.get(s.atom || s.bond), e.name);
      if (s.atom) {
        centres++;
        equal(s.branches.length, 4, e.name);
        const [p1, p2, p3] = s.branches.map((b) => b.atom && flat(b.atom.p, s.atom.p)), p4 = s.branches[3].atom && flat(s.branches[3].atom.p, s.atom.p);
        if (p4) ok(Math.hypot(p4[0], p4[1]) < 0.01 && p4[2] < -0.9, `${e.name}: 4 points away ${p4}`);
        ok(Math.abs(p1[0]) < 0.01 && p1[1] > 0, `${e.name}: 1 is up`);
        const right = s.label === 'R' ? 1 : -1;
        ok(p2[0] * right > 0 && p3[0] * right < 0, `${e.name}: ${s.label} runs the wrong way`);
        const all = s.branches.flatMap((b) => b.atoms);
        equal(all.length, new Set(all).size, `${e.name}: no atom in two groups`);
        const piece = m.pieces().find((x) => x.includes(s.atom));
        equal(all.length, piece.length - 1, `${e.name}: every atom in a group`);
      } else {
        bonds++;
        const [one, two] = s.ends.map((x) => flat(x.high.atom.p, x.atom.p)[1]);
        ok(one > 0 && (two > 0) === (s.label === 'Z'), `${e.name}: ${s.label}`);
      }
      for (const page of [true, false]) {
        const svg = stereoSvg(s, { page, title: e.name }), doc = new DOMParser().parseFromString(svg, 'image/svg+xml');
        ok(!doc.querySelector('parsererror') && !/NaN|undefined|null/.test(svg), `${e.name}: ${svg}`);
        ok(page || !svg.includes('var('), 'a file has colours of its own');
      }
    }
  }
  note(`${centres} centres and ${bonds} double bonds in the examples are explained`);
});

test('the figure: numbers and names keep off each other and inside, R and S are mirror images', () => {
  const holder = document.createElement('div');
  document.body.append(holder);
  const wrong = [];
  for (const e of examples) for (const m of [read(e), mirrored(read(e))]) for (const s of stereoSites(m)) {
    holder.innerHTML = stereoSvg(s, { page: true });
    const svg = holder.querySelector('svg'), v = svg.viewBox.baseVal, t = [...svg.querySelectorAll('circle, text.group')].map((x) => [x.textContent || 'circle', x.getBBox()]);
    for (const [n, a] of t) {
      if (a.x < v.x || a.x + a.width > v.x + v.width || a.y < v.y - 1 || a.y + a.height > v.y + v.height + 1) wrong.push(`${e.name} ${s.key}: ${n} outside`);
      for (const [k, b] of t) if (a !== b && n !== 'circle' && a.x < b.x + b.width - 1 && a.x + a.width > b.x + 1 && a.y + 3 < b.y + b.height - 3 && a.y + a.height - 3 > b.y + 3) wrong.push(`${e.name} ${s.key}: ${n} on ${k}`);
    }
  }
  holder.remove();
  equal([...new Set(wrong)], []);
});

test('the file says what the figure shows, within its width', () => {
  const [s] = stereoSites(example('L-Alanine')), doc = new DOMParser().parseFromString(stereoSvg(s, { title: 'L-Alanine <1>' }), 'image/svg+xml');
  equal(doc.querySelector('title').textContent, 'L-Alanine <1>: stereocentre S, NH₂ > COOH > CH₃ > H');
  const text = doc.documentElement.textContent;
  for (const says of ['anticlockwise, seen with 4 pointing away', '1 = NH₂', '2 before 3: C(O, O, O) before C(H, H, H) in sphere 2']) ok(text.includes(says), says);
  const holder = document.createElement('div');
  document.body.append(holder);
  holder.innerHTML = stereoSvg(s, { title: 'Poly'.repeat(60) });
  const out = [...holder.querySelectorAll('svg > g > text')].filter((t) => { const b = t.getBBox(); return b.x + b.width > 600; }).length;
  holder.remove();
  equal(out, 0, 'lines too long');
});

/** Any molecule from [[element, x, y, z, charge]…] and [[a, b, order]…]. */
const table = (atoms, bonds) => Molecule.fromJSON({ a: atoms.map(([el, x, y, z, q = 0]) => [el, x, y, z, q]), b: bonds });

/** A drawing of the same atoms in the same places, but numbered, bonded and written in an order that `seed` decides: { mol, to: old number → new }. */
function redrawn(atoms, bonds, seed) {
  let x = seed * 7919 + 1;
  const mix = (n) => { const list = [...Array(n).keys()]; for (let k = n - 1; k > 0; k--) { x = (x * 48271) % 2147483647; const j = x % (k + 1); [list[k], list[j]] = [list[j], list[k]]; } return list; };
  const from = seed ? mix(atoms.length) : [...atoms.keys()], to = []; from.forEach((old, now) => { to[old] = now; });
  return { mol: table(from.map((k) => atoms[k]), (seed ? mix(bonds.length) : [...bonds.keys()]).map((k) => { const [p, q, o] = bonds[k]; return k * seed % 2 ? [to[q], to[p], o] : [to[p], to[q], o]; })), to };
}

test('R and S are those of RDKit, however the molecule is drawn', () => {
  let labels = 0, drawings = 0;
  for (const { name, labels: want, atoms, bonds, orders } of CIP) {
    let first;
    for (const order of orders) for (let seed = 0; seed < 8; seed++) {
      const { mol, to } = redrawn(atoms, bonds.map(([p, q], k) => [p, q, +order[k]]), seed), sites = stereoSites(mol).filter((s) => s.atom);
      // RDKit goes on to the later rules, so a centre without a label here is one that ties by the first
      for (const s of sites) { equal(s.label, want[to.indexOf(s.atom.i)], `${name}, atom ${to.indexOf(s.atom.i)}, drawing ${seed}`); labels++; }
      equal(sites.length, Object.keys(want).length, `${name}: every centre has a label`);
      const says = sites.map((s) => [to.indexOf(s.atom.i), s.branches.map((b) => b.atom && to.indexOf(b.atom.i)), s.whys]).sort((p, q) => p[0] - q[0]);
      equal(says, first ||= says, `${name}: the same reasons`);
      drawings++;
    }
  }
  note(`${CIP.length} molecules in ${drawings} drawings: ${labels} labels as RDKit has them`);
});

test('a tie inside a group is settled by all that follows', () => {
  // C with OH, H, CH(CH₂CH₂F)(CH₂CH₃) and CH(CH₂CH₂Cl)(CH₂CH₃), the hydrogens left out
  const atoms = [[6, 0, 0, 0], [8, ...CORNERS[0]], [6, ...CORNERS[1]], [6, ...CORNERS[2]], [1, ...CORNERS[3]]], bonds = [[0, 1, 1], [0, 2, 1], [0, 3, 1], [0, 4, 1]];
  const chain = (from, els) => { let last = from; for (const el of els) { atoms.push([el, atoms.length, 5, 0]); bonds.push([last, atoms.length - 1, 1]); last = atoms.length - 1; } };
  chain(2, [6, 6, 9]); chain(2, [6, 6]); chain(3, [6, 6, 17]); chain(3, [6, 6]);
  for (let seed = 0; seed < 12; seed++) {
    const { mol, to } = redrawn(atoms, bonds, seed), [s] = stereoSites(mol);
    equal([s.branches.map((b) => to.indexOf(b.atom.i)), s.whys[1]], [[1, 3, 2, 4], 'alike as far as sphere 3, then C(Cl) before C(F) in sphere 4']);
  }
});

test('an aromatic ring with nitrogen ranks the same in both drawings, an imidazole has only one', () => {
  const ring = (els, orders) => {
    const n = els.length, atoms = [[6, 0, 0, 0], [8, ...CORNERS[0]], [6, ...CORNERS[1]], [1, ...CORNERS[2]], ...els.map((el, k) => [el, k, 3, -3])];
    return table(atoms, [[0, 1, 1], [0, 2, 1], [0, 3, 1], [0, 4, 1], ...els.map((_, k) => [4 + k, 4 + (k + 1) % n, orders[k]])]);
  };
  const why = (...of) => stereoSites(ring(...of))[0].whys[1];
  const pyridine = [[1, 2, 1, 2, 1, 2], [2, 1, 2, 1, 2, 1]].map((o) => why([6, 7, 6, 6, 6, 6], o));
  equal(pyridine, Array(2).fill('C(N, 6.5, C) before C(nothing) in sphere 2, where 6.5 is the mean of the atoms that a double bond of the ring can go to'));
  equal(why([6, 7, 6, 7, 6], [1, 1, 2, 1, 2]), 'C(N, C, C) before C(nothing) in sphere 2');
  const pyrylium = ring([6, 8, 6, 6, 6, 6], [2, 1, 2, 1, 2, 1]); pyrylium.atoms[5].q = 1; pyrylium.touch();
  // the reason tells of the group it stands by, also when two that tie so far part farther out
  const pair = [[6, 0, 0, 0], [6, ...CORNERS[0]], [6, ...CORNERS[1]], [6, ...CORNERS[2]], [1, ...CORNERS[3]], [8, 3, 0, 0], [7, 3, 1, 0], [6, 3, 2, 0], ...[8, 6, 6, 6, 6].map((el, k) => [el, -3, k, 0, el === 8 ? 1 : 0])];
  const links = [[0, 1, 1], [0, 2, 1], [0, 3, 1], [0, 4, 1], [1, 5, 1], [1, 6, 1], [1, 7, 1], [2, 8, 2], [8, 9, 1], [9, 10, 2], [10, 11, 1], [11, 12, 2], [12, 2, 1]];
  for (let seed = 0; seed < 8; seed++) {
    const { mol, to } = redrawn(pair, links, seed), s = stereoSites(mol).find((x) => x.atom?.i === to[0]);
    s.branches.slice(0, 2).forEach((b, k) => { if (to.indexOf(b.atom.i) === 1) ok(!s.whys[k].includes('mean'), s.whys[k]); });
    equal(s.whys[1].startsWith(to.indexOf(s.branches[1].atom.i) === 1 ? 'C(O, N, C)' : 'C(O, 7, C)'), true, s.whys[1]);
  }
  equal(stereoSites(pyrylium)[0].whys[1], 'C(O, 7, C) before C(nothing) in sphere 2, where 7 is the mean of the atoms that a double bond of the ring can go to', 'no N where there is none');
});

test('rings of equal size and rings sharing a side: where a double bond can go does not hang on the order of the bonds', () => {
  const cases = {
    // two rings of six through one pyridine bridged by CH₂CH₂: only one of them is found, and which goes by the order of the bonds
    'O[C@H](c1ncccc1)c1nc2ccc1CC2': [[8, 6, 6, 7, 6, 6, 6, 6, 6, 7, 6, 6, 6, 6, 6, 6], [[0, 1], [1, 2], [2, 3], [3, 4], [4, 5], [5, 6], [6, 7], [1, 8], [8, 9], [9, 10], [10, 11], [11, 12], [12, 13], [13, 14], [14, 15], [7, 2], [13, 8], [15, 10]],
      ['112121212121211111', '112121211212111121', '111212112121211211', '111212111212111221'], [0, 8, 2]],
    // the two carbons where the furan meets the pyridine never share a double bond with the benzene ring (RDKit counts as if they could)
    'O[C@H](c1ccc2oc3ccccc3c2n1)c1cccc(C)n1': [[8, 6, 6, 6, 6, 6, 8, 6, 6, 6, 6, 6, 6, 6, 7, 6, 6, 6, 6, 6, 6, 7], [[0, 1], [1, 2], [2, 3], [3, 4], [4, 5], [5, 6], [6, 7], [7, 8], [8, 9], [9, 10], [10, 11], [11, 12], [12, 13], [13, 14], [1, 15], [15, 16], [16, 17], [17, 18], [18, 19], [19, 20], [19, 21], [14, 2], [21, 15], [13, 5], [12, 7]],
      ['1121211212121212121121111', '1121211212121211212111211', '1121211121211212121121112', '1121211121211211212111212', '1112111212121112121122121', '1112111212121111212112221', '1112111121211112121122122', '1112111121211111212112222'], [0, 2, 15]],
  };
  for (const [name, [els, pairs, orders, want]] of Object.entries(cases)) {
    // only the centre needs its shape: O, the two rings, and a hydrogen
    const atoms = [...els, 1].map((el, k) => [el, k, 5, 5]), near = pairs.flatMap(([p, q]) => (p === 1 ? [q] : q === 1 ? [p] : []));
    atoms[1] = [6, 0, 0, 0]; [...near, els.length].forEach((a, k) => { atoms[a] = [atoms[a][0], ...CORNERS[k]]; });
    let first;
    for (const order of orders) for (let seed = 0; seed < 10; seed++) {
      const { mol, to } = redrawn(atoms, [...pairs.map(([p, q], k) => [p, q, +order[k]]), [1, els.length, 1]], seed), s = stereoSites(mol).find((x) => x.atom?.i === to[1]);
      const says = [s.branches.slice(0, 3).map((b) => to.indexOf(b.atom.i)), s.whys];
      equal(says[0], want, `${name}, drawing ${seed}`); equal(says, first ||= says, name);
    }
  }
});

test('a sulfoxide is chiral however its oxygen is drawn', () => {
  const ring = [0, 1, 2, 3, 4, 5].map((k) => [6, 2.9 + 1.4 * Math.cos(Math.PI + k * Math.PI / 3), 1.4 * Math.sin(k * Math.PI / 3), 0]);
  const make = (order, q) => table([[16, 0, 0, 0, q], [8, -0.6, 1.2, 0.6, -q], [6, -0.6, -1.4, 0.6], ...ring], [[0, 1, order], [0, 2, 1], [0, 3, 1], ...[0, 1, 2, 3, 4, 5].map((k) => [3 + k, 3 + (k + 1) % 6, k % 2 ? 1 : 2])]);
  equal([make(2, 0), make(1, 1)].map((m) => stereoKind(m).kind), ['Chiral', 'Chiral']);
});

test('trans-cyclooctene is chiral, cis-cyclooctene is not', () => {
  // the double bond is what counts: the rest of the ring only closes it
  const make = (y, z) => table([[6, -0.67, 0, 0], [6, 0.67, 0, 0], [6, 1.3, y, z], [6, 2, y, 1.5], [6, 0.8, 0.5, 2.5], [6, -0.8, -0.5, 2.5], [6, -2, 1, 1.5], [6, -1.3, 1.2, 0.5]], [0, 1, 2, 3, 4, 5, 6, 7].map((k) => [k, (k + 1) % 8, k ? 1 : 2]));
  equal([stereoKind(make(-1.2, 0.8)).kind, stereoKind(make(1.2, 0.5)).kind], ['Chiral', 'Achiral']);
});

test('inositols are meso though no centre has a label, and 1,4-dimethylcyclohexane is not', () => {
  const ring = (ups, on) => {
    const atoms = [], bonds = [];
    [...ups].forEach((u, k) => {
      const x = Math.cos(k * Math.PI / 3), y = Math.sin(k * Math.PI / 3), z = u === 'u' ? 1 : -1;
      atoms.push([6, 1.5 * x, 1.5 * y, 0], [on.includes(k) ? (on.length === 6 ? 8 : 6) : 1, 2 * x, 2 * y, 1.2 * z], [1, 2 * x, 2 * y, -z]);
      bonds.push([3 * k, 3 * ((k + 1) % 6), 1], [3 * k, 3 * k + 1, 1], [3 * k, 3 * k + 2, 1]);
    });
    return table(atoms, bonds);
  };
  const all = [0, 1, 2, 3, 4, 5];
  equal(['uuuuuu', 'uuuuud', 'uududd'].map((u) => stereoKind(ring(u, all)).kind), ['Meso', 'Meso', 'Chiral']);
  equal(['uuuuuu', 'uuuddd'].map((u) => stereoKind(ring(u, [0, 3])).kind), ['Achiral', 'Achiral'], 'cis and trans, neither has a hand');
});

test('L- and D-alanine with water: no claim about the water', () => {
  const m = example('L-Alanine');
  for (const [k, x] of [mirrored(m), example('Water')].entries()) { const to = x.atoms.map((a) => m.addAtom(a.el, [a.p[0] + 12 * (k + 1), a.p[1], a.p[2]], a.q)); for (const b of x.bonds) m.addBond(to[b.a.i], to[b.b.i], b.order); }
  equal(stereoKind(m), { kind: 'Achiral', why: 'as a whole: each chiral molecule here has its mirror image beside it' });
});

test('a double bond whose groups differ far out only, drawn in two orders', () => {
  const atoms = [[6, -0.67, 0, 0], [6, 0.67, 0, 0]], bonds = [[0, 1, 2]];
  const arm = (from, x, y, halogen) => {
    const add = (on, el, k) => { atoms.push([el, x + Math.sign(x) * k, y, k]); bonds.push([on, atoms.length - 1, 1]); return atoms.length - 1; };
    const c = add(from, 6, 0), ethyl = add(c, 6, 1); add(ethyl, 6, 2);      // the ethyl first, though the longer arm outranks it
    const far = add(c, 6, 3); add(add(far, 6, 4), halogen, 5);
  };
  arm(0, -1.4, 1.2, 9); arm(0, -1.4, -1.2, 17); arm(1, 1.4, 1.2, 9); arm(1, 1.4, -1.2, 17);
  for (const flip of [false, true]) {
    const list = bonds.slice();
    if (flip) for (const n of [0, 2]) { const at = 1 + 6 * n; [list[at + 1], list[at + 3]] = [list[at + 3], list[at + 1]]; }
    const [s] = stereoSites(table(atoms, list));
    equal(s.label, 'Z', `flip ${flip}`);
    ok(s.ends.every((e) => e.high.atoms.some((a) => a.el === 17)), 'chlorine goes first');
  }
});

test('trans-cyclooctene with a flat double bond, a flattened sulfoxide, nine centres in a ring', () => {
  const ring = table([[6, -0.67, 0, 0], [6, 0.67, 0, 0], [6, 1.3, -1.2, 0], [6, 2, -1, 1.5], [6, 0.8, -0.4, 2.5], [6, -0.8, 0.4, 2.5], [6, -2, 1, 1.5], [6, -1.3, 1.2, 0]], [0, 1, 2, 3, 4, 5, 6, 7].map((k) => [k, (k + 1) % 8, k ? 1 : 2]));
  equal(stereoKind(ring).kind, 'Chiral');
  const benzene = [0, 1, 2, 3, 4, 5].map((k) => [6, 3.2 + 1.4 * Math.cos(Math.PI + k * Math.PI / 3), 1.4 * Math.sin(k * Math.PI / 3), 0]);
  const flat = table([[16, 0, 0, 0, 1], [8, -0.6, 1.2, 0, -1], [6, -0.6, -1.4, 0], ...benzene], [[0, 1, 1], [0, 2, 1], [0, 3, 1], ...[0, 1, 2, 3, 4, 5].map((k) => [3 + k, 3 + (k + 1) % 6, k % 2 ? 1 : 2])]);
  equal(stereoKind(flat).kind, null); ok(stereoKind(flat).why.includes('lays such a sulfur flat'));
  const atoms = [], bonds = [];
  for (let k = 0; k < 9; k++) { const x = Math.cos(k * Math.PI / 4.5), y = Math.sin(k * Math.PI / 4.5); atoms.push([6, 2.2 * x, 2.2 * y, 0], [8, 2.7 * x, 2.7 * y, 1.2], [1, 2.7 * x, 2.7 * y, -1]); bonds.push([3 * k, 3 * ((k + 1) % 9), 1], [3 * k, 3 * k + 1, 1], [3 * k, 3 * k + 2, 1]); }
  equal(stereoKind(table(atoms, bonds)).kind, 'Meso');
});

test('large cages and long chains are answered at once', () => {
  // a piece of the diamond lattice with a fluorine here and there
  const atoms = [], bonds = [], at = new Map(), R = 5.2, a = 3.57;
  for (let i = -3; i <= 3; i++) for (let j = -3; j <= 3; j++) for (let k = -3; k <= 3; k++) for (const [x, y, z] of [[0, 0, 0], [0, 2, 2], [2, 0, 2], [2, 2, 0]]) for (const s of [0, 1]) {
    const p = [i * 4 + x + s, j * 4 + y + s, k * 4 + z + s];
    if (Math.hypot(...p) * a / 4 < R) { at.set(p.join(), atoms.length); atoms.push([6, ...p.map((v) => v * a / 4)]); }
  }
  let n = 0;
  for (const [key, c] of [...at]) {
    const p = key.split(',').map(Number), s = p[0] & 1 ? -1 : 1;
    for (const d of [[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]]) {
      const q = p.map((v, i) => v + s * d[i]), o = at.get(q.join());
      if (o == null) { atoms.push([n++ % 7 ? 1 : 9, ...q.map((v, i) => (p[i] + (v - p[i]) * 0.7) * a / 4)]); bonds.push([c, atoms.length - 1, 1]); } else if (c < o) bonds.push([c, o, 1]);
    }
  }
  const m = table(atoms, bonds);
  let t = performance.now(); const { sites, open } = stereoDetails(m), cage = performance.now() - t;
  note(open || 'all centres of the cage are ranked');
  const line = [], links = [];
  for (let k = 0; k < 900; k++) { line.push([6, k * 1.27, k % 2 * 0.8, 0], [1, k * 1.27, k % 2 * 0.8, 1], [1, k * 1.27, k % 2 * 0.8, -1]); links.push([3 * k, 3 * k + 1, 1], [3 * k, 3 * k + 2, 1]); if (k) links.push([3 * k - 3, 3 * k, 1]); }
  const long = table(line, links); stereoLabels(long);
  t = performance.now(); const { kind } = stereoKind(long), chain = performance.now() - t;
  note(`a cage of ${atoms.length} atoms with ${sites.length} centres: ${cage.toFixed(0)} ms, a chain of 900 carbons: ${chain.toFixed(0)} ms`);
  equal(kind, 'Achiral'); ok(cage < 600 && chain < 200, `${cage} ${chain}`);
});

test('groups with too many paths to follow get no label, and that is said', () => {
  // dodecahedrane: all carbons alike, and paths without end
  const links = '0-1 1-2 2-3 3-4 4-0 0-5 1-6 2-7 3-8 4-9 5-10 10-6 6-11 11-7 7-12 12-8 8-13 13-9 9-14 14-5 10-15 11-16 12-17 13-18 14-19 15-16 16-17 17-18 18-19 19-15'.split(' ').map((b) => [...b.split('-').map(Number), 1]);
  const atoms = [...Array(40).keys()].map((k) => [k < 20 ? 6 : 1, Math.cos(k * 2.4) * 3, Math.sin(k * 2.4) * 3, k % 20 * 0.3]);
  for (let k = 0; k < 20; k++) links.push([k, k + 20, 1]);
  const t = performance.now(), got = stereoDetails(table(atoms, links)), ms = performance.now() - t;
  equal([got.sites, got.open], [[], '20 centres or double bonds have no label because the groups there have too many paths to follow']);
  atoms[20][0] = 9; atoms[27][0] = 17;
  equal(stereoDetails(table(atoms, links)).open, '', 'with a fluorine and a chlorine all are ranked');
  ok(ms < 1500, `${ms} ms`);
});

test('a chain of CF₂ has no centre, and that is seen at once', () => {
  const atoms = [], links = [];
  for (let k = 0; k < 900; k++) { atoms.push([6, k * 1.27, k % 2 * 0.8, 0], [9, k * 1.27, k % 2 * 0.8, 1], [9, k * 1.27, k % 2 * 0.8, -1]); links.push([3 * k, 3 * k + 1, 1], [3 * k, 3 * k + 2, 1]); if (k) links.push([3 * k - 3, 3 * k, 1]); }
  const m = table(atoms, links); perceive(m);
  const t = performance.now(), labels = stereoLabels(m).size, ms = performance.now() - t;
  equal([labels, stereoDetails(m).open], [0, '']); ok(ms < 300, `${ms} ms`);
});

test('a row of rings with ten centres without a label: achiral, and that meso was not settled', () => {
  const atoms = [], bonds = [], add = (el, p, on) => { atoms.push([el, ...p]); if (on != null) bonds.push([on, atoms.length - 1, 1]); return atoms.length - 1; };
  let last = add(6, [-2.9, 0, 0]);
  for (let n = 0; n < 5; n++) {
    const x = n * 4.4, ring = [0, 1, 2, 3, 4, 5].map((k) => add(6, [x - 1.45 * Math.cos(k * Math.PI / 3), 1.45 * Math.sin(k * Math.PI / 3), k % 2 ? 0.25 : -0.25]));
    ring.forEach((a, k) => bonds.push([a, ring[(k + 1) % 6], 1]));
    bonds.push([last, ring[0], 1]); add(1, [x - 1.6, 0, 1], ring[0]); add(1, [x + 1.6, 0, 1], ring[3]);
    for (const k of [1, 2, 4, 5]) for (const z of [1, -1]) add(1, [x - 1.8 * Math.cos(k * Math.PI / 3), 1.8 * Math.sin(k * Math.PI / 3), z], ring[k]);
    last = ring[3];
  }
  for (let k = 0; k < 400; k++) { last = add(6, [20.5 + k * 1.27, k % 2 * 0.8, 0], last); }
  const m = table(atoms, bonds), t = performance.now(), got = stereoKind(m), ms = performance.now() - t;
  note(`five rings and a chain, ${atoms.length} atoms: ${ms.toFixed(0)} ms`);
  equal(got.kind, 'Achiral'); ok(got.why.includes('not tried whether it is meso'), got.why);
  const back = table(atoms.slice().reverse(), bonds.map(([a, b, o]) => [atoms.length - 1 - a, atoms.length - 1 - b, o]));
  equal(stereoKind(back), got, 'the atoms in the other order'); ok(ms < 1500, `${ms} ms`);
});
