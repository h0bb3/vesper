// The infrared spectrum: which bonds absorb where, read from a table of typical bands as students use it, and the curve
// those bands make. Nothing is calculated from the shape or the masses: a band stands where its kind of bond usually has it.
import { neighbours, other, hydrogens } from './molecule.js';
import { perceive, functionalGroups, hydrogenBonds, equalEnds } from './chem.js';
import { classes, widthOf, n1, esc } from './skeletal.js';
import { stereoLabels } from './stereo.js';
import { EL } from './periodic.js';
import * as V from './vec.js';

export const FROM = 4000, TO = 400;                   // cm⁻¹: the ends of the chart
const DEPTH = { strong: 0.95, medium: 0.4, weak: 0.13 };      // how much a band takes, as absorbance: 11 %, 40 % and 74 % are let through at its middle
const WIDTH = { sharp: 12, broad: 110 };              // half the width at half the depth, cm⁻¹, unless the band says otherwise
const HALOGENS = [9, 17, 35, 53];
const TIED = 'Broad because these groups hold on to each other by hydrogen bonds.', LOOSE = 'Sharp because nothing holds on to it by a hydrogen bond.';

/** The bands of a molecule between 4000 and 400 cm⁻¹, from the highest to the lowest:
 *    [{ key, name: 'C=O stretch', of: 'ester', at, peaks: [cm⁻¹…], from, to, shape: 'sharp' | 'broad', strength: 'strong' | 'medium' | 'weak',
 *       width, note, count: how many such groups, atoms, bonds }…]
 *  from and to are where the band is usually found, the higher first. As in the spectrum of the pure compound, where O–H and
 *  N–H are hydrogen-bonded to their neighbours; `dilute`: as in a dilute solution, where only those of the shape itself are. */
export function irBands(mol, { dilute = false } = {}) {
  // kept until the bonds change, or what the shape says of them: its hydrogen bonds, and which side the H of a C=C are on
  const held = hydrogenBonds(mol), d = perceive(mol), labels = stereoLabels(mol);
  const key = `${held.map((b) => `${b.h.i}-${b.a.i}`)}|${mol.bonds.filter((b) => b.order === 2 && b.a.el === 6 && b.b.el === 6).map((b) => `${labels.get(b) || ''}${acrossH(b) ? 't' : ''}`)}`;
  d.ir = d.ir || {};
  if (d.ir[dilute]?.key !== key) d.ir[dilute] = { key, bands: find(mol, dilute, new Set(held.flatMap((b) => [b.h, b.a]))) };
  return d.ir[dilute].bands;
}

/** Whether a C=C has one H on each carbon, on opposite sides. */
function acrossH(b) {
  const [p, q] = [hydrogens(b.a), hydrogens(b.b)];
  return p.length === 1 && q.length === 1 && Math.abs(V.dihedral(p[0].p, b.a.p, b.b.p, q[0].p)) > Math.PI / 2;
}

function find(mol, dilute, held) {
  const { atom, bond, rings } = perceive(mol), groups = functionalGroups(mol), out = new Map(), number = classes(mol);
  const bondsOf = (atoms) => { const all = new Set(atoms); return mol.bonds.filter((b) => all.has(b.a) && all.has(b.b)); };
  /** at: a number, or the numbers of several dips, the first of them the band's own. */
  const add = (name, of, at, [from, to], strength, atoms, { shape = 'sharp', width = WIDTH[shape], note = '', bonds = bondsOf(atoms) } = {}) => {
    const peaks = [].concat(at), key = `${name}|${of}|${peaks}`;
    const band = out.get(key) || { key, name, of, at: peaks[0], peaks, from, to, shape, strength, width, note, count: 0, atoms: [], bonds: [] };
    band.count++;
    for (const [list, more] of [[band.atoms, atoms], [band.bonds, bonds]]) for (const x of more) if (!list.includes(x)) list.push(x);
    out.set(key, band);
  };
  const broad = { shape: 'broad' };
  const carbon = (a) => a.el === 6, aromatic = (a) => atom[a.i].aromatic, order = (a, b) => mol.bondBetween(a, b)?.order || 0;
  const doubleTo = (a, el) => a.bonds.find((b) => b.order === 2 && (!el || other(b, a).el === el));
  const terminalO = (a) => neighbours(a).filter((x) => x.el === 8 && x.bonds.length === 1);
  /** A π system on the carbon x that a C=O or C=C beside it is conjugated with. */
  const pi = (x) => carbon(x) && (aromatic(x) || x.bonds.some((b) => b.order > 1 && carbon(other(b, x))));
  const smallest = (a) => Math.min(...atom[a.i].rings.map((r) => rings[r].atoms.length));      // Infinity outside rings
  const ringOf = (a, b) => bond.get(mol.bondBetween(a, b)).ring;
  /** Whether the two ends of a double or triple bond pull alike, so that stretching it moves no charge and infrared light passes. */
  const silent = (b) => number.get(b.a) === number.get(b.b) && !b.a.q && !b.b.q && !bond.get(b).ring
    && (b.order === 3 || stereoLabels(mol).get(b) !== 'Z');
  const kind = new Map();                             // atom → the name of the group it makes: the O of an acid's OH, the N of an amide
  for (const g of groups) for (const a of g.atoms) if (!kind.has(a) && !(g.name === 'Aromatic ring')) kind.set(a, g.name);
  const told = new Set();                             // the bonds of C, N, S and P to O that have had their band

  // ---- X–H
  for (const x of mol.atoms) {
    const hs = hydrogens(x), all = [x, ...hs], near = neighbours(x), g = kind.get(x), cs = near.filter(carbon);
    if (!hs.length || x.el === 1) continue;
    const free = dilute && !hs.some((h) => held.has(h));
    if (x.el === 8) {
      if (near.length === hs.length && hs.length === 2) {
        if (free) add('O–H stretch', 'water', [3657, 3756], [3760, 3650], 'medium', all, { note: LOOSE });
        else add('O–H stretch', 'water', 3400, [3700, 3000], 'strong', all, { ...broad, width: 170, note: TIED });
        add('H–O–H bend', 'water', 1640, [1650, 1590], 'medium', all, { width: 25 });
      } else if (x.q > 0) add('O–H stretch', 'O⁺–H', 2900, [3300, 2300], 'strong', all, { ...broad, width: 280 });
      else if (g === 'Carboxylic acid') {
        if (free) add('O–H stretch', 'carboxylic acid', 3530, [3560, 3500], 'medium', all, { note: LOOSE });
        else add('O–H stretch', 'carboxylic acid', 3000, [3300, 2500], 'strong', all, { ...broad, width: 270, note: 'Very broad, and lies over the C–H bands: acids hold on to each other in pairs.' });
        if (!free) add('O–H bend', 'carboxylic acid', 930, [960, 900], 'medium', all, { ...broad, width: 25 });
      } else if (near.some((n) => n.el === 15 || n.el === 16)) add('O–H stretch', `${near.some((n) => n.el === 15) ? 'P' : 'S'}–OH`, free ? 3600 : 2850, free ? [3650, 3550] : [3200, 2100], 'medium', all, free ? {} : { ...broad, width: 300, note: TIED });
      else {
        const of = { Alcohol: 'alcohol', Phenol: 'phenol', Enol: 'enol' }[g] || 'O–H', at = { phenol: [3610, 3330], enol: [3590, 3300] }[of] || [3620, 3340];
        if (free) add('O–H stretch', `${of}, free`, at[0], [3650, 3580], 'medium', all, { note: LOOSE });
        else if (dilute) add('O–H stretch', `${of}, hydrogen-bonded`, 3400, [3570, 3200], 'medium', all, { ...broad, width: 80, note: 'Broad because it is in a hydrogen bond in this shape.' });
        else add('O–H stretch', of, at[1], [3550, 3200], 'strong', all, { ...broad, width: 120, note: TIED });
      }
    } else if (x.el === 7) {
      const n = hs.length, two = n === 2, wide = { width: 45 };
      const pair = two ? 'Two dips: the two N–H bonds stretch in step and against each other.' : '';
      if (x.q > 0) {
        if (n === 4) { add('N–H stretch', 'ammonium', 3140, [3300, 3030], 'strong', all, broad); add('N–H bend', 'ammonium', 1400, [1430, 1390], 'strong', all, { width: 25 }); }
        else { add('N–H stretch', 'N⁺–H', 2950, [3200, 2400], 'strong', all, { ...broad, width: 220 }); if (n > 1) add('N–H bend', 'N⁺–H', [1600, 1520], [1620, 1490], 'medium', all, { width: 25 }); }
      } else if (g === 'Amide' || g === 'Carbamate' || g === 'Sulfonamide') {
        const of = g.toLowerCase();
        if (two) add('N–H stretch', `${of}, NH₂`, free ? [3520, 3400] : [3350, 3180], free ? [3530, 3390] : [3370, 3170], 'medium', all, { ...wide, note: pair });
        else add('N–H stretch', `${of}, NH`, free ? 3440 : 3300, free ? [3460, 3400] : [3350, 3270], 'medium', all, { ...wide, width: free ? 15 : 45 });
        if (g === 'Sulfonamide') add('N–H bend', `${of}, N–H`, 1555, [1570, 1530], 'weak', all, { width: 18 });
        else if (two) add('N–H bend', `${of}, NH₂`, 1625, [1650, 1590], 'medium', all, { width: 18 });
        else if (smallest(x) > 8) add('N–H bend', `${of}, with its C–N stretch`, 1540, [1570, 1515], 'strong', [...all, ...cs.filter((c) => doubleTo(c, 8)).slice(0, 1)], { width: 18, note: 'The amide II band: the N–H bend together with the C–N stretch.' });
      } else if (n === 3) {
        add('N–H stretch', 'ammonia', free ? [3337, 3444] : [3380, 3220], [3450, 3200], 'medium', all, wide);
        add('N–H bend', 'ammonia', 1628, [1650, 1600], 'medium', all, { width: 25 });
        add('N–H bend', 'ammonia, all three together', 950, [1070, 930], 'strong', all, { width: 30, note: 'The three H fold up and down like an umbrella.' });
      } else if (two) {
        const ring = cs.some(aromatic), of = `${ring ? 'aromatic ' : ''}${g === 'Amine' ? 'amine, ' : ''}NH₂`;
        add('N–H stretch', of, ring ? (free ? [3395, 3480] : [3355, 3430]) : free ? [3400, 3330] : [3370, 3290], [3500, 3280], 'medium', all, { ...wide, width: free ? 20 : 40, note: pair });
        add('N–H bend', of, 1610, [1650, 1580], 'medium', all, { width: 22 });
      } else if (aromatic(x)) add('N–H stretch', 'N–H in an aromatic ring', free ? 3490 : 3400, [3500, 3100], 'medium', all, { ...wide, width: free ? 15 : 80 });
      else add('N–H stretch', g === 'Amine' ? 'amine, NH' : 'N–H', free ? 3340 : 3300, [3500, 3270], g === 'Amine' ? 'weak' : 'medium', all, wide);
    } else if (carbon(x)) {
      const triple = x.bonds.some((b) => b.order === 3), db = x.bonds.filter((b) => b.order === 2), carbonyl = doubleTo(x, 8);
      const halides = near.filter((n) => HALOGENS.includes(n.el)).length;
      if (triple) {
        add('≡C–H stretch', 'C–H on a triple bond', 3300, [3330, 3270], 'strong', all, { width: 18 });
        add('≡C–H bend', 'C–H on a triple bond', near.some((n) => n.el === 7) ? 712 : 640, [735, 610], 'strong', all, { width: 28 });
      } else if (g === 'Aldehyde') {
        if (hs.length === 1) add('C–H stretch', 'aldehyde', [2720, 2820], [2850, 2700], 'medium', all, { width: 16, note: 'Two dips, of which the one near 2720 cm⁻¹ stands clear of other C–H bands: a sign of an aldehyde.' });
        else add('C–H stretch', 'formaldehyde', [2780, 2850], [2850, 2770], 'medium', all);
      } else if (carbonyl) add('C–H stretch', 'C–H on a C=O', 2930, [2960, 2850], 'weak', all, { width: 25 });
      else if (aromatic(x)) add('=C–H stretch', 'aromatic ring', 3040, [3100, 3000], 'weak', all, { width: 18, note: 'Above 3000 cm⁻¹: H on a flat (sp²) carbon.' });
      else if (db.some((b) => carbon(other(b, x)))) add('=C–H stretch', 'alkene', 3080, [3100, 3010], 'medium', all, { width: 16, note: 'Above 3000 cm⁻¹: H on a flat (sp²) carbon.' });
      else if (db.length) add('C–H stretch', 'C–H on a C=N or C=S', 3000, [3050, 2850], 'weak', all, { width: 25 });
      else if (near.length === 4 && hs.length === 4) {
        add('C–H stretch', 'methane', 3020, [3025, 3010], 'strong', all);
        add('C–H bend', 'methane', 1306, [1310, 1300], 'strong', all);
      } else if (near.length === 4 && halides > 1) add('C–H stretch', 'C–H beside halogens', 3020, [3080, 2980], 'weak', all);
      else if (near.length === 4 && smallest(x) === 3) add('C–H stretch', 'C–H in a three-membered ring', 3040, [3100, 2990], 'medium', all, { width: 25 });
    } else {
      const el = EL[x.el].sym;
      const [at, range, strength, width] = { 16: [2560, [2600, 2550], 'weak', 14], 15: [2350, [2440, 2275], 'medium', 25], 14: [2150, [2250, 2100], 'strong', 22], 5: [2500, [2640, 2350], 'strong', 40], 34: [2290, [2310, 2270], 'weak', 14], 32: [2080, [2160, 2000], 'strong', 20],
        ...(near.length === 1 && { 9: [3960, [4000, 3900], 'strong', 14], 17: [2890, [2900, 2880], 'strong', 14], 35: [2560, [2570, 2550], 'strong', 14], 53: [2230, [2240, 2220], 'weak', 14] }) }[x.el] || [];
      if (at) add(`${el}–H stretch`, `${el}–H`, at, range, strength, all, { width });
    }
  }

  // C–H on carbons with four single bonds: all together, as they lie in the spectrum. Weak when they are few in a large molecule
  const alkyl = mol.atoms.filter((x) => carbon(x) && x.bonds.length === 4 && hydrogens(x).length && hydrogens(x).length < 4), heavy = mol.atoms.filter((a) => a.el !== 1).length;
  const plain = alkyl.filter((x) => smallest(x) > 3 && neighbours(x).filter((n) => HALOGENS.includes(n.el)).length < 2), share = plain.reduce((s, x) => s + hydrogens(x).length, 0) / heavy;
  const each = (list, f) => list.forEach((x) => f([x, ...hydrogens(x)]));
  each(plain, (all) => add('C–H stretch', 'alkyl', [2960, 2925, 2860], [3000, 2840], share >= 1.6 ? 'strong' : share >= 0.4 ? 'medium' : 'weak', all, { width: 18, note: 'Below 3000 cm⁻¹: H on a carbon with four single bonds (sp³).' }));
  each(alkyl.filter((x) => hydrogens(x).length > 1), (all) => add('C–H bend', 'CH₂ and CH₃', 1455, [1475, 1430], share >= 0.4 ? 'medium' : 'weak', all, { width: 16 }));
  each(alkyl.filter((x) => hydrogens(x).length === 3), (all) => {
    const acyl = neighbours(all[0]).some((n) => carbon(n) && n.bonds.length === 3 && doubleTo(n, 8));
    add('C–H bend', acyl ? 'CH₃ on a C=O' : 'CH₃', acyl ? 1365 : 1378, acyl ? [1375, 1350] : [1390, 1370], acyl && share >= 0.4 ? 'medium' : 'weak', all, { width: 11 });
  });

  const CYANATE = ['cyanate ion', 2165, [2225, 2150]], THIOCYANATE = ['thiocyanate ion', 2055, [2100, 2040]];
  // ---- triple bonds, and two double bonds in line
  for (const b of mol.bonds) {
    if (b.order !== 3) continue;
    const { a, b: z } = b, pair = [a, z], els = [a.el, z.el].sort((p, q) => p - q).join();
    if (els === '6,6') {
      const end = pair.some((x) => hydrogens(x).length);
      if (!silent(b)) add('C≡C stretch', end ? 'alkyne at the end of a chain' : 'alkyne inside a chain', end ? 2120 : 2220, end ? [2140, 2100] : [2260, 2190], 'weak', pair);
    } else if (els === '6,7') {
      const [c, n] = a.el === 6 ? [a, z] : [z, a], more = neighbours(c).filter((x) => x !== n);
      if (n.bonds.length > 1) add('N≡C stretch', 'isocyanide', 2145, [2165, 2110], 'strong', pair);
      else if (!more.length || more[0].el === 1) add('C≡N stretch', more.length ? 'hydrogen cyanide' : 'cyanide', more.length ? 2095 : 2080, [2200, 2070], more.length ? 'weak' : 'medium', pair);
      else if (more[0].q < 0 && (more[0].el === 8 || more[0].el === 16)) add('C≡N stretch', ...(more[0].el === 8 ? CYANATE : THIOCYANATE), 'strong', pair, { width: 18 });
      else if (more[0].el === 16) add('C≡N stretch', 'thiocyanate', 2155, [2170, 2130], 'medium', pair);
      else if (more[0].el === 7) add('C≡N stretch', 'cyanamide', 2225, [2260, 2200], 'strong', pair);
      else add('C≡N stretch', more.some(pi) ? 'conjugated nitrile' : 'nitrile', more.some(pi) ? 2228 : 2250, more.some(pi) ? [2240, 2215] : [2260, 2240], 'medium', pair);
    } else if (els === '6,8') add('C≡O stretch', 'carbon monoxide', 2143, [2150, 2130], 'strong', pair);
    else if (els === '7,7' && pair.some((x) => x.q > 0) && !pair.some((x) => neighbours(x).some((n) => n.q < 0))) add('N≡N stretch', 'diazonium', 2280, [2300, 2240], 'strong', pair);
  }
  for (const y of mol.atoms) {
    if (y.bonds.length !== 2 || y.bonds.reduce((s, b) => s + b.order, 0) !== 4 || !(carbon(y) || (y.el === 7 && y.q > 0))) continue;
    const ends = neighbours(y), all = [ends[0], y, ends[1]], name = ends.map((e) => EL[e.el].sym).sort(), is = y.bonds.map((b) => b.order);
    if (is.includes(3) && !(y.el === 7 && ends.some((e) => e.q < 0))) continue;      // an alkyne or a nitrile, told above
    const text = `${EL[ends[0].el].sym}=${EL[y.el].sym}=${EL[ends[1].el].sym}`, ion = ends.some((e) => e.q < 0) && !y.q, alike = number.get(ends[0]) === number.get(ends[1]);
    const [at, range, of, strength = 'strong'] = (ion && { 'N,O': [CYANATE[1], CYANATE[2], CYANATE[0]], 'N,S': [THIOCYANATE[1], THIOCYANATE[2], THIOCYANATE[0]] }[`${name}`]) || (alike && y.el === 7 && `${name}` === 'N,N' && [2040, [2060, 2010], 'azide ion']) || {
      'C|O,O': [2349, [2360, 2330], 'carbon dioxide'], 'C|S,S': [1530, [1540, 1510], 'carbon disulfide'], 'C|N,O': [2270, [2285, 2250], 'isocyanate'], 'C|N,S': [2100, [2140, 1990], 'isothiocyanate'],
      'C|C,O': [2130, [2155, 2100], 'ketene'], 'C|C,C': [1950, [1980, 1930], 'allene', 'medium'], 'C|N,N': [2130, [2145, 2100], 'carbodiimide'], 'C|O,S': [2060, [2075, 2045], 'carbonyl sulfide'],
      'N|N,N': [2110, [2160, 2090], 'azide'], 'N|N,O': [2224, [2240, 2210], 'nitrous oxide'], 'N|O,O': [2360, [2390, 2340], 'nitronium ion'], 'N|C,N': [2080, [2120, 2010], 'diazo compound'],
    }[`${EL[y.el].sym}|${name}`] || [2150, [2300, 1900], 'two double bonds in line'];
    for (const b of y.bonds) told.add(b);
    add(`${text} stretch`, of, at, range, strength, all, { width: 20, note: alike ? 'The two ends move the same way, against the middle. When they move apart together no charge shifts, and that stretch gives no band.' : '' });
    if (`${name}` === 'O,O' && carbon(y)) add(`${text} bend`, of, 667, [670, 660], 'strong', all);
    if (`${name}` === 'N,O' && y.el === 7) add('N–O stretch', of, 1285, [1300, 1270], 'medium', [y, ends.find((e) => e.el === 8)]);
    if (`${name}` === 'N,N' && y.el === 7 && !alike) add('N=N=N stretch', 'azide, in step', 1270, [1340, 1180], 'medium', all, { width: 18 });
  }

  for (const o of mol.atoms) {
    const ends = neighbours(o);
    if (o.el !== 8 || o.q !== 1 || ends.length !== 2 || ends.some((x) => x.el !== 8 || x.bonds.length !== 1)) continue;
    add('O–O stretch', 'ozone', 1042, [1060, 1030], 'strong', [o, ...ends], { note: 'The two bonds are alike and stretch against each other.' });
    add('O–O–O bend', 'ozone', 701, [710, 690], 'weak', [o, ...ends]);
  }

  // ---- C=O, from the groups; what hangs on the C moves the band
  const allyl = (c, not) => neighbours(c).filter((x) => x !== not && pi(x)).length;      // how many π systems the C=O shares its electrons with
  const CO = 'C=O stretch', lower = 'Lower than usual: the C=O shares its electrons with the double bonds next to it.', strained = 'Higher than usual: the C=O is in a small ring.';
  for (const g of groups) {
    const [c, o] = g.atoms, set = (at, range, of, { strength = 'strong', width = 14, note = '', atoms = [c, o] } = {}) => { add(CO, of, at, range, strength, atoms, { width, note, bonds: atoms.length === 2 ? undefined : atoms.flatMap((x) => (x.el === 8 && x.bonds.length === 1 ? x.bonds : [])) }); };
    const conj = c && carbon(c) ? allyl(c, o) : 0, ring = c ? smallest(c) : Infinity, small = ring < 6;
    if (g.name === 'Carboxylic acid') {
      const alone = dilute && !g.atoms.some((h) => held.has(h));
      set(...(alone ? [conj ? 1740 : 1760, [1780, 1730]] : conj ? [1690, [1710, 1680]] : [1710, [1725, 1700]]), conj ? 'conjugated carboxylic acid' : 'carboxylic acid', { width: 18, note: conj ? lower : '' });
    } else if (g.name === 'Carboxylate' || (g.name === 'Carbamate' && g.atoms.some((a) => a.el === 8 && a.q < 0))) {
      const os = terminalO(c);
      for (const x of os) told.add(mol.bondBetween(c, x));
      add('CO₂⁻ stretch', 'carboxylate', 1580, [1610, 1550], 'strong', [c, ...os], { width: 25, note: 'The two C–O bonds are alike and share the double bond. They stretch against each other here, and in step near 1400 cm⁻¹.' });
      add('CO₂⁻ stretch', 'carboxylate, in step', 1405, [1440, 1360], 'medium', [c, ...os], { width: 22 });
    } else if (g.name === 'Ester') {
      const oxygens = neighbours(c).filter((x) => x.el === 8 && x !== o), far = oxygens.flatMap((x) => neighbours(x).filter((n) => n !== c));
      if (oxygens.length > 1) set(small ? 1800 : 1750, small ? [1820, 1780] : [1760, 1740], small ? 'cyclic carbonate' : 'carbonate');
      else if (small) set(ring === 5 ? (conj ? 1755 : 1770) : 1820, ring === 5 ? [1795, 1740] : [1840, 1810], 'ester in a small ring', { note: strained });
      else if (far.some(pi)) set(conj ? 1735 : 1765, conj ? [1745, 1725] : [1775, 1755], 'ester of a phenol or enol', { note: conj ? '' : 'Higher than in other esters: the ring or C=C on the O draws its electrons away from the C=O.' });
      else set(conj ? 1720 : 1740, conj ? [1730, 1715] : [1750, 1735], conj ? 'conjugated ester' : 'ester', { note: conj ? lower : '' });
    } else if (g.name === 'Aldehyde') {
      if (hydrogens(c).length === 2) set(1745, [1750, 1740], 'formaldehyde');
      else set(conj ? 1695 : 1725, conj ? [1710, 1680] : [1740, 1720], conj ? 'conjugated aldehyde' : 'aldehyde', { note: conj ? lower : '' });
    } else if (g.name === 'Ketone') {
      const at = { 3: 1850, 4: 1780, 5: 1745 }[ring] || 1715, down = conj ? (conj > 1 ? 50 : 32) : 0;
      set(at - down, small ? [at - down + 15, at - down - 15] : conj ? [1700, 1650] : [1725, 1705], `${conj ? 'conjugated ' : ''}ketone${small ? ' in a small ring' : ''}`, { note: conj ? lower : small ? strained : '' });
    } else if (g.name === 'Amide') {
      const ns = neighbours(c).filter((x) => x.el === 7), imide = ns.some((n) => neighbours(n).some((x) => x !== c && carbon(x) && x.bonds.length === 3 && doubleTo(x, 8)));
      const h = hydrogens(ns[0]).length, free = dilute && ![o, ...ns.flatMap(hydrogens)].some((x) => held.has(x));
      if (ring === 4) set(1765, [1775, 1730], 'β-lactam', { note: strained });
      else if (imide && aromatic(c)) set([1700, 1655], [1760, 1630], 'two C=O on a flat ring', { note: 'As in uracil and caffeine: two C=O on one N, lowered since they share electrons with the ring.' });
      else if (imide) set([1705, 1760], [1780, 1680], 'imide', { note: 'Two C=O on one N stretch in step and against each other.' });
      else if (ring === 5) set(1700, [1720, 1680], 'amide in a small ring', { note: strained });
      else set(ns.length > 1 ? 1665 : h && free ? 1690 : h === 2 ? 1660 : h ? 1655 : 1650, [1695, 1630], ns.length > 1 ? 'urea' : 'amide', { note: 'Lower than other C=O: the N shares its lone pair with it. Also called amide I.' });
    } else if (g.name === 'Acid anhydride') {
      const at = ring === 5 ? [1780, 1860] : [1760, 1820];
      set(at, ring === 5 ? [1870, 1770] : [1830, 1740], 'acid anhydride', { atoms: [c, o, g.atoms[3], g.atoms[4]], note: 'Two C=O on one O stretch in step and against each other.' });
    } else if (g.name === 'Acyl halide') set(...(neighbours(c).some((x) => x.el === 9) ? (conj ? [1810, [1825, 1790]] : [1845, [1870, 1830]]) : conj ? [1770, [1800, 1750]] : [1800, [1820, 1780]]), 'acyl halide', { note: 'Higher than usual: the halogen draws electrons from the C=O.' });
    else if (g.name === 'Thioester') set(conj ? 1665 : 1690, [1710, 1640], 'thioester');
    else if (g.name === 'Carbamate') set(1710, [1740, 1680], 'carbamate');
    else continue;
    for (const a of g.atoms) if (carbon(a)) { const b = doubleTo(a, 8); if (b && g.atoms.includes(other(b, a))) told.add(b); }
  }

  // ---- other bonds of C, N, S and P to O that is bound to nothing else
  const equal = new Map(equalEnds(mol).map((e) => [e.centre, e.bonds]));
  for (const x of mol.atoms) {
    const os = terminalO(x).filter((o) => !told.has(mol.bondBetween(x, o))), all = [x, ...os], near = neighbours(x), g = kind.get(x), n = os.length;
    if (!n || (x.el === 6 && !doubleTo(x, 8))) continue;
    if (carbon(x)) {
      if (equal.has(x) && n === 3) { add('C–O stretch', 'carbonate ion', 1420, [1470, 1400], 'strong', all, { ...broad, width: 45, note: 'The three C–O bonds are alike and share the double bond.' }); add('O–C–O bend', 'carbonate ion', 875, [885, 860], 'medium', all); }
      else if (equal.has(x)) { add('CO₂⁻ stretch', 'hydrogen carbonate', 1630, [1660, 1600], 'strong', all, { width: 30 }); add('CO₂⁻ stretch', 'hydrogen carbonate, in step', 1370, [1410, 1300], 'strong', all, { width: 25 }); }
      else add(CO, 'C=O', 1730, [1800, 1650], 'strong', all, { width: 18 });
    } else if (x.el === 7) {
      if (g === 'Nitro') {
        const ring = near.some((y) => carbon(y) && pi(y)), note = ring ? lower.replace('C=O shares', 'NO₂ shares') : '';
        add('N–O stretch', 'nitro, against each other', ring ? 1525 : 1555, ring ? [1550, 1475] : [1570, 1540], 'strong', all, { width: 16, note: note || 'The two N–O bonds are alike and share the double bond. They stretch against each other here, and in step at a lower wavenumber.' });
        add('N–O stretch', 'nitro, in step', ring ? 1345 : 1380, ring ? [1360, 1290] : [1390, 1360], 'strong', all, { width: 14 });
      } else if (n === 3) add('N–O stretch', 'nitrate ion', 1380, [1410, 1340], 'strong', all, { ...broad, width: 40, note: 'The three N–O bonds are alike and share the double bond.' });
      else if (n === 2 && near.length === 3) { add('N–O stretch', 'nitrate, against each other', 1640, [1660, 1620], 'strong', all, { width: 16 }); add('N–O stretch', 'nitrate, in step', 1280, [1300, 1260], 'strong', all, { width: 16 }); }
      else if (n === 2) add('N–O stretch', near.some((o) => o.q < 0) && !x.q ? 'nitrite ion' : 'nitrogen dioxide', near.some((o) => o.q < 0) && !x.q ? 1250 : 1618, near.some((o) => o.q < 0) && !x.q ? [1275, 1230] : [1630, 1600], 'strong', all, { width: 25 });
      else if (os[0].q < 0) add('N–O stretch', 'N-oxide', 1250, [1310, 1200], 'strong', all, { width: 18 });
      else if (near.length === 1) add('N=O stretch', 'nitrogen monoxide', 1876, [1885, 1865], 'strong', all);
      else add('N=O stretch', near.some((y) => y.el === 8 && y.bonds.length > 1) ? 'nitrite' : 'nitroso', near.some((y) => y.el === 8 && y.bonds.length > 1) ? 1650 : 1550, near.some((y) => y.el === 8 && y.bonds.length > 1) ? [1680, 1610] : [1620, 1500], 'strong', all, { width: 16 });
    } else if (x.el === 16) {
      const ion = os.some((o) => o.q < 0) && x.q <= 0, two = (of, a, b, ra, rb) => { add('S=O stretch', `${of}, against each other`, a, ra, 'strong', all, { width: 18 }); add('S=O stretch', `${of}, in step`, b, rb, 'strong', all, { width: 16 }); };
      if (n === 4) { add('S–O stretch', 'sulfate ion', 1100, [1130, 1080], 'strong', all, { ...broad, width: 40 }); add('O–S–O bend', 'sulfate ion', 615, [680, 610], 'medium', all); }
      else if (n === 3 && near.length === 3) add('S=O stretch', ion ? 'sulfite ion' : 'sulfur trioxide', ion ? 970 : 1390, ion ? [1000, 930] : [1400, 1380], 'strong', all, { width: 25 });
      else if (n === 2 && near.length === 2) two('sulfur dioxide', 1360, 1151, [1370, 1330], [1160, 1140]);
      else if (n > 1) {
        if (g === 'Sulfonate' && ion) two('sulfonate', 1195, 1050, [1230, 1150], [1070, 1030]);
        else if (g === 'Sulfate') two('sulfate', ion ? 1250 : 1390, ion ? 1060 : 1195, ion ? [1270, 1210] : [1415, 1370], ion ? [1080, 1040] : [1210, 1180]);
        else if (g === 'Sulfonamide') two('sulfonamide', 1335, 1160, [1370, 1320], [1180, 1140]);
        else if (g === 'Sulfonyl') two('sulfone', 1310, 1140, [1350, 1290], [1160, 1120]);
        else two({ 'Sulfonic acid': 'sulfonic acid', Sulfonate: 'sulfonate' }[g] || 'SO₂', 1350, 1165, [1420, 1330], [1200, 1145]);
      } else add('S=O stretch', near.filter(carbon).length === 2 ? 'sulfoxide' : 'S=O', near.filter(carbon).length === 2 ? 1050 : 1200, near.filter(carbon).length === 2 ? [1070, 1030] : [1250, 1100], 'strong', all, { width: 20 });
    } else if (x.el === 15) {
      if (n === 4) { add('P–O stretch', 'phosphate ion', 1010, [1100, 980], 'strong', all, { ...broad, width: 45 }); add('O–P–O bend', 'phosphate ion', 560, [600, 540], 'medium', all, { width: 18 }); }
      else if (n > 1 && os.some((o) => o.q < 0)) {
        const of = n === 3 ? 'PO₃²⁻' : 'PO₂⁻', note = 'These P–O bonds are alike and share the double bond.';
        add('P–O stretch', `${of}, against each other`, n === 3 ? 1080 : 1230, n === 3 ? [1130, 1050] : [1260, 1150], 'strong', all, { width: 28, note });
        add('P–O stretch', `${of}, in step`, n === 3 ? 985 : 1085, n === 3 ? [1010, 960] : [1100, 1060], 'strong', all, { width: 20 });
      } else add('P=O stretch', near.filter((y) => y.el === 8).length > 1 ? 'phosphate' : 'P=O', near.filter((y) => y.el === 8).length > 1 ? 1240 : 1190, [1300, 1140], 'strong', all, { width: 28 });
    }
  }

  // ---- C=C, C=N, N=N, C=S and the rings
  for (const b of mol.bonds) {
    if (b.order !== 2 || bond.get(b).aromatic || told.has(b)) continue;
    const pair = [b.a, b.b], els = pair.map((x) => x.el).sort((p, q) => p - q).join();
    if (els === '6,6') {
      const beside = pair.flatMap((x) => neighbours(x).filter((y) => !pair.includes(y))), ends = pair.map((x) => hydrogens(x).length);
      const conj = beside.some((y) => pi(y) || (carbon(y) && doubleTo(y, 8))), polar = beside.some((y) => y.el === 8 || y.el === 7);
      if (!silent(b)) add('C=C stretch', conj ? 'conjugated alkene' : 'alkene', conj ? 1625 : 1650, conj ? [1650, 1600] : [1680, 1620], conj || polar ? 'medium' : 'weak', pair, { note: conj ? 'Lower than usual: it shares its electrons with the double bonds next to it.' : '' });
      const hs = pair.flatMap(hydrogens), n = ends[0] + ends[1];
      if (!n) continue;
      const [of, at, range] = n === 4 ? ['ethene', 949, [955, 940]] : n === 3 ? ['–CH=CH₂', [910, 990], [1000, 900]] : ends.includes(2) ? ['C=CH₂', 890, [900, 880]] : n === 1 ? ['C=CH–', 815, [840, 790]] : acrossH(b) ? ['trans –CH=CH–', 965, [980, 960]] : ['cis –CH=CH–', 700, [730, 665]];
      add('=C–H bend', of, at, range, n === 1 ? 'medium' : 'strong', [...pair, ...hs], { width: 13, note: 'The H move out of the plane of the C=C. Where this band lies tells how many H there are and on which side.' });
    } else if (els === '6,7') add('C=N stretch', 'C=N', 1655, [1690, 1620], 'medium', pair, { width: 16 });
    else if (els === '7,7' && !silent(b) && !pair.some((x) => x.q > 0)) add('N=N stretch', 'N=N', 1580, [1630, 1550], 'weak', pair);
    else if (els === '6,16') add('C=S stretch', 'C=S', 1100, [1200, 1050], 'medium', pair, { width: 20 });
  }
  for (const r of rings) {
    if (!r.aromatic) continue;
    if (!r.atoms.some(carbon)) continue;
    const n = r.atoms.length, bonds = r.atoms.map((a, k) => mol.bondBetween(a, r.atoms[(k + 1) % n])), whole = { bonds }, CC = bonds.some((b) => carbon(b.a) && carbon(b.b));
    const name = r.atoms.every(carbon) ? 'C=C stretch' : r.atoms.some((a) => !carbon(a) && a.el !== 7) ? 'Ring stretch' : CC ? 'C=C and C=N stretch' : 'C=N stretch';
    if (n === 6 && !CC) {
      add(name, 'aromatic ring', 1555, [1580, 1520], 'strong', r.atoms, { ...whole, width: 16 });
      add(name, 'aromatic ring, second band', 1410, [1450, 1380], 'strong', r.atoms, { ...whole, width: 14 });
    } else if (n === 6) {
      const even = r.atoms.every((a, k) => number.get(a) === number.get(r.atoms[(k + 3) % 6]));
      if (!even) add(name, 'aromatic ring', 1600, [1620, 1580], 'medium', r.atoms, { ...whole, note: 'With the band near 1500 cm⁻¹ a sign of an aromatic ring.' });
      add(name, 'aromatic ring, second band', 1495, [1525, 1470], 'medium', r.atoms, { ...whole, width: 11, note: even ? 'The band near 1600 cm⁻¹ is missing: the two halves of this ring are alike, and no charge shifts.' : '' });
    } else add('Ring stretch', 'aromatic ring of five', [1500, 1560], [1610, 1380], 'medium', r.atoms, whole);
    // the H out of the plane of the ring: it counts how many stand side by side
    const has = r.atoms.map((a) => carbon(a) && hydrogens(a).length === 1), hs = r.atoms.filter((a, k) => has[k]).flatMap(hydrogens);
    if (!hs.length) continue;
    const bend = (atoms, of, at, range, strength) => add('=C–H bend', of, at, range, strength, atoms, { width: 13, bonds: bondsOf(atoms).filter((b) => b.a.el === 1 || b.b.el === 1), note: 'The H move out of the plane of the ring. Where this band lies tells how many stand side by side.' });
    if (n !== 6) { bend([...r.atoms.filter((_, k) => has[k]), ...hs], 'H on an aromatic ring of five', 740, [840, 700], 'strong'); continue; }
    const off = has.indexOf(false), runs = [[]];      // the carbons with an H, as they stand side by side round the ring
    for (let k = 0; k < n; k++) { const at = (Math.max(off, 0) + k) % n; if (has[at]) runs[runs.length - 1].push(r.atoms[at]); else runs.push([]); }
    const most = Math.max(...runs.map((run) => run.length));
    for (const run of runs) {
      if (!run.length) continue;
      const [of, at, range] = { 6: ['benzene', 674, [680, 670]], 5: ['five H side by side', [750, 695], [770, 690]], 4: ['four H side by side', 750, [770, 735]], 3: ['three H side by side', 780, [810, 750]], 2: ['two H side by side', 825, [860, 800]], 1: ['an H on its own', 870, [900, 860]] }[run.length];
      bend([...run, ...run.flatMap(hydrogens)], run.length === 6 ? of : `aromatic, ${of}`, at, range, run.length === most ? 'strong' : 'medium');
    }
  }

  // ---- single bonds from C to O, N and halogens
  for (const x of mol.atoms) {
    if (x.el === 8 && !x.q && x.bonds.length === 2 && x.bonds.every((b) => b.order === 1) && !aromatic(x)) {
      const cs = neighbours(x).filter(carbon), g = kind.get(x), phosphorus = neighbours(x).some((y) => y.el === 15);
      if (phosphorus) { const bare = !cs.length && terminalO(neighbours(x).find((y) => y.el === 15)).length > 1; if (cs.length || hydrogens(x).length) add('P–O stretch', bare ? 'P–OH' : 'P–O', bare ? 870 : 1030, bare ? [950, 840] : [1100, 950], 'strong', [x, ...neighbours(x).filter((y) => y.el !== 1)], { width: 32 }); continue; }
      if (!cs.length) continue;
      const C_O = (of, at, range, width = 20, to = cs) => add('C–O stretch', of, at, range, 'strong', [x, ...to], { width, bonds: x.bonds.filter((b) => to.includes(other(b, x))) });
      const acyl = cs.find((c) => doubleTo(c, 8));
      if (g === 'Carboxylic acid') C_O('carboxylic acid', 1280, [1320, 1210], 25);
      else if (g === 'Acid anhydride') C_O('acid anhydride', 1050, [1300, 900], 35);
      else if (acyl && hydrogens(x).length) { if (terminalO(acyl).some((o) => o.q < 0)) C_O('hydrogen carbonate', 1005, [1040, 980]); }
      else if (acyl) {
        if (cs.length < 2) continue;                    // a peroxy acid
        const y = cs.find((c) => c !== acyl), conj = allyl(acyl);
        if (y && pi(y)) C_O('ester of a phenol or enol', 1200, [1230, 1180], 24);
        else {
          const of = g === 'Carbamate' ? 'carbamate' : conj ? 'conjugated ester' : 'ester';
          C_O(`${of}, on the C=O side`, conj ? 1280 : 1240, conj ? [1310, 1250] : [1260, 1160], 24, [acyl]);
          if (y) C_O(`${of}, on the other side`, conj ? 1110 : 1050, conj ? [1130, 1100] : [1100, 1030], 20, [y]);
        }
      } else if (cs.length === 2) {
        if (ringOf(x, cs[0]) === 3) { C_O('epoxide, in step', 1255, [1280, 1230]); C_O('epoxide, against each other', 840, [950, 750]); }
        else if (cs.some(pi)) {
          C_O('ether, on the side of the ring or C=C', 1245, [1275, 1200], 20, cs.filter(pi));
          if (!cs.every(pi)) C_O('ether, on the other side', 1040, [1075, 1020], 18, cs.filter((c) => !pi(c)));
        }
        else C_O('ether', 1115, [1150, 1070], 24);
      } else if (g === 'Phenol') C_O('phenol', 1230, [1260, 1180], 24);
      else if (g === 'Enol') C_O('enol', 1200, [1260, 1150], 24);
      else if (hydrogens(x).length) {                 // not the C–O of a nitrate or sulfate ester, or of a peroxide
        const more = neighbours(cs[0]).filter(carbon).length;
        if (neighbours(cs[0]).filter((y) => y.el === 8).length > 1) C_O('hemiacetal', 1080, [1140, 1020], 24);
        else C_O(['methanol', 'primary alcohol', 'secondary alcohol', 'tertiary alcohol'][more], [1030, 1050, 1105, 1155][more], [[1040, 1020], [1085, 1030], [1125, 1085], [1205, 1125]][more], 22);
      }
    } else if (x.el === 7 && kind.get(x) === 'Amine') {
      for (const c of neighbours(x).filter(carbon)) {
        if (aromatic(c)) add('C–N stretch', 'aromatic amine', 1280, [1340, 1250], 'strong', [x, c], { width: 18 });
        else if (c.bonds.length === 4) add('C–N stretch', 'amine', 1090, [1250, 1020], 'medium', [x, c], { width: 20 });
      }
    } else if (HALOGENS.includes(x.el) && x.bonds.length === 1 && carbon(neighbours(x)[0])) {
      const c = neighbours(x)[0], sym = EL[x.el].sym, ring = aromatic(c), many = neighbours(c).filter((y) => y.el === x.el).length > 1;
      const [at, range] = doubleTo(c, 8) ? { 9: [1100, [1240, 1000]], 17: [900, [950, 600]], 35: [840, [880, 550]], 53: [800, [850, 500]] }[x.el]
        : ring ? { 9: [1225, [1270, 1100]], 17: [1090, [1100, 1030]], 35: [1070, [1075, 1010]], 53: [1060, [1070, 1000]] }[x.el]
          : { 9: many ? [1160, [1350, 1100]] : [1050, [1100, 1000]], 17: many ? [765, [830, 700]] : [700, [785, 600]], 35: many ? [660, [700, 580]] : [600, [690, 515]], 53: [520, [600, 480]] }[x.el];
      add(`C–${sym} stretch`, doubleTo(c, 8) ? 'acyl halide' : ring ? `${sym} on an aromatic ring` : many ? `several ${sym} on one carbon` : 'halide', at, range, ring && x.el !== 9 ? 'medium' : 'strong', [x, c], { width: x.el === 9 ? 30 : 20 });
    }
  }
  return [...out.values()].sort((p, q) => q.at - p.at || (p.key < q.key ? -1 : 1));
}

/** The kinds of bond between unlike atoms that the table says nothing about: ['S–F'…]. The page tells them, so that no one takes
 *  the spectrum for whole. */
export function irMissing(mol, bands) {
  const told = new Set(bands.flatMap((b) => b.bonds)), kinds = new Set();
  // the C first, else the one that pulls less: C–S, S–F
  const place = (a) => (a.el === 6 ? 0 : EL[a.el].en || 9);
  for (const b of mol.bonds) if (!told.has(b) && b.a.el !== b.b.el) kinds.add([b.a, b.b].sort((p, q) => place(p) - place(q)).map((a) => EL[a.el].sym).join('–'));
  return [...kinds].sort();
}

/** Why there is no band at all, in words, or ''. */
export function irNone(mol, bands) {
  if (bands.length) return '';
  if (!mol.bonds.length) return 'Without a bond there is nothing to stretch or bend, so there is no spectrum here.';
  if (mol.bonds.every((b) => b.a.el === b.b.el && b.a.bonds.length === 1 && b.b.bonds.length === 1)) return 'Infrared light passes straight through: stretching a bond between two equal atoms shifts no charge.';
  return 'The table of typical bands has nothing on the bonds of this molecule.';
}

/** How much light gets through at a wavenumber, 0 to 1. */
export function transmittance(bands, at) {
  let absorbance = 0.015;
  for (const b of bands) {
    // several alike make a band deeper, but not without end
    // and one as wide as the O–H of an acid spreads over more light and is shallower: the C–H on its slope are still seen
    const depth = DEPTH[b.strength] * Math.min(1.5, 1 + 0.12 * (b.count - 1)) * (b.width > 200 ? 0.5 : 1);
    let most = 0;
    b.peaks.forEach((p, k) => { const x = (at - p) / b.width; most = Math.max(most, (k ? 0.8 : 1) / (1 + 0.414 * x * x) ** 2); });      // half as deep at x = 1
    absorbance += depth * most;
  }
  return 10 ** -absorbance;
}

export const strengthText = (b) => `${b.strength}, ${b.shape}`;

// ---- the drawing

const TURN = 2000, LEFT_PART = 0.4;                   // as on printed spectra the part below 2000 cm⁻¹, where most bands lie, gets more room
const share = (at) => (at >= TURN ? (FROM - at) / (FROM - TURN) * LEFT_PART : LEFT_PART + (TURN - at) / (TURN - TO) * (1 - LEFT_PART));
const INK = { paper: { line: '#111111', soft: '#5b6270', grid: '#dddddd' }, page: { line: 'var(--ink)', soft: 'var(--soft)', grid: 'var(--line)' } };

/** Where the parts of the chart are, in pixels: { left, right, top, bottom, x(cm⁻¹), y(0 to 1), zones: [[from, to]…] }. A zone is where a
 *  press means that band: up to halfway to the next one. */
export function layIr(bands, { width, height, top = 6, left = 20, right = 8, foot = 18 }) {
  const x = (at) => left + share(at) * (width - left - right), bottom = height - foot, y = (t) => bottom - t * (bottom - top);
  const dips = bands.flatMap((b, k) => b.peaks.map((p) => ({ k, x: x(p) }))).sort((p, q) => p.x - q.x), zones = bands.map(() => []);
  dips.forEach((d, n) => {
    const reach = Math.max(16, Math.abs(x(bands[d.k].at - bands[d.k].width) - x(bands[d.k].at + bands[d.k].width)));
    const from = Math.max(left, d.x - reach, n ? (dips[n - 1].x + d.x) / 2 : 0), to = Math.min(width - right, d.x + reach, n < dips.length - 1 ? (dips[n + 1].x + d.x) / 2 : width);
    if (to > from) zones[d.k].push([from, to]);
  });
  return { left, right: width - right, top, bottom, x, y, zones };
}

/** The curve as points, one for each pixel and one at the bottom of each dip. */
function points(bands, lay, from = FROM, to = TO) {
  const at = new Set(bands.flatMap((b) => b.peaks)), n = Math.max(2, Math.round(lay.x(to) - lay.x(from)));
  const back = (s) => (s <= LEFT_PART ? FROM - s / LEFT_PART * (FROM - TURN) : TURN - (s - LEFT_PART) / (1 - LEFT_PART) * (TURN - TO));
  for (let k = 0; k <= n; k++) at.add(back(share(from) + (share(to) - share(from)) * k / n));
  return [...at].filter((v) => v <= from + 1e-6 && v >= to - 1e-6).sort((p, q) => q - p).map((v) => `${n1(lay.x(v))} ${n1(lay.y(transmittance(bands, v)))}`);
}

/** The heading of the file. A long name is cut, so that what the chart is stays in sight. */
function heading(title, rest, room, size) {
  const letters = [...title];
  if (!title) return rest;
  while (letters.length && widthOf(`${letters.join('')}…: ${rest}`, size) > room) letters.pop();
  return `${letters.length < [...title].length && widthOf(`${title}: ${rest}`, size) > room ? `${letters.join('').trim()}…` : title}: ${rest}`;
}

/** The words for each band under the chart of the file, in columns. */
const line = (b) => `${b.peaks.slice().sort((p, q) => q - p).join(', ')}  ${b.name}, ${b.of} (${strengthText(b)})`;

/** The spectrum as the text of an SVG file, on white, with a wavenumber over each dip and the bands listed under it. `page`: for
 *  Vesper's own page instead, `width` by `height` pixels in its colours, each band to be pressed (data-key) and the one with the key `on` marked. `missing`: the bonds
 *  the table has nothing on, told in the file. */
export function irSvg(bands, { title = '', page = false, width = 960, height = page ? 200 : 420, on = null, dilute = false, missing = [] } = {}) {
  const hue = INK[page ? 'page' : 'paper'], small = page ? 11 : 13, name = `${title ? `${title}: ` : ''}estimated infrared spectrum${dilute ? ', dilute solution' : ''}`;
  const lay = layIr(bands, page ? { width, height } : { width, height, top: 100, left: 62, right: 24, foot: 50 }), { left, right, top, bottom, x, y } = lay;
  const ticks = page && width < 430 ? [4000, 3000, 2000, 1500, 1000, 500] : [4000, 3500, 3000, 2500, 2000, 1800, 1600, 1400, 1200, 1000, 800, 600, 400];
  const text = (tx, ty, words, more = '') => `<text x="${n1(tx)}" y="${n1(ty)}"${more}>${esc(words)}</text>`;
  const grid = ticks.filter((t) => t !== FROM && t !== TO).map((t) => `M${n1(x(t))} ${top}V${bottom}`).join('') + [0.25, 0.5, 0.75].map((t) => `M${left} ${n1(y(t))}H${right}`).join('');
  const label = (t) => (t === FROM && page ? ' text-anchor="start"' : t === TO && page ? ' text-anchor="end"' : ' text-anchor="middle"');
  const curve = `<path class="curve" d="M${points(bands, lay).join('L')}" fill="none" stroke="${hue.line}" stroke-width="${page ? 1.6 : 1.8}" stroke-linejoin="round"/>`;
  const frame = `<path d="${grid}" fill="none" stroke="${hue.grid}" stroke-width="1"/>
<path d="M${left} ${top}V${bottom}H${right}" fill="none" stroke="${hue.soft}" stroke-width="1"/>`;
  const open = (h, inner) => `<svg xmlns="http://www.w3.org/2000/svg" width="${n1(width)}" height="${n1(h)}" viewBox="0 0 ${n1(width)} ${n1(h)}" role="img"${page ? ` aria-label="${esc(name)}"` : ''}>${inner}
</svg>
`;
  const font = `font-family="Arial, Helvetica, sans-serif" font-size="${small}"`;
  if (page) {
    const lit = bands.find((b) => b.key === on), span = lit && [Math.min(FROM, Math.max(lit.from, ...lit.peaks)), Math.max(TO, Math.min(lit.to, ...lit.peaks))];
    const wide = span && Math.max(3, x(span[1]) - x(span[0]));
    return open(height, `
${span ? `<rect class="range" x="${n1(x(span[0]))}" y="${top}" width="${n1(wide)}" height="${n1(bottom - top)}" fill="var(--accent)" opacity="0.16"/>` : ''}${frame}
${curve}
${lit ? `<path class="lit" d="M${points(bands, lay, ...span).join('L')}" fill="none" stroke="var(--accent)" stroke-width="2.6" stroke-linecap="round" stroke-linejoin="round"/>${lit.peaks.map((p) => `<circle cx="${n1(x(p))}" cy="${n1(y(transmittance(bands, p)))}" r="4" fill="var(--accent)" stroke="var(--panel-solid)" stroke-width="2"/>`).join('')}` : ''}
<g fill="${hue.soft}" ${font}>${ticks.map((t) => text(x(t), height - 4, t, label(t))).join('')}
${text(0, 0, 'Transmittance', ` transform="translate(12 ${n1((top + bottom) / 2)}) rotate(-90)" text-anchor="middle"`)}</g>
${bands.map((b, k) => `<g class="band" data-act="band" data-key="${esc(b.key)}"><title>${esc(`${b.name}, ${b.of}: ${b.peaks.join(' and ')} cm⁻¹`)}</title>${lay.zones[k].map(([a, z]) => `<rect x="${n1(a)}" y="${top}" width="${n1(z - a)}" height="${n1(bottom - top)}" fill="transparent"/>`).join('')}</g>`).join('\n')}`);
  }
  // a number over each dip, stepping aside where they would meet
  const dips = bands.flatMap((b) => b.peaks).filter((p, k, all) => all.indexOf(p) === k).sort((p, q) => q - p).map((p) => ({ p, x: x(p), at: x(p) })), gap = 15;
  const step = Math.min(gap, (right - left) / Math.max(1, dips.length - 1));
  for (let n = 1; n < dips.length; n++) dips[n].at = Math.max(dips[n].at, dips[n - 1].at + step);
  for (let n = dips.length - 1, end = right; n >= 0; n--) { dips[n].at = Math.min(dips[n].at, end); end = dips[n].at - step; }
  const rows = bands.map(line), widest = Math.max(0, ...rows.map((r) => widthOf(r, small))), columns = widest * 2 + 30 < right - left ? 2 : 1, per = Math.ceil(rows.length / columns), list = height + 20, tall = list + per * 19 + 34 + (missing.length ? 17 : 0);
  return open(tall, `
<title>${esc(name)}</title>
<rect width="${n1(width)}" height="${n1(tall)}" fill="#ffffff"/>
${frame}
<path class="leaders" d="${dips.map((l) => `M${n1(l.at)} ${top - 24}L${n1(l.x)} ${top - 8}V${n1(Math.max(top - 8, y(transmittance(bands, l.p)) - 4))}`).join('')}" fill="none" stroke="#b9bec8" stroke-width="0.8"/>
${curve}
<g fill="${hue.line}" ${font}>
${text(left, 22, heading(title, `estimated infrared spectrum${dilute ? ', dilute solution' : ''}`, right - left, 17), ' font-size="17"')}
${dips.map((l) => text(0, 0, l.p, ` class="dip" transform="translate(${n1(l.at + 4.5)} ${top - 27}) rotate(-90)" font-size="12"`)).join('\n')}
${ticks.map((t) => text(x(t), bottom + 17, t, ' text-anchor="middle"')).join('')}
${[0, 50, 100].map((t) => text(left - 7, y(t / 100) + 4.5, t, ' text-anchor="end"')).join('')}
${text((left + right) / 2, bottom + 38, 'Wavenumber (cm⁻¹)', ' text-anchor="middle"')}
${text(0, 0, 'Transmittance (%)', ` transform="translate(18 ${n1((top + bottom) / 2)}) rotate(-90)" text-anchor="middle"`)}
${rows.map((r, k) => text(left + Math.floor(k / per) * (right - left + 10) / 2, list + (k % per) * 19, r, ' class="row"')).join('\n')}
${missing.length ? `${text(left, tall - 29, `Bonds that are not in the table, and so not in the chart: ${missing.join(', ')}.`, ' class="missing" font-size="12"')}
` : ''}${text(left, tall - 12, 'Drawn by Vesper from typical positions of each kind of bond. Not measured, and not calculated for this molecule.', ` font-size="12" fill="${hue.soft}"`)}
</g>`);
}
