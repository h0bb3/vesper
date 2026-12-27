// The ultraviolet and visible spectrum: which parts of a molecule take up light between 200 and 700 nm, where, how strongly, and the colour
// that is left. Small chromophores, benzene rings, polyenes and enones are read from the tables and rules of a first course (Woodward, Fieser,
// Kuhn, Scott), common ring systems from measured spectra. Only conjugated systems that none of these reach are calculated (src/pi.js).
import { neighbours, other, hydrogens } from './molecule.js';
import { perceive, formulaText } from './chem.js';
import { widthOf, n1, esc } from './skeletal.js';
import { excitations } from './pi.js';
import { EL } from './periodic.js';

export const FROM = 200, TO = 700, VISIBLE = 380;     // nm: the ends of the chart, and where the eye begins to see
const HALOGENS = [9, 17, 35, 53];
const MOST = 64;                                      // atoms in a system that is still calculated
const PI = 'π→π*', N_PI = 'n→π*', N_SIGMA = 'n→σ*';

const carbon = (a) => a.el === 6;
const multiple = (a) => a.bonds.some((b) => b.order > 1);
const doubles = (a) => a.bonds.filter((b) => b.order === 2);
const sp3 = (a) => carbon(a) && a.bonds.length === 4;
const isOxo = (o) => o.el === 8 && o.bonds.length === 1 && o.bonds[0].order === 2;
const oxo = (c) => (carbon(c) && neighbours(c).find(isOxo)) || null;
const isNitro = (n) => n.el === 7 && n.q === 1 && neighbours(n).filter((x) => x.el === 8 && x.bonds.length === 1).length === 2;
const between = (atoms, mol) => { const on = new Set(atoms); return mol.bonds.filter((b) => on.has(b.a) && on.has(b.b)); };

/** The bands of a molecule between 200 and 700 nm, from the shortest wavelength to the longest:
 *    { bands: [{ key, type: 'π→π*' …, of: 'conjugated ketone', at: nm, off: about how far it may lie from there, log: log ε, width (cm⁻¹, half
 *                the width at half the height), how: 'typical' | 'rule' | 'calculated', sum: how the rule adds up or '', note, count, atoms, bonds }…],
 *      gaps:  [what is not told, in sentences…],
 *      colour: { name, css, seen: whether any band lies in the visible } or null when it cannot be told } */
export function uvVis(mol) {
  const d = perceive(mol);
  if (!d.uv) {
    const { bands, gaps } = find(mol);
    d.uv = { bands, gaps, colour: gaps.length || !mol.atoms.length ? null : colourOf(bands) };
  }
  return d.uv;
}

// ---- conjugated systems

/** An atom whose p orbital is part of a double or triple bond or an aromatic ring. Not one with two double bonds, whose two π bonds do not meet. */
function inPi(mol, a) {
  if (![6, 7, 8, 16].includes(a.el) || (a.el === 16 && a.bonds.length > 2) || doubles(a).length > 1) return false;
  if (perceive(mol).atom[a.i].aromatic || (carbon(a) && a.q > 0 && a.bonds.length === 3)) return true;
  return a.bonds.some((b) => { const x = other(b, a); return b.order > 1 && [6, 7, 8, 16].includes(x.el) && !(x.el === 16 && x.bonds.length > 2) && doubles(x).length < 2; });
}

/** The conjugated systems: [{ core: atoms with π bonds, joined without a break, donors: atoms beside them that share a lone pair }…]. */
export function piSystems(mol) {
  const { atom } = perceive(mol), core = new Set(mol.atoms.filter((a) => inPi(mol, a))), seen = new Set(), out = [];
  const shares = (a) => !core.has(a) && [7, 8, 16].includes(a.el) && a.bonds.every((b) => b.order === 1) && atom[a.i].lp > 0 && (a.el !== 16 || a.bonds.length < 3);
  /** An N between two systems joins them, as in diphenylamine and hydrazones. Next to a C=O its pair is busy there. */
  const bridge = (a) => shares(a) && a.el === 7 && neighbours(a).filter((x) => core.has(x)).length > 1 && !neighbours(a).some(oxo);
  for (const start of mol.atoms) {
    if (!core.has(start) || seen.has(start)) continue;
    const all = [start];
    seen.add(start);
    for (const x of all) for (const y of neighbours(x)) if (!seen.has(y) && (core.has(y) || (bridge(y) && core.has(x)))) { seen.add(y); all.push(y); }
    const mine = new Set(all), donors = new Set(all.filter((x) => core.has(x)).flatMap(neighbours).filter((y) => !mine.has(y) && shares(y)));
    out.push({ core: all, donors: [...donors] });
  }
  return out;
}

/** Two C=O on one CH₂, each conjugated further, as in curcumin: most of it is the enol, in which the CH₂ is =CH– and joins the two. The
 *  systems with such pairs made one: { core, donors, enol: the O that takes up the H, middle: the C between }. */
function withEnols(mol, systems) {
  const out = systems.slice();
  for (const c of mol.atoms) {
    if (!sp3(c) || hydrogens(c).length !== 2) continue;
    const ends = neighbours(c).filter((x) => x.el !== 1), found = ends.map((x) => out.find((s) => s.core.includes(x)));
    if (!ends.every(oxo) || found.includes(undefined) || found[0] === found[1] || found.some((s) => s.enol || s.core.length < 4)) continue;
    if (ends.some((x) => neighbours(x).some((y) => y !== c && !carbon(y) && y !== oxo(x)))) continue;
    out.splice(out.indexOf(found[0]), 1); out.splice(out.indexOf(found[1]), 1);
    out.push({ core: [...found[0].core, c, ...found[1].core], donors: [...new Set([...found[0].donors, ...found[1].donors])], enol: oxo(ends[0]), middle: c });
  }
  return out;
}

/** The π system as src/pi.js takes it. */
export function piNodes(mol, { core, donors, enol, middle }) {
  const { atom } = perceive(mol), all = [...core, ...donors], at = new Map(all.map((a, i) => [a, i]));
  const nodes = all.map((a) => {
    if (a === enol) return { kind: 'O:', n: 2 };
    if (a === middle) return { kind: 'C', n: 1 };
    const sym = EL[a.el].sym, alkyl = neighbours(a).some(oxo) && !carbon(a) ? 0 : neighbours(a).filter((x) => sp3(x) && x !== middle).length;      // on the N of an amide, whose pair is busy, they do little
    if (sym === 'C') return { kind: 'C', n: multiple(a) ? 1 : a.q > 0 ? 0 : 2, eased: EASE.C * alkyl };
    if (a.el === 7 && a.q >= 0 && (!multiple(a) || a.q > 0)) return { kind: atom[a.i].aromatic && !multiple(a) ? 'n:' : 'N:', n: multiple(a) ? 1 : 2, eased: EASE.N * alkyl };
    if (multiple(a)) return { kind: a.q > 0 ? `${sym}:` : sym, n: 1 };
    return { kind: a.q < 0 ? sym : `${sym}:`, n: 2, eased: a.q < 0 ? 0 : EASE.O * alkyl };
  });
  return { nodes, links: mol.bonds.filter((b) => at.has(b.a) && at.has(b.b)).map((b) => [at.get(b.a), at.get(b.b)]) };
}
export const EASE = { C: 0.1, N: 1.2, O: 1.4 };      // eV

// ---- ring systems whose spectra are known

/** Written as SMILES without bond orders. Small letters: atoms in rings. O: the O of a C=O. D, A: an O or an N that gives of a lone pair.
 *  Alkyl groups and halogens are left out: they move the bands by a few nm. Each band: [nm, log ε, type if not π→π*]. */
const KNOWN = [
  ['c1ccc2ccccc2c1', 'naphthalene', [[221, 5.0], [275, 3.75], [312, 2.4]]],
  ['c1cc(D)c2ccccc2c1', '1-naphthol', [[232, 4.5], [293, 3.7], [322, 3.3]]],
  ['c1c(D)cc2ccccc2c1', '2-naphthol', [[226, 4.9], [274, 3.7], [330, 3.3]]],
  ['c1cc(A)c2ccccc2c1', '1-naphthylamine', [[242, 4.4], [320, 3.7]]],
  ['c1c(A)cc2ccccc2c1', '2-naphthylamine', [[236, 4.8], [280, 3.8], [340, 3.3]]],
  ['c1ccc2cc3ccccc3cc2c1', 'anthracene', [[252, 5.3], [375, 3.9]]],
  ['c1ccc2c(c1)ccc1ccccc12', 'phenanthrene', [[251, 4.8], [293, 4.1], [345, 2.3]]],
  ['c1ccc2cc3cc4ccccc4cc3cc2c1', 'tetracene', [[274, 5.1], [474, 4.0]]],
  ['c1ccc2cc3cc4cc5ccccc5cc4cc3cc2c1', 'pentacene', [[303, 5.3], [576, 4.0]]],
  ['c1cc2ccc3cccc4ccc(c1)c2c34', 'pyrene', [[241, 4.9], [273, 4.7], [335, 4.7]]],
  ['c1ccc2c(c1)ccc1c2ccc2ccccc21', 'chrysene', [[267, 5.2], [320, 4.1], [360, 2.9]]],
  ['c1ccc2cccc2cc1', 'azulene', [[274, 4.7], [341, 3.6], [580, 2.5]]],
  ['c1ccccc1c1ccccc1', 'biphenyl', [[247, 4.2]]],
  ['c1ccccc1CCc1ccccc1', 'stilbene', [[229, 4.2], [295, 4.4]]],
  ['c1ccccc1NNc1ccccc1', 'azobenzene', [[230, 4.1], [318, 4.3], [440, 2.7, N_PI]]],
  ['c1ccccc1C(O)c1ccccc1', 'benzophenone', [[252, 4.3], [330, 2.2, N_PI]]],
  ['c1ccncc1', 'pyridine', [[257, 3.4], [270, 2.6, N_PI]]],
  ['c1ccnnc1', 'pyridazine', [[246, 3.1], [340, 2.5, N_PI]]],
  ['c1cncnc1', 'pyrimidine', [[243, 3.3], [298, 2.5, N_PI]]],
  ['c1cnccn1', 'pyrazine', [[260, 3.8], [328, 3.0, N_PI]]],
  ['c1cncc(C(O)D)c1', 'nicotinic acid', [[262, 3.5]]],
  ['c1cncc(C(O)A)c1', 'nicotinamide', [[262, 3.5]]],
  ['c1cccn1', 'pyrrole', [[210, 4.0]]],
  ['c1ccco1', 'furan', [[208, 3.9]]],
  ['c1cccs1', 'thiophene', [[231, 3.9]]],
  ['c1cncn1', 'imidazole', [[207, 3.7]]],
  ['c1cnnc1', 'pyrazole', [[210, 3.5]]],
  ['c1cocn1', 'oxazole', [[205, 3.6]]],
  ['c1cscn1', 'thiazole', [[233, 3.6]]],
  ['c1ccc2nccc2c1', 'indole', [[217, 4.5], [271, 3.8], [287, 3.7]]],
  ['c1c(D)cc2ccnc2c1', '5-hydroxyindole', [[222, 4.4], [276, 3.8], [296, 3.7]]],
  ['c1ccc2occc2c1', 'benzofuran', [[245, 4.0], [275, 3.4]]],
  ['c1ccc2sccc2c1', 'benzothiophene', [[227, 4.4], [257, 3.7], [297, 3.5]]],
  ['c1ccc2ncnc2c1', 'benzimidazole', [[243, 3.8], [274, 3.7]]],
  ['c1ccc2c(c1)c1ccccc1n2', 'carbazole', [[234, 4.6], [293, 4.2], [324, 3.5]]],
  ['c1ccc2ncccc2c1', 'quinoline', [[226, 4.5], [275, 3.6], [313, 3.4]]],
  ['c1c(D)cc2cccnc2c1', '6-methoxyquinoline', [[235, 4.5], [280, 3.6], [331, 3.7]]],
  ['c1ccc2cnccc2c1', 'isoquinoline', [[217, 4.6], [266, 3.6], [318, 3.5]]],
  ['c1ccc2nc3ccccc3cc2c1', 'acridine', [[249, 5.2], [356, 4.0]]],
  ['c1ncc2ncnc2n1', 'purine', [[263, 3.9]]],
  ['c1nc(A)c2ncnc2n1', 'adenine', [[207, 4.4], [261, 4.1]]],
  ['c1(A)nc(O)c2ncnc2n1', 'guanine', [[246, 4.0], [274, 3.9]]],
  ['c1cc(A)nc(O)n1', 'cytosine', [[267, 3.8]]],
  ['c1cc(O)nc(O)n1', 'uracil or thymine', [[205, 3.9], [262, 3.9]]],
  ['c1(O)nc(O)c2ncnc2n1', 'xanthine', [[205, 4.4], [273, 4.0]]],
  ['c1(O)nc(O)c2nc(O)nc2n1', 'uric acid', [[235, 4.0], [290, 4.1]]],
  ['c1ccc2oc(O)ccc2c1', 'coumarin', [[274, 4.0], [311, 3.8]]],
  ['c1ccc2c(O)nc(O)c2c1', 'phthalimide', [[219, 4.5], [293, 3.3]]],
  ['c1ccc2c(O)oc(O)c2c1', 'phthalic anhydride', [[219, 4.6], [292, 3.3]]],
  ['c1ccc2c(c1)nc1c(O)nc(O)nc1n2', 'flavin', [[223, 4.5], [266, 4.5], [373, 4.0], [445, 4.1]]],
  ['c1ccc2c(c1)c(O)c(n2)c1nc2ccccc2c1O', 'indigo', [[285, 4.3], [335, 3.8], [610, 4.3]]],
  ['c1ccc2c(c1)c(O)c(n2)c1nc2ccccc2c1D', 'indigo', [[285, 4.3], [335, 3.8], [610, 4.3]]],      // as PubChem draws it
  ['c1ccc2c(O)cc(D)c(O)c2c1', '2-hydroxy-1,4-naphthoquinone', [[250, 4.2], [334, 3.4], [452, 3.0]]],
  ['c1ccc2c(D)cc(O)c(O)c2c1', '4-hydroxy-1,2-naphthoquinone', [[250, 4.2], [334, 3.4], [452, 3.0]]],      // the same substance, as PubChem draws it
  ['c(D)c(D)c(O)o', 'ascorbic acid', [[245, 4.0]]],
  ['c1cc(O)ccc1(O)', 'p-benzoquinone', [[242, 4.3], [281, 2.6], [434, 1.3, N_PI]]],
  ['c1ccc2c(O)ccc(O)c2c1', '1,4-naphthoquinone', [[246, 4.3], [330, 3.4], [425, 1.7, N_PI]]],
  ['c1ccc2c(O)c3ccccc3c(O)c2c1', 'anthraquinone', [[252, 4.7], [325, 3.7], [405, 1.9, N_PI]]],
];

/** Atoms and bonds as a word that is the same for the same pattern: each atom's letter, made finer by its neighbours' a few times over. */
function signature(letters, links) {
  const near = letters.map(() => []), hash = (text) => { let h = 5381; for (const c of text) h = (h * 33 + c.charCodeAt(0)) % 4294967291; return h.toString(36); };
  for (const [i, j] of links) { near[i].push(j); near[j].push(i); }
  let at = letters;
  for (let round = 0; round < 8; round++) at = at.map((x, i) => hash(`${x}(${near[i].map((j) => at[j]).sort()})`));
  return at.sort().join();
}

/** The atoms and bonds of a pattern of the table. */
function read(pattern) {
  const letters = [], links = [], open = new Map(), back = [];
  let last = -1;
  for (const c of pattern) {
    if (c === '(') back.push(last);
    else if (c === ')') last = back.pop();
    else if (/\d/.test(c)) { if (open.has(c)) { links.push([open.get(c), last]); open.delete(c); } else open.set(c, last); }
    else { letters.push(c); if (last >= 0) links.push([last, letters.length - 1]); last = letters.length - 1; }
  }
  return signature(letters, links);
}
let table = null;

/** The entry of the table for a conjugated system, or undefined. */
function known(mol, { core, donors }) {
  table = table || new Map(KNOWN.map(([pattern, name, bands]) => [read(pattern), { name, bands }]));
  const { atom } = perceive(mol), all = [...core, ...donors], at = new Map(all.map((a, i) => [a, i]));
  const letters = all.map((a) => { const sym = EL[a.el].sym; if (a.bonds.some((b) => b.order === 3)) return '#'; return isOxo(a) ? 'O' : donors.includes(a) && !atom[a.i].inRing ? { N: 'A', O: 'D', S: 'T' }[sym] : atom[a.i].inRing ? sym.toLowerCase() : sym; });
  return table.get(signature(letters, mol.bonds.filter((b) => at.has(b.a) && at.has(b.b)).map((b) => [at.get(b.a), at.get(b.b)])));
}

// ---- where the bands are

/** Small molecules and ions without a carbon frame, by formula: [name, bands, true when the tail of a band under 380 nm gives it its colour]. */
const SMALL = {
  'Cl₂': ['chlorine', [[330, 1.8, 'π*→σ*', 3000], [395, 0.6, 'π*→σ*', 2500]]], 'Br₂': ['bromine', [[415, 2.2, 'π*→σ*', 2600], [480, 1.9, 'π*→σ*', 2000]]], 'I₂': ['iodine', [[520, 2.9, 'π*→σ*', 1700]]], 'I₃⁻': ['triiodide', [[288, 4.6, 'σ→σ*'], [353, 4.4, 'σ→σ*'], [440, 3.0, 'σ→σ*', 3000]]],
  'O₃': ['ozone', [[254, 3.5], [600, 0.1, N_PI, 1700]]], 'O₂S': ['sulfur dioxide', [[284, 2.5, N_PI]]], 'NO₂': ['nitrogen dioxide', [[400, 2.2, N_PI, 3300], [480, 1.7, N_PI, 2500]]], 'CS₂': ['carbon disulfide', [[207, 4.8], [318, 1.8, N_PI]]],
  'NO₃⁻': ['nitrate', [[201, 4.0], [302, 0.9, N_PI]]], 'NO₂⁻': ['nitrite', [[210, 3.7], [354, 1.4, N_PI]]], 'HNO₃': ['nitric acid', [[302, 0.9, N_PI]]], HI: ['hydrogen iodide', [[220, 2.3, N_SIGMA]]],
  'MnO₄⁻': ['permanganate', [[310, 3.2, 'O→Mn', 2500], [526, 3.4, 'O→Mn', 1700]]], 'CrO₄²⁻': ['chromate', [[273, 3.6, 'O→Cr'], [372, 3.7, 'O→Cr']], true], 'Cr₂O₇²⁻': ['dichromate', [[257, 3.6, 'O→Cr'], [350, 3.5, 'O→Cr'], [440, 2.9, 'O→Cr']]],
};
const TRANSFER = 'The light moves an electron from the O to the metal, which has none in its d orbitals.';

/** What hangs on a benzene ring: [primary band, log ε, secondary band, log ε] of the ring with this group alone (Silverstein and others), nm. */
const RING = {
  H: [204, 3.9, 254, 2.3], alkyl: [207, 3.85, 261, 2.35], F: [204, 3.8, 254, 3.0], Cl: [210, 3.9, 264, 2.3], Br: [210, 3.9, 261, 2.3], I: [207, 3.85, 257, 2.85],
  OH: [211, 3.8, 270, 3.15], OR: [217, 3.8, 269, 3.2], 'O⁻': [235, 4.0, 287, 3.4], OAcyl: [204, 3.8, 258, 2.4], NH2: [230, 3.95, 280, 3.15], NHR: [244, 4.05, 293, 3.3], NR2: [251, 4.15, 298, 3.3], NAcyl: [238, 4.0, 280, 2.7], SH: [236, 3.9, 269, 2.85], SR: [254, 4.0, 275, 3.1],
  cyano: [224, 4.1, 271, 3.0], sulfonyl: [217, 4.0, 264, 2.85], vinyl: [246, 4.1, 282, 2.7], ethynyl: [236, 4.1, 278, 2.8],
  acid: [230, 4.05, 273, 2.95], carboxylate: [224, 3.95, 268, 2.75], ester: [230, 4.1, 273, 2.95], amide: [225, 4.0, 268, 2.9], acyl: [241, 4.1, 282, 3.05], thioester: [240, 4.0, 270, 3.3], ketone: [246, 4.05, 278, 3.05], aldehyde: [250, 4.05, 280, 3.15], nitro: [268, 3.9, 280, 3.0],
};
const ORDER = Object.keys(RING);                      // of the groups in a name, whichever way round the ring is numbered
const ACCEPT = ['cyano', 'sulfonyl', 'vinyl', 'ethynyl', 'acid', 'carboxylate', 'ester', 'amide', 'acyl', 'thioester', 'ketone', 'aldehyde', 'nitro'];
const GROUP = { alkyl: 'alkyl', F: 'F', Cl: 'Cl', Br: 'Br', I: 'I', OH: 'OH', OR: 'OR', 'O⁻': 'O⁻', OAcyl: 'OCOR', NH2: 'NH₂', NHR: 'NHR', NR2: 'NR₂', NAcyl: 'NHCOR', SH: 'SH', SR: 'SR', cyano: 'CN', sulfonyl: 'SO₂', vinyl: 'C=C', ethynyl: 'C≡C', acid: 'COOH', carboxylate: 'COO⁻', ester: 'COOR', amide: 'CONR₂', acyl: 'CO–halogen', thioester: 'COSR', ketone: 'COR', aldehyde: 'CHO', nitro: 'NO₂' };
// Scott's rules: how far a group ortho, meta or para to a C=O moves the primary band
const SCOTT = { alkyl: [3, 3, 10], OH: [7, 7, 25], OR: [7, 7, 25], 'O⁻': [11, 20, 78], Cl: [0, 0, 10], Br: [2, 2, 15], NH2: [13, 13, 58], NAcyl: [20, 20, 45], NHR: [16, 16, 73], NR2: [20, 20, 85], SH: [10, 10, 40], SR: [10, 10, 50] };
// the longest band of a nitrobenzene with one such group ortho, meta or para: [nm, log ε]
const NITRO = { OH: [[351, 3.5], [330, 3.3], [317, 4.0]], OR: [[317, 3.4], [325, 3.3], [306, 4.05]], 'O⁻': [[416, 3.7], [390, 3.2], [402, 4.25]], NH2: [[412, 3.7], [373, 3.2], [381, 4.15]], NHR: [[414, 3.7], [382, 3.2], [386, 4.2]], NR2: [[416, 3.7], [390, 3.2], [390, 4.25]], NAcyl: [[340, 3.4], [330, 3.0], [315, 4.1]], SR: [[370, 3.4], [340, 3.0], [340, 4.1]], SH: [[360, 3.4], [340, 3.0], [320, 4.1]], alkyl: [[268, 3.8], [273, 3.85], [274, 4.0]] };
const PLACE = ['ortho', 'meta', 'para'];
const nth = (n, words) => (n > 1 ? `${n} × ${words}` : words);

function find(mol) {
  const { atom, rings } = perceive(mol), out = new Map(), gaps = [];
  const add = (type, of, at, log, atoms, { off = 8, width = 2100, how = 'typical', sum = '', note = '', bonds = between(atoms, mol) } = {}) => {
    const nm = Math.round(at), key = `${type}|${of}|${nm}|${log.toFixed(1)}|${sum}`;
    if (nm < FROM || nm > TO + 60) return;
    const band = out.get(key) || { key, type, of, at: nm, off, one: log, width, how, sum, note, count: 0, atoms: [], bonds: [] };
    band.count++;
    for (const [list, more] of [[band.atoms, atoms], [band.bonds, bonds]]) for (const x of more) if (!list.includes(x)) list.push(x);
    out.set(key, band);
  };
  const gap = (words) => { if (!gaps.includes(words)) gaps.push(words); };
  const ringsOf = (a) => atom[a.i].rings.map((r) => rings[r]), sharedRing = (...atoms) => ringsOf(atoms[0]).find((r) => atoms.every((a) => r.atoms.includes(a)));

  // what hangs on a chain of double bonds: alkyl groups and ring residues, and the rings that a C=C touches with one end only
  const alkylOn = (x) => neighbours(x).filter(sp3).length;
  const outside = ([a, b]) => new Set([...ringsOf(a).filter((r) => !r.atoms.includes(b)), ...ringsOf(b).filter((r) => !r.atoms.includes(a))]).size;

  // ---- what stands outside the rules
  const done = new Set();                             // atoms of small molecules that are told as a whole
  for (const piece of mol.pieces()) {
    if (piece.length > 9) continue;
    const hit = SMALL[formulaText({ atoms: piece })];
    if (!hit) continue;
    for (const a of piece) done.add(a);
    for (const [at, log, type = PI, width] of hit[1]) add(type, hit[0], at, log, piece, { off: 5, width, note: type.startsWith('O→') ? TRANSFER : '' });
    if (hit[2]) for (const b of out.values()) if (b.of === hit[0]) b.tail = true;
  }
  for (const a of mol.atoms) {
    if (done.has(a)) continue;
    const row = a.el >= 21 && a.el <= 29 || a.el >= 39 && a.el <= 47 || a.el >= 57 && a.el <= 79 || a.el >= 89;
    if (row) gap(`The colour and most bands of a compound of ${EL[a.el].name.toLowerCase()} come from the d or f electrons of the metal, which are not counted here.`);
    else if (a.el === 7 && a.bonds.reduce((s, b) => s + b.order, 0) > 4) gap('An N is drawn with five bonds, which the rules do not know. Draw a nitro group as N⁺ with one =O and one –O⁻.');
    else if (atom[a.i].radical) gap('It has an unpaired electron, which gives bands of its own that are not told here.');
  }
  for (const b of mol.bonds) {
    if (done.has(b.a) || b.a.el === 6 || b.b.el === 6 || [b.a, b.b].some((a) => [1, 8, 9].includes(a.el))) continue;
    const heavy = [b.a, b.b].filter((a) => [17, 35, 53].includes(a.el)), chain = b.a.el === 16 && b.b.el === 16 && [b.a, b.b].some((a) => neighbours(a).filter((x) => x.el === 16).length > 1);
    const partner = [b.a, b.b].find((a) => !heavy.includes(a));
    if (chain || heavy.length === 2 || (heavy.length === 1 && ([7, 16, 34, 52].includes(partner.el) || (partner.el === 15 && heavy[0].el !== 17)))) gap(`Bonds such as ${EL[b.a.el].sym}–${EL[b.b.el].sym} can take up visible light too, and are not in the tables.`);
  }

  // ---- lone pairs and σ bonds
  for (const x of mol.atoms) {
    if (done.has(x)) continue;
    const near = neighbours(x), saturated = near.every((n) => n.el === 1 || sp3(n));
    if (carbon(x) && x.bonds.length === 4) {
      const I = near.filter((n) => n.el === 53), Br = near.filter((n) => n.el === 35);
      if (I.length) add(N_SIGMA, I.length > 1 ? 'several I on one carbon' : 'alkyl iodide', [0, 258, 292, 349, 386][I.length], [0, 2.6, 3.1, 3.3, 3.2][I.length], [x, ...I]);
      else if (Br.length) add(N_SIGMA, Br.length > 1 ? 'several Br on one carbon' : 'alkyl bromide', [0, 208, 220, 224, 226][Br.length], [0, 2.5, 3.0, 3.3, 3.6][Br.length], [x, ...Br]);
    } else if (x.el === 16 && x.bonds.length === 2 && x.bonds.every((b) => b.order === 1)) {
      const S = near.find((n) => n.el === 16);
      if (S) { if (S.i > x.i && neighbours(S).filter((n) => n.el === 16).length === 1) add(N_SIGMA, 'disulfide', 250, 2.5, [x, S]); }
      else if (saturated && near.some(carbon)) { if (hydrogens(x).length) add(N_SIGMA, 'thiol', 228, 2.1, [x, ...near.filter(carbon)]); else add(N_SIGMA, 'thioether', 210, 3.1, [x, ...near]); }
    } else if (x.el === 7 && !x.q && x.bonds.length === 3 && saturated && near.some(carbon)) add(N_SIGMA, 'amine', hydrogens(x).length ? 215 : 227, hydrogens(x).length ? 2.8 : 2.9, [x, ...near.filter(carbon)]);
  }

  // two double bonds on one atom: the π bonds stand across each other
  for (const y of mol.atoms) {
    if (done.has(y) || doubles(y).length !== 2 || y.bonds.length !== 2 || ![6, 7].includes(y.el)) continue;
    const ends = neighbours(y), n = ends.filter((e) => e.el === 7).length;
    if (y.el === 7 && n === 2) add(N_PI, 'azide', 285, 1.4, [ends[0], y, ends[1]]);
    else if (y.el === 7 && n === 1 && ends.some(carbon)) add(N_PI, 'diazo compound', 420, 1.0, [ends[0], y, ends[1]], { off: 30 });
    else if (carbon(y) && ends.some(carbon) && ends.some((e) => e.el === 8)) add(N_PI, 'ketene', 325, 1.1, ends.flatMap((e, k) => (k ? [y, e] : [e])), { off: 20 });
    else if (carbon(y) && n === 1 && ends.some((e) => e.el === 16)) add(N_PI, 'isothiocyanate', 248, 2.9, [ends[0], y, ends[1]], { off: 10 });
    if (ends.some((e) => neighbours(e).some((x) => x !== y && inPi(mol, x)))) gap('Two double bonds side by side on one atom next to a conjugated system are not in the rules.');
  }

  // ---- conjugated systems
  for (const system of withEnols(mol, piSystems(mol))) {
    const { core, donors } = system;
    if (core.some((a) => done.has(a)) || core.some((a) => atom[a.i].radical)) continue;
    if (system.enol) { calculated(system); continue; }
    if (small(system) || fromTable(system) || benzene(system) || polyene(system) || enone(system)) continue;
    calculated(system);
  }

  /** One double or triple bond alone, two C=O side by side, and a C=C with an N or S beside it. */
  function small({ core, donors }) {
    if (core.length === 1) return true;
    const has = (el) => core.filter((a) => a.el === el), [c] = has(6), els = core.map((a) => a.el).sort((p, q) => p - q).join(), all = [...core, ...donors];
    if (core.length === 2) {
      const [a, b] = core, bond = mol.bondBetween(a, b);
      if (bond.order === 3) return true;              // a nitrile or an alkyne: under 200 nm
      if (els === '6,6') {
        if (atom[a.i].aromatic) return false;
        const N = donors.filter((x) => x.el === 7), S = donors.filter((x) => x.el === 16);
        if (core.some((x) => x.q)) return false;
        if (N.length || S.length) add(PI, N.length ? 'C=C with N beside it' : 'C=C with S beside it', N.length ? 228 : 225, 3.8, [...core, ...N, ...S], { off: 15 });
      } else if (els === '6,8') {
        const on = donors.map((x) => (x.el === 7 ? 'N' : x.el === 16 ? 'S' : x.q < 0 ? 'O-' : hydrogens(x).length ? 'OH' : 'OR')), hal = neighbours(c).find((x) => HALOGENS.includes(x.el)), ring = Math.min(...ringsOf(c).map((r) => r.atoms.length));
        if (on.includes('O-') || on.length > 1) return true;
        if (on[0] === 'S') add(PI, 'thioester', 235, 3.6, all);
        else if (on[0] === 'N') add(N_PI, 'amide', 214, 1.8, core);
        else if (on[0] === 'OH') add(N_PI, 'carboxylic acid', 204, 1.6, core);
        else if (on[0] === 'OR') { const anhydride = neighbours(donors[0]).some((x) => x !== c && oxo(x)); add(N_PI, anhydride ? 'acid anhydride' : 'ester', anhydride ? 225 : 207, 1.7, core); }
        else if (hal) add(N_PI, 'acyl halide', hal.el === 9 ? 205 : 235, 1.7, core);
        else if (hydrogens(c).length) add(N_PI, 'aldehyde', 290, 1.2, core);
        else add(N_PI, 'ketone', ring === 5 ? 300 : ring === 6 ? 285 : 279, 1.2, core);
      } else if (els === '6,16') {
        if (donors.some((x) => x.el === 7)) { add(PI, donors.length > 1 ? 'thiourea' : 'thioamide', donors.length > 1 ? 238 : 266, 4.1, all); if (donors.length === 1) add(N_PI, 'thioamide', 330, 1.7, core); }
        else if (donors.length) add(PI, 'C=S with O or S beside it', 300, 4.0, all, { off: 25 });
        else { add(PI, 'thioketone', 230, 3.8, core); add(N_PI, 'thioketone', 500, 1.0, core, { off: 20 }); }
      } else if (els === '6,7') { if (!donors.length && !core.some((x) => x.q)) add(N_PI, 'imine', 235, 2.0, core, { off: 15 }); }
      else if (els === '7,7') { if (donors.length) add(PI, 'N=N with N beside it', 285, 3.9, all, { off: 20 }); else if (!core.some((x) => x.q)) add(N_PI, 'azo compound', 345, 1.2, core); }
      else if (els === '7,8') {
        const n = has(7)[0], on = donors.filter((x) => neighbours(x).length > 1 || x.el === 7);
        if (isNitro(n)) {
          if (on.some((x) => x.el === 8)) add(N_PI, 'nitrate ester', 270, 1.2, [n, ...neighbours(n).filter((x) => x.el === 8 && x.bonds.length === 1)]);
          else if (on.length) add(PI, 'nitramine', 235, 3.8, all, { off: 10 });
          else { const no2 = [n, ...neighbours(n).filter((x) => x.el === 8)]; add(PI, 'nitro', 201, 3.7, no2); add(N_PI, 'nitro', 275, 1.3, no2); }
        } else if (on.some((x) => x.el === 7)) { add(PI, 'nitrosamine', 230, 3.8, all); add(N_PI, 'nitrosamine', 345, 1.9, core); }
        else if (on.length) { add(PI, 'nitrite ester', 218, 3.0, all); add(N_PI, 'nitrite ester', 356, 1.8, core); }
        else if (!n.q) { add(PI, 'nitroso', 300, 2.0, core); add(N_PI, 'nitroso', 665, 1.3, core, { off: 20 }); }
      } else return false;
      return true;
    }
    if (core.length === 4 && els === '6,6,8,8' && has(6).every(oxo)) {
      const beside = has(6).map((x) => neighbours(x).some((y) => donors.includes(y))), n = beside.filter(Boolean).length;
      if (n === 2) add(N_PI, 'two C=O side by side', 250, 1.8, core, { off: 15 });
      else if (n === 1) add(N_PI, 'two C=O side by side', 330, 1.3, core, { off: 15 });
      else { add(N_PI, 'two C=O side by side', 285, 1.4, core); add(N_PI, 'two C=O side by side', 420, 1.0, core, { off: 15, note: 'The two C=O share their π electrons, so this band lies far longer than that of one C=O.' }); }
      return true;
    }
    return false;
  }

  function fromTable(system) {
    const hit = known(mol, system);
    if (!hit) return false;
    const all = [...system.core, ...system.donors], lone = system.core.filter(isOxo), azo = system.core.filter((a) => a.el === 7 && !a.q && a.bonds.length === 2), cation = system.core.some((a) => a.el === 7 && a.q > 0);
    if (cation && system.core.length > 10) return false;      // H⁺ moves the bands of acridine far, those of pyridine and quinoline little
    for (const [at, log, type = PI] of hit.bands) if (type === PI || lone.length || azo.length) add(type, `${hit.name}${cation ? ', as its cation' : ''}`, at, log, type === PI ? all : lone.length ? lone.flatMap((o) => [o, neighbours(o)[0]]) : azo, { off: 6, width: at > 450 && log > 3 ? 1500 : 1900 });
    return true;
  }

  /** The group on an atom of a benzene ring, by its name in RING; null when it is none of those. */
  function groupOn(c, x, core) {
    if (x.el === 1) return 'H';
    if (HALOGENS.includes(x.el)) return EL[x.el].sym;
    if (carbon(x)) {
      if (!core.has(x)) return 'alkyl';
      const o = oxo(x), beside = neighbours(x).filter((y) => y !== c && y !== o), pi = beside.filter((y) => core.has(y));
      if (o) {
        if (pi.length) return null;
        const y = beside.find((z) => z.el !== 1 && !sp3(z));
        if (!y) return beside.some((z) => z.el === 1) ? 'aldehyde' : 'ketone';
        return y.el === 8 ? (y.q < 0 ? 'carboxylate' : hydrogens(y).length ? 'acid' : 'ester') : y.el === 7 ? 'amide' : y.el === 16 ? 'thioester' : HALOGENS.includes(y.el) ? 'acyl' : null;
      }
      if (pi.length !== 1 || neighbours(pi[0]).some((y) => y !== x && core.has(y)) || [x, pi[0]].some((y) => y.q || neighbours(y).some((z) => [7, 8, 16].includes(z.el) && z !== pi[0]))) return null;
      const { order } = mol.bondBetween(x, pi[0]);
      return pi[0].el === 7 ? (order === 3 ? 'cyano' : null) : pi[0].el === 6 ? (order === 3 ? 'ethynyl' : 'vinyl') : null;
    }
    if (x.el === 7) {
      if (isNitro(x)) return 'nitro';
      if (core.has(x)) return null;
      if (x.q > 0) return 'H';
      if (x.bonds.some((b) => b.order > 1)) return null;
      const more = neighbours(x).filter((y) => y !== c);
      if (more.some((y) => oxo(y) || y.el === 16)) return 'NAcyl';
      if (more.some((y) => y.el !== 1 && !carbon(y))) return null;
      return x.q < 0 ? null : more.filter(carbon).length === 2 ? 'NR2' : more.some(carbon) ? 'NHR' : 'NH2';
    }
    if (x.el === 8) { const y = neighbours(x).find((z) => z !== c); return x.q < 0 ? 'O⁻' : !y ? null : y.el === 1 ? 'OH' : oxo(y) || y.el === 15 || y.el === 16 ? 'OAcyl' : 'OR'; }
    if (x.el === 16) return x.bonds.length > 2 ? (x.bonds.filter((b) => b.order === 2).length > 1 ? 'sulfonyl' : 'H') : x.q < 0 ? null : hydrogens(x).length ? 'SH' : 'SR';
    return 'H';
  }

  /** A benzene ring with ordinary groups on it. */
  function benzene({ core: list, donors }) {
    const core = new Set(list), ring = rings.find((r) => r.aromatic && r.atoms.length === 6 && r.atoms.every((a) => carbon(a) && core.has(a)));
    if (!ring || rings.some((r) => r !== ring && r.atoms.filter((a) => core.has(a) && !ring.atoms.includes(a)).length > 1)) return false;
    const at = ring.atoms.map((c) => { const x = neighbours(c).find((y) => !ring.atoms.includes(y)); return x ? groupOn(c, x, core) : null; });
    if (at.includes(null)) return false;
    // every atom of the system must belong to the ring or to a group that has been named
    const told = new Set(ring.atoms.flatMap((c) => [c, ...neighbours(c)]).flatMap((x) => (ring.atoms.includes(x) ? [x] : [x, ...neighbours(x)])));
    if (list.some((a) => !told.has(a))) return false;
    const groups = at.map((name, k) => ({ name, k })).filter((g) => g.name !== 'H').sort((p, q) => ORDER.indexOf(p.name) - ORDER.indexOf(q.name)), away = (p, q) => { const d = Math.abs(p.k - q.k); return Math.min(d, 6 - d) - 1; };
    const second = (x) => x.q < 0 && x.el === 8 && neighbours(x).some((y) => !ring.atoms.includes(y) && core.has(y) && (oxo(y) || isNitro(y)));      // the other O of a nitro group or a carboxylate: which one is drawn with the double bond means nothing
    const all = [...new Set([...list, ...donors.filter((x) => neighbours(x).some((y) => ring.atoms.includes(y))), ...mol.atoms.filter(second)])], acceptors = groups.filter((g) => ACCEPT.includes(g.name)), others = groups.filter((g) => !ACCEPT.includes(g.name));
    const of = groups.length ? `benzene ring with ${[...new Set(groups.map((g) => g.name))].map((n) => nth(groups.filter((g) => g.name === n).length, GROUP[n])).join(', ')}` : 'benzene', ringOnly = groups.length ? all : ring.atoms;
    const words = (start, list) => (list.length ? `${start}${list.map(([by, what]) => ` + ${by} (${what})`).join('')}` : '');
    // the primary band
    let first = null;
    for (const a of acceptors) {
      const steps = [], nitro = a.name === 'nitro';
      let nm = RING[a.name][0], log = RING[a.name][1];
      if (nitro) {
        const best = others.filter((g) => NITRO[g.name]).map((g) => ({ g, hit: NITRO[g.name][away(a, g)], where: PLACE[away(a, g)] })).sort((p, q) => q.hit[0] - p.hit[0])[0];
        if (best) { [nm, log] = best.hit; if (best.g.name !== 'alkyl') steps.push([0, `${GROUP[best.g.name]} ${best.where}`]); }
      } else {
        const share = { cyano: 0.9, vinyl: 0.6, ethynyl: 0.6, sulfonyl: 0.7 }[a.name] || 1;
        for (const g of others) { const by = Math.round((SCOTT[g.name]?.[away(a, g)] || 0) * share); if (by) { nm += by; steps.push([by, `${GROUP[g.name]} ${PLACE[away(a, g)]}`]); if (by > 20) log = Math.max(log, 4.2); } }
      }
      if (!first || nm > first.nm) first = { nm, log, nitro, steps, a };
    }
    if (!first) {
      const pushed = others.map((g) => [RING[g.name][0] - RING.H[0], g.name]).sort((p, q) => q[0] - p[0]);
      const steps = pushed.map(([by, n], k) => [Math.round(by * (k ? 0.4 : 1)), GROUP[n]]).filter(([by]) => by);
      first = { nm: RING.H[0] + steps.reduce((s, [by]) => s + by, 0), log: Math.max(RING.H[1], ...others.map((g) => RING[g.name][1])), steps, a: null };
    }
    const push = first.nitro && first.steps.length, start = first.a ? `${RING[first.a.name][0]} for a ring with ${GROUP[first.a.name]}` : `${RING.H[0]} for benzene`;
    add(PI, of, first.nm, first.log, ringOnly, { how: groups.length ? 'rule' : 'typical', sum: push ? '' : words(start, first.steps), note: push ? `NO₂ pulls and the ${first.steps[0][1].replace(' ', ' in the ')} place pushes electrons through the ring: light moves charge from one to the other, and needs less energy for it.` : '' });
    // the secondary band: forbidden in benzene, and so weak
    const donating = others.map((g) => [RING[g.name][2] - RING.H[2], g]).sort((p, q) => q[0] - p[0]), steps = [];
    if (push && first.nm > 300) { if (acceptors.length) return true; }
    const main = first.a ? [[RING[first.a.name][2] - RING.H[2], GROUP[first.a.name]]] : [];
    const strong = (g) => ['OH', 'OR', 'O⁻', 'NH2', 'NHR', 'NR2', 'NAcyl', 'SH', 'SR'].includes(g.name);
    donating.forEach(([by, g], k) => { const top = k === 0 || donating.slice(0, k).some(([, h]) => away(g, h) === 2 && strong(g) && strong(h)); const n = Math.round(by * (top && !first.a ? 1 : first.a && k === 0 ? 1 : 0.4)); if (n > 0) steps.push([n, GROUP[g.name]]); });
    const across = first.a && others.some((g) => strong(g) && g.name !== 'OAcyl' && away(g, first.a) < 2);
    const sum = [...main, ...steps, ...(across ? [[14, 'pushing and pulling group side by side or two apart']] : [])], nm = RING.H[2] + sum.reduce((s, [by]) => s + by, 0);
    if (first.nm < nm - 12) add(PI, `${of}, secondary band`, nm, across ? 3.6 : Math.max(first.a ? RING[first.a.name][3] : RING.H[3], ...others.map((g) => RING[g.name][3])), ringOnly, { width: 1700, how: groups.length ? 'rule' : 'typical', sum: words(`${RING.H[2]} for benzene`, sum), note: groups.some((g) => strong(g) || ACCEPT.includes(g.name)) ? '' : 'Weak, since the symmetry of the ring forbids it: only the ring\'s vibrations let it through, and give it fine lines.' });
    lonePairs(list, first.nm, first.log, others.some(strong));
    return true;
  }

  /** The weak n→π* bands of C=O, NO₂ and N=N in a larger system, unless a strong band lies over them. */
  function lonePairs(core, over, log, pushed = false) {
    const on = new Set(core);
    for (const c of core) {
      const o = oxo(c);
      if (!o) { if (isNitro(c) && !pushed && over < 300) add(N_PI, neighbours(c).some((x) => atom[x.i].inRing) ? 'nitro on a ring' : 'conjugated nitro', 330, 2.1, [c, ...neighbours(c).filter((x) => x.el === 8 && x.bonds.length === 1)], { off: 10 }); continue; }
      const rest = neighbours(c).filter((x) => x !== o);
      if (rest.some((x) => !carbon(x) && x.el !== 1) || !rest.some((x) => on.has(x))) continue;
      const aldehyde = rest.some((x) => x.el === 1), nm = aldehyde ? 328 : rest.filter((x) => on.has(x)).length > 1 ? 333 : 318;
      if (log > 3 && over > nm - 25) continue;
      add(N_PI, aldehyde ? 'conjugated aldehyde' : 'conjugated ketone', nm, aldehyde ? 1.5 : 1.7, [c, o], { off: 10, note: 'Longer than in a C=O alone: conjugation lowers the empty π* orbital that the lone pair goes to.' });
    }
    for (const b of between(core, mol)) if (b.order === 2 && b.a.el === 7 && b.b.el === 7 && !ringsOf(b.a).some((r) => r.aromatic && r.atoms.includes(b.b)) && !(over > 400)) add(N_PI, [b.a, b.b].every((x) => neighbours(x).some((y) => atom[y.i].inRing)) ? 'N=N between rings' : 'conjugated N=N', 440, 2.7, [b.a, b.b], { off: 15 });
  }

  /** The double and triple bonds of a system as links of one chain: [[near atom, far atom]…] in order from `from`, or null when they branch or close a ring. */
  function chain(core, order) {
    const on = new Set(core), units = between(core, mol).filter((b) => b.order > 1);
    if (units.length * 2 !== core.length || between(core, mol).length !== core.length - 1) return null;
    const single = (a) => neighbours(a).filter((x) => on.has(x) && mol.bondBetween(a, x).order === 1);
    if (core.some((a) => single(a).length > 1)) return null;
    const ends = units.filter((b) => !single(b.a).length || !single(b.b).length);
    if (units.length > 1 && ends.length !== 2) return null;
    const start = ends.find((b) => order(b)) || ends[0], out = [];
    let [near, far] = single(start.a).length ? [start.b, start.a] : [start.a, start.b];
    for (;;) {
      out.push([near, far]);
      const next = single(far)[0];
      if (!next) break;
      near = next; far = other(units.find((b) => b.a === next || b.b === next), next);
    }
    return out.length === units.length ? out : null;
  }

  /** Fieser and Kuhn's rule for five double bonds or more in a row. */
  function fieserKuhn(links, all, of) {
    const n = links.length, cc = links.filter(([a, b]) => carbon(a) && carbon(b)), M = cc.flat().reduce((s, x) => s + alkylOn(x), 0), endo = cc.filter(([a, b]) => sharedRing(a, b)).length, exo = cc.reduce((s, l) => s + outside(l), 0);
    const cho = n < 8 && links.some(([a, b]) => [a, b].some((x) => oxo(x) && hydrogens(x).length)), nm = 114 + 5 * M + n * (48 - 1.7 * n) - 16.5 * endo - 10 * exo + (cho ? 30 : 0);      // 30: set by retinal
    if (n > 14) return false;
    add(PI, of, nm, Math.log10(17400 * n), all, { off: 12, width: 2300, how: 'rule', sum: `114 + ${5 * M} (${M} alkyl) + ${n} × (48 − 1.7 × ${n})${endo ? ` − ${16.5 * endo} (${endo} C=C in a ring)` : ''}${exo ? ` − ${10 * exo} (${exo} C=C outside a ring)` : ''}${cho ? ' + 30 (CHO at the end)' : ''}`, note: `Fieser and Kuhn's rule for polyenes.${cc.length < n ? ' It is made for C=C only: here each C=O counts as one more.' : ''} The more double bonds in a row, the closer the orbitals lie, and the longer the wavelength.` });
    return true;
  }

  /** Woodward and Fieser's rules for dienes and up to four double bonds in a row. */
  function polyene({ core, donors }) {
    if (!core.every((a) => carbon(a) && !a.q)) return false;
    // cyclooctatetraene is a tub, whose double bonds hardly meet
    if (core.length === 8 && rings.some((r) => r.atoms.length === 8 && r.atoms.every((a) => core.includes(a))) && between(core, mol).length === 8) { add(PI, 'cyclooctatetraene', 282, 2.4, core, { note: 'The ring is shaped like a tub, so its double bonds hardly touch each other: it is no polyene and not aromatic.' }); return true; }
    const links = chain(core, () => true);
    if (!links) return false;
    const n = links.length, all = [...core, ...donors], triple = links.filter(([a, b]) => mol.bondBetween(a, b).order === 3).length;
    if (triple === n) { if (n > 4) return false; add(PI, 'conjugated triple bonds', [0, 0, 236, 306, 354][n], 2.5, core, { off: 12 }); return true; }
    if (n > 4) return !donors.length && fieserKuhn(links, all, 'polyene');
    const pairs = links.slice(1).map((l, k) => sharedRing(...links[k], ...l)).filter(Boolean), inner = pairs.find((r) => r.atoms.length === 6) || pairs.find((r) => [5, 7].includes(r.atoms.length));
    const two = !inner && links.filter(([a, b]) => sharedRing(a, b)).length > 1, base = inner ? { 5: 229, 6: 253, 7: 238 }[inner.atoms.length] : two ? 214 : 217;
    const sum = [`${base} for a diene${inner ? ' within one ring' : two ? ' across two rings' : ''}`], alkyl = core.reduce((s, x) => s + alkylOn(x), 0), exo = links.reduce((s, l) => s + outside(l), 0);
    let nm = base;
    const plus = (by, count, what) => { if (count) { nm += by * count; sum.push(`${count > 1 ? `${count} × ` : ''}${by} (${what})`); } };
    plus(30, n - 2, 'one more double bond'); plus(5, alkyl, 'alkyl or ring carbon'); plus(5, exo, 'C=C outside a ring');
    plus(60, donors.filter((x) => x.el === 7).length, 'N beside it'); plus(30, donors.filter((x) => x.el === 16).length, 'S beside it'); plus(6, donors.filter((x) => x.el === 8 && !neighbours(x).some(oxo)).length, 'O beside it');
    plus(5, core.reduce((s, x) => s + neighbours(x).filter((y) => y.el === 17 || y.el === 35).length, 0), 'Cl or Br');
    const yne = triple > 0;
    add(PI, yne ? 'C=C conjugated with C≡C' : n === 2 ? 'conjugated diene' : 'polyene', nm, Math.log10([0, 0, 15000, 35000, 60000][n]) - (inner ? 0.3 : 0), all, { off: 10, how: 'rule', sum: sum.length > 1 ? sum.join(' + ') : '', note: `Woodward and Fieser's rules for conjugated double bonds.${yne ? ' They are made for C=C, and here used for a triple bond too.' : ''}` });
    return true;
  }

  /** The same for a C=O with C=C in a row beside it. */
  function enone({ core, donors }) {
    const os = core.filter(isOxo), c = os.length && neighbours(os[0])[0];
    if (!os.length || core.some((a) => a.q || (!carbon(a) && !os.includes(a)))) return false;
    const on = new Set(core), order = (b) => os.includes(b.a) || os.includes(b.b);
    if (os.length > 1) { const links = chain(core, order); return !!links && links.length > 4 && fieserKuhn(links, [...core, ...donors.filter((x) => !neighbours(x).some(oxo))], 'polyene with C=O'); }
    // from the C=O outwards on each side: the side that comes out longest counts
    const sides = neighbours(c).filter((x) => carbon(x) && on.has(x)).map((x) => {
      const part = [], todo = [x], seen = new Set([c, x]);
      for (const y of todo) { part.push(y); for (const z of neighbours(y)) if (on.has(z) && !seen.has(z)) { seen.add(z); todo.push(z); } }
      return chain([os[0], c, ...part], order);
    });
    if (sides.includes(null)) return false;
    const beside = neighbours(c).filter((x) => x !== os[0] && !on.has(x)), acyl = beside.find((x) => !carbon(x) && x.el !== 1), kind = !acyl ? (beside.some((x) => x.el === 1) || (hydrogens(c).length > 0) ? 'aldehyde' : 'ketone') : acyl.el === 8 ? (hydrogens(acyl).length || acyl.q ? 'acid' : 'ester') : acyl.el === 7 ? 'amide' : null;
    if (!kind) return false;
    const done = sides.map((links) => {
      const n = links.length, cc = links.slice(1);
      if (n > 4) return { n, links };
      const five = kind === 'ketone' && sharedRing(c, ...cc[0])?.atoms.length === 5, base = { aldehyde: 208, ketone: five ? 202 : 215, acid: 195, ester: 195, amide: 195 }[kind];
      const sum = [`${base} for ${{ aldehyde: 'a C=C beside CHO', ketone: five ? 'an enone in a ring of five' : 'an enone', acid: 'a C=C beside COOH', ester: 'a C=C beside COOR', amide: 'a C=C beside CONR₂' }[kind]}`], many = new Map(), left = new Set();
      let nm = base;
      const plus = (by, what) => { if (!by) return; nm += by; const k = `${by} (${what})`; many.set(k, (many.get(k) || 0) + 1); };
      if (n > 2) for (let k = 2; k < n; k++) plus(30, 'one more C=C');
      cc.slice(1).forEach((l, k) => { if (sharedRing(...cc[k], ...l)) plus(39, 'two C=C in one ring'); });
      cc.flat().forEach((x, k) => {
        const at = Math.min(k, 3), name = 'αβγδεζ'[k];
        for (const y of neighbours(x)) {
          if (y.el === 1 || on.has(y) || y === c) continue;
          if (sp3(y)) plus([10, 12, 18, 18][at], `alkyl at ${name}`);
          else if (y.el === 17) plus([15, 12, 12, 12][at], `Cl at ${name}`);
          else if (y.el === 35) plus([25, 30, 25, 25][at], `Br at ${name}`);
          else if (y.el === 8) { if (neighbours(y).some(oxo)) plus(6, `OCOR at ${name}`); else if (hydrogens(y).length) plus([35, 30, 50, 50][at], `OH at ${name}`); else plus([35, 30, 17, 31][at], `OR at ${name}`); }
          else if (!donors.includes(y)) left.add(`${y.q > 0 ? `${EL[y.el].sym}⁺` : y.el === 16 ? 'SO₂ or SO' : EL[y.el].sym} at ${name}`);
          else if (y.el === 7) plus([30, 95, 95, 95][at], `N at ${name}`);
          else if (y.el === 16) plus([30, 85, 85, 85][at], `S at ${name}`);
        }
      });
      cc.forEach((l) => { for (let k = outside(l); k > 0; k--) plus(5, 'C=C outside a ring'); });
      return { n, links, nm, left, sum: [...sum, ...[...many].map(([w, times]) => (times > 1 ? `${times} × ${w}` : w))].join(' + ') };
    });
    const far = done.sort((p, q) => q.n - p.n || q.nm - p.nm)[0], all = [...far.links.flat(), ...donors.filter((x) => neighbours(x).some((y) => far.links.slice(1).flat().includes(y)))];
    if (far.n > 4) { if (done.length > 1 || !fieserKuhn(far.links, all, 'polyene with C=O')) return false; return true; }
    const triple = far.links.some(([a, b]) => mol.bondBetween(a, b).order === 3), of = `C=C conjugated with ${{ aldehyde: 'an aldehyde', ketone: 'a ketone', acid: 'an acid', ester: 'an ester', amide: 'an amide' }[kind]}`;
    add(PI, of, far.nm, 4.05 + 0.15 * (far.n - 2), all, { off: 10, how: 'rule', sum: far.sum.includes(' + ') ? far.sum : '', note: `Woodward and Fieser's rules for a C=O conjugated with C=C${done.length > 1 ? ', used on the side that gives the longest wavelength' : ''}${triple ? '. They are made for C=C, and here used for a triple bond too' : ''}.${far.left.size ? ` They have no number for a group without a lone pair to share: ${[...far.left].join(', ')} is left out.` : ''}` });
    lonePairs(core, far.nm, 4);
    return true;
  }

  /** Anything else: from its π electrons. */
  function calculated(system) {
    const { core, donors } = system, all = [...core, ...donors];
    if (all.length > MOST) { gap(`A conjugated system of ${all.length} atoms is too large to be calculated here.`); return; }
    const { nodes, links } = piNodes(mol, system), states = excitations(nodes, links);
    if (!states) { gap('A conjugated system here has an electron without a partner, or none that light could lift: it is not calculated.'); return; }
    const macro = porphyrin(core), azo = hydroxyAzo(core, donors), quinone = !azo && hydroxyQuinone(core, donors), less = azo ? 0.4 : quinone ? 0.3 : 0, of = `conjugated system of ${all.length} atoms`;
    if (macro) { for (const [at, log] of macro.bands) add(PI, macro.name, at, log, all, { off: 10, width: 600 }); return; }
    // states close together are seen as one band
    const kept = [];
    for (const s of states.map((x) => ({ ...x, nm: 1239.84 / (1239.84 / x.nm - (x.nm > 330 ? less : 0)) })).filter((x) => x.f > 0.015 && x.nm >= FROM)) {
      const near = kept.find((k) => Math.abs(1239.84 / k.nm - 1239.84 / s.nm) < 0.3);
      if (near) { near.nm = (near.nm * near.f + s.nm * s.f) / (near.f + s.f); near.f += s.f; } else kept.push({ ...s });
    }
    const bands = [kept[0], ...kept.slice(1).sort((p, q) => q.f - p.f).slice(0, 3)].filter(Boolean);
    if (!bands.length) return;
    for (const s of bands) add(PI, of, 5 * Math.round(s.nm / 5), Math.max(2, Math.min(5.3, Math.log10(50000 * s.f))), all, { off: s.nm > 400 ? 50 : 30, width: 1900, how: 'calculated', note: s !== bands[0] ? '' : system.enol ? 'Taken as the enol, the form most of it has: there the C between the two C=O is =CH–, and joins the two halves into one long system.' : azo ? 'The OH beside the N=N gives its H to the N for much of the time, which moves this band to a longer wavelength: that is counted.' : quinone ? 'The OH is held by the C=O next to it, which moves this band to a longer wavelength: that is counted.' : '' });
    if (!system.enol) lonePairs(core, bands[0].nm, Math.log10(50000 * bands[0].f));
  }

  /** The large ring of heme and chlorophyll: four rings of five with an N each, joined by single carbons. */
  function porphyrin(core) {
    const on = new Set(core), five = rings.filter((r) => r.atoms.length === 5 && r.atoms.filter((a) => a.el === 7).length === 1 && r.atoms.filter((a) => on.has(a)).length > 2), inside = new Set(five.flatMap((r) => r.atoms));
    const bridges = core.filter((a) => carbon(a) && !inside.has(a) && five.filter((r) => neighbours(a).some((x) => r.atoms.includes(x))).length === 2);
    if (five.length !== 4 || bridges.length !== 4) return null;
    const lacking = five.filter((r) => r.atoms.some(sp3)).length;
    return lacking ? { name: 'chlorin (a porphyrin with one C=C less)', bands: [[430, 5.0], [535, 3.7], [662, 4.8]] } : { name: 'porphyrin', bands: [[400, 5.2], [500, 4.1], [535, 3.9], [570, 3.8], [622, 3.4]] };
  }
  /** An OH in a hydrogen bond to a C=O of a quinone, on the ring beside it. */
  function hydroxyQuinone(core, donors) {
    const quinone = (c) => core.includes(c) && oxo(c) && ringsOf(c).some((r) => r.atoms.length === 6 && !r.aromatic && r.atoms.filter(oxo).length === 2 && r.atoms.every((a) => core.includes(a)));
    return donors.some((o) => o.el === 8 && hydrogens(o).length && neighbours(o).some((c) => core.includes(c) && ringsOf(c).some((r) => r.aromatic) && neighbours(c).some((x) => core.includes(x) && neighbours(x).some((y) => y !== c && quinone(y)))));
  }
  /** An OH next to the N=N of an azo dye, on a naphthalene or a like ring. */
  function hydroxyAzo(core, donors) {
    const azo = (n) => n.el === 7 && n.bonds.some((b) => b.order === 2 && other(b, n).el === 7);
    return donors.some((o) => o.el === 8 && hydrogens(o).length && neighbours(o).some((c) => core.includes(c) && neighbours(c).some((x) => {
      const ring = sharedRing(c, x);
      return ring && neighbours(x).some((n) => azo(n) && !ring.atoms.includes(n)) && ring.atoms.some((a) => ringsOf(a).length > 1);
    })));
  }

  const bands = [...out.values()].map((b) => ({ ...b, log: b.one + Math.log10(b.count) })).sort((p, q) => p.at - q.at || (p.key < q.key ? -1 : 1));
  return { bands: bands.filter((b) => b.at <= TO), gaps };
}

/** Why there is no band, in words, or ''. */
export function uvNone(mol) {
  const { bands, gaps } = uvVis(mol);
  if (bands.length) return '';
  if (!mol.atoms.length) return 'There is nothing on the table.';
  if (gaps.length) return `No band can be told for this molecule. ${gaps.join(' ')}`;
  return `No chromophore that absorbs above ${FROM} nm. Electrons in single bonds, lone pairs on O and halogens, and a double bond on its own need light of shorter wavelength, which air absorbs too. Such a molecule is colourless and lets the light of a UV–Vis spectrometer through: ethanol, water and hexane are used as solvents for that reason.`;
}

/** What the reader should know about this very molecule, in words, or ''. */
export function uvNotes(mol) {
  const { bands, gaps, colour } = uvVis(mol), words = [...gaps];
  if (bands.some((b) => b.how === 'calculated')) words.push('No rule covers a system like the one marked “calculated”: its bands come from a small calculation of its π electrons, taken as flat. They are often within 50 nm, at times 100 off.');
  const tail = bands.filter((b) => b.at < VISIBLE && b.at >= 345 && b.log >= 3.3).pop();
  if (colour && !colour.seen && tail) words.push(`The band at ${tail.at} nm ends close to the visible, so the real substance may look pale yellow.`);
  return words.join(' ');
}

/** ε at a wavelength, in L/(mol·cm): each band a bell, as wide in cm⁻¹ whichever wavelength it has. */
export const absorption = (bands, nm) => bands.reduce((s, b) => s + 10 ** b.log * 2 ** -(((1e7 / nm - 1e7 / b.at) / b.width) ** 2), 0);

// ---- the colour

const bell = (x, at, left, right) => Math.exp(-0.5 * ((x - at) / (x < at ? left : right)) ** 2);
/** How the eye takes a wavelength: x, y and z of the CIE 1931 observer, by the formulas of Wyman, Sloan and Shirley. */
const eye = (nm) => [1.056 * bell(nm, 599.8, 37.9, 31) + 0.362 * bell(nm, 442, 16, 26.7) - 0.065 * bell(nm, 501.1, 20.4, 26.2), 0.821 * bell(nm, 568.8, 46.9, 40.5) + 0.286 * bell(nm, 530.9, 16.3, 31.1), 1.217 * bell(nm, 437, 11.8, 36) + 0.681 * bell(nm, 459, 26, 13.8)];
const WHITE = [0.9505, 1, 1.089];
/** The part of white light that a filter lets through, as red, green and blue from 0 to 1. */
function seenThrough(through) {
  const sum = [0, 0, 0], all = [0, 0, 0];
  for (let nm = VISIBLE; nm <= 730; nm += 5) { const e = eye(nm), t = through(nm); for (let k = 0; k < 3; k++) { sum[k] += e[k] * t; all[k] += e[k]; } }
  const [x, y, z] = sum.map((s, k) => s / all[k] * WHITE[k]);
  return [3.2406 * x - 1.5372 * y - 0.4986 * z, -0.9689 * x + 1.8758 * y + 0.0415 * z, 0.0557 * x - 0.204 * y + 1.057 * z].map((v) => { const c = Math.max(0, Math.min(1, v)); return c <= 0.0031308 ? 12.92 * c : 1.055 * c ** (1 / 2.4) - 0.055; });
}
const HUES = [[16, 'red'], [48, 'orange'], [66, 'yellow'], [90, 'yellow-green'], [160, 'green'], [198, 'blue-green'], [248, 'blue'], [285, 'violet'], [335, 'purple'], [361, 'red']];

/** The colour that is left of white light: what is not absorbed. Weak bands are taken as in a stronger solution, yet stay paler. */
function colourOf(bands) {
  if (!bands.some((b) => b.at >= VISIBLE || b.tail)) return { name: bands.length ? 'Colourless (UV only)' : 'Colourless', css: '#ffffff', seen: false };
  let most = 0;
  for (let nm = 420; nm <= TO; nm += 5) most = Math.max(most, absorption(bands, nm));
  const depth = most > 3000 ? 1.3 : most > 100 ? 0.8 : 0.35;
  const [r, g, b] = seenThrough((nm) => 10 ** (-depth * Math.min(1.5, absorption(bands, nm) / most))), top = Math.max(r, g, b), low = Math.min(r, g, b), d = top - low || 1e-9;
  const hue = (top === r ? ((g - b) / d + 6) % 6 : top === g ? (b - r) / d + 2 : (r - g) / d + 4) * 60, name = HUES.find(([end]) => hue < end)[1], pale = d / top < 0.35;
  return { name: `${pale ? 'Pale ' : ''}${pale ? name : name[0].toUpperCase() + name.slice(1)}`, css: `#${[r, g, b].map((v) => Math.round(v * 255).toString(16).padStart(2, '0')).join('')}`, seen: true };
}

// ---- words

export const strengthText = (b) => (b.log >= 4 ? 'strong' : b.log >= 3 ? 'medium' : b.log >= 2 ? 'weak' : 'very weak');
export const howText = (b) => ({ typical: 'typical value', rule: 'from a rule', calculated: 'calculated' }[b.how]);
/** The colour of light of a wavelength, as a word. */
const lightName = (nm) => (nm < VISIBLE ? 'ultraviolet' : nm < 440 ? 'violet' : nm < 490 ? 'blue' : nm < 560 ? 'green' : nm < 590 ? 'yellow' : nm < 625 ? 'orange' : 'red');
export const lightText = (b) => `${lightName(b.at)} light`;

// ---- the drawing

const INK = { paper: { line: '#111111', soft: '#5b6270', grid: '#dddddd' }, page: { line: 'var(--ink)', soft: 'var(--soft)', grid: 'var(--line)' } };
const LOG = 5.5;                                      // the top of the chart: log ε. A linear scale would hide every n→π* band
const RAINBOW = [[380, '#3d1259'], [400, '#5a1fa0'], [420, '#4a2ad0'], [440, '#2b3ff0'], [460, '#1668ff'], [480, '#0099f0'], [490, '#00b3c4'], [500, '#00bd86'], [510, '#12c14a'], [530, '#4fcb1f'], [550, '#97d400'], [565, '#d3d800'], [575, '#f7d400'], [585, '#ffb800'], [595, '#ff9500'], [605, '#ff7000'], [620, '#f84416'], [640, '#e52320'], [660, '#c31220'], [680, '#970c1b']];

/** Where the parts of the chart are, in pixels: { left, right, top, bottom, x(nm), y(log ε), zones: [[from, to] or null…] }. A zone is
 *  where a press means that band: up to halfway to the next one. */
export function layUv(bands, { width, height, top = 8, left = 34, right = 10, foot = 28 }) {
  const end = width - right, bottom = height - foot, x = (nm) => left + (nm - FROM) / (TO - FROM) * (end - left), y = (log) => bottom - Math.max(0, Math.min(LOG, log)) / LOG * (bottom - top);
  const at = bands.map((b, k) => ({ k, x: x(b.at) })).sort((p, q) => p.x - q.x), zones = bands.map(() => null);
  at.forEach((d, n) => {
    const from = Math.max(left - 8, d.x - 26, n ? (at[n - 1].x + d.x) / 2 : 0), to = Math.min(end + 8, d.x + 26, n < at.length - 1 ? (at[n + 1].x + d.x) / 2 : width);
    if (to - from > 0.5) zones[d.k] = [from, to];
  });
  return { left, right: end, top, bottom, x, y, zones };
}

/** A curve as the parts of it that rise over the floor of the chart. */
function curve(bands, lay, from = FROM, to = TO) {
  const at = new Set(bands.map((b) => b.at)), step = (TO - FROM) / (lay.right - lay.left);
  for (let nm = from; nm < to; nm += step) at.add(nm);
  at.add(to);
  return `M${[...at].filter((nm) => nm >= from && nm <= to).sort((p, q) => p - q).map((nm) => `${n1(lay.x(nm))} ${n1(lay.y(Math.log10(absorption(bands, nm) + 1)))}`).join('L')}`;
}

const rainbow = (lay, tall) => `<g class="rainbow">${RAINBOW.map(([nm, fill], k) => { const a = lay.x(nm), b = lay.x(RAINBOW[k + 1]?.[0] || TO); return `<rect x="${n1(a)}" y="${n1(lay.bottom + 2)}" width="${n1(b - a + (k < RAINBOW.length - 1 ? 0.6 : 0))}" height="${tall}" fill="${fill}"/>`; }).join('')}</g>`;

/** A long name is cut, so that what the chart is stays in sight. */
function heading(title, what, room, size) {
  const letters = [...title].slice(0, 300);
  if (!title) return what[0].toUpperCase() + what.slice(1);
  if (letters.length < 300 && widthOf(`${title}: ${what}`, size) <= room) return `${title}: ${what}`;
  while (letters.length && widthOf(`${letters.join('')}…: ${what}`, size) > room) letters.pop();
  return `${letters.join('').trim()}…: ${what}`;
}

/** The spectrum as the text of an SVG file, on white, with λmax over each band, the colour, and the bands listed under it. `page`: for
 *  Vesper's own page instead, `width` by `height` pixels in its colours, each band to be pressed (data-key) and the one with the key `on`
 *  marked. `notes`: told in the file. */
export function uvSvg({ bands, colour }, { title = '', page = false, width = 960, height = page ? 190 : 420, on = null, notes = '' } = {}) {
  const hue = INK[page ? 'page' : 'paper'], small = page ? 11 : 13, what = 'estimated UV–Vis spectrum', name = `${title ? `${title}: ` : ''}${what}`;
  const lay = layUv(bands, page ? { width, height } : { width, height, top: 84, left: 62, right: 30, foot: 62 }), { left, right, top, bottom, x, y } = lay;
  const text = (tx, ty, words, more = '') => `<text x="${n1(tx)}" y="${n1(ty)}"${more}>${esc(words)}</text>`, font = `font-family="Arial, Helvetica, sans-serif" font-size="${small}"`;
  const ticks = page && width < 430 ? [200, 300, 400, 500, 600, 700] : [200, 250, 300, 350, 400, 450, 500, 550, 600, 650, 700], logs = [1, 2, 3, 4, 5];
  const open = (h, inner) => `<svg xmlns="http://www.w3.org/2000/svg" width="${n1(width)}" height="${n1(h)}" viewBox="0 0 ${n1(width)} ${n1(h)}" role="img"${page ? ` aria-label="${esc(name)}"` : ''}>${inner}
</svg>
`;
  const frame = `<path d="${logs.map((l) => `M${n1(left)} ${n1(y(l))}H${n1(right)}`).join('')}${ticks.slice(1, -1).map((t) => `M${n1(x(t))} ${n1(top)}V${n1(bottom)}`).join('')}" fill="none" stroke="${hue.grid}" stroke-width="1"/>
<path d="M${n1(left)} ${n1(top)}V${n1(bottom)}H${n1(right)}" fill="none" stroke="${hue.soft}" stroke-width="1"/>
${rainbow(lay, page ? 6 : 10)}`;
  const line = `<path class="curve" d="${curve(bands, lay)}" fill="none" stroke="${hue.line}" stroke-width="${page ? 1.6 : 1.8}" stroke-linejoin="round"/>`;
  if (page) {
    const lit = bands.find((b) => b.key === on), reach = lit && [Math.max(FROM, lit.at - lit.off), Math.min(TO, lit.at + lit.off)];
    return open(height, `
${lit ? `<rect class="range" x="${n1(x(reach[0]))}" y="${n1(top)}" width="${n1(Math.max(3, x(reach[1]) - x(reach[0])))}" height="${n1(bottom - top)}" fill="var(--accent)" opacity="0.16"/>` : ''}${frame}
${line}
${lit ? `<path class="lit" d="${curve([lit], lay)}" fill="none" stroke="var(--accent)" stroke-width="2.4" stroke-linejoin="round"/><circle cx="${n1(x(lit.at))}" cy="${n1(y(Math.log10(absorption(bands, lit.at) + 1)))}" r="4" fill="var(--accent)" stroke="var(--panel-solid)" stroke-width="2"/>` : ''}
<g fill="${hue.soft}" ${font}>${ticks.map((t) => text(x(t), height - 5, t, ` text-anchor="${t === TO ? 'end' : 'middle'}"`)).join('')}${logs.filter((l) => height > 150 || l % 2).map((l) => text(left - 5, y(l) + 4, l, ' text-anchor="end"')).join('')}
${text(0, 0, 'log ε', ` transform="translate(11 ${n1((top + bottom) / 2)}) rotate(-90)" text-anchor="middle"`)}</g>
${bands.map((b, k) => (lay.zones[k] ? `<g class="band" data-act="uv" data-key="${esc(b.key)}"><title>${esc(`${b.at} nm: ${b.type}, ${b.of}`)}</title><rect x="${n1(lay.zones[k][0])}" y="${n1(top)}" width="${n1(lay.zones[k][1] - lay.zones[k][0])}" height="${n1(bottom - top)}" fill="transparent"/></g>` : '')).join('\n')}`);
  }
  // λmax over each band, stepping aside where two would meet
  const room = 30, marks = bands.filter((b, k) => bands.findIndex((o) => o.at === b.at) === k).map((b) => ({ at: b.at, x: x(b.at), to: x(b.at) })), step = Math.min(room, (right - left) / Math.max(1, marks.length));
  for (let k = 1; k < marks.length; k++) marks[k].to = Math.max(marks[k].to, marks[k - 1].to + step);
  for (let k = marks.length - 1, end = right; k >= 0; k--) { marks[k].to = Math.min(marks[k].to, end); end = marks[k].to - step; }
  const wrap = (words, size, space = width - 60) => { const out = ['']; for (const w of words.split(' ')) { const now = out[out.length - 1]; if (now && widthOf(`${now} ${w}`, size) > space) out.push(`   ${w}`); else out[out.length - 1] = now ? `${now} ${w}` : w; } return out; };
  const rows = bands.flatMap((b) => wrap(`${b.at} nm  ${b.type}, ${b.of}${b.count > 1 ? ` ×${b.count}` : ''}, log ε ${b.log.toFixed(1)} (${strengthText(b)}, ${howText(b)})${b.sum ? `: ${b.sum}` : ''}`, small));
  const foot = [...(notes ? wrap(notes, 12) : []), ...wrap('Drawn by Vesper. Positions, heights and the colour are estimated from conjugation and the rules of textbooks. Not measured. A solvent moves bands too.', 12)];
  const list = height + 46, tall = list + rows.length * 19 + foot.length * 17 + 14;
  return open(tall, `
<title>${esc(name)}</title>
<rect width="${n1(width)}" height="${n1(tall)}" fill="#ffffff"/>
${frame}
<path class="leaders" d="${marks.map((l) => `M${n1(l.to)} ${top - 14}L${n1(l.x)} ${top - 3}V${n1(Math.max(top - 3, y(Math.log10(absorption(bands, l.at) + 1)) - 4))}`).join('')}" fill="none" stroke="#b9bec8" stroke-width="0.8"/>
${line}
<g fill="${hue.line}" ${font}>
${text(30, 26, heading(title, what, width - 60, 17), ' font-size="17"')}
${marks.map((l) => text(l.to, top - 18, l.at, ' class="max" text-anchor="middle" font-size="12"')).join('')}
${ticks.map((t) => text(x(t), bottom + 28, t, ' text-anchor="middle"')).join('')}${logs.map((l) => text(left - 7, y(l) + 4.5, l, ' text-anchor="end"')).join('')}
${text((left + right) / 2, bottom + 48, 'Wavelength (nm)', ' text-anchor="middle"')}
${text(0, 0, 'log ε', ` transform="translate(24 ${n1((top + bottom) / 2)}) rotate(-90)" text-anchor="middle"`)}
${colour ? `<rect class="swatch" x="30" y="${height + 8}" width="26" height="16" rx="3" fill="${colour.css}" stroke="#8a90a0" stroke-width="1"/>${text(64, height + 21, `Estimated colour: ${colour.name}`)}` : text(30, height + 21, 'Colour: cannot be told here')}
${rows.map((r, k) => text(30, list + k * 19, r, ` class="${r.startsWith('   ') ? 'more' : 'row'}"`)).join('\n')}
${foot.map((words, k) => text(30, tall - 12 - 17 * (foot.length - 1 - k), words, ` class="foot" font-size="12" fill="${hue.soft}"`)).join('\n')}
</g>`);
}
