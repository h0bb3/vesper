// Acids and bases: which groups give off or take up H⁺ between pH 0 and 14, with typical pKa values from a table as students use it,
// what that makes of the charge at any pH, and the molecule in the form it then mostly has. Nothing is calculated from the shape.
import { neighbours, other, hydrogens, heavyNeighbours } from './molecule.js';
import { perceive } from './chem.js';
import { moveProton } from './builder.js';
import { n1, esc } from './skeletal.js';
import * as V from './vec.js';

export const LOW = 0, HIGH = 14;

const carbon = (a) => a.el === 6;
const near = (a, el) => heavyNeighbours(a).filter((x) => x.el === el);
/** The O of a C=O, S=O or P=O on `a`: those that hang on it alone by a double bond. */
const oxos = (a) => a.bonds.filter((b) => b.order === 2 && other(b, a).el === 8 && other(b, a).bonds.length === 1).map((b) => other(b, a));
/** An O or S that hangs on one atom only and carries an H or has lost it. */
const acidic = (o) => heavyNeighbours(o).length === 1 && o.bonds.every((b) => b.order === 1) && ((o.q === 0 && hydrogens(o).length === 1) || (o.q === -1 && !hydrogens(o).length));
const acids = (a) => near(a, 8).filter(acidic);
const withH = (atoms) => atoms.flatMap((a) => [a, ...hydrogens(a)]);
const sum = (list) => list.reduce((s, x) => s + x, 0);

/** How many bonds lie between two atoms, over atoms that are not hydrogen; Infinity when more than `most`. */
function apart(a, b, most, over = () => true) {
  let edge = [a];
  const seen = new Set(edge);
  for (let n = 0; n <= most; n++) {
    if (edge.includes(b)) return n;
    edge = edge.flatMap((x) => heavyNeighbours(x).filter((y) => !seen.has(y) && over(y) && seen.add(y)));
  }
  return Infinity;
}

/** The groups that give off or take up H⁺, the most acidic first:
 *    [{ key, name, at: the atom it is told by, pkas: [the first H⁺ to go, the second …], lost: how many are gone now, full: its charge with all of them,
 *       atoms, bonds, donors: the atoms the H⁺ sit on, form(lost): what it looks like then, such as '–COO⁻' }…]
 *  What a group is, and its pKa, does not depend on whether its H⁺ is there now: else a second pH would find other groups. */
export function acidSites(mol) {
  const d = perceive(mol);
  return (d.acid = d.acid || find(mol, d));
}

function find(mol, d) {
  const out = [], aromatic = (a) => d.atom[a.i].aromatic, ringsOf = (a) => d.atom[a.i].rings.map((r) => d.rings[r]).filter((r) => r.aromatic);
  const add = (name, at, donors, pkas, atoms, form, base = false) => {      // base: neutral when its H⁺ are gone
    const all = new Set(atoms), lost = donors.filter((x) => (base ? !x.q : x.q < 0)).length;
    const site = { name, at, donors, pkas, lost, full: lost + sum(atoms.map((a) => a.q)), atoms, bonds: mol.bonds.filter((b) => all.has(b.a) && all.has(b.b)), form };
    out.push(site);
    return site;
  };
  const pair = (...forms) => (lost) => forms[lost];

  // ---- amines first: the acids and thiols near one are stronger
  const amines = [];
  for (const n of mol.atoms) {
    const cs = heavyNeighbours(n), hs = hydrogens(n).length;
    if (n.el !== 7 || aromatic(n) || !cs.every(carbon) || n.bonds.some((b) => b.order > 1)) continue;
    if (!(n.q === 0 && n.bonds.length === 3) && !(n.q === 1 && n.bonds.length === 4 && hs)) continue;
    if (cs.some((c) => !aromatic(c) && c.bonds.some((b) => b.order > 1))) continue;            // amides, amidines, enamines: the pair is shared
    const aryl = cs.filter(aromatic), h = 4 - cs.length, form = cs.length ? pair(h > 1 ? `–NH${h > 2 ? '₃' : '₂'}⁺` : '–NH⁺', h > 2 ? '–NH₂' : h > 1 ? '–NH–' : '–N') : pair('NH₄⁺', 'NH₃');
    if (aryl.length > 2 || aryl.some((c) => ringsOf(c).some((r) => !r.atoms.every(carbon)))) continue;      // in aminopyridines and adenine the ring takes the H⁺
    if (aryl.length) {
      const pull = 3.6 * across(aryl[0], nitro) + 2.2 * Math.min(1, across(aryl[0], (x) => (carbon(x) && !aromatic(x) && oxos(x).length) || (x.el === 16 && oxos(x).length > 1)));
      add('Aromatic amine', n, [n], [aryl.length > 1 ? 0.8 : 4.6 - pull], withH([n]), form, true);
      continue;
    }
    let pka = !cs.length ? 9.2 : cs.length < 3 ? [10.6, 11][cs.length - 1] : cs.some((c) => heavyNeighbours(c).length === 1) ? 9.8 : 10.4;
    const alpha = cs.flatMap((c) => heavyNeighbours(c).filter((x) => x !== n).map((x) => [c, x]));
    if (alpha.some(([, x]) => carbon(x) && acids(x).length && oxos(x).length)) pka = 9.6;       // an amino acid
    else if (alpha.some(([, x]) => carbon(x) && oxos(x).length)) pka = 7.8;                      // its amide or ester
    else {
      if (alpha.some(([, x]) => aromatic(x))) pka -= 1.3;
      for (const [, x] of alpha) for (const o of near(x, 8)) if (o.bonds.every((b) => b.order === 1)) pka -= acidic(o) ? 0.9 : 1.8;
      // an N that shares its pair pulls a little, as in ciprofloxacin
      pka -= 1.1 * alpha.flatMap(([, x]) => (carbon(x) ? near(x, 7).filter((y) => y !== n && heavyNeighbours(y).some((z) => aromatic(z) || oxos(z).length)) : [])).length;
      pka -= 0.8 * alpha.flatMap(([c, x]) => (carbon(x) && !aromatic(x) ? near(x, 6).filter((y) => y !== c && (aromatic(y) || y.bonds.some((b) => b.order === 2 && carbon(other(b, y))))) : [])).length;      // phenethylamines, morphine
    }
    amines.push(add(cs.length ? 'Amine' : 'Ammonia', n, [n], [pka], withH([n]), form, true));
  }
  // amines close together: an H⁺ is pushed away by those that sit next to it already, most in a small ring. The outer ones take theirs first
  const pushes = (s, t) => (apart(s.at, t.at, 3) > 3 ? 0 : d.rings.some((r) => r.atoms.length < 8 && r.atoms.includes(s.at) && r.atoms.includes(t.at)) ? 5.6 : 3.6);
  const close = new Map(amines.map((s) => [s, amines.filter((t) => t !== s && pushes(s, t)).length])), have = [];
  for (const s of amines.filter((x) => close.get(x)).sort((p, q) => close.get(p) - close.get(q) || q.pkas[0] - p.pkas[0] || p.at.i - q.at.i)) {
    s.pkas[0] -= sum(have.map((t) => pushes(s, t))) || 0.7;
    have.push(s);
  }

  const fromAmine = (a, most) => Math.min(Infinity, ...amines.map((s) => apart(a, s.at, most)));

  // ---- the acids of carbon
  const carboxyls = [];
  for (const c of mol.atoms) {
    if (!carbon(c) || c.bonds.length !== 3 || oxos(c).length !== 1) continue;
    const os = acids(c), rest = neighbours(c).find((x) => x.el === 6 || x.el === 1), atoms = withH([c, ...oxos(c), ...os]);
    if (os.length === 2) add('Carbonic acid', c, os, [6.4, 10.3], atoms, pair('H₂CO₃', 'HCO₃⁻', 'CO₃²⁻'));
    if (os.length !== 1 || !rest) continue;
    let pka = 4.8, own = false;                       // own: what stands beside it decides, more than other acids do
    const n = fromAmine(c, 4), beside = carbon(rest) ? neighbours(rest).filter((x) => x !== c) : [];
    const halogens = beside.filter((x) => [9, 17, 35, 53].includes(x.el)).length;
    if (!carbon(rest)) pka = 3.8;
    else if (n <= 4) { pka = [2.3, 3.7, 4.1][n - 2] ?? 4.1; own = true; }
    else if (beside.some((x) => x.el === 7 && x.bonds.length === 4 && !hydrogens(x).length)) { pka = 2; own = true; }               // betaine
    else if (ringsOf(rest).some((r) => r.atoms.length === 6 && r.atoms.some(imine))) pka = beside.some(imine) ? 1 : 2.1;      // pyridine acids
    else if (aromatic(rest)) {
      const ortho = beside.flatMap((x) => heavyNeighbours(x).filter((y) => y !== rest && !aromatic(y)));
      pka = beside.some((x) => oxos(x).length) ? 6.1 : ortho.some((x) => x.el === 8 && acidic(x)) ? 3 : ortho.some((x) => x.el === 8) ? 3.5 : 4.2 - 0.8 * Math.min(2, across(rest, nitro));
    } else if (oxos(rest).length) pka = 2.5;
    else if (halogens) pka = [2.8, 1.4, 0.6][halogens - 1];
    else if (beside.some((x) => x.el === 7)) pka = 3.4;                      // in a peptide or penicillin
    else if (beside.some((x) => x.el === 8)) pka = 3.8;
    const site = add('Carboxylic acid', c, os, [pka], atoms, pair('–COOH', '–COO⁻'));
    if (!own) carboxyls.push(site);
  }
  // several close together, as in citric acid: the first goes more easily, the last less
  for (const group of clusters(carboxyls, (s) => s.at, 3)) group.sort((p, q) => p.pkas[0] - q.pkas[0] || p.at.i - q.at.i).forEach((s, k) => {
    const side = group.length === 2 && facing(...group.map((x) => x.at));
    if (side) s.pkas[0] = (side === 'Z' ? [1.9, 6.2] : [3, 4.4])[k];                             // maleic and fumaric acid
    else s.pkas[0] += 1.4 * k - 0.7 * (group.length - 1);
  });

  // ---- P and S
  const phosphates = [];
  for (const a of mol.atoms) {
    if (a.q || a.bonds.length !== 4) continue;
    const os = acids(a), ends = oxos(a), atoms = withH([a, ...near(a, 8)]);
    if (a.el === 15 && ends.length === 1 && os.length) {
      const free = os.length === 3, ester = near(a, 8).length === 4;
      const s = add(ester ? 'Phosphate' : 'Phosphonic acid', a, os, free ? [2.1, 7.2, 12.3] : os.length === 2 ? (ester ? [1.5, 6.5] : [2.4, 7.5]) : [1.5], atoms,
        free ? pair('H₃PO₄', 'H₂PO₄⁻', 'HPO₄²⁻', 'PO₄³⁻') : os.length === 2 ? pair('–PO₃H₂', '–PO₃H⁻', '–PO₃²⁻') : pair('–PO₂H–', '–PO₂⁻–'));
      if (os.length === 2 && ester) phosphates.push(s);
    } else if (a.el === 16 && ends.length === 2 && os.length) {
      if (os.length === 2) add('Sulfuric acid', a, os, [-3, 2], atoms, pair('H₂SO₄', 'HSO₄⁻', 'SO₄²⁻'));
      else add(near(a, 8).length === 4 ? 'Sulfate ester' : 'Sulfonic acid', a, os, [-2], atoms, pair('–SO₃H', '–SO₃⁻'));
    }
  }

  // the two ends of a pyrophosphate or longer chain: the last H⁺ leaves a chain that has lost all others
  for (const group of clusters(phosphates, (s) => s.at, 4, (x) => x.el === 15 || x.el === 8)) if (group.length > 1) group.sort((p, q) => p.at.i - q.at.i).forEach((s, k) => { s.pkas = [0.9 + 1.1 * k, 6.6 + 2.8 * k]; });
  // hydrogen halides, which PubChem writes beside the free base in the salts of medicines
  for (const x of mol.atoms) {
    const pka = { 9: 3.2, 17: -6, 35: -8, 53: -9 }[x.el], sym = { 9: 'F', 17: 'Cl', 35: 'Br', 53: 'I' }[x.el];
    if (pka && !heavyNeighbours(x).length && ((!x.q && x.bonds.length === 1) || (x.q === -1 && !x.bonds.length))) add(`Hydrogen ${{ F: 'fluoride', Cl: 'chloride', Br: 'bromide', I: 'iodide' }[sym]}`, x, [x], [pka], withH([x]), pair(`H${sym}`, `${sym}⁻`));
  }

  // ---- OH, SH and the N–H between two C=O
  const phenols = [], spoken = new Set();
  urates();
  for (const a of mol.atoms) {
    if (spoken.has(a)) continue;
    const c = heavyNeighbours(a)[0];
    if ((a.el === 8 || a.el === 16) && acidic(a) && carbon(c)) {
      if (a.el === 16) {
        if (!c.bonds.some((b) => b.order > 1) || aromatic(c)) add('Thiol', a, [a], [aromatic(c) ? 6.6 : mol.atoms.some((x) => x.el === 7 && apart(a, x, 3) <= 3) ? 8.3 : 10.5], withH([a]), pair('–SH', '–S⁻'));
      } else if (aromatic(c)) {
        if (!ringsOf(c).every((r) => r.atoms.every(carbon))) continue;
        const beside = neighbours(c).filter((x) => aromatic(x)).flatMap((x) => heavyNeighbours(x).filter((y) => y !== c && !aromatic(y)));
        const s = add('Phenol', a, [a], [beside.some((x) => carbon(x) && oxos(x).length && acids(x).length) ? 13 : 10 - 2.9 * across(c, nitro) - 2.2 * Math.min(1, across(c, acyl))], withH([a]), pair('–OH', '–O⁻'));
        phenols.push(s);
      } else {
        // the OH of a C=C that ends in a C=O: vitamin C
        const x = c.bonds.filter((b) => b.order === 2 && carbon(other(b, c))).map((b) => other(b, c))[0], end = x && neighbours(x).find((y) => y !== c && carbon(y) && oxos(y).length);
        if (!end) continue;
        const lactone = d.atom[end.i].inRing && near(end, 8).some((o) => d.atom[o.i].inRing), twin = lactone && acids(x)[0];
        if (twin) spoken.add(twin);                     // the two OH of vitamin C share the first charge, which may be drawn on either
        add(twin ? 'Enediol' : 'Enol', a, twin ? [a, twin] : [a], twin ? [4.1, 11.6] : [lactone ? 4.1 : 8.5], withH(twin ? [a, c, x, twin] : [a]), twin ? pair('HO–C=C–OH', 'HO–C=C–O⁻', '⁻O–C=C–O⁻') : pair('–OH', '–O⁻'));
      }
    } else if (a.el === 7 && heavyNeighbours(a).length === 2 && neighbours(a).every((x) => x.el === 1 || (carbon(x) && oxos(x).length))
      && a.bonds.every((b) => b.order === 1) && ((a.q === 0 && hydrogens(a).length === 1) || (a.q === -1 && !hydrogens(a).length))) add('Imide', a, [a], [9.7], withH([a]), pair('–NH–', '–N⁻–'));
  }
  // barbiturates: two N–H around one C=O
  const imides = out.filter((s) => s.name === 'Imide');
  for (const group of clusters(imides, (s) => s.at, 2)) if (group.length > 1) group.sort((p, q) => p.at.i - q.at.i).forEach((s, k) => { s.pkas[0] = k ? 12.7 : 8; });
  // OH groups side by side on a ring (catechols): one goes a little more easily, and then holds on to the H of the other
  for (const group of clusters(phenols, (s) => s.at, 3)) if (group.length > 1) group.sort((p, q) => p.pkas[0] - q.pkas[0] || p.at.i - q.at.i).forEach((s, k) => { s.pkas[0] = k ? 13 : s.pkas[0] - 0.7; });

  // ---- N with a double bond: rings, guanidines and amidines
  const taken = new Set();
  for (const ring of d.rings.filter((r) => r.aromatic)) {
    if (taken.has(ring)) continue;
    const system = [ring];                             // rings that share atoms take up one H⁺ between them
    for (const r of system) for (const s of d.rings) if (s.aromatic && !system.includes(s) && s.atoms.some((a) => r.atoms.includes(a))) system.push(s);
    for (const r of system) taken.add(r);
    const can = [...new Set(system.flatMap((r) => r.atoms))].map((n) => [n, ringBase(n, system)]).filter(([, pka]) => pka != null);
    const [best] = can.sort(([a, p], [b, q]) => b.q - a.q || q - p || a.i - b.i);
    if (!best) continue;
    const [n, pka] = best, five = ringsOf(n).some((r) => r.atoms.length === 5);
    add(five ? 'Imidazole-type N' : 'Pyridine-type N', n, [n], [pka - (five ? (fromAmine(n, 5) <= 5 ? 0.9 : 0) : fromAmine(n, 4) <= 4 ? 2 : 0)], withH([n]), pair('=NH⁺–', '=N–'), true);
  }
  // in a biguanide such as metformin two of them share an N, and take up one H⁺ between them: at the end, or where it is already
  const guanidine = (c) => carbon(c) && !aromatic(c) && c.bonds.length === 3 && near(c, 7).length === 3, holds = (c) => near(c, 7).some((n) => n.q);
  const ends = (c) => near(c, 7).some((n) => n.bonds.some((b) => b.order === 2 && other(b, n) === c) && heavyNeighbours(n).length === 1);
  const partner = (c) => near(c, 7).flatMap((n) => near(n, 6)).find((x) => x !== c && guanidine(x));
  for (const c of mol.atoms) {
    const b = carbon(c) && !aromatic(c) && c.bonds.length === 3 && c.bonds.find((x) => x.order === 2), n = b && other(b, c), twin = b && guanidine(c) && partner(c);
    if (twin && (holds(c) !== holds(twin) ? holds(twin) : ends(c) !== ends(twin) ? ends(twin) : twin.i < c.i)) continue;
    if (!n || n.el !== 7 || !((n.q === 0 && n.bonds.length === 2) || (n.q === 1 && n.bonds.length === 3 && hydrogens(n).length))) continue;
    const ns = near(c, 7), plain = (x) => x === c || x === twin || (carbon(x) && !aromatic(x) && x.bonds.every((y) => y.order === 1));
    if (ns.length < 2 || !ns.every((x) => (x === n || !x.q) && heavyNeighbours(x).every(plain)) || !heavyNeighbours(c).every((x) => x.el === 7 || carbon(x))) continue;
    add(ns.length === 3 ? 'Guanidine' : 'Amidine', n, [n], [ns.length === 3 ? 12.5 : 11.5], withH([c, ...ns]), ns.length === 3 ? pair('–C(NH₂)₂⁺', '–C(=NH)NH₂') : pair('–C(NH₂)=NH₂⁺', '–C(=NH)NH₂'), true);
  }

  for (const s of out) { s.key = `${s.at.i}`; s.pkas = s.pkas.map((p) => Math.round(p * 10) / 10); }
  return out.sort((p, q) => p.pkas[0] - q.pkas[0] || p.at.i - q.at.i);

  /** An N in a ring with a double bond, as in pyridine, with an H⁺ or without. */
  function imine(x) { return x.el === 7 && x.bonds.some((b) => b.order === 2); }
  /** 'Z' or 'E' when two atoms stand at the two ends of one C=C, else ''. */
  function facing(a, b) {
    for (const x of near(a, 6)) for (const y of near(b, 6)) {
      const bond = x !== y && !aromatic(x) && mol.bondBetween(x, y);
      if (bond && bond.order === 2) return Math.abs(V.dihedral(a.p, x.p, y.p, b.p)) < Math.PI / 2 ? 'Z' : 'E';
    }
    return '';
  }
  /** Uric acid: with three C=O around the two rings of a purine an N–H is as acidic as a carboxylic acid. The first is the one between the rings and a C=O. */
  function urates() {
    for (const six of d.rings) for (const five of d.rings) {
      const shared = six.atoms.filter((a) => five.atoms.includes(a)), all = [...new Set([...six.atoms, ...five.atoms])];
      if (six.atoms.length !== 6 || five.atoms.length !== 5 || shared.length !== 2 || all.filter((a) => carbon(a) && oxos(a).length).length !== 3) continue;
      const ns = all.filter((a) => a.el === 7 && a.bonds.every((b) => b.order === 1) && heavyNeighbours(a).length === 2 && ((!a.q && hydrogens(a).length === 1) || (a.q === -1 && !hydrogens(a).length)));
      if (all.filter((a) => a.el === 7).length !== 4 || !ns.length) continue;
      const rank = (a) => (five.atoms.includes(a) ? 2 : heavyNeighbours(a).some((x) => shared.includes(x)) ? 0 : 1);
      ns.sort((a, b) => rank(a) - rank(b) || a.i - b.i).forEach((a) => spoken.add(a));
      add('Uric acid N–H', ns[0], ns, [5.4, 10.3].slice(0, ns.length), withH(ns), pair('–NH–', '–N⁻–', 'two –N⁻–'));
    }
  }
  function nitro(x) { return x.el === 7 && x.bonds.length === 3 && near(x, 8).filter((o) => o.bonds.length === 1).length === 2; }
  /** An aldehyde, a ketone or an ester. */
  function acyl(x) { return carbon(x) && !aromatic(x) && oxos(x).length > 0 && !near(x, 7).length && !acids(x).length; }
  /** How many groups of a kind stand next to c or straight across from it on its ring of six. */
  function across(c, is) {
    const at = new Set();
    for (const r of ringsOf(c)) if (r.atoms.length === 6) r.atoms.forEach((a, k) => { if (Math.abs(k - r.atoms.indexOf(c)) % 2) at.add(a); });
    return [...at].filter((a) => heavyNeighbours(a).some(is)).length;
  }
  /** The pKa of an N in an aromatic ring when it has taken up H⁺, or null. */
  function ringBase(n, system) {
    if (n.el !== 7 || !n.bonds.some((b) => b.order === 2) || !((n.q === 0 && n.bonds.length === 2) || (n.q === 1 && n.bonds.length === 3 && hydrogens(n).length))) return null;
    const mine = system.filter((r) => r.atoms.includes(n));
    if (mine.length !== 1) return null;
    const [{ atoms }] = mine, size = atoms.length, step = (a) => { const k = Math.abs(atoms.indexOf(a) - atoms.indexOf(n)); return Math.min(k, size - k); };
    const hetero = atoms.filter((a) => a !== n && !carbon(a)), keto = (list) => list.filter((a) => carbon(a) && oxos(a).length).length;
    const fused = system.filter((r) => r !== mine[0] && r.atoms.some((a) => atoms.includes(a)));
    if (size === 5) {
      if (hetero.length !== 1) return null;
      if (hetero[0].el !== 7) return hetero[0].el === 8 ? 0.8 : 2.5;
      if (step(hetero[0]) === 1) return 2.5;                                                     // pyrazole
      if (!fused.length) return 7;
      const six = fused[0].atoms;
      return six.every(carbon) ? 5.5 : [null, 3.2, 0.6][keto(six)] ?? null;                     // benzimidazole, guanine, caffeine
    }
    if (size !== 6 || hetero.some((a) => a.el !== 7) || hetero.length > 1) return null;
    const amino = atoms.filter((a) => step(a) % 2 && heavyNeighbours(a).some((x) => x.el === 7 && !aromatic(x) && !x.q && x.bonds.every((b) => b.order === 1))).map(step), five = fused.some((r) => r.atoms.length === 5);
    if (!hetero.length) {
      const pulls = atoms.flatMap((a) => near(a, 6)).filter((x) => !atoms.includes(x) && !aromatic(x) && oxos(x).length);      // nicotinic acid, nicotinamide
      return keto(atoms) ? null : (fused.length ? 4.9 : 5.2) + (amino.includes(3) ? 3.9 : amino.length ? 1.7 : 0) - (pulls.length ? (pulls.some((x) => acids(x).length) ? 0.3 : 1.8) : 0);
    }
    if (keto(atoms)) return keto(atoms) === 1 && amino.length && !five ? 4.5 : null;           // cytosine
    if (amino.length > 1) return (fused.length ? 5.3 : 7.1) - (amino.includes(1) ? 0 : 0.1);   // trimethoprim
    if (amino.length) return amino.includes(1) ? 4.2 : 4.1;                                       // adenine
    return five ? 2.4 : [null, 2.3, 1.3, 0.7][step(hetero[0])];
  }
}

/** Puts together the sites that are at most `most` bonds from another of the group, over any atoms or those that `over` takes. */
function clusters(sites, at, most, over) {
  const left = [...sites], out = [];
  while (left.length) {
    const group = [left.shift()];
    for (const s of group) for (const t of [...left]) if (apart(at(s), at(t), most, over) <= most) { left.splice(left.indexOf(t), 1); group.push(t); }
    out.push(group);
  }
  return out;
}

// ---- what a pH makes of it

/** How many H⁺ a group has mostly lost at a pH. At its pKa itself, where half have, it counts as not lost. */
export const lostAt = (site, ph) => site.pkas.filter((p) => p < ph - 1e-9).length;

/** The share of a group that has lost none, one, two … H⁺. */
export function shares(site, ph) {
  const w = [1];
  for (const p of site.pkas) w.push(w[w.length - 1] * 10 ** (ph - p));
  const all = sum(w);
  return w.map((x) => x / all);
}

/** The charge that no pH changes here: metal ions, N⁺ without H, and what the table does not have. */
const fixedCharge = (mol, sites) => sum(mol.atoms.map((a) => a.q)) - sum(sites.map((s) => s.full - s.lost));

/** The mean charge of all molecules at a pH: between two whole numbers around a pKa. */
export function meanCharge(mol, ph) {
  const sites = acidSites(mol);
  return fixedCharge(mol, sites) + sum(sites.map((s) => s.full - sum(shares(s, ph).map((x, k) => x * k))));
}

/** The share of the molecules with each net charge: Map charge → 0 to 1. */
export function chargeShares(mol, ph) {
  const sites = acidSites(mol);
  let all = new Map([[fixedCharge(mol, sites) + sum(sites.map((s) => s.full)), 1]]);
  for (const s of sites) {
    const next = new Map();
    for (const [q, x] of all) shares(s, ph).forEach((y, k) => next.set(q - k, (next.get(q - k) || 0) + x * y));
    all = next;
  }
  return all;
}

/** The form that each group mostly has at a pH, taken together: { net, both: one molecule has + and −, zwitterion: and is neutral as a whole }. */
export function formAt(mol, ph) {
  return told(mol, (s) => s.full - lostAt(s, ph));
}
/** The same of the molecule as it is now. */
export const formNow = (mol) => told(mol, (s) => s.full - s.lost);

function told(mol, chargeOf) {
  const sites = acidSites(mol), own = new Set(sites.flatMap((s) => s.atoms)), net = fixedCharge(mol, sites) + sum(sites.map(chargeOf));
  let both = false, zwitterion = false;
  for (const piece of mol.pieces()) {
    // + and − side by side are only a way of drawing a bond, as in nitro
    const has = new Set(piece), fixed = piece.filter((a) => a.q && !own.has(a) && !neighbours(a).some((x) => x.q * a.q < 0)).map((a) => a.q);
    const all = [...fixed, ...sites.filter((s) => has.has(s.at)).map(chargeOf)];
    if (!all.some((q) => q > 0) || !all.some((q) => q < 0)) continue;
    both = true;
    if (!sum(all)) zwitterion = true;
  }
  return { net, both, zwitterion };
}

/** The pH at which the mean charge is zero, for a molecule that is positive below it and negative above; else null. */
export function isoelectric(mol) {
  if (!acidSites(mol).length || mol.pieces().length > 1) return null;
  let lo = LOW, hi = HIGH;
  if (meanCharge(mol, lo) < 0.05 || meanCharge(mol, hi) > -0.05) return null;
  while (hi - lo > 1e-4) { const mid = (lo + hi) / 2; if (meanCharge(mol, mid) > 0) lo = mid; else hi = mid; }
  return (lo + hi) / 2;
}

/** Gives each group the form it mostly has at a pH: H⁺ go or come, and the charges with them. The shape has still to settle. Returns how many H⁺ moved. */
export function applyPh(mol, ph) {
  let moved = 0;
  for (const s of acidSites(mol)) {
    for (let n = lostAt(s, ph) - s.lost; n; n -= Math.sign(n), moved++) {
      const loses = n > 0, has = (a) => hydrogens(a).length > 0;
      moveProton(mol, s.donors.length === 1 ? s.donors[0] : s.donors.find((a) => has(a) === loses), loses ? -1 : 1);
    }
  }
  return moved;
}

/** Is the molecule in the form of this pH already? */
export const isAt = (mol, ph) => acidSites(mol).every((s) => s.lost === lostAt(s, ph));

/** Why there is nothing to tell, in words, or ''. */
export function acidNone(mol) {
  if (acidSites(mol).length) return '';
  if (mol.atoms.every((a) => a.el === 1 || a.el === 8) && mol.atoms.some((a) => a.el === 8 && a.bonds.length && neighbours(a).every((x) => x.el === 1))) return 'pH is measured in water’s own ions, H₃O⁺ and OH⁻, so water has no curve of its own here.';
  return 'No common acid or base here: nothing in this molecule gives off or takes up H⁺ between pH 0 and 14, as far as the table goes.';
}

export const signed = (q) => (q > 0 ? `+${q}` : q < 0 ? `−${-q}` : '0');
export const pkaText = (site) => site.pkas.map((p) => (p < 0 ? `−${(-p).toFixed(1)}` : p.toFixed(1))).join(', ');

/** What a form is called: 'zwitterion, net charge 0'. */
export const formText = ({ net, both, zwitterion }) => (zwitterion && !net ? 'zwitterion, net charge 0' : `net charge ${signed(net)}${both ? ', with + and − in one molecule' : ''}`);

/** How much of a group carries which form at a pH, the most common first: '98 % –COO⁻'. */
export function shareText(site, ph) {
  const all = shares(site, ph), k = lostAt(site, ph), p = all[k] * 100;
  return `${p > 99.9 ? 'over 99.9' : p > 99 ? p.toFixed(1) : Math.round(p)} % ${site.form(k)}`;
}

// ---- the chart

export const EDGE = { left: 40, right: 14 };           // the slider under the chart keeps to the same places (style.css)

/** The curves over pH as SVG for the page, in its colours: the mean net charge, or with `forms` the share of the molecules with each
 *  net charge. `ph` is where the line stands, `on` the key of the group whose pKa is marked. */
export function acidSvg(mol, { ph, width, height, on = null, forms = false, title = '' }) {
  const { left, right } = EDGE, top = forms ? 20 : 8, bottom = height - 20, wide = width - left - right, sites = acidSites(mol);
  const x = (v) => left + (v - LOW) / (HIGH - LOW) * wide, every = Array.from({ length: Math.round(wide / 2) + 1 }, (_, k, n = Math.round(wide / 2)) => LOW + k / n * (HIGH - LOW));
  const path = (f) => `M${every.map((v) => `${n1(x(v))} ${n1(f(v))}`).join('L')}`;
  const text = (tx, ty, words, more = '') => `<text x="${n1(tx)}" y="${n1(ty)}"${more}>${esc(words)}</text>`;
  let y, ticks, curves, dot = '';
  if (forms) {
    y = (v) => bottom - v * (bottom - top);
    ticks = [0, 0.5, 1].map((v) => [v, `${v * 100}`]);
    const all = every.map((v) => chargeShares(mol, v)), kinds = [...all[0].keys()].map((q) => { const s = all.map((m) => m.get(q) || 0), most = Math.max(...s); return { q, s, most, at: every[s.indexOf(most)] }; }).filter((k) => k.most > 0.02);
    // the names stand over the tops, the commonest first; one without room is left out
    const named = [];
    for (const k of kinds.slice().sort((p, q) => q.most - p.most)) {
      const flat = every.filter((_, n) => k.s[n] > k.most - 0.01), at = Math.max(left + 10, Math.min(width - right - 10, x((flat[0] + flat[flat.length - 1]) / 2)));
      if (k.most > 0.3 && named.every((m) => Math.abs(m.at - at) > 24)) named.push({ ...k, at });
    }
    const hue = (q) => (q > 0 ? 'var(--plus)' : q < 0 ? 'var(--minus)' : 'var(--ink)');
    curves = kinds.map((k) => `<path class="curve" d="M${k.s.map((v, n) => `${n1(x(every[n]))} ${n1(y(v))}`).join('L')}" fill="none" stroke="${hue(k.q)}" stroke-width="1.8" stroke-linejoin="round"/>`).join('')
      + named.map((k) => text(k.at, y(k.most) - 5, signed(k.q), ` text-anchor="middle" font-weight="700" fill="${hue(k.q)}"`)).join('');
  } else {
    const hi = Math.max(0, Math.ceil(meanCharge(mol, LOW) - 0.1)), lo = Math.min(hi - 1, Math.floor(meanCharge(mol, HIGH) + 0.1)), room = 0.12 * (hi - lo), step = Math.max(1, Math.ceil((hi - lo) / 4));
    y = (v) => bottom - (v - lo + room) / (hi - lo + 2 * room) * (bottom - top);
    ticks = Array.from({ length: hi - lo + 1 }, (_, k) => lo + k).filter((v) => v % step === 0).map((v) => [v, signed(v)]);
    curves = `<path class="curve" d="${path((v) => y(meanCharge(mol, v)))}" fill="none" stroke="var(--ink)" stroke-width="1.8" stroke-linejoin="round"/>`;
    dot = `<circle cx="${n1(x(ph))}" cy="${n1(y(meanCharge(mol, ph)))}" r="4.5" fill="var(--accent)" stroke="var(--panel-solid)" stroke-width="2"/>`;
  }
  const pkas = sites.flatMap((s) => s.pkas.filter((p) => p >= LOW && p <= HIGH).map((p) => ({ p, lit: s.key === on })));
  const marks = pkas.map(({ p, lit }) => `${lit ? `<path class="lit" d="M${n1(x(p))} ${top}V${bottom}" stroke="var(--accent)" stroke-width="1.2" stroke-dasharray="3 3"/>` : ''}<path class="pka" d="M${n1(x(p))} ${bottom - 7}l4 7h-8z" fill="var(${lit ? '--accent' : '--soft'})"/>`).join('');
  return `<svg xmlns="http://www.w3.org/2000/svg" width="${n1(width)}" height="${n1(height)}" viewBox="0 0 ${n1(width)} ${n1(height)}" role="img" aria-label="${esc(`${title ? `${title}: ` : ''}${forms ? 'share of each net charge' : 'net charge'} against pH, estimated`)}">
<path d="${ticks.map(([v]) => `M${left} ${n1(y(v))}H${width - right}`).join('')}" fill="none" stroke="var(--line)" stroke-width="1"/>
<path d="M${left} ${top}V${bottom}H${width - right}" fill="none" stroke="var(--soft)" stroke-width="1"/>
<g font-family="Arial, Helvetica, sans-serif" font-size="11" fill="var(--soft)">${[0, 2, 4, 6, 8, 10, 12, 14].map((v) => text(x(v), height - 5, v, ' text-anchor="middle"')).join('')}${ticks.map(([v, t]) => text(left - 5, y(v) + 4, t, ' text-anchor="end"')).join('')}
${text(0, 0, forms ? '% of each' : 'Net charge', ` transform="translate(11 ${n1((top + bottom) / 2)}) rotate(-90)" text-anchor="middle"`)}
${marks}${curves}</g>
<path class="now" d="M${n1(x(ph))} ${top}V${bottom}" stroke="var(--accent)" stroke-width="1.6"/>${dot}
<rect data-act="ph-at" x="${left}" y="0" width="${n1(wide)}" height="${n1(height)}" fill="transparent"/></svg>`;
}
