// Reading and writing molecules: MOL files (V2000) and the records of an SDF, XYZ, SMILES, and the
// short text that carries a molecule in a link.
import { Molecule, other, neighbours } from './molecule.js';
import { EL, Z } from './periodic.js';
import { allowedValences } from './chem.js';
import { stereoLabels, stereoParts } from './stereo.js';
import * as V from './vec.js';

const unixLines = (text) => text.replace(/\r*\n|\r/g, '\n');
/** The line with the counts, which ends the header. A title may have V2000 in it too, so digits alone go before it, and
 *  of two such lines ("1 V2000" is a name too) the later one in the header is meant. */
const countsAt = (lines, version) => {
  const counts = (l) => new RegExp(`^[\\s\\d]+${version}`).test(l), at = lines.findIndex(counts);
  if (at < 0) return lines.findIndex((l) => new RegExp(version).test(l));
  return counts(lines[at + 3] || '') ? at + 3 : at;
};
const nameAt = (lines, at) => (lines[at - 3] || '').trim();
const PROGRAM = '  Vesper  ';                          // two places for initials and eight for the program

/** The molecules of an SDF, or the one of a MOL file, unread: [{ text, name, before }], `before` being the number of
 *  lines of the file above the text. */
export function records(text) {
  const out = [];
  let before = 0;
  for (const part of unixLines(text).split(/^\$\$\$\$[ \t]*$/m)) {
    const lines = part.split('\n');
    if (part.trim()) out.push({ text: part, name: nameAt(lines, countsAt(lines, 'V[23]000')), before });
    before += lines.length - 1;
  }
  return out;
}

/** Reads one record. `before`: the lines of the file above it, for the line numbers in what is said about a fault.
 *  { mol, name, flat, wedges }: flat when every atom lies in one plane, as in a file from a drawing program. Vesper's
 *  own files are never flat: benzene and a methyl radical may lie in that plane too, and lack no hydrogens;
 *  wedges: [from, to, up] for each wedge or hash of the drawing, `from` its narrow end. */
export function parseMol(text, before = 0) {
  const lines = unixLines(text).split('\n');
  const at = countsAt(lines, 'V2000');
  if (at < 0) {
    if (/V3000/.test(text)) throw new Error('This is a V3000 file: save it as V2000, the usual MOL format');
    throw new Error('This does not look like a MOL or SDF file');
  }
  const na = parseInt(lines[at].slice(0, 3), 10), nb = parseInt(lines[at].slice(3, 6), 10);
  if (!(na > 0)) throw new Error('The file has no atoms in it');
  const mol = new Molecule(), aromatic = [], wedges = [], either = [], wavy = [];
  for (let i = 0; i < na; i++) {
    const l = lines[at + 1 + i] || '';
    let x = parseFloat(l.slice(0, 10)), y = parseFloat(l.slice(10, 20)), z = parseFloat(l.slice(20, 30)), sym = l.slice(31, 34).trim(), code = parseInt(l.slice(36, 39), 10) || 0;
    if ([x, y, z].some(Number.isNaN) || !sym) {
      const f = l.trim().split(/\s+/);
      [x, y, z] = f.slice(0, 3).map(parseFloat); sym = f[3] || ''; code = parseInt(f[5], 10) || 0;
    }
    if (sym === 'D' || sym === 'T') sym = 'H';
    if (!Z[sym] || [x, y, z].some(Number.isNaN)) throw new Error(`Line ${before + at + 2 + i} of the file is not an atom this app knows`);
    mol.addAtom(Z[sym], [x, y, z], [0, 3, 2, 1, 0, -1, -2, -3][code] || 0);
  }
  for (let i = 0; i < nb; i++) {
    const l = lines[at + 1 + na + i] || '';
    let a = parseInt(l.slice(0, 3), 10), b = parseInt(l.slice(3, 6), 10), t = parseInt(l.slice(6, 9), 10);
    if (!(a > 0 && b > 0 && a <= na && b <= na && t > 0)) {
      [a, b, t] = l.trim().split(/\s+/).map((s) => parseInt(s, 10));
      if (!(a > 0 && b > 0 && a <= na && b <= na)) throw new Error(`Line ${before + at + 2 + na + i} of the file is not a bond`);
    }
    if (a === b) throw new Error(`Line ${before + at + 2 + na + i} of the file bonds an atom to itself`);
    const bond = mol.addBond(mol.atoms[a - 1], mol.atoms[b - 1], t >= 1 && t <= 3 ? t : 1);
    if (t === 4) aromatic.push(bond);
    const wedge = parseInt(l.slice(9, 12), 10);
    if (t === 1 && (wedge === 1 || wedge === 6)) wedges.push([bond.a, bond.b, wedge === 1]);
    if (t === 2 && wedge === 3) either.push(bond);
    if (t === 1 && wedge === 4) wavy.push(bond);
  }
  let first = true;
  for (let i = at + 1 + na + nb; i < lines.length && !/^M {2}END/.test(lines[i]) && !/^\$\$\$\$/.test(lines[i]); i++) {
    if (!/^M {2}CHG/.test(lines[i])) continue;
    if (first) { mol.atoms.forEach((a) => { a.q = 0; }); first = false; }
    const f = lines[i].slice(6).trim().split(/\s+/).map((s) => parseInt(s, 10));
    for (let k = 0; k < f[0]; k++) if (mol.atoms[f[1 + 2 * k] - 1]) mol.atoms[f[1 + 2 * k] - 1].q = f[2 + 2 * k];
  }
  if (aromatic.length) kekulize(mol, aromatic);
  // a crossed double bond, or a wavy bond beside it: the file does not say whether it is E or Z
  for (const w of wavy) for (const a of [w.a, w.b]) either.push(...a.bonds.filter((b) => b.order === 2));
  mol.touch();
  const zs = mol.atoms.map((a) => a.p[2]), ours = (lines[at - 2] || '').padEnd(10).startsWith(PROGRAM);
  return { mol, name: nameAt(lines, at), flat: !ours && Math.max(...zs) - Math.min(...zs) < 0.01, wedges, either };
}

/** Turns bonds marked aromatic into alternating single and double bonds. */
function kekulize(mol, aromatic) {
  const inSet = new Set(aromatic);
  const needs = new Map();
  for (const bond of aromatic) {
    for (const a of [bond.a, bond.b]) {
      if (needs.has(a)) continue;
      const allowed = allowedValences(a.el, a.q) || [0];
      const sum = a.bonds.reduce((s, b) => s + (inSet.has(b) ? 1 : b.order), 0);
      needs.set(a, sum + 1 <= allowed[0]);
    }
  }
  const atoms = [...needs.keys()].filter((a) => needs.get(a)), paired = new Set();
  const solve = (k) => {
    while (k < atoms.length && paired.has(atoms[k])) k++;
    if (k === atoms.length) return true;
    const a = atoms[k];
    for (const b of a.bonds) {
      const x = other(b, a);
      if (!inSet.has(b) || !needs.get(x) || paired.has(x)) continue;
      paired.add(a); paired.add(x); b.order = 2;
      if (solve(k + 1)) return true;
      paired.delete(a); paired.delete(x); b.order = 1;
    }
    return false;
  };
  solve(0);
}

const fixed = (n, width, places) => n.toFixed(places).padStart(width);

export function writeMol(mol, title = '') {
  if (mol.atoms.length > 999 || mol.bonds.length > 999) throw new Error('Too large for a MOL file');
  // the title is one line, and $$$$ first on a line would end the record
  const out = [title.replace(/[\r\n\u2028\u2029]+/g, ' ').replace(/^\$\$\$\$/, ' $&'), PROGRAM + ' '.repeat(10) + '3D', ''];
  out.push(`${String(mol.atoms.length).padStart(3)}${String(mol.bonds.length).padStart(3)}  0  0  0  0  0  0  0  0999 V2000`);
  for (const a of mol.atoms) out.push(`${fixed(a.p[0], 10, 4)}${fixed(a.p[1], 10, 4)}${fixed(a.p[2], 10, 4)} ${EL[a.el].sym.padEnd(3)} 0  0  0  0  0  0  0  0  0  0  0  0`);
  for (const b of mol.bonds) out.push(`${String(b.a.i + 1).padStart(3)}${String(b.b.i + 1).padStart(3)}${String(b.order).padStart(3)}  0  0  0  0`);
  const charged = mol.atoms.filter((a) => a.q);
  for (let i = 0; i < charged.length; i += 8) {
    const part = charged.slice(i, i + 8);
    out.push(`M  CHG${String(part.length).padStart(3)}${part.map((a) => String(a.i + 1).padStart(4) + String(a.q).padStart(4)).join('')}`);
  }
  out.push('M  END', '');
  return out.join('\n');
}

/** The molecules of the list My molecules as one SDF: { text, left }, `left` the names of those that do not go in a file. */
export function writeSdf(list) {
  let text = '';
  const left = [];
  for (const { name, data } of list) {
    try { text += writeMol(unpack(data), name) + '$$$$\n'; } catch (e) { left.push(name); }
  }
  return { text, left };
}

export function writeXyz(mol, title = '') {
  return [String(mol.atoms.length), title, ...mol.atoms.map((a) => `${EL[a.el].sym.padEnd(3)}${fixed(a.p[0], 12, 5)}${fixed(a.p[1], 12, 5)}${fixed(a.p[2], 12, 5)}`), ''].join('\n');
}

// ---- a molecule in a link: a few bytes per atom, as URL-safe base64

export function pack(mol) {
  const n = mol.atoms.length, wide = n > 255, c = mol.centroid();
  const bytes = new Uint8Array(5 + n * 8 + mol.bonds.length * (wide ? 5 : 3)), view = new DataView(bytes.buffer);
  view.setUint8(0, 1);
  view.setUint16(1, n);
  view.setUint16(3, mol.bonds.length);
  let o = 5;
  for (const a of mol.atoms) {
    view.setUint8(o, a.el); view.setInt8(o + 1, a.q);
    for (let k = 0; k < 3; k++) view.setInt16(o + 2 + 2 * k, Math.max(-32767, Math.min(32767, Math.round((a.p[k] - c[k]) * 500))));
    o += 8;
  }
  for (const b of mol.bonds) {
    if (wide) { view.setUint16(o, b.a.i); view.setUint16(o + 2, b.b.i); view.setUint8(o + 4, b.order); o += 5; }
    else { view.setUint8(o, b.a.i); view.setUint8(o + 1, b.b.i); view.setUint8(o + 2, b.order); o += 3; }
  }
  let s = '';
  for (const byte of bytes) s += String.fromCharCode(byte);
  return btoa(s).replace(/\+/g, '-').replace(/\//g, '_').replace(/=+$/, '');
}

export function unpack(text) {
  const s = atob(text.replace(/-/g, '+').replace(/_/g, '/'));
  const bytes = Uint8Array.from(s, (ch) => ch.charCodeAt(0)), view = new DataView(bytes.buffer);
  if (view.getUint8(0) !== 1) throw new Error('This link was made by a newer Vesper');
  const n = view.getUint16(1), nb = view.getUint16(3), wide = n > 255, mol = new Molecule();
  let o = 5;
  for (let i = 0; i < n; i++, o += 8) {
    if (!EL[view.getUint8(o)]) throw new Error('The link is damaged');
    mol.addAtom(view.getUint8(o), [0, 1, 2].map((k) => view.getInt16(o + 2 + 2 * k) / 500), view.getInt8(o + 1));
  }
  for (let i = 0; i < nb; i++) {
    const [a, b, order] = wide ? [view.getUint16(o), view.getUint16(o + 2), view.getUint8(o + 4)] : [view.getUint8(o), view.getUint8(o + 1), view.getUint8(o + 2)];
    o += wide ? 5 : 3;
    if (!mol.atoms[a] || !mol.atoms[b] || a === b) throw new Error('The link is damaged');
    mol.addBond(mol.atoms[a], mol.atoms[b], Math.max(1, Math.min(3, order)));
  }
  return mol;
}

// ---- SMILES, with the stereochemistry the 3D shape shows

const ORGANIC = { 5: [3], 6: [4], 7: [3, 5], 8: [2], 15: [3, 5], 16: [2, 4, 6], 9: [1], 17: [1], 35: [1], 53: [1] };

export function toSmiles(mol) {
  // hydrogens are folded into the atom they sit on, unless they are something on their own (H2, H+)
  const folded = (a) => a.el === 1 && a.q === 0 && a.bonds.length === 1 && other(a.bonds[0], a).el !== 1;
  const shown = mol.atoms.filter((a) => !folded(a));
  const stereo = stereoParts(mol), labels = stereoLabels(mol), doubles = new Set([...stereo.bonds.map((x) => x.bond), ...stereo.open.filter((x) => x.order)]);
  const chiral = new Set([...labels.keys(), ...stereo.open].filter((a) => a.bonds?.length === 4));      // those too large to rank keep their hand too

  // a spanning tree: who is written after whom, and which bonds close rings
  const parent = new Map(), kids = new Map(shown.map((a) => [a, []])), rings = new Map(shown.map((a) => [a, []])), roots = [];
  const seen = new Set(), tree = new Set();
  const walk = (a) => {
    seen.add(a);
    // a double bond with E or Z goes first, so that it never closes a ring: the marks could then contradict each other
    for (const b of [...a.bonds].sort((p, q) => doubles.has(q) - doubles.has(p))) {
      const x = other(b, a);
      if (folded(x) || tree.has(b)) continue;
      if (seen.has(x)) { if (!rings.get(a).includes(b)) { rings.get(a).push(b); rings.get(x).push(b); } tree.add(b); continue; }
      tree.add(b);
      parent.set(x, a);
      kids.get(a).push(x);
      walk(x);
    }
  };
  // start at an end of the molecule, a carbon if there is one: CCO reads better than C(C)O
  const ends = (a) => neighbours(a).filter((x) => !folded(x)).length <= 1;
  const first = [...shown.filter((a) => ends(a) && a.el === 6), ...shown.filter(ends), ...shown];
  for (const a of first) if (!seen.has(a)) { roots.push(a); walk(a); }

  // E and Z: which side of its double-bond atom a neighbour is written on. Single bond → whether its atom b is above a
  const marks = new Map(), written = new Set(), tied = new Map();
  const treeNeighbour = (x, y) => [parent.get(x), ...kids.get(x)].find((n) => n && n !== y && mol.bondBetween(x, n).order === 1);
  // two single bonds at a double bond fix each other, so in a row of double bonds all hang together
  const tie = (x, p, y, q, same) => {
    const s = mol.bondBetween(x, p), t = mol.bondBetween(y, q), alike = same === ((s.a === x) === (t.a === y));
    for (const [one, two] of [[s, t], [t, s]]) tied.set(one, [...(tied.get(one) || []), [two, alike]]);
  };
  const rows = [...doubles].map((b) => [b.a, b.b, treeNeighbour(b.a, b.b), treeNeighbour(b.b, b.a)]).filter(([, , nx, ny]) => nx && ny);
  for (const [x, y, nx, ny] of rows) written.add(mol.bondBetween(x, nx)).add(mol.bondBetween(y, ny));
  for (const [x, y, nx, ny] of rows) {
    tie(x, nx, y, ny, Math.abs(V.dihedral(nx.p, x.p, y.p, ny.p)) < Math.PI / 2);
    for (const [a, one, across] of [[x, nx, y], [y, ny, x]]) { const two = neighbours(a).find((n) => n !== one && n !== across && written.has(mol.bondBetween(a, n))); if (two) tie(a, one, a, two, false); }
  }
  for (const [x, , nx] of rows) {
    const first = mol.bondBetween(x, nx), queue = [first];
    if (marks.has(first)) continue;
    marks.set(first, first.a !== x);
    for (const s of queue) for (const [t, alike] of tied.get(s)) if (!marks.has(t)) { marks.set(t, marks.get(s) === alike); queue.push(t); }
  }
  const bondText = (bond, from, to) => {
    if (bond.order === 2) return '=';
    if (bond.order === 3) return '#';
    if (!written.has(bond)) return '';
    return marks.get(bond) === (bond.a === from) ? '/' : '\\';      // `to` above `from`: a rising stroke
  };

  const digits = new Map(), free = [];
  let top = 0;
  const write = (a) => {
    const hs = neighbours(a).filter(folded);
    // the neighbours in the order SMILES counts them: where we came from, a hydrogen, ring closures, branches
    const order = [];
    if (parent.get(a)) order.push(parent.get(a));
    if (hs.length === 1) order.push(hs[0]);
    let closures = '';
    for (const b of rings.get(a)) {
      const x = other(b, a);
      order.push(x);
      let d = digits.get(b);
      if (d === undefined) {
        d = free.length ? free.sort((p, q) => p - q).shift() : ++top;
        digits.set(b, d);
        closures += (b.order === 2 ? '=' : b.order === 3 ? '#' : '') + (d > 9 ? '%' + d : d);
      } else {
        closures += d > 9 ? '%' + d : d;
        free.push(d);
      }
    }
    order.push(...kids.get(a));
    let mark = '';
    if (chiral.has(a) && order.length === 4) {
      const label = labels.get(a), rank = label && stereo.centres.find((c) => c.atom === a).order.map((x) => order.indexOf(x));
      if (label) {
        // from the highest priority to the lowest S is @, and every two that change places turn it round
        const odd = rank.reduce((n, x, k) => n + rank.slice(k + 1).filter((y) => y < x).length, 0) % 2 === 1;
        mark = (label === 'S') === odd ? '@@' : '@';
      } else {
        const [p, q, r] = order.slice(1).map((x) => V.sub(x.p, order[0].p)), turn = V.dot(V.cross(p, q), r);
        if (Math.abs(turn) > 0.1) mark = turn > 0 ? '@@' : '@';
      }
    }
    const heavy = a.bonds.reduce((s, b) => s + (folded(other(b, a)) ? 0 : b.order), 0);
    const normal = ORGANIC[a.el] && ORGANIC[a.el].find((v) => v >= heavy);
    const plain = ORGANIC[a.el] && !a.q && !mark && (normal === undefined ? hs.length === 0 : normal - heavy === hs.length);
    let s = plain ? EL[a.el].sym : `[${EL[a.el].sym}${mark}${hs.length ? 'H' + (hs.length > 1 ? hs.length : '') : ''}${a.q ? (a.q > 0 ? '+' : '-') + (Math.abs(a.q) > 1 ? Math.abs(a.q) : '') : ''}]`;
    s += closures;
    const list = kids.get(a);
    list.forEach((k, i) => {
      const part = bondText(mol.bondBetween(a, k), a, k) + write(k);
      s += i < list.length - 1 ? `(${part})` : part;
    });
    return s;
  };
  return roots.map(write).join('.');
}
