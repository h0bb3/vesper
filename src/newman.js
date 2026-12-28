// The Newman projection: the molecule seen straight along one bond, as chemists draw it. The front atom is the point where
// its bonds meet, the back atom the circle behind it. The front stands still with its reference atom up, and the back turns.
import { neighbours } from './molecule.js';
import { perceive, subscript } from './chem.js';
import { EL } from './periodic.js';
import { HUES, PAPER, PAGE, widthOf, n1, esc } from './skeletal.js';
import * as V from './vec.js';

const DEG = 180 / Math.PI;
const wrap = (d) => d - 360 * Math.ceil((d - 180) / 360);      // degrees, in (-180, 180]
const mean = (list) => Math.atan2(list.reduce((s, a) => s + Math.sin(a), 0), list.reduce((s, a) => s + Math.cos(a), 0));

/** Whether x lies straight out along the line from `other` through a, so that it has no direction across the bond. */
export function along(x, a, other) {
  const axis = V.norm(V.sub(other.p, a.p)), v = V.norm(V.sub(x.p, a.p));
  return Math.abs(V.dot(axis, v)) > 0.97;
}

/** The atom on `a` that the dihedral about the bond to `other` is measured from: the heaviest that shows a direction. */
export const reference = (a, other) => neighbours(a).filter((n) => n !== other)
  .sort((p, q) => along(p, a, other) - along(q, a, other) || q.el - p.el || q.bonds.length - p.bonds.length)[0];

const LONGEST = 6;                                    // letters and figures in a label: more is told with R
const charge = (q) => (q ? `${Math.abs(q) > 1 ? '²³⁴⁵⁶⁷'[Math.abs(q) - 2] || '' : ''}${q > 0 ? '⁺' : '⁻'}` : '');
const times = (text, n) => (n === 1 ? text : `${[...text.replace(/[₀-₉]/g, '')].length > 1 && !/^[A-Z][a-z]$/.test(text) ? `(${text})` : text}${subscript(n)}`);

/** What hangs on an atom, as it is written in a formula: CH₃, OH, COOH. R stands for the rest where that would be long or runs in a ring. */
export function groupLabel(mol, x, from) {
  const d = perceive(mol);
  const ring = d.atom[x.i].aromatic && d.atom[x.i].rings.map((r) => d.rings[r]).find((r) => r.atoms.length === 6 && !r.atoms.includes(from)
    && r.atoms.every((a) => a.el === 6 && !a.q && a.bonds.length === 3 && neighbours(a).every((n) => r.atoms.includes(n) || (a === x ? n === from : n.el === 1 && !n.q))));
  if (ring) return 'C₆H₅';
  const seen = new Set([from]);
  const parts = (a, before) => {
    const rest = neighbours(a).filter((n) => n !== before), hs = rest.filter((n) => n.el === 1 && n.bonds.length === 1 && !n.q).length;
    return { head: `${EL[a.el].sym}${hs ? `H${hs > 1 ? subscript(hs) : ''}` : ''}`, others: rest.filter((n) => !(n.el === 1 && n.bonds.length === 1 && !n.q)) };
  };
  const nitro = (a) => a.el === 7 && a.q === 1 && neighbours(a).filter((n) => n.el === 8 && n.bonds.length === 1).length === 2;      // its charges cancel
  /** The text, or null when the way leads back into a ring. */
  const write = (a, before) => {
    if (seen.has(a)) return null;
    seen.add(a);
    const { head, others } = parts(a, before), count = new Map();
    for (const n of others) {
      const t = write(n, a);
      if (t == null) return null;
      const order = mol.bondBetween(a, n).order, bare = nitro(a) ? t.replace('⁻', '') : t;
      const text = n.el === 6 && a.el === 6 && order > 1 ? '=≡'[order - 2] + bare : bare;
      count.set(text, (count.get(text) || 0) + 1);
    }
    return head + (nitro(a) ? '' : charge(a.q)) + [...count].sort(([p], [q]) => p.length - q.length).map(([t, n]) => times(t, n)).join('');
  };
  const whole = write(x, from);
  if (whole != null && [...whole].length <= LONGEST) return whole;
  const { head, others } = parts(x, from), bare = others.filter((n) => n.bonds.length === 1 && !n.q), rest = others.length - bare.length, symbols = new Map();
  for (const n of bare) symbols.set(EL[n.el].sym, (symbols.get(EL[n.el].sym) || 0) + 1);
  return head + charge(x.q) + [...symbols].map(([t, n]) => times(t, n)).join('') + (rest ? times('R', rest) : '');
}

/** What is seen along the bond from j, in front, to k, behind:
 *    front, back    [{ atom, label, angle }…]: where each points, in degrees clockwise from straight up. i is up.
 *    hidden         atoms in line with the bond, which have no direction in the drawing
 *    dihedral       i–j–k–l in degrees, or null when i or l is in line with the bond
 *    arrangement    'staggered', 'eclipsed', 'skew' (between them), or '' when one end is flat, linear or crowded
 *    relation       'anti', 'gauche' or 'syn' for the only two groups that are not hydrogen, or '' */
export function newman(mol, j, k, { i = reference(j, k), l = reference(k, j) } = {}) {
  if (j === k || !mol.bondBetween(j, k)) throw new Error('Those atoms are not bonded');
  if (!i || !l) throw new Error('A Newman projection needs a bond with atoms on both of its ends');
  const back = V.norm(V.sub(j.p, k.p)), across = (v) => V.addScaled(v, back, -V.dot(v, back));
  const first = along(i, j, k) ? null : across(V.sub(i.p, j.p));
  const up = first ? V.norm(first) : V.perpendicular(back), right = V.cross(up, back), hidden = [];
  const spokes = (a, other) => neighbours(a).filter((n) => n !== other).flatMap((n) => {
    if (along(n, a, other)) { hidden.push(n); return []; }
    const v = V.sub(n.p, a.p);
    return [{ atom: n, label: groupLabel(mol, n, a), angle: wrap(Math.atan2(V.dot(v, right), V.dot(v, up)) * DEG) }];
  });
  const out = { j, k, i, l, front: spokes(j, k), back: spokes(k, j), hidden, dihedral: null, arrangement: '', relation: '' };
  if (!hidden.includes(i) && !hidden.includes(l)) out.dihedral = V.dihedral(i.p, j.p, k.p, l.p) * DEG;
  const d = perceive(mol).atom, ends = [out.front, out.back];
  if (out.dihedral != null && !hidden.length && [j, k].every((a) => d[a.i].hyb === 'sp³') && ends.some((s) => s.length === 3)) {
    // each end has its bonds a third of a turn apart, more or less: how far one end stands from the other, 0° to 60°
    const [f, b] = ends.map((s) => mean(s.map((x) => 3 * x.angle / DEG))), off = Math.abs(wrap((b - f) * DEG)) / 3;
    out.arrangement = off <= 15 ? 'eclipsed' : off >= 45 ? 'staggered' : 'skew';
    if (ends.every((s) => s.filter((x) => x.atom.el !== 1).length === 1) && i.el !== 1 && l.el !== 1) {
      const turn = Math.abs(out.dihedral);
      if (out.arrangement === 'staggered') out.relation = turn > 120 ? 'anti' : 'gauche';
      else if (out.arrangement === 'eclipsed' && turn < 60) out.relation = 'syn';
    }
  }
  return out;
}

export const conformation = (n) => [n.relation, n.arrangement].filter(Boolean).join(', ');
/** The angle in words. It does not say −180.0° or −0.0°. */
export const angleText = (deg, places = 1) => { const t = deg.toFixed(places); return `${+t === -180 ? t.slice(1) : +t === 0 ? (0).toFixed(places) : t}°`; };

// ---- the drawing

export const FONT = 15;
const RING = 25, TIP = 43, SMALL = 10.5, HALF = 8, GAP = 2.5;      // pixels: the circle, the ends of the bonds, letters, figures, half a line of letters, and the air round it
const LEAST = 14, UNTIL = 26;                         // degrees: how far aside the back is drawn when eclipsed, and from where on it is drawn just where it is

/** How the bonds of one end lie round it: { n: how many times a turn they come back to themselves, at: where, in degrees }. */
function pattern(spokes) {
  if (spokes.length < 2) return { n: 1, at: spokes.length ? spokes[0].angle : 0 };
  const even = (n) => Math.hypot(spokes.reduce((s, x) => s + Math.cos(n * x.angle / DEG), 0), spokes.reduce((s, x) => s + Math.sin(n * x.angle / DEG), 0));
  const n = [2, 3, 4, 5, 6].reduce((p, q) => (even(q) > even(p) + 0.05 * spokes.length ? q : p));
  return { n, at: mean(spokes.map((x) => n * x.angle / DEG)) * DEG / n };
}

/** How far the back is turned aside in the drawing, in degrees, so that it does not hide behind the front when eclipsed. It goes by
 *  how the two ends stand as wholes: from pair to pair the nearest changes, and the back would jump to and fro. */
export function aside(front, back) {
  if (!front.length || !back.length) return 0;
  const f = pattern(front), b = pattern(back), gcd = (x, y) => (y ? gcd(y, x % y) : x), n = f.n * b.n / gcd(f.n, b.n);
  const gap = wrap((b.at - f.at) * n) / n, until = Math.min(UNTIL, 180 / n);
  if (Math.abs(gap) >= until) return 0;
  const side = gap > -1 ? 1 : -1;                     // it changes at −1°, not at 0°, where a held angle trembles
  // the pairs do not meet at quite the same angle: the last of them is to be seen too
  const late = Math.max(0, ...back.flatMap((x) => front.map((y) => side * (gap - wrap(x.angle - y.angle)))).filter((d) => Math.abs(d) < 20));
  return side * Math.min(LEAST + Math.min(late, 10), until * 0.92) * (1 - Math.abs(gap) / until);
}

/** A label cut into pieces of one size, with small figures low and charges high: SVG has no letters for them that every font knows. */
export const runs = (label) => [...label.matchAll(/[₀-₉]+|[⁺⁻²³⁴-⁷]+|[^₀-₉⁺⁻²³⁴-⁷]+/g)].map(([t]) => {
  const low = /[₀-₉]/.test(t), high = /[⁺⁻²³⁴-⁷]/.test(t);
  const text = low ? [...t].map((c) => '₀₁₂₃₄₅₆₇₈₉'.indexOf(c)).join('') : high ? [...t].map((c) => ({ '⁺': '+', '⁻': '−', '²': '2', '³': '3', '⁴': '4', '⁵': '5', '⁶': '6', '⁷': '7' }[c])).join('') : t;
  return { text, dy: low ? 3.5 : high ? -5.5 : 0, size: low || high ? SMALL : FONT };
});
export const wide = (label) => runs(label).reduce((s, r) => s + widthOf(r.text, r.size), 0);

/** The middle of a label out in direction `a` (radians), just so far that all of it is outside the ends of the bonds. */
function seat(a, half) {
  const x = Math.sin(a), y = -Math.cos(a), clear = (r) => Math.hypot(Math.max(0, Math.abs(r * x) - half), Math.max(0, Math.abs(r * y) - HALF)) >= TIP + GAP;
  let lo = TIP, hi = TIP + GAP + half + HALF + 1;
  for (let n = 0; n < 14; n++) { const r = (lo + hi) / 2; if (clear(r)) hi = r; else lo = r; }
  return [hi * x, hi * y];
}

/** Where everything stands: { lines: [{ from, to, front, main }], labels: [{ at, half, label, atom }], w, h }. The size does not
 *  change while the bond is turned. */
export function layNewman(n) {
  const turn = aside(n.front, n.back);
  const all = [...n.back.map((s) => ({ ...s, angle: s.angle + turn, front: false })), ...n.front.map((s) => ({ ...s, front: true }))]
    .map((s) => ({ ...s, a: s.angle / DEG, half: wide(s.label) / 2 }));
  // labels that would lie on each other step apart round the circle
  for (const s of all) { s.to = s.a; s.at = seat(s.to, s.half); }
  for (let round = 0; round < 120; round++) {
    let moved = false;
    all.forEach((s, x) => all.slice(0, x).forEach((t) => {
      if (Math.abs(s.at[0] - t.at[0]) >= s.half + t.half + GAP || Math.abs(s.at[1] - t.at[1]) >= 2 * HALF) return;
      const way = Math.sin(s.to - t.to) >= 0 ? 1 : -1;
      for (const [u, by] of [[s, way], [t, -way]]) { u.to += by * 0.012; u.at = seat(u.to, u.half); }
      moved = true;
    }));
    if (!moved) break;
  }
  const reach = TIP + GAP + 2, half = Math.max(0, ...all.map((s) => s.half));
  return {
    lines: all.map((s) => { const r = s.front ? 0 : RING, x = Math.sin(s.a), y = -Math.cos(s.a); return { from: [r * x, r * y], to: [TIP * x, TIP * y], front: s.front, main: s.atom === n.i || s.atom === n.l }; }),
    labels: all.map(({ at, half: h, label, atom, front }) => ({ at, half: h, label, atom, front })),
    w: 2 * Math.max(reach + 2 * half, reach + 2 * HALF), h: 2 * (reach + 2 * HALF),
  };
}

/** The projection as the text of an SVG file, on white with its angle under it. `page`: for Vesper's own page instead, in its
 *  colours, with the two bonds the dihedral is measured between marked, and no words. */
export function newmanSvg(n, { title = '', page = false } = {}) {
  const { lines, labels, w, h } = layNewman(n), hue = page ? PAGE : PAPER, words = conformation(n), foot = !page && n.dihedral != null ? 26 : 0;
  const says = [n.dihedral == null ? '' : angleText(n.dihedral), words].filter(Boolean).join(' '), full = foot ? Math.max(w, widthOf(says, 13) + 16) : w, tall = h + foot;
  const name = `${title ? `${title}: ` : ''}Newman projection${says ? `, ${says}` : ''}`;
  const stroke = (l) => `<path class="${l.front ? 'front' : 'back'}" d="M${l.from.map(n1).join(' ')}L${l.to.map(n1).join(' ')}"${page && l.main ? ' stroke="var(--accent)"' : ''}/>`;
  const text = ({ at, half, label, atom }) => {
    let dy = 0;
    const html = runs(label).map((r) => { const by = r.dy - dy; dy = r.dy; return `<tspan${by ? ` dy="${by}"` : ''}${r.size === FONT ? '' : ` font-size="${r.size}"`}>${esc(r.text)}</tspan>`; }).join('');
    return `<text x="${n1(at[0] - half)}" y="${n1(at[1] + 0.36 * FONT)}"${HUES[atom.el] ? ` fill="${hue[HUES[atom.el]]}"` : ''}>${html}</text>`;
  };
  return `<svg xmlns="http://www.w3.org/2000/svg" width="${n1(full)}" height="${n1(tall)}" viewBox="${n1(-full / 2)} ${n1(-h / 2)} ${n1(full)} ${n1(tall)}" role="img"${page ? ` aria-label="${esc(name)}"` : ''}>${page ? '' : `
<title>${esc(name)}</title>
<rect x="${n1(-full / 2)}" y="${n1(-h / 2)}" width="${n1(full)}" height="${n1(tall)}" fill="#ffffff"/>`}
<g fill="none" stroke="${hue.line}" stroke-width="2" stroke-linecap="round">
${lines.filter((l) => !l.front).map(stroke).join('\n')}
<circle r="${RING}"/>
${lines.filter((l) => l.front).map(stroke).join('\n')}
</g>
<g fill="${hue.line}" font-family="Arial, Helvetica, sans-serif" font-size="${FONT}">
${labels.map(text).join('\n')}${foot ? `
<text x="0" y="${n1(h / 2 + 12)}" text-anchor="middle" font-size="13">${esc(says)}</text>` : ''}
</g>
</svg>
`;
}
