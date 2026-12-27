// The skeletal formula: the flat drawing chemists write. depict() finds a place in the plane for every atom that is
// drawn, and which bonds are wedges; skeletalSvg() draws that. The bonds decide the drawing. The 3D shape decides
// only what a flat drawing must keep of it: E or Z, and the hand of each stereocentre.
//
// Lengths are in bonds here (a bond is 1 long), with y upwards. Rings become regular polygons, chains zigzags. Where
// that puts things on top of each other, branches are flipped over the bond that holds them, or turned a little.
import { EL } from './periodic.js';
import { neighbours, other } from './molecule.js';
import { perceive, wantedHydrogens } from './chem.js';
import { stereoLabels, stereoParts } from './stereo.js';
import * as V from './vec.js';

const TAU = 2 * Math.PI, STEP = Math.PI / 6;
export const MOST = 400;                              // atoms drawn: more could neither be laid out quickly nor read

const plainH = (a) => a.el === 1 && !a.q && a.bonds.length === 1 && other(a.bonds[0], a).el !== 1;

// ---- points in the plane

const at = (p, angle, r = 1) => [p[0] + r * Math.cos(angle), p[1] + r * Math.sin(angle)];
const dirOf = (p, q) => Math.atan2(q[1] - p[1], q[0] - p[0]);
const gap2 = (p, q) => (p[0] - q[0]) ** 2 + (p[1] - q[1]) ** 2;
const cross2 = (o, a, b) => (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0]);
const turn = (x) => ((x % TAU) + TAU) % TAU;
const crosses = (a, b, c, d) => cross2(a, b, c) * cross2(a, b, d) < 0 && cross2(c, d, a) * cross2(c, d, b) < 0;
/** p mirrored in the line through a and b. */
function mirrored(p, a, b) {
  const x = b[0] - a[0], y = b[1] - a[1], t = ((p[0] - a[0]) * x + (p[1] - a[1]) * y) / (x * x + y * y);
  return [2 * (a[0] + t * x) - p[0], 2 * (a[1] + t * y) - p[1]];
}
function turned(p, about, angle) {
  const c = Math.cos(angle), s = Math.sin(angle), x = p[0] - about[0], y = p[1] - about[1];
  return [about[0] + x * c - y * s, about[1] + x * s + y * c];
}
function inside(p, polygon) {
  let within = false;
  polygon.forEach((a, i) => {
    const b = polygon[(i + 1) % polygon.length];
    if ((a[1] > p[1]) !== (b[1] > p[1]) && p[0] < a[0] + (p[1] - a[1]) / (b[1] - a[1]) * (b[0] - a[0])) within = !within;
  });
  return within;
}

// ---- which centres have a hand worth drawing

/** A number for each atom that is no plain hydrogen: the same for atoms the bonds cannot tell apart. `hands`: what is known
 *  of the centres, which then counts too, with E and Z. */
export function classes(mol, hands = new Map(), labels = new Map(), alike = []) {
  // the bare ends of a phosphate or sulfonate, =O and –O⁻, share their charge
  const end = (a) => (a.el === 8 || a.el === 16) && a.bonds.length === 1;
  const shares = (a) => { if (!end(a)) return false; const same = neighbours(neighbours(a)[0]).filter((x) => x.el === a.el && end(x)); return new Set(same.map((x) => x.bonds[0].order)).size > 1; };
  const shared = new Set([...mol.atoms.filter(shares), ...alike]), kind = (b) => (shared.has(b.a) || shared.has(b.b) ? 's' : info.get(b).aromatic ? 'a' : `${b.order}${labels.get(b) || ''}`);
  const info = perceive(mol).bond, atoms = mol.atoms.filter((a) => !plainH(a));
  let number = new Map(), count = 0;
  const sort = (key) => {
    const seen = new Map(), next = new Map();
    for (const a of atoms) { const k = key(a); if (!seen.has(k)) seen.set(k, seen.size); next.set(a, seen.get(k)); }
    number = next;
    return seen.size;
  };
  let now = sort((a) => `${a.el},${shared.has(a) ? 's' : a.q},${a.bonds.length},${hands.get(a) || 0}`);
  while (now > count) {
    count = now;
    now = sort((a) => `${number.get(a)}|${a.bonds.map((b) => `${kind(b)}:${number.get(other(b, a)) ?? 'H'}`).sort()}`);
  }
  return number;
}

/** The atoms whose hand the drawing must show. More than those that get an R or S: also the two ends of
 *  cis-1,4-dimethylcyclohexane, which have none, and those where Vesper's rule for R and S does not decide. */
export function centresOf(mol) {
  const d = perceive(mol), number = classes(mol), sure = new Set(), tied = [];
  // the ends of a bridge, as in norbornane, can be put together in one way only
  const bridged = (a) => { const [one, ...more] = d.atom[a.i].rings.map((r) => d.rings[r].atoms); return more.some((r) => r.filter((x) => one.includes(x)).length > 2); };
  for (const a of mol.atoms) {
    const info = d.atom[a.i], nb = neighbours(a);
    const four = info.sigma === 4 && info.sn === 4;
    const three = info.sigma === 3 && info.sn === 4 && info.lpShape === 1 && (a.el === 16 || a.el === 15);      // sulfoxides, phosphines
    if (!(four || three) || Math.abs(hand3(a, nb)) < 0.05) continue;
    const kinds = nb.map((x) => number.get(x) ?? 'H'), pairs = [];
    kinds.forEach((k, i) => { for (let j = i + 1; j < kinds.length; j++) if (kinds[j] === k) pairs.push([nb[i], nb[j]]); });
    if (!pairs.length) sure.add(a);
    else if (pairs.length === 1 && !pairs[0].some(plainH) && !bridged(a)) tied.push([a, pairs[0]]);
  }
  // two ways out that the bonds make equal: they differ after all when their own centres have opposite hands (the middle
  // of a meso compound), or one is E and the other Z
  const labels = stereoLabels(mol), hands = new Map();
  for (let more = true, now = number; more && tied.length;) {
    more = false;
    const place = (x) => now.get(x) ?? -1;
    for (const a of sure) if (!hands.has(a)) hands.set(a, Math.sign(hand3(a, neighbours(a).sort((x, y) => place(x) - place(y)))));
    now = classes(mol, hands, labels);
    for (const one of [...tied]) if (now.get(one[1][0]) !== now.get(one[1][1])) { sure.add(one[0]); tied.splice(tied.indexOf(one), 1); more = true; }
  }
  // around a ring there is still a cis and a trans if another centre is like that
  const around = tied.filter(([a, pair]) => pair.every((x) => d.bond.get(mol.bondBetween(a, x)).ring));
  const systems = ringSystems(mol);
  for (const [a] of around) {
    const ring = systems.find((s) => s.has(a));
    if (around.some(([x]) => x !== a && ring.has(x))) sure.add(a);
  }
  return sure;
}

/** Above zero or below: the hand of the neighbours in the order given. Of three neighbours, seen from the centre. */
function hand3(centre, list) {
  const [a, b, c] = list.map((x) => V.sub(x.p, list.length === 4 ? list[3].p : centre.p));
  return V.dot(V.cross(a, b), c);
}

function ringSystems(mol) {
  const out = [];
  for (const { atoms } of perceive(mol).rings) {
    const meet = out.filter((s) => atoms.some((a) => s.has(a)));
    const all = new Set(atoms);
    for (const s of meet) { for (const a of s) all.add(a); out.splice(out.indexOf(s), 1); }
    out.push(all);
  }
  return out;
}

// ---- ring systems

/** Places for the atoms of one ring system: Map atom → [x, y]. Rings fused at a bond or an atom become regular polygons;
 *  where that cannot be (bridged rings), the 3D shape is seen from the side that shows most, and evened out. */
function layRings(mol, system, marks, drawn) {
  const rings = perceive(mol).rings.filter((r) => system.has(r.atoms[0])), bonds = mol.bonds.filter((b) => system.has(b.a) && system.has(b.b));
  const places = new Map(), left = new Set(rings);
  const put = (ring, from, start, step) => {          // round the polygon from atom number `from`, whose corner is at `start`
    const n = ring.atoms.length, r = 0.5 / Math.sin(Math.PI / n);
    for (let k = 0; k < n; k++) {
      const a = ring.atoms[(from + k) % n];
      if (!places.has(a)) places.set(a, at(start.centre, start.angle + step * k * TAU / n, r));
    }
  };
  // the ring that most others are fused to comes first
  const joined = (r) => rings.filter((x) => x !== r && x.atoms.some((a) => r.atoms.includes(a))).length;
  const first = rings.reduce((p, q) => (joined(q) > joined(p) || (joined(q) === joined(p) && q.atoms.length === 6 && p.atoms.length !== 6) ? q : p));
  put(first, 0, { centre: [0, 0], angle: Math.PI / 2 }, 1);
  left.delete(first);
  while (left.size) {
    let best = null;
    for (const ring of left) {
      const shared = ring.atoms.filter((a) => places.has(a)).length;
      if (shared && (!best || shared > best.shared)) best = { ring, shared };
    }
    const { ring } = best, n = ring.atoms.length, r = 0.5 / Math.sin(Math.PI / n), apothem = 0.5 / Math.tan(Math.PI / n);
    left.delete(ring);
    const k = ring.atoms.findIndex((a, i) => places.has(a) && places.has(ring.atoms[(i + 1) % n]));
    if (k >= 0) {
      const p = places.get(ring.atoms[k]), q = places.get(ring.atoms[(k + 1) % n]), mid = [(p[0] + q[0]) / 2, (p[1] + q[1]) / 2];
      // on the side of the bond where there is less already
      const side = [1, -1].map((s) => {
        const centre = at(mid, dirOf(p, q) + s * Math.PI / 2, apothem);
        return { s, centre, near: Math.min(...[...places].filter(([a]) => !ring.atoms.includes(a)).map(([, x]) => gap2(x, centre)), 99) };
      }).reduce((x, y) => (y.near > x.near ? y : x));
      put(ring, k, { centre: side.centre, angle: dirOf(side.centre, p) }, side.s);
    } else {                                          // a spiro atom
      const i = ring.atoms.findIndex((a) => places.has(a)), p = places.get(ring.atoms[i]);
      const out = widest(p, neighbours(ring.atoms[i]).filter((x) => places.has(x)).map((x) => dirOf(p, places.get(x)))).middle;
      put(ring, i, { centre: at(p, out, r), angle: out + Math.PI }, 1);
    }
  }
  const atoms = [...system], pts = atoms.map((a) => places.get(a)), number = new Map(atoms.map((a, i) => [a, i]));
  const pairs = bonds.map((b) => [number.get(b.a), number.get(b.b)]);
  const work = 2.5e7 * system.size / drawn.size;
  const holders = atoms.map((a, i) => { const near = neighbours(a); return [i, near.filter((x) => system.has(x)).map((x) => number.get(x)), near.filter((x) => drawn.has(x) && !system.has(x)).length]; }).filter(([, , count]) => count);
  const wrongEnds = (list) => marks.filter((m) => [m.x, m.y, m.sx, m.sy].every((a) => system.has(a)) && !keeps(m, (a) => list[number.get(a)])).length;
  const cost = (list) => {
    let c = 40 * wrongEnds(list);
    for (const [i, j] of pairs) c += 6 * (Math.sqrt(gap2(list[i], list[j])) - 1) ** 2;
    for (let i = 0; i < list.length; i++) for (let j = 0; j < i; j++) c += 8 * Math.max(0, 0.75 - Math.sqrt(gap2(list[i], list[j]))) ** 2;
    for (let i = 0; i < pairs.length; i++) for (let j = 0; j < i; j++) if (crosses(...[...pairs[i], ...pairs[j]].map((k) => list[k]))) c += 2.5;
    // room for what hangs on the rings
    for (const [i, joined, count] of holders) {
      const open = widest(list[i], joined.map((j) => dirOf(list[i], list[j])));
      for (let k = 1; k <= count; k++) {
        const end = at(list[i], open.middle - open.size / 2 + open.size * k / (count + 1));
        for (const q of list) c += 3 * Math.max(0, 0.7 - Math.sqrt(gap2(end, q)));
        for (const [a, b] of pairs) if (a !== i && b !== i && crosses(list[i], end, list[a], list[b])) c += 1;
      }
    }
    return c;
  };
  const regular = pairs.every(([i, j]) => Math.abs(gap2(pts[i], pts[j]) - 1) < 0.02) && pts.every((p, i) => pts.every((q, j) => i === j || gap2(p, q) > 0.6));
  if (regular && !wrongEnds(pts)) return places;

  // the distances a flat ring has, as springs; other atoms only keep out of each other's way
  const springs = new Map(), spring = (i, j, length, weight, push) => { const k = i < j ? `${i},${j}` : `${j},${i}`; if (!springs.has(k)) springs.set(k, [i, j, length, weight, push]); };
  for (const [i, j] of pairs) spring(i, j, 1, 0.5, false);
  for (const { atoms: ring } of rings) {
    const n = ring.length, r = 0.5 / Math.sin(Math.PI / n);
    if (n <= 8) ring.forEach((a, k) => { for (let m = 2; m <= n / 2; m++) spring(number.get(a), number.get(ring[(k + m) % n]), 2 * r * Math.sin(m * Math.PI / n), 0.15, false); });
    else ring.forEach((a, k) => spring(number.get(a), number.get(ring[(k + 2) % n]), 1.73, 0.2, false));
  }
  for (let i = 0; i < atoms.length; i++) for (let j = 0; j < i; j++) spring(i, j, 1.1, 0.2, true);
  const ease = (start) => {
    const list = start.map((p) => [...p]);
    for (let k = 0; k < rounds; k++) {
      for (const [i, j, length, weight, push] of springs.values()) {
        const p = list[i], q = list[j], x = q[0] - p[0] || 1e-4, y = q[1] - p[1], is = Math.hypot(x, y);
        if (push && is > length) continue;
        const f = weight * (is - length) / is / 2;
        p[0] += f * x; p[1] += f * y; q[0] -= f * x; q[1] -= f * y;
      }
    }
    return list;
  };
  const starts = [pts], solid = atoms.map((a) => a.p), { across, up } = axes(solid);
  for (const tilt of [0, 0.4, 0.8, 1.2, 1.5]) {
    for (let k = 0; k < (tilt ? 12 : 1); k++) {
      const axis = V.add(V.scale(across, Math.cos(k * TAU / 12)), V.scale(up, Math.sin(k * TAU / 12)));
      const [u, v] = [across, up].map((w) => V.rotate(w, axis, tilt));
      starts.push(solid.map((p) => [V.dot(p, u) / 1.45, V.dot(p, v) / 1.45]));
    }
  }
  // a large ring gets fewer tries: each takes time by the square of its size
  const tries = Math.max(2, Math.min(starts.length, Math.floor(work / 250 / springs.size))), rounds = Math.max(30, Math.min(250, Math.floor(work / tries / springs.size)));
  const tried = starts.slice(0, tries).map((s) => { const list = ease(s); return { list, cost: cost(list) }; }).reduce((p, q) => (q.cost < p.cost - 1e-6 ? q : p));
  return new Map(atoms.map((a, i) => [a, tried.list[i]]));
}

/** The two directions in which points in space are spread most, at right angles. */
function axes(points) {
  const c = V.scale(points.reduce(V.add, [0, 0, 0]), 1 / points.length), from = points.map((p) => V.sub(p, c));
  const most = (start, without) => {
    let v = start;
    for (let k = 0; k < 60; k++) {
      v = from.reduce((s, p) => V.addScaled(s, p, V.dot(p, v)), V.scale(v, 1e-6));
      if (without) v = V.addScaled(v, without, -V.dot(v, without));
      v = V.norm(v);
    }
    return v;
  };
  const across = most([0.9, 0.4, 0.17]), up = most(V.perpendicular(across), across);
  return { across, up };
}

/** The widest opening between directions: its middle and size. */
function widest(p, dirs) {
  if (!dirs.length) return { middle: 0, size: TAU };
  const list = dirs.map(turn).sort((a, b) => a - b);
  return list.map((d, i) => { const size = i + 1 < list.length ? list[i + 1] - d : list[0] + TAU - d; return { middle: d + size / 2, size }; })
    .reduce((a, b) => (b.size > a.size + 1e-6 ? b : a));
}

/** Does a double bond have its ends on the sides where the 3D shape has them? */
function keeps({ x, y, sx, sy, cis }, place) {
  const p = place(x), q = place(y);
  return (cross2(p, q, place(sx)) * cross2(p, q, place(sy)) > 0) === cis;
}

// ---- a whole molecule

/** Places for the drawn atoms of one molecule. */
function layPiece(mol, all, drawn, marks) {
  const d = perceive(mol);
  // the hydrogen of an atom whose other bonds are all in rings finds its place last
  const late = all.filter((a) => plainH(a) && d.atom[neighbours(a)[0].i].inRing), atoms = all.filter((a) => !late.includes(a));
  drawn = new Set(atoms);
  const near = new Map(atoms.map((a) => [a, neighbours(a).filter((x) => drawn.has(x))]));
  const places = new Map(), systems = ringSystems(mol).filter((s) => atoms.includes([...s][0]));
  const systemOf = new Map(systems.flatMap((s) => [...s].map((a) => [a, s])));
  const inRing = (b) => d.bond.get(b).ring > 0;

  /** How many atoms the longest way out through a from `from` has, and how many there are in all. */
  const reach = (a, from) => {
    const seen = new Set([from, a]);
    let edge = [a], long = 0;
    while (edge.length) { long++; edge = edge.flatMap((x) => near.get(x).filter((y) => !seen.has(y) && seen.add(y))); }
    return long * 1000 + seen.size;
  };

  const rings = new Map(systems.map((s) => [s, layRings(mol, s, marks, drawn)]));
  /** Puts a ring system down with atom a at p, so that the bond to a's place outside the ring points along `back`. */
  const putSystem = (a, p, back) => {
    const flat = rings.get(systemOf.get(a)), was = flat.get(a);
    const outside = near.get(a).filter((x) => !flat.has(x)).length, open = outward(a, flat);
    const angle = back - (open.middle - open.size / 2 + open.size / (outside + 1));
    for (const [x, q] of flat) { const t = turned(q, was, angle); places.set(x, [t[0] - was[0] + p[0], t[1] - was[1] + p[1]]); }
  };
  /** The opening at a ring atom where a substituent goes: outside the rings if there is room there. */
  const outward = (a, where) => {
    const p = where.get(a), dirs = near.get(a).filter((x) => where.has(x)).map((x) => turn(dirOf(p, where.get(x)))).sort((x, y) => x - y);
    const polygons = d.atom[a.i].rings.map((r) => d.rings[r].atoms.map((x) => where.get(x))).filter((q) => q.every(Boolean));
    return dirs.map((from, i) => { const size = i + 1 < dirs.length ? dirs[i + 1] - from : dirs[0] + TAU - from; return { middle: from + size / 2, size }; })
      .map((g) => ({ ...g, worth: g.size - (polygons.some((q) => inside(at(p, g.middle, 0.3), q)) ? 3 : 0) }))
      .reduce((x, y) => (y.worth > x.worth + 1e-6 ? y : x));
  };

  const queue = [];
  const put = (kid, from, angle) => {
    const p = at(places.get(from), angle);
    if (systemOf.has(kid)) { putSystem(kid, p, angle + Math.PI); queue.push(...systemOf.get(kid)); } else { places.set(kid, p); queue.push(kid); }
  };
  const straight = (a) => d.atom[a.i].shape === 'linear' || a.bonds.some((b) => b.order === 3);

  const start = [...systems].sort((s, t) => t.size - s.size)[0];
  if (start) { for (const [a, p] of rings.get(start)) places.set(a, p); queue.push(...start); } else {
    // the end of the longest chain, by going as far as one can twice
    let end = atoms[0];
    for (let k = 0; k < 2; k++) {
      const seen = new Set([end]);
      let edge = [end];
      while (edge.length) { end = edge[0]; edge = edge.flatMap((x) => near.get(x).filter((y) => !seen.has(y) && seen.add(y))); }
    }
    places.set(end, [0, 0]); queue.push(end);
  }
  for (let q = 0; q < queue.length; q++) {
    const a = queue[q], p = places.get(a), kids = near.get(a).filter((x) => !places.has(x));
    if (!kids.length) continue;
    const reaches = new Map(kids.map((x) => [x, reach(x, a)]));
    kids.sort((x, y) => reaches.get(y) - reaches.get(x));
    const before = near.get(a).filter((x) => places.has(x)), n = near.get(a).length;
    // a flat square keeps its cis and trans: the one across comes where the drawing has it
    const facing = across(a, before[0] || kids[0], near);
    if (facing && kids.includes(facing)) { kids.splice(kids.indexOf(facing), 1); kids.splice(before.length ? 0 : 1, 0, facing); }
    if (systemOf.has(a)) {
      const open = outward(a, places);
      kids.forEach((x, k) => put(x, a, open.middle - open.size / 2 + open.size * (k + 1) / (kids.length + 1)));
    } else if (!before.length) {
      kids.forEach((x, k) => put(x, a, (n === 4 ? [0, 2, 1, 3][k] * Math.PI / 2 : k * TAU / n) + (n === 4 ? 0 : STEP)));
    } else {
      const from = before[0], back = dirOf(p, places.get(from));
      if (n === 2) {
        // away from the atom before the one before: a zigzag
        const far = near.get(from).filter((x) => x !== a && places.has(x)), side = far.length ? Math.sign(cross2(places.get(from), p, places.get(far[0]))) || 1 : 1;
        put(kids[0], a, straight(a) ? back + Math.PI : back + side * TAU / 3);
      } else if (n === 3) {
        const far = near.get(from).filter((x) => x !== a && places.has(x)), side = far.length ? Math.sign(cross2(places.get(from), p, places.get(far[0]))) || 1 : 1;
        kids.forEach((x, k) => put(x, a, back + (k ? -1 : 1) * side * TAU / 3));
      } else if (n === 4) kids.forEach((x, k) => put(x, a, back + [2, 1, 3][k] * Math.PI / 2));
      else kids.forEach((x, k) => put(x, a, back + (k + 1) * TAU / n));
    }
  }

  // E and Z as the 3D shape has them, by flipping what is on one side of the bond
  const beyond = (a, from) => {                       // the atoms on a's side of a bond that is in no ring
    const seen = new Set([a, from]), out = [a];
    for (let i = 0; i < out.length; i++) for (const y of near.get(out[i])) if (!seen.has(y)) { seen.add(y); out.push(y); }
    return out;
  };
  const flipped = (list, a, b) => list.map((x) => mirrored(places.get(x), places.get(a), places.get(b)));
  for (const m of marks) if (near.has(m.x) && !inRing(m.bond) && !keeps(m, (a) => places.get(a))) { const list = beyond(m.y, other(m.bond, m.y)), to = flipped(list, m.x, m.y); list.forEach((x, k) => places.set(x, to[k])); }

  untangle(mol, atoms, near, places, { inRing, beyond, flipped, marks });
  for (const h of late) {
    const a = neighbours(h)[0], p = places.get(a), dirs = near.get(a).map((x) => turn(dirOf(p, places.get(x)))).sort((x, y) => x - y);
    const outside = outward(a, places).middle;
    const hidden = (end) => {
      let c = 0;
      for (const [x, q] of places) if (x !== a) c += 3 * Math.max(0, 0.75 - Math.sqrt(gap2(end, q)));
      for (const b of mol.bonds) if (b.a !== a && b.b !== a && places.has(b.a) && places.has(b.b)) { if (crosses(p, end, places.get(b.a), places.get(b.b))) c += 3; c += 4 * Math.max(0, 0.35 - fromLine(end, places.get(b.a), places.get(b.b))); }
      return c;
    };
    const spots = dirs.map((from, i) => { const to = i + 1 < dirs.length ? dirs[i + 1] : dirs[0] + TAU, end = at(p, (from + to) / 2, 0.7); return { end, cost: hidden(end) - (to - from) / 4 + (Math.abs((from + to) / 2 - outside) < 1e-6 ? 0 : 0.6) }; });
    places.set(h, spots.reduce((x, y) => (y.cost < x.cost - 1e-6 ? y : x)).end);
  }
  return level(mol, all, places);
}

/** How far p is from the nearest point between a and b. */
function fromLine(p, a, b) {
  const x = b[0] - a[0], y = b[1] - a[1], t = Math.max(0, Math.min(1, ((p[0] - a[0]) * x + (p[1] - a[1]) * y) / (x * x + y * y || 1)));
  return Math.hypot(a[0] + t * x - p[0], a[1] + t * y - p[1]);
}

/** The neighbour across from x at an atom whose four neighbours make a flat square around it, as in cisplatin. */
function across(a, x, near) {
  const list = near.get(a);
  if (list.length !== 4 || a.bonds.length !== 4) return null;
  const facing = (p) => list.find((q) => q !== p && V.angle(p.p, a.p, q.p) > 2.6);
  return list.every(facing) ? facing(x) : null;
}

/** Moves branches until nothing lies on anything else, as far as that can be had. */
function untangle(mol, atoms, near, places, { inRing, beyond, flipped, marks }) {
  const fixed = new Set(marks.flatMap((m) => [m.x, m.y])), rows = new Set(marks.flatMap((m) => m.row));
  const bonds = mol.bonds.filter((b) => places.has(b.a) && places.has(b.b)), bonded = new Set(bonds.flatMap((b) => [`${b.a.i},${b.b.i}`, `${b.b.i},${b.a.i}`]));
  const wide = (a) => a.el !== 6;
  const clash = (a, p, b, q) => {
    const dd = gap2(p, q);
    if (dd > 4) return 0;
    let c = dd < 0.81 && !bonded.has(`${a.i},${b.i}`) ? 1 + 6 * (0.9 - Math.sqrt(dd)) : 0;
    if (wide(a) && wide(b) && Math.abs(p[1] - q[1]) < 0.45 && Math.abs(p[0] - q[0]) < 1.1 && !bonded.has(`${a.i},${b.i}`)) c += 0.4;
    return c + 0.01 / (0.1 + dd);
  };
  let left = 1.5e7;                                  // comparisons: a very large molecule is drawn as it is by then
  /** What is wrong between the atoms of `moved` (at `to`) and the others. */
  const cost = (moved, to) => {
    left -= 4 * moved.length * atoms.length;
    const now = new Map(moved.map((a, i) => [a, to[i]])), where = (a) => now.get(a) || places.get(a);
    let c = 0;
    for (const b of atoms) if (!now.has(b)) { const q = places.get(b); for (let i = 0; i < moved.length; i++) c += clash(moved[i], to[i], b, q); }
    const mine = [], theirs = [];
    for (const b of bonds) (now.has(b.a) || now.has(b.b) ? mine : theirs).push(b);
    for (const b of mine) {
      const p = where(b.a), q = where(b.b);
      for (const o of theirs) {
        const r = places.get(o.a), s = places.get(o.b);
        if (Math.abs(p[0] + q[0] - r[0] - s[0]) > 4 || Math.abs(p[1] + q[1] - r[1] - s[1]) > 4) continue;
        if (b.a !== o.a && b.a !== o.b && b.b !== o.a && b.b !== o.b && crosses(p, q, r, s)) c += 4;
      }
    }
    // an atom on a bond that is not its own
    const on = (x, p, q) => { const l = gap2(p, q), t = ((x[0] - p[0]) * (q[0] - p[0]) + (x[1] - p[1]) * (q[1] - p[1])) / l; return t > 0.05 && t < 0.95 && gap2(x, [p[0] + t * (q[0] - p[0]), p[1] + t * (q[1] - p[1])]) < 0.09; };
    for (const b of theirs) moved.forEach((a, i) => { if (a !== b.a && a !== b.b && on(to[i], places.get(b.a), places.get(b.b))) c += 2; });
    for (const b of mine) for (const a of atoms) if (!now.has(a) && a !== b.a && a !== b.b && on(places.get(a), where(b.a), where(b.b))) c += 2;
    return c;
  };
  const arms = bonds.filter((b) => !inRing(b) && near.get(b.a).length > 1 && near.get(b.b).length > 1).map((b) => {
    const p = beyond(b.a, b.b), q = beyond(b.b, b.a);
    return p.length < q.length ? { a: b.b, b: b.a, list: p } : { a: b.a, b: b.b, list: q };
  }).concat(bonds.filter((b) => !inRing(b) && (near.get(b.a).length === 1) !== (near.get(b.b).length === 1)).map((b) => (near.get(b.a).length === 1 ? { a: b.b, b: b.a, list: [b.a], end: true } : { a: b.a, b: b.b, list: [b.b], end: true })));
  const now = (arm) => cost(arm.list, arm.list.map((x) => places.get(x)));
  const set = (arm, to) => arm.list.forEach((x, k) => places.set(x, to[k]));
  const sweep = (moves, least) => {
    for (let round = 0, better = true; better && round < 8; round++) {
      better = false;
      for (const arm of arms) {
        if (left < 0) return;
        let was = now(arm);
        if (was < least) continue;
        for (const to of moves(arm)) {
          const c = cost(arm.list, to.places) + to.price;
          if (c < was - 0.02) { set(arm, to.places); was = c - to.price; better = true; }
        }
      }
    }
  };
  const locked = (arm) => arm.end || rows.has(mol.bondBetween(arm.a, arm.b));
  const flip = (arm) => (locked(arm) ? [] : [{ places: flipped(arm.list, arm.a, arm.b), price: 0 }]);
  sweep(flip, 0);
  // two branches of one atom trade places, or a branch is turned out of the way
  const swap = (arm) => {
    if (fixed.has(arm.a) || near.get(arm.a).length < 3 || across(arm.a, arm.b, near)) return [];
    const p = places.get(arm.a), mine = dirOf(p, places.get(arm.b));
    return arms.filter((o) => o !== arm && o.a === arm.a).map((o) => {
      const angle = dirOf(p, places.get(o.b)) - mine;
      return { other: o, to: arm.list.map((x) => turned(places.get(x), p, angle)), back: o.list.map((x) => turned(places.get(x), p, -angle)) };
    });
  };
  for (const arm of arms) {
    for (let k = 0; k < 4 && left > 0 && now(arm) > 1; k++) {
      const was = now(arm), done = swap(arm).some(({ other: o, to, back }) => {
        if (left < 0) return false;
        const olds = [arm, o].map((x) => x.list.map((y) => places.get(y))), sum = was + now(o);
        set(arm, to); set(o, back);
        if (now(arm) + now(o) < sum - 0.5) return true;
        set(arm, olds[0]); set(o, olds[1]);
        return false;
      });
      if (!done) break;
      sweep(flip, 0);
    }
  }
  sweep((arm) => [...flip(arm), ...[1, -1, 2, -2].flatMap((k) => {
    const p = places.get(arm.a), to = arm.list.map((x) => turned(places.get(x), p, k * STEP / 2));
    const tight = near.get(arm.a).some((x) => x !== arm.b && gap2(to[arm.list.indexOf(arm.b)], places.get(x)) < 0.7);
    const now = new Map(arm.list.map((x, i) => [x, to[i]])), lost = marks.some((m) => (m.x === arm.a || m.y === arm.a) && !keeps(m, (x) => now.get(x) || places.get(x)));
    return tight || lost ? [] : [{ places: to, price: 0.3 * Math.abs(k) }, ...(locked(arm) ? [] : [{ places: to.map((x) => mirrored(x, p, to[arm.list.indexOf(arm.b)])), price: 0.3 * Math.abs(k) }])];
  })], 0.9);
}

/** Turns the drawing as one draws: bonds upright or at 30 degrees, and wider than it is high. */
function level(mol, atoms, places) {
  const bonds = mol.bonds.filter((b) => places.has(b.a) && atoms.includes(b.a) && places.has(b.b)), pts = atoms.map((a) => places.get(a));
  const first = bonds.length ? dirOf(places.get(bonds[0].a), places.get(bonds[0].b)) : 0;
  const line = bonds.every((b) => Math.abs(Math.sin(dirOf(places.get(b.a), places.get(b.b)) - first)) < 1e-3);
  const bias = [0.4, 0, 1, 0, 1, 0];                  // for bonds at 0, 30, 60, 90, 120 and 150 degrees
  // C=O points up where it can
  const oxo = bonds.filter((b) => b.order === 2 && (b.a.el === 6) !== (b.b.el === 6)).map((b) => (b.a.el === 6 ? [b.a, b.b] : [b.b, b.a])).filter(([, x]) => x.bonds.length === 1).map((b) => b.map((a) => places.get(a)));
  let best = null;
  for (let k = 0; k < 12; k++) {
    const angle = line ? -first : k * STEP, all = pts.map((p) => turned(p, [0, 0], angle));
    let slant = 0;
    for (const b of bonds) {
      const t = ((dirOf(places.get(b.a), places.get(b.b)) + angle) / STEP % 6 + 6) % 6, i = Math.floor(t);
      slant += bias[i % 6] * (1 - t + i) + bias[(i + 1) % 6] * (t - i);
    }
    const w = spread(all, 0) + 1, h = spread(all, 1) + 1, rise = oxo.reduce((s, [p, q]) => s + Math.sin(dirOf(p, q) + angle), 0) / (oxo.length || 1);
    const cost = 0.6 * slant / (bonds.length || 1) + Math.max(0, h / w - 0.9) + 0.6 * h / (w + h) - 0.15 * rise;
    if (!best || cost < best.cost - 1e-6) best = { cost, all };
  }
  return new Map(atoms.map((a, i) => [a, best.all[i]]));
}
const spread = (list, k) => Math.max(...list.map((p) => p[k])) - Math.min(...list.map((p) => p[k]));

/** The molecule flat: { places: Map atom → [x, y], bonds: the bonds between them, wedges: Map bond → { from, up }, hs: Map atom → how many
 *  hydrogens are written with it, notes: Map bond → 'E' or 'Z' where the drawing cannot show it }. */
export function depict(mol) {
  const d = perceive(mol), centres = centresOf(mol), labels = stereoLabels(mol);
  // a hydrogen is drawn only where the hand or the E and Z would be lost without it
  const kept = new Set(mol.atoms.filter((a) => !plainH(a)));
  const hOf = (a) => neighbours(a).filter(plainH);
  for (const a of centres) if (hOf(a).length === 1 && (a.bonds.length < 4 || a.bonds.every((b) => plainH(other(b, a)) || d.bond.get(b).ring))) kept.add(hOf(a)[0]);
  for (const { bond } of stereoParts(mol).bonds) for (const [x, y] of [[bond.a, bond.b], [bond.b, bond.a]]) if (neighbours(x).every((n) => n === y || plainH(n))) kept.add(hOf(x)[0]);
  if (kept.size > MOST) throw new Error(`Too large for a 2D formula: it has ${kept.size} atoms to draw, and ${MOST} is the most`);

  const marks = [], inRow = (a) => a.bonds.length === 2 && a.bonds.every((b) => b.order === 2);
  for (const first of mol.bonds) {
    if (first.order !== 2 || (d.bond.get(first).ring && d.bond.get(first).ring < 8) || (inRow(first.a) && inRow(first.b))) continue;
    // an odd number of double bonds in a row is flat with a cis and a trans, as one is
    const x = inRow(first.a) ? first.b : first.a;
    let bond = first, y = other(first, x), doubles = 1;
    const row = [first];
    while (inRow(y)) { bond = y.bonds.find((b) => b !== bond); y = other(bond, y); row.push(bond); doubles++; if (y === x) break; }
    if (doubles % 2 === 0 || (doubles > 1 && x.i > y.i)) continue;
    const side = (a, along) => (a.bonds.filter((b) => b.order > 1).length === 1 && a.bonds.length <= 3 ? a.bonds.filter((b) => b !== along && kept.has(other(b, a))).sort((p, q) => !!d.bond.get(q).ring - !!d.bond.get(p).ring).map((b) => other(b, a))[0] : null);      // in a ring the way round it
    const sx = side(x, first), sy = side(y, bond);
    if (sx && sy) marks.push({ bond, row, x, y, sx, sy, cis: Math.abs(V.dihedral(sx.p, x.p, y.p, sy.p)) < Math.PI / 2 });
  }

  const pieces = mol.pieces().map((p) => p.filter((a) => kept.has(a))).map((p) => layPiece(mol, p, kept, marks));
  // several molecules stand in rows
  const box = (m) => { const all = [...m.values()]; return { m, w: spread(all, 0) + 2.2, h: spread(all, 1) + 1.6, x: Math.min(...all.map((p) => p[0])), y: Math.min(...all.map((p) => p[1])) }; };
  const boxes = pieces.map(box).sort((p, q) => q.h - p.h), across = Math.max(...boxes.map((b) => b.w), Math.sqrt(1.8 * boxes.reduce((s, b) => s + b.w * b.h, 0)) + 0.5, 0);
  const places = new Map();
  let x = 0, y = 0, high = 0;
  for (const b of boxes) {
    if (x && x + b.w > across + 1e-6) { x = 0; y -= high; high = 0; }
    if (!x) high = b.h;
    for (const [a, p] of b.m) places.set(a, [x + p[0] - b.x, y - high / 2 + p[1] - b.y - (b.h - 1.6) / 2]);
    x += b.w;
  }
  const bonds = mol.bonds.filter((b) => places.has(b.a) && places.has(b.b));
  const hs = new Map([...places.keys()].map((a) => [a, hOf(a).filter((h) => !places.has(h)).length]));
  const notes = new Map(marks.filter((m) => labels.has(m.bond) && !keeps(m, (a) => places.get(a))).map((m) => [m.bond, labels.get(m.bond)]));
  return { places, bonds, hs, notes, wedges: wedge(mol, centres, places) };
}

/** Chooses for each centre the bond that shows its hand, and whether it comes forward or goes back. */
function wedge(mol, centres, places) {
  const d = perceive(mol), out = new Map(), number = (a) => neighbours(a).filter((x) => places.has(x)).length;
  const choices = (a) => a.bonds.filter((b) => places.has(other(b, a)) && b.order === 1 && !out.has(b)).map((b) => {
    const x = other(b, a), rest = neighbours(a).filter((y) => y !== x && places.has(y)).map((y) => dirOf(places.get(a), places.get(y)));
    // from between two bonds of three that lie to one side it could be read either way
    const w = rest.length === 2 && widest(places.get(a), rest), between = w && Math.abs(turn(dirOf(places.get(a), places.get(x)) - w.middle + Math.PI) - Math.PI) > w.size / 2;
    return { b, price: (between ? 50 : 0) + (x.el === 1 ? -5 : 0) + (d.bond.get(b).ring ? 20 : 0) + (centres.has(x) ? 10 : 0) + (number(x) - 1) * 2 + (x.el === 6 ? 1 : 0) };
  }).sort((p, q) => p.price - q.price);
  const left = new Set(centres);
  while (left.size) {
    // the one with the fewest good choices first
    const a = [...left].map((c) => ({ c, good: choices(c).filter((x) => x.price < 10).length })).reduce((p, q) => (q.good < p.good ? q : p)).c;
    left.delete(a);
    const best = choices(a)[0];
    if (!best) continue;
    const list = neighbours(a).filter((x) => places.has(x)), o = places.get(a), x = other(best.b, a);
    if (list.length < 3) continue;
    const flat = list.map((y) => { const t = dirOf(o, places.get(y)); return [Math.cos(t), Math.sin(t), y === x ? 1 : 0]; });
    const [p, q, r] = list.length === 4 ? flat.slice(0, 3).map((v) => V.sub(v, flat[3])) : flat;
    out.set(best.b, { from: a, up: V.dot(V.cross(p, q), r) * hand3(a, list) > 0 });
  }
  return out;
}

// ---- drawing it

const SCALE = 40, FONT = 16, SMALL = 11.5, LINE = 1.9, GAP = 6.2;      // pixels for a bond, letters, figures, a stroke, and between the strokes of a double bond
/** Colours of the letters: on white paper, and as the page's own variables, which follow light and dark. */
export const HUES = { 7: 'n', 8: 'o', 9: 'hal', 17: 'hal', 35: 'br', 53: 'i', 15: 'p', 16: 's' };
export const PAPER = { line: '#111111', n: '#2447c4', o: '#c4161c', hal: '#1a7f2e', br: '#9a3b12', i: '#7a1fa2', p: '#b35400', s: '#7a6000' };
export const PAGE = Object.fromEntries(Object.keys(PAPER).map((k) => [k, k === 'line' ? 'var(--ink)' : `var(--atom-${k})`]));

const WIDTHS = { i: 0.23, l: 0.23, r: 0.34, t: 0.28, f: 0.28, I: 0.28, m: 0.84, M: 0.84, W: 0.95, C: 0.73, H: 0.73, N: 0.73, O: 0.78, S: 0.67, F: 0.61, P: 0.67, B: 0.67, '•': 0.35, '+': 0.59, '−': 0.59 };
export const widthOf = (text, size) => [...text].reduce((s, c) => s + (WIDTHS[c] || 0.57), 0) * size;
export const n1 = (x) => String(+x.toFixed(1));
export const esc = (s) => String(s).replace(/[&<>"]/g, (c) => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' }[c]))
  .replace(/[^\t\n\r\x20-\ud7ff\ue000-\ufffd\u{10000}-\u{10ffff}]/gu, '');      // what XML cannot hold

/** The skeletal formula as the text of an SVG file, on white. `page`: for Vesper's own page instead, in its colours and with no ground. */
export function skeletalSvg(mol, { title = '', page = false } = {}) {
  if (!mol.atoms.length) throw new Error('There is nothing to draw');
  const { places, bonds, hs, notes, wedges } = depict(mol), d = perceive(mol), hue = page ? PAGE : PAPER;
  const pt = new Map([...places].map(([a, p]) => [a, [p[0] * SCALE, -p[1] * SCALE]]));
  const near = (a) => neighbours(a).filter((x) => places.has(x));
  const alone = new Set(mol.pieces().map((p) => p.filter((a) => places.has(a))).filter((p) => p.length <= 2).flat());      // ethane is CH3–CH3, not a bare line

  // ---- the letters: which atoms have them, and the room they take
  const labels = new Map(), boxes = [];
  for (const a of places.keys()) {
    const info = d.atom[a.i], chain = near(a).length === 2 && a.bonds.filter((b) => b.order === 2).length === 2;
    if (a.el === 6 && !a.q && !alone.has(a) && !info.radical && !chain && hs.get(a) + near(a).filter((x) => x.el === 1).length === wantedHydrogens(a)) continue;
    labels.set(a, letters(a, hs.get(a), near(a).map((x) => dirOf(pt.get(a), pt.get(x))), info.radical));
  }
  const parts = { bonds: [], text: [] };
  for (const [a, l] of labels) {
    const [x, y] = pt.get(a), colour = hue[HUES[a.el]] || hue.line;
    l.boxes = l.boxes.map((b) => [x + b[0], y + b[1], x + b[2], y + b[3]]);
    boxes.push(...l.boxes);
    for (const t of l.runs) parts.text.push(`<text x="${n1(x + t.x)}" y="${n1(y + t.y)}"${t.end ? ' text-anchor="end"' : ''}${colour === hue.line ? '' : ` fill="${colour}"`}>${t.html}</text>`);
  }

  // ---- the bonds, which stop before the letters
  const clear = (a, to) => {                          // how far from a, along the way to `to`, its letters reach
    const l = labels.get(a), p = pt.get(a), dx = to[0] - p[0], dy = to[1] - p[1], long = Math.hypot(dx, dy) || 1;
    if (!l) return 0;
    let out = 0;
    for (const b of l.boxes) {
      let t0 = 0, t1 = Infinity;
      for (const [o, v, lo, hi] of [[p[0], dx / long, b[0] - 1.5, b[2] + 1.5], [p[1], dy / long, b[1] - 1.5, b[3] + 1.5]]) {
        if (Math.abs(v) < 1e-9) { if (o < lo || o > hi) t1 = -1; continue; }
        const s = (lo - o) / v, t = (hi - o) / v;
        t0 = Math.max(t0, Math.min(s, t)); t1 = Math.min(t1, Math.max(s, t));
      }
      if (t1 > t0 && t0 < long * 0.6) out = Math.max(out, t1);
    }
    return Math.min(out, long * 0.42);
  };
  const line = (p, q) => parts.bonds.push(`<path d="M${n1(p[0])} ${n1(p[1])}L${n1(q[0])} ${n1(q[1])}"/>`);
  for (const b of bonds) {
    const P = pt.get(b.a), Q = pt.get(b.b), long = Math.hypot(Q[0] - P[0], Q[1] - P[1]) || 1, u = [(Q[0] - P[0]) / long, (Q[1] - P[1]) / long], v = [-u[1], u[0]];
    const from = clear(b.a, Q), to = long - clear(b.b, P), spot = (t, s) => [P[0] + u[0] * t + v[0] * s, P[1] + u[1] * t + v[1] * s];
    const w = wedges.get(b);
    if (w) {
      const [s, e, sign] = w.from === b.a ? [from, to, 1] : [to, from, -1], half = 4.2;
      if (w.up) parts.bonds.push(`<path class="wedge" d="M${[spot(s, 0), spot(e, half), spot(e, -half)].map((p) => p.map(n1).join(' ')).join('L')}Z" fill="${hue.line}" stroke-width="0.6"/>`);
      else {
        const n = Math.max(4, Math.round(Math.abs(e - s) / 4.6));
        let path = '';
        for (let k = 0; k <= n; k++) { const t = s + sign * Math.abs(e - s) * k / n, h = 0.7 + (half - 0.7) * k / n; path += `M${spot(t, h).map(n1).join(' ')}L${spot(t, -h).map(n1).join(' ')}`; }
        parts.bonds.push(`<path class="hash" d="${path}" stroke-width="1.5"/>`);
      }
      continue;
    }
    if (b.order === 1) line(spot(from, 0), spot(to, 0));
    else if (b.order === 3) for (const s of [0, GAP * 0.85, -GAP * 0.85]) line(spot(from, s), spot(to, s));
    else {
      const side = innerSide(d, b, near, pt, labels, v);
      if (!side) for (const s of [GAP / 2, -GAP / 2]) line(spot(from, s), spot(to, s));
      else {
        line(spot(from, 0), spot(to, 0));
        line(spot(Math.max(from, near(b.a).length > 1 && !labels.has(b.a) ? 5 : 0), side * GAP), spot(Math.min(to, long - (near(b.b).length > 1 && !labels.has(b.b) ? 5 : 0)), side * GAP));
      }
    }
    if (notes.has(b)) {
      const [x, y] = spot(long / 2, -14 * (innerSide(d, b, near, pt, labels, v) || 1));
      parts.text.push(`<text x="${n1(x)}" y="${n1(y + 4)}" text-anchor="middle" font-size="${SMALL}">(${notes.get(b)})</text>`);
      boxes.push([x - 12, y - 8, x + 12, y + 8]);
    }
  }

  const xs = [...pt.values()].map((p) => p[0]), ys = [...pt.values()].map((p) => p[1]), pad = 10;
  const x0 = Math.min(...xs, ...boxes.map((b) => b[0])) - pad, y0 = Math.min(...ys, ...boxes.map((b) => b[1])) - pad;
  const w = Math.max(...xs, ...boxes.map((b) => b[2])) + pad - x0, h = Math.max(...ys, ...boxes.map((b) => b[3])) + pad - y0;
  const name = `${title ? `${title}: ` : ''}skeletal formula`;
  return `<svg xmlns="http://www.w3.org/2000/svg" width="${n1(w)}" height="${n1(h)}" viewBox="${n1(x0)} ${n1(y0)} ${n1(w)} ${n1(h)}" role="img"${page ? ` aria-label="${esc(name)}"` : ''}>${page ? '' : `
<title>${esc(name)}</title>
<rect x="${n1(x0)}" y="${n1(y0)}" width="${n1(w)}" height="${n1(h)}" fill="#ffffff"/>`}
<g fill="none" stroke="${hue.line}" stroke-width="${LINE}" stroke-linecap="round" stroke-linejoin="round">
${parts.bonds.join('\n')}
</g>
<g fill="${hue.line}" font-family="Arial, Helvetica, sans-serif" font-size="${FONT}">
${parts.text.join('\n')}
</g>
</svg>
`;
}

/** Which side of a double bond its second stroke goes on (1 or -1, along v): into the ring, else to where more hangs. 0: one on each side. */
function innerSide(d, b, near, pt, labels, v) {
  const P = pt.get(b.a), Q = pt.get(b.b), mid = [(P[0] + Q[0]) / 2, (P[1] + Q[1]) / 2], of = (p) => Math.sign((p[0] - mid[0]) * v[0] + (p[1] - mid[1]) * v[1]);
  const rings = d.rings.filter((r) => r.atoms.includes(b.a) && r.atoms.includes(b.b));
  if (rings.length) {
    const doubles = (r) => r.atoms.reduce((s, a, k) => s + (a.bonds.some((x) => x.order === 2 && other(x, a) === r.atoms[(k + 1) % r.atoms.length]) ? 1 : 0), 0);
    const ring = rings.reduce((r, s) => ((s.aromatic - r.aromatic || doubles(s) - doubles(r) || r.atoms.length - s.atoms.length) > 0 ? s : r));
    const n = ring.atoms.length, c = ring.atoms.reduce((s, a) => [s[0] + pt.get(a)[0] / n, s[1] + pt.get(a)[1] / n], [0, 0]);
    return of(c) || 1;
  }
  const beside = [b.a, b.b].map((a) => near(a).filter((x) => x !== b.a && x !== b.b));
  if (beside.some((l) => !l.length) || beside.every((l) => l.length > 1)) return 0;
  return Math.sign(beside.flat().reduce((s, x) => s + of(pt.get(x)), 0)) || 1;
}

/** The letters of one atom, with its place as origin: { runs: [{ x, y, html, end }], boxes: [[x0, y0, x1, y1]…] }. `dirs`: where its bonds go, y downwards. */
function letters(a, h, dirs, radical) {
  const sym = EL[a.el].sym, half = widthOf(sym, FONT) / 2, top = -0.36 * FONT, base = 0.36 * FONT, runs = [], boxes = [[-half, top, half, base]];
  const small = (text, dy) => `<tspan font-size="${SMALL}" dy="${dy}">${text}</tspan>`;
  const charge = a.q ? `${Math.abs(a.q) > 1 ? Math.abs(a.q) : ''}${a.q > 0 ? '+' : '−'}` : '', marks = (radical ? '•' : '') + charge;
  const free = (angle) => Math.min(Math.PI, ...dirs.map((t) => Math.abs(turn(t - angle + Math.PI) - Math.PI)));
  const hWide = h ? widthOf('H', FONT) + (h > 1 ? widthOf(String(h), SMALL) : 0) : 0, hText = `H${h > 1 ? small(h, 4) : ''}`;
  // the hydrogens go to the right, to the left, or over or under, where no bond is in the way
  let side = '';
  if (h) {
    const [right, left, down, up] = [0, Math.PI, Math.PI / 2, -Math.PI / 2].map(free), wide = Math.PI / 3 + 0.01;
    if (!dirs.length) side = a.q >= 0 && (a.el === 8 || a.el === 16 || [9, 17, 35, 53].includes(a.el)) ? 'left' : 'right';
    else if (right >= wide && right >= left - 0.1) side = 'right';
    else if (left >= wide) side = 'left';
    else if (Math.max(up, down) > 0.9) side = up > down + 0.01 ? 'up' : 'down';
    else side = right >= left ? 'right' : 'left';
  }
  let html = sym, right = half;
  if (side === 'right') { html += hText; right += hWide; boxes.push([half, top, half + hWide, h > 1 ? base + 5 : base]); }
  if (side === 'left') { runs.push({ x: -half, y: base, html: hText, end: true }); boxes.push([-half - hWide, top, -half, h > 1 ? base + 5 : base]); }
  if (side === 'up' || side === 'down') {
    const y = side === 'up' ? -0.92 * FONT - (h > 1 ? 3 : 0) : 0.92 * FONT;
    runs.push({ x: -widthOf('H', FONT) / 2, y: base + y, html: hText });
    boxes.push([-widthOf('H', FONT) / 2, top + y, -widthOf('H', FONT) / 2 + hWide, base + y + (h > 1 ? 5 : 0)]);
  }
  if (marks) {
    const wide = widthOf(marks, SMALL), beside = side === 'left' || side === 'right';
    // at the upper right, unless a bond goes there and there is more room elsewhere
    const spots = beside ? [-Math.PI / 4] : [-1, -3, -2, 1, 3, 2, 0, 4].map((k) => k * Math.PI / 4);
    const angle = spots.find((t) => free(t) > 0.8) ?? spots.reduce((p, q) => (free(q) > free(p) + 0.1 ? q : p));
    if (beside || (angle === spots[0] && half > 4)) {
      html += small(marks, side === 'right' && h > 1 ? -12.5 : -8.5);
      boxes.push([right, top - 5, right + wide, top + 4]);
    } else {
      const upright = Math.abs(Math.cos(angle)) < 0.1, left = Math.cos(angle) < 0, y = top + 3 + (Math.sin(angle) + 0.7) * 8, half = Math.max(5, widthOf(sym, FONT) / 2);
      if (upright) {
        const under = angle > 0 ? base + 9 : top - 1;
        runs.push({ x: -wide / 2, y: under, html: `<tspan font-size="${SMALL}">${marks}</tspan>` });
        boxes.push([-wide / 2, under - 8, wide / 2, under]);
      } else runs.push({ x: left ? -half - 0.5 : half + 0.5, y, html: `<tspan font-size="${SMALL}">${marks}</tspan>`, end: left });
      if (!upright) boxes.push(left ? [-half - 1 - wide, y - 8, -half, y] : [half, y - 8, half + 1 + wide, y]);
    }
  }
  runs.push({ x: -half, y: base, html });
  return { runs, boxes };
}
