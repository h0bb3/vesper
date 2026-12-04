// Where the lone pairs of an atom point, for drawing them.
import { perceive } from './chem.js';
import { neighbours } from './molecule.js';
import { spread, W_PAIR, W_DOUBLE } from './forcefield.js';
import * as V from './vec.js';

/** [{ dir, kind }] for one atom. kind: 'pair' (a lone pair), 'p' (a pair shared with a neighbouring pi
 *  bond: it sits in a p orbital, on both sides of the atom's plane), 'single' (an unpaired electron). */
export function lonePairs(mol, atom) {
  const info = perceive(mol).atom[atom.i];
  if (!info.known || (!info.lp && !info.radical)) return [];
  const around = neighbours(atom), fixed = around.map((n) => V.norm(V.sub(n.p, atom.p)));
  const out = [];
  if (info.conj) {
    let normal;
    if (fixed.length >= 3) normal = V.cross(V.sub(fixed[1], fixed[0]), V.sub(fixed[2], fixed[0]));
    else if (fixed.length === 2) normal = V.cross(fixed[0], fixed[1]);
    else normal = V.perpendicular(fixed[0] || [0, 0, 1]);
    out.push({ dir: V.norm(normal), kind: 'p' });
  }
  const pairs = info.lpShape, count = pairs + info.radical;
  if (!count) return out;
  const weights = atom.bonds.map((b) => (b.order > 1 ? W_DOUBLE : 1));
  let dirs = spread(fixed, weights, [...Array(pairs).fill(W_PAIR), ...Array(info.radical).fill(1)]);
  // With one neighbour the pairs could sit anywhere around the bond: put them in the plane of a double
  // bond's other atoms (the oxygen of C=O), or staggered against the neighbour's other bonds (a halogen).
  if (around.length === 1 && count > 1 && info.sn <= 4) {
    const x = around[0], y = neighbours(x).find((n) => n !== atom);
    if (y) {
      const want = info.sn === 3 ? 0 : Math.PI / 3, axis = fixed[0];
      const now = V.dihedral(V.add(atom.p, dirs[0]), atom.p, x.p, y.p);
      for (const turn of [want - now, now - want]) {
        const tried = dirs.map((d) => V.rotate(d, axis, turn));
        const got = V.dihedral(V.add(atom.p, tried[0]), atom.p, x.p, y.p);
        if (Math.abs(Math.atan2(Math.sin(got - want), Math.cos(got - want))) < 0.02) { dirs = tried; break; }
      }
    }
  }
  dirs.forEach((dir, k) => out.push({ dir, kind: k < pairs ? 'pair' : 'single' }));
  return out;
}
