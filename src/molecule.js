// The model: atoms with positions in angstrom, and the bonds between them. Hydrogens are atoms like any
// other. Everything else (lone pairs, shapes, energies) is worked out from this.

export class Molecule {
  constructor() {
    this.atoms = [];     // { i, el, p: [x, y, z], q, bonds: [] }   el: atomic number, q: formal charge
    this.bonds = [];     // { a, b, order }                         a, b: atoms; order 1, 2 or 3
    this.version = 0;    // goes up with every change of what is bonded to what: derived data is cached per version
  }

  touch() {
    this.version++;
    this._derived = null;
  }

  addAtom(el, p, q = 0) {
    const atom = { i: this.atoms.length, el, p: [p[0], p[1], p[2]], q, bonds: [] };
    this.atoms.push(atom);
    this.touch();
    return atom;
  }

  removeAtom(atom) {
    for (const b of [...atom.bonds]) this.removeBond(b);
    this.atoms.splice(this.atoms.indexOf(atom), 1);
    this.atoms.forEach((a, i) => { a.i = i; });
    this.touch();
  }

  addBond(a, b, order = 1) {
    const bond = { a, b, order };
    a.bonds.push(bond);
    b.bonds.push(bond);
    this.bonds.push(bond);
    this.touch();
    return bond;
  }

  removeBond(bond) {
    bond.a.bonds.splice(bond.a.bonds.indexOf(bond), 1);
    bond.b.bonds.splice(bond.b.bonds.indexOf(bond), 1);
    this.bonds.splice(this.bonds.indexOf(bond), 1);
    this.touch();
  }

  bondBetween(a, b) {
    return a.bonds.find((x) => x.a === b || x.b === b) || null;
  }

  /** Plain data: what is saved, shared and kept for undo. */
  toJSON() {
    return {
      a: this.atoms.map((t) => [t.el, +t.p[0].toFixed(4), +t.p[1].toFixed(4), +t.p[2].toFixed(4), t.q]),
      b: this.bonds.map((t) => [t.a.i, t.b.i, t.order]),
    };
  }

  static fromJSON(data) {
    const m = new Molecule();
    for (const [el, x, y, z, q] of data.a) m.addAtom(el, [x, y, z], q || 0);
    for (const [i, j, order] of data.b) m.addBond(m.atoms[i], m.atoms[j], order);
    return m;
  }

  clone() {
    return Molecule.fromJSON(this.toJSON());
  }

  /** Makes this molecule the same as another, keeping the object. */
  assign(other) {
    const copy = other.clone();
    this.atoms = copy.atoms;
    this.bonds = copy.bonds;
    this.touch();
  }

  centroid() {
    const c = [0, 0, 0];
    for (const a of this.atoms) { c[0] += a.p[0]; c[1] += a.p[1]; c[2] += a.p[2]; }
    const n = this.atoms.length || 1;
    return [c[0] / n, c[1] / n, c[2] / n];
  }

  /** The atoms of each separate piece. */
  pieces() {
    const seen = new Set(), out = [];
    for (const start of this.atoms) {
      if (seen.has(start)) continue;
      const piece = [], todo = [start];
      seen.add(start);
      while (todo.length) {
        const a = todo.pop();
        piece.push(a);
        for (const n of neighbours(a)) if (!seen.has(n)) { seen.add(n); todo.push(n); }
      }
      out.push(piece);
    }
    return out;
  }
}

export const other = (bond, atom) => (bond.a === atom ? bond.b : bond.a);
export const neighbours = (atom) => atom.bonds.map((b) => other(b, atom));
export const hydrogens = (atom) => neighbours(atom).filter((n) => n.el === 1);
export const heavyNeighbours = (atom) => neighbours(atom).filter((n) => n.el !== 1);
