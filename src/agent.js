// The commands an AI agent gives. They are done one at a time, with the same functions the buttons use, and answered
// when the molecule has come to rest. What each one takes is written in agent-tools.json. They come over the relay
// (bridge.js), or from the MCP server on this computer (tools/mcp_server.py).
import { Molecule, neighbours, other } from './molecule.js';
import { perceive, formulaText, functionalGroups, hBondCounts, hydrogenBonds, molarMass, polarity, polarityWords } from './chem.js';
import { ForceField, KJ } from './forcefield.js';
import * as build from './builder.js';
import { EL } from './periodic.js';
import { siteWords, stereoDetails, stereoLabels, stereoSites, stereoSvg } from './stereo.js';
import { chairWords, kindNote, ringConformations, ringSvg } from './rings.js';
import { records, writeMol, writeXyz, toSmiles, unpack } from './formats.js';
import { skeletalSvg } from './skeletal.js';
import { newman, newmanSvg } from './newman.js';
import { irBands, irMissing, irNone, irSvg } from './ir.js';
import { nmrMissing, nmrNone, nmrSignals, nmrSvg, NUCLEI } from './nmr.js';
import { strengthText, uvNone, uvNotes, uvSvg, uvVis } from './uvvis.js';
import { massSpectrum, msNone, msNotes, msSvg, nitrogenRule } from './ms.js';
import { drugNone, drugNotes, drugProfile, drugSvg } from './druglike.js';
import { acidSites, acidNone, formAt, formNow, formText, isoelectric, LOW, HIGH } from './acidbase.js';
import { textStl } from './stl.js';
import { symmetry, symmetryWords } from './symmetry.js';
import * as V from './vec.js';

const DEG = 180 / Math.PI;
const round = (x, places) => +x.toFixed(places);

/** Gives run(name, args, mayStart), which does a command and resolves to { result } or { error }. When its turn comes it
 *  asks `mayStart`, if there is one: a command nobody waits for any more is left undone, and resolves to null. */
export function createAgent(app, tools) {
  const { state, settings, camera, store } = app;

  /** Waits until nothing moves. A tab in the background gets no animation frames: there the steps are taken here. */
  async function rest() {
    const moving = () => state.relax || state.fly || state.insetTo != null || (state.twist && !state.twist.scan.done) || (!document.hidden && app.arranging());
    while (moving()) {
      if (document.hidden) app.frame(performance.now());
      else {
        await new Promise((done) => {
          const go = () => { cancelAnimationFrame(next); document.removeEventListener('visibilitychange', go); done(); };
          const next = requestAnimationFrame(go);
          document.addEventListener('visibilitychange', go);
        });
      }
    }
  }

  function describe() {
    const mol = state.mol;
    if (!mol.atoms.length) return { empty: true, atoms: [] };
    const d = perceive(mol), marks = stereoLabels(mol), energy = new ForceField(mol).energy() * KJ, polar = polarityWords(mol), hb = hBondCounts(mol);
    const carried = (a) => a.el === 1 && !a.q && a.bonds.length === 1 && other(a.bonds[0], a).el !== 1;
    return {
      name: state.name || undefined,
      formula: formulaText(mol),
      molar_mass: round(molarMass(mol), 3),
      smiles: toSmiles(mol),
      atom_count: mol.atoms.length,
      pieces: mol.pieces().length,
      rings: d.rings.map((r) => ({ atoms: r.atoms.map((a) => a.i), aromatic: r.aromatic })),
      functional_groups: functionalGroups(mol).map((g) => ({ name: g.name, atoms: g.atoms.map((a) => a.i) })),
      strain_energy_kj_mol: round(energy, 1),
      polarity: { is: polar.title, why: polar.why, dipole_direction: polarity(mol).dir?.map((x) => round(x, 3)) },
      symmetry: symmetryOf(mol),
      infrared: infraredOf(mol),
      acid_base: acidBaseOf(mol),
      hydrogen_bonding: {
        donors: hb.donors, acceptors: hb.acceptors,
        bonds: hydrogenBonds(mol).map((b) => ({ donor: b.d.i, hydrogen: b.h.i, acceptor: b.a.i, distance: round(b.length, 3) })),
      },
      atoms: mol.atoms.filter((a) => !carried(a)).map((a) => {
        const at = d.atom[a.i], hs = neighbours(a).filter(carried).map((h) => h.i);
        return {
          i: a.i, element: EL[a.el].sym, position: a.p.map((x) => round(x, 3)), charge: a.q || undefined,
          hybridisation: at.hyb || undefined, shape: at.shape || undefined, axe: at.axe || undefined,
          lone_pairs: at.known ? at.lp : undefined, unpaired_electron: at.radical ? true : undefined, stereo: marks.get(a),
          bonds: a.bonds.filter((b) => !carried(other(b, a))).map((b) => ({ to: other(b, a).i, order: b.order, stereo: marks.get(b) })),
          hydrogens: hs.length ? hs : undefined,
        };
      }),
    };
  }

  /** The point group and its elements, each with its direction: that of an axis, or the normal of a plane. */
  function symmetryOf(mol) {
    const found = symmetry(mol), { is, so } = symmetryWords(found, mol.pieces().length === 1 && !mol.atoms.reduce((s, a) => s + a.q, 0));
    const of = { axis: 'rotation axis', plane: 'mirror plane', centre: 'centre of inversion', improper: 'improper axis' };
    return {
      point_group: found.name, why: so ? `${is} ${so}` : is, middle: found.middle.map((x) => round(x, 3)),
      elements: found.kinds.map((k) => ({
        symbol: k.key, is: of[k.what], count: k.count === Infinity ? 'infinitely many, two of them given' : k.count,
        [k.what === 'plane' ? 'normals' : 'directions']: k.what === 'centre' ? undefined : k.items.map(({ dir }) => dir.map((x) => round(x, 3))),
      })),
    };
  }

  /** The bands of the estimated infrared spectrum, as of the pure compound. */
  function infraredOf(mol) {
    const list = irBands(mol), missing = irMissing(mol, list);
    return {
      bands: list.map((b) => ({ wavenumbers: b.peaks, range: [b.from, b.to], is: `${b.name}, ${b.of}`, strength: b.strength, shape: b.shape, atoms: b.atoms.map((a) => a.i) })),
      bonds_not_in_the_table: missing.length ? missing : undefined,
    };
  }

  const ppm = (s, at) => +(at.toFixed(NUCLEI[s.nucleus].places)) || 0;
  /** The signals of one estimated NMR spectrum. */
  function nmrOf(mol, nucleus) {
    const list = nmrSignals(mol, nucleus), H = nucleus === 'H';
    return {
      signals: list.map((s) => ({
        shift_ppm: ppm(s, s.at), range_ppm: s.range.map((x) => ppm(s, x)), is: s.of, carbon_type: H ? undefined : s.type, [H ? 'integration' : 'equivalent_carbons']: s.count,
        multiplicity: H ? s.split : undefined, broad: s.broad || undefined, why: s.why || undefined, couplings: s.js.length ? s.js.map(([j, n]) => ({ j_hz: j, to: n })) : undefined, atoms: s.atoms.map((a) => a.i), note: s.note || undefined,
      })),
      note: [nmrNone(mol, nucleus), list.length ? nmrMissing(mol, nucleus) : ''].filter(Boolean).join(' ') || undefined,
    };
  }

  const NUCLEUS = { '1H': 'H', '13C': 'C' };
  /** The chart of an NMR spectrum. */
  function nmrDrawing(asked = '1H', title) {
    const nucleus = NUCLEUS[asked];
    if (!nucleus) throw new Error('nucleus is 1H or 13C');
    const none = nmrNone(state.mol, nucleus);
    if (none) throw new Error(none);
    return nmrSvg(nmrSignals(state.mol, nucleus), nucleus, { title, missing: nmrMissing(state.mol, nucleus) });
  }

  /** The mass spectrum: the masses and isotopes, which are calculated, and the fragments, which are estimated. */
  function msOf(mol) {
    const none = msNone(mol), s = massSpectrum(mol), list = (atoms) => atoms.map((a) => a.i);
    if (none) return { isotope_pattern: [], fragments: [], note: none };
    const M = s.peaks.filter((p) => p.off !== null);
    return {
      monoisotopic_mass: round(s.mono, 4), nominal_mass: s.nominal, nitrogen_rule: nitrogenRule(mol),
      molecular_ion: { mz: round(M.find((p) => !p.off).mz, 2), exact_mz: round(M.find((p) => !p.off).exact, 4), formula: M[0].formula, relative_intensity: round(M.find((p) => !p.off).height, 1) },
      isotope_pattern: M.map((p) => ({ peak: p.off ? p.name : 'M', mz: round(p.mz, 2), exact_mz: p.exact === null ? undefined : round(p.exact, 4), percent_of_m: round(p.ofM, 1), is: p.how })),
      fragments: s.peaks.filter((p) => p.off === null).map((p) => ({
        mz: p.mz, exact_mz: round(p.exact, 4), formula: p.formula, relative_intensity: round(p.height, 1), loses: p.steps, by: p.how, why: p.why, atoms: list(p.atoms), atoms_lost: list(p.gone),
        isotope_lines: p.lines.filter(([, h]) => h >= p.height * 0.2).length > 1 ? p.lines.filter(([, h]) => h >= 1).map(([mz, h]) => ({ mz, relative_intensity: round(h, 1) })) : undefined,
      })),
      note: msNotes(mol) || undefined,
    };
  }

  /** The chart of the mass spectrum. */
  function msDrawing(title) {
    const none = msNone(state.mol);
    if (none) throw new Error(none);
    return msSvg(massSpectrum(state.mol), { title, notes: msNotes(state.mol) });
  }

  /** The bands of the estimated UV–Vis spectrum, and the colour they leave. */
  function uvOf(mol) {
    const { bands, colour } = uvVis(mol), none = uvNone(mol);
    return {
      bands: bands.map((b) => ({ lambda_max_nm: b.at, transition: b.type, is: b.of, log_epsilon: round(b.log, 1), strength: strengthText(b), count: b.count, estimated_from: { typical: 'measured spectra of such groups', rule: 'an empirical rule', calculated: 'a small calculation of the π electrons' }[b.how], adds_up_as: b.sum || undefined, note: b.note || undefined, atoms: b.atoms.map((a) => a.i), bonds: b.bonds.map((x) => [x.a.i, x.b.i]) })),
      colour: colour ? { name: colour.name, hex: colour.css, absorbs_visible_light: colour.seen } : null,
      note: none || uvNotes(mol) || undefined,
    };
  }

  /** The chart of the UV–Vis spectrum. */
  function uvDrawing(title) {
    const none = uvNone(state.mol);
    if (none) throw new Error(none);
    return uvSvg(uvVis(state.mol), { title, notes: uvNotes(state.mol) });
  }

  /** What each R, S, E and Z comes from, and what the molecule is as a whole. */
  function stereoOf(mol) {
    const { kind, why, sites, open } = stereoDetails(mol);
    const branch = (b) => ({ priority: b.rank, group: b.text, atom: b.atom?.i, atoms: b.atom ? b.atoms.map((a) => a.i) : undefined });
    const centres = sites.filter((s) => s.atom), bonds = sites.filter((s) => s.bond);
    return {
      kind, why,
      stereocentres: centres.map((s) => ({ atom: s.atom.i, element: EL[s.atom.el].sym, label: s.label, says: siteWords(s), priorities: s.branches.map(branch), first_differences: s.whys.map((w, k) => ({ higher: k + 1, lower: k + 2, why: w })) })),
      double_bonds: bonds.map((s) => ({ bond: [s.bond.a.i, s.bond.b.i], label: s.label, says: siteWords(s), ends: s.ends.map((e) => ({ atom: e.atom.i, priorities: [branch(e.high), branch(e.low)], first_difference: e.why })) })),
      note: `By the first Cahn–Ingold–Prelog rule only (atomic number, sphere by sphere). A centre or double bond it cannot decide has no label and is not listed.${open ? ` ${open}.` : ''} The twist of a helicene is not seen when chirality is told.`,
    };
  }

  /** The figure of one stereocentre or double bond: the one asked for, else the one on the card, else the first. */
  function stereoDrawing(atom, bond, title) {
    const sites = stereoSites(state.mol);
    let site;
    if (atom != null && bond != null) throw new Error('Give atom or bond, not both');
    if (atom != null) {
      const a = atomAt(atom);
      site = sites.find((s) => s.atom === a);
      if (!site) throw new Error(`Atom ${a.i} has no R or S`);
    } else if (bond != null) {
      if (!Array.isArray(bond) || bond.length !== 2) throw new Error('bond is the two bonded atoms: [a, b]');
      const found = state.mol.bondBetween(...bond.map(atomAt));
      site = found && sites.find((s) => s.bond === found);
      if (!site) throw new Error(`Atoms ${bond.join(' and ')} have no double bond with E or Z between them`);
    } else {
      const { groups } = state, on = groups?.stereo && groups.version === state.mol.version ? groups.on : null;
      site = sites.find((s) => s.key === on) || sites[0];
      if (!site) throw new Error('This molecule has no stereocentre with R or S and no double bond with E or Z');
    }
    return stereoSvg(site, { title });
  }

  /** Every six-membered ring that is not aromatic, with what stands axial and equatorial. */
  function ringsOf(mol) {
    const list = ringConformations(mol), kcal = (x) => round(x * KJ, 1);
    if (!list.length) return { rings: [], note: 'This molecule has no saturated or partly saturated six-membered ring' };
    const groups = (r, place) => r.groups.filter((g) => g.place === place).map((g) => ({ ring_atom: g.at.i, group: g.text, atom: g.atom.i, face: g.above ? 'up' : 'down', a_value_kj_mol: g.a == null ? null : kcal(g.a), goes_on_in_another_ring: g.ring || undefined }));
    return {
      rings: list.map((r, k) => ({
        ring: k + 1, atoms: r.atoms.map((a) => a.i), conformation: r.kind, near_an_envelope: r.envelope || undefined,
        puckering: { q_angstrom: round(r.Q, 3), theta: round(r.theta, 1), phi: round(r.phi, 1) }, torsions: r.torsions.map((t) => round(t, 1)),
        axial: groups(r, 'axial'), equatorial: groups(r, 'equatorial'), isoclinal: r.groups.some((g) => g.place === 'isoclinal') ? groups(r, 'isoclinal') : undefined,
        chairs: r.chairs ? { axial_sum_here_kj_mol: r.chairs.gap == null ? null : kcal(r.chairs.here), axial_sum_flipped_kj_mol: r.chairs.gap == null ? null : kcal(r.chairs.there), this_chair_lower_by_kj_mol: r.chairs.gap == null ? null : kcal(r.chairs.gap), groups_without_a_value: r.chairs.missing.length ? r.chairs.missing : undefined } : undefined,
        says: chairWords(r) || undefined, note: kindNote(r) || undefined, cannot_flip: r.held || undefined,
      })),
      note: 'Estimated: A-values of cyclohexanes with one group, added up. Groups that touch each other, solvent and hydrogen bonds are not counted. A ring without cannot_flip may still be held by strain: flip_ring tries it.',
    };
  }

  /** The number, from 0, of the ring asked for (counted from 1), else of the one on the card, else of the first. */
  function ringAt(asked) {
    const list = ringConformations(state.mol), { groups } = state;
    if (!list.length) throw new Error('This molecule has no saturated or partly saturated six-membered ring');
    if (asked != null && !(Number.isInteger(asked) && list[asked - 1])) throw new Error(`There is no ring ${asked}: ring_conformation lists ${list.length}, counted from 1`);
    return asked != null ? asked - 1 : Math.max(0, groups?.ring && groups.version === state.mol.version ? list.findIndex((r) => r.key === groups.on) : 0);
  }

  /** The physical and chemical profile: Lipinski, Veber, TPSA, the estimated LogP and what each one counts. */
  function drugOf(mol) {
    const none = drugNone(mol);
    if (none) return { note: none };
    const p = drugProfile(mol), notes = drugNotes(mol);
    const rules = (r) => r.rules.map((x) => ({ name: x.name, value: x.value, limit: x.limit, within_limit: x.ok }));
    return {
      molar_mass: round(p.mass, 2),
      estimated_logp: p.logp,
      tpsa_angstrom2: p.tpsa.total,
      tpsa_with_sulfur_and_phosphorus: p.tpsa.sulfur ? p.tpsa.withSP : undefined,
      polar_atoms: p.tpsa.atoms.map((a) => a.i),
      hydrogen_bond_donors: p.donors,
      hydrogen_bond_acceptors: p.acceptors,
      hydrogen_bonds_counted_as: 'donors: every H on N, O or F, which is Lipinski\'s own count of N–H and O–H (PubChem counts donor atoms instead, and says fewer for a group such as NH₂); acceptors: every N, O or F with a free lone pair, which is PubChem\'s way, not Lipinski\'s count of every N and O.',
      rotatable_bonds: { count: p.rotatable.count, amide_c_n: p.rotatable.amides || undefined, left_out: p.rotatable.amides ? 'the C–N of an amide, as PubChem leaves it out' : undefined, bonds: p.rotatable.bonds.map((b) => [b.a.i, b.b.i]) },
      fraction_csp3: p.fsp3.value,
      lipinski: { violations: p.lipinski.violations, passes: p.lipinski.pass, rules: rules(p.lipinski) },
      veber: { passes: p.veber.pass, rules: rules(p.veber) },
      radar: p.axes.map((a) => ({ axis: a.name, is: a.text, favourable_range: [a.from, a.to], within_range: a.ok })),
      note: notes || undefined,
    };
  }

  /** The bioavailability radar. */
  function drugDrawing(title) {
    const none = drugNone(state.mol);
    if (none) throw new Error(none);
    return drugSvg(drugProfile(state.mol), { title, notes: drugNotes(state.mol) });
  }

  /** The groups that give off or take up H⁺, with estimated pKa values, and the net charge they make at three pH. */
  function acidBaseOf(mol) {
    const none = acidNone(mol), pi = isoelectric(mol);
    if (none) return { groups: [], note: none };
    return {
      groups: acidSites(mol).map((s) => ({ name: s.name, pka: s.pkas, form_now: s.form(s.lost), charge_now: s.full - s.lost, atoms: s.atoms.map((a) => a.i) })),
      now: formText(formNow(mol)), at_ph: Object.fromEntries([2, 7.4, 12].map((v) => [v, formText(formAt(mol, v))])),
      isoelectric_point: pi == null ? undefined : round(pi, 1),
    };
  }

  /** A Newman projection in words: what is in front and behind, and where each points. */
  function newmanOf(n) {
    const list = (s) => s.map((x) => ({ atom: x.atom.i, group: x.label, angle: round(x.angle, 1) }));
    return {
      front_atom: n.j.i, back_atom: n.k.i, arrangement: n.arrangement || undefined, relation: n.relation || undefined,
      front: list(n.front), back: list(n.back), in_line_with_the_bond: n.hidden.length ? n.hidden.map((x) => x.i) : undefined,
    };
  }

  /** The Newman projection of a bond, the first atom in front, or of the one being turned. */
  function newmanDrawing(bond, title) {
    if (bond != null && (!Array.isArray(bond) || bond.length !== 2)) throw new Error('bond is the two bonded atoms: [a, b]');
    const tw = state.twist;
    if (!bond && !tw) throw new Error('Give bond, the two bonded atoms with the front one first: no bond is being turned');
    return newmanSvg(bond ? newman(state.mol, ...bond.map(atomAt)) : newman(state.mol, tw.j, tw.k, tw), { title });
  }

  /** The chart of the infrared spectrum. Without a band there is none: a flat line would say that nothing is absorbed. */
  function irDrawing(dilute, title) {
    const list = irBands(state.mol, { dilute }), none = irNone(state.mol, list);
    if (none) throw new Error(none);
    return irSvg(list, { title, dilute, missing: irMissing(state.mol, list) });
  }

  const atomAt = (i) => {
    const atom = state.mol.atoms[i];
    if (!atom) throw new Error(`There is no atom ${i}: get_molecule lists them`);
    return atom;
  };
  const unsure = (atoms) => (atoms.length ? atoms.map((x) => x.i) : undefined);
  const filled = () => { if (!state.mol.atoms.length) throw new Error('The table is empty: load or build a molecule first'); };

  function element(text) {
    const t = String(text).trim().toLowerCase();
    const z = EL.findIndex((e) => e && (e.sym.toLowerCase() === t || e.name.toLowerCase() === t));
    if (z < 1) throw new Error(`"${text}" is not an element`);
    return z;
  }

  /** Does one edit; `ref` finds the atom that an index or a label stands for. */
  function edit(e, ref, groups) {
    const mol = state.mol;
    if (e.action === 'set_element') return build.transmute(mol, ref(e.atom), element(e.element));
    if (e.action === 'add_atom') {
      const beside = () => { const c = mol.centroid(); return [c[0] + Math.max(0, ...mol.atoms.map((a) => V.dist(a.p, c))) + 3, c[1], c[2]]; };
      const r = e.to == null ? build.place(mol, element(e.element), mol.atoms.length ? beside() : [0, 0, 0]) : build.grow(mol, ref(e.to), element(e.element));
      return r.ok && !r.atom ? { ok: true, atom: ref(e.to) } : r;
    }
    if (e.action === 'set_bond') {
      if (!Array.isArray(e.atoms) || e.atoms.length !== 2 || ![0, 1, 2, 3].includes(e.order)) throw new Error('set_bond takes atoms: [a, b] and order: 0, 1, 2 or 3');
      const [a, b] = e.atoms.map(ref);
      if (a === b) throw new Error('those are the same atom');
      const bond = mol.bondBetween(a, b);
      if (bond) return e.order ? build.setBondOrder(mol, bond, e.order) : build.erase(mol, bond);
      if (!e.order) throw new Error('Those atoms are not bonded');
      const [p, q] = [build.seat(a), build.seat(b)], there = p !== q && mol.bondBetween(p, q);
      const r = there ? { ok: true } : build.connect(mol, p, q);
      return r.ok ? build.setBondOrder(mol, mol.bondBetween(p, q), e.order) : r;
    }
    if (e.action === 'attach_group') {
      const g = groups.find((x) => x.name.toLowerCase() === String(e.group).trim().toLowerCase());
      if (!g) throw new Error(`There is no group "${e.group}". The groups: ${groups.map((x) => x.name).join(', ')}`);
      return build.attach(mol, e.to == null ? null : ref(e.to), { mol: Molecule.fromJSON(g.data), at: g.at, leave: g.leave });
    }
    if (e.action === 'remove') return build.erase(mol, ref(e.atom));
    if (e.action === 'set_charge') {
      if (!Number.isInteger(e.charge)) throw new Error('set_charge takes a whole number as charge');
      return build.setCharge(mol, ref(e.atom), e.charge);
    }
    if (e.action === 'auto_hydrogens') { build.settings.autoH = !!e.on; return { ok: true }; }
    if (e.action === 'clear') { mol.assign(new Molecule()); return { ok: true }; }
    throw new Error(`There is no action "${e.action}"`);
  }

  /** Opens one molecule of a file, the first if none is asked for, and tells what else the file holds. */
  function openFile(text, record) {
    const list = records(text), n = record ?? 1, several = list.length > 1;
    if (record != null && !list[n - 1]) throw new Error(`There is no record ${n}: the file holds ${list.length}`);
    const file = several ? { record: n, records_in_file: list.length, record_names: list.slice(0, 100).map((r, i) => `${i + 1}: ${r.name || 'no name'}`) } : {};
    try {
      return { ...file, stereo_not_as_asked: unsure(app.openRecord(list[n - 1] || { text })) };
    } catch (e) {
      throw new Error(several ? `Record ${n} of ${list.length} could not be opened: ${e.message}. Give record to open another.` : e.message);
    }
  }

  const commands = {
    async load_molecule(a) {
      const ways = ['name', 'smiles', 'formula', 'cid', 'mol', 'link', 'saved'].filter((k) => a[k] != null && a[k] !== '');
      if (ways.length !== 1) throw new Error('Give one of name, smiles, formula, cid, mol, link or saved');
      if (a.record != null && a.mol == null) throw new Error('record goes with the text of a file');
      const [way] = ways, what = String(a[way]).trim();
      const more = {};
      const called = (list) => list.find((x) => x.name === what) || list.find((x) => x.name.toLowerCase() === what.toLowerCase());
      const example = way === 'name' && called((await app.loadLibrary()).EXAMPLES.flatMap((s) => s.items));
      if (example) app.openExample(example);
      else if (way === 'mol') Object.assign(more, openFile(a.mol, a.record));
      else if (way === 'link' || way === 'saved') {
        const kept = way === 'saved' && called(store.get('saved', []));
        if (way === 'saved' && !kept) throw new Error(`Nothing is saved as "${what}"`);
        const data = kept ? kept.data : (/[#&]m=([\w-]+)/.exec(what) || [])[1];
        if (!data) throw new Error('That is not a link to a molecule in Vesper');
        app.open(unpack(data), kept ? kept.name : '');
      } else {
        const pubchem = await import('./pubchem.js');
        const found = await (way === 'smiles' ? pubchem.fromSmiles(what) : way === 'formula' ? pubchem.fromFormula(what) : pubchem.fromName(what));
        app.open(found.mol, found.name, { relax: true });
        Object.assign(more, { pubchem_cid: found.cid || undefined, drawn_from_2d: found.drawn || undefined,
          stereo_not_as_asked: unsure(found.unsure), others_with_this_formula: found.others });
      }
      await rest();
      return { ...more, ...describe() };
    },

    get_molecule: () => describe(),

    async edit_molecule({ edits }) {
      if (!Array.isArray(edits)) throw new Error('edits is a list of edits');
      const { GROUPS } = await app.loadLibrary();
      const mol = state.mol, before = mol.clone(), autoH = settings.autoH;
      const start = [...mol.atoms], labels = new Map();
      const ref = (x) => {
        const atom = labels.get(x) || start[x];
        if (!atom || !mol.atoms.includes(atom)) throw new Error(atom ? `atom ${x} is gone after the edits before` : `there is no atom ${x}`);
        return atom;
      };
      state.selected = []; state.twist = null; state.hover = null;
      edits.forEach((e, n) => {
        let why;
        try { const r = edit(e, ref, GROUPS); if (!r.ok) why = r.why; else if (e.label != null) labels.set(e.label, r.atom); } catch (err) { why = err.message; }
        if (!why) return;
        mol.assign(before);
        build.settings.autoH = autoH;
        app.refresh(); app.redraw();
        throw new Error(`Edit ${n + 1} (${e.action}) could not be done: ${why}. Nothing was changed.`);
      });
      if (build.settings.autoH !== autoH) app.saveSetting('autoH', build.settings.autoH);
      if (edits.some((e) => e.action !== 'auto_hydrogens')) {
        state.name = '';
        app.commit({ relax: mol.atoms.length > 0 });
        await rest();
      } else { app.refresh(); app.redraw(); }
      return describe();
    },

    measure({ atoms }) {
      if (!Array.isArray(atoms) || atoms.length < 1 || atoms.length > 4) throw new Error('Give one to four atoms');
      const s = atoms.map(atomAt), p = s.map((a) => a.p);
      app.setTool('inspect');
      state.groups = null;
      state.selected = s;
      app.refresh(); app.redraw();
      const elements = s.map((a) => EL[a.el].sym).join('–');
      if (s.length === 1) return describe().atoms.find((a) => a.i === s[0].i) || { i: s[0].i, element: elements, position: p[0].map((x) => round(x, 3)), bonds: [{ to: neighbours(s[0])[0].i, order: 1 }] };
      if (s.length === 2) return { atoms: elements, distance: round(V.dist(...p), 3), bond_order: state.mol.bondBetween(...s)?.order ?? 0, hydrogen_bond: hydrogenBonds(state.mol).some(({ h, a }) => s.includes(h) && s.includes(a)) || undefined };
      if (s.length === 3) return { atoms: elements, angle: round(V.angle(...p) * DEG, 1) };
      return { atoms: elements, dihedral: round(V.dihedral(...p) * DEG, 1) };
    },

    async twist_bond({ bond, angle, lowest, look_along: along }) {
      if (!Array.isArray(bond) || bond.length !== 2) throw new Error('bond is the two bonded atoms: [a, b]');
      const [a, b] = bond.map(atomAt), found = state.mol.bondBetween(a, b);
      if (!found) throw new Error(`Atoms ${a.i} and ${b.i} are not bonded`);
      app.setTool('twist');
      const why = app.chooseTwist(found);
      if (why) throw new Error(why);
      await rest();
      const tw = state.twist;
      if (lowest) app.goToLowest();
      else if (angle != null) { app.twistTo(angle / DEG); app.settleHeld(); }
      await rest();
      if (along) { app.lookAlong(tw); await rest(); }
      return {
        dihedral: round(V.dihedral(tw.i.p, tw.j.p, tw.k.p, tw.l.p) * DEG, 1),
        atoms: [tw.i, tw.j, tw.k, tw.l].map((x) => x.i),
        above_lowest_kj_mol: round(Math.max(0, tw.energy - tw.scan.low), 1),
        curve: tw.scan.points.map((q) => [Math.round(q.phi), round(q.e - tw.scan.low, 1)]),
        newman: newmanOf(newman(state.mol, tw.j, tw.k, tw)),
      };
    },

    async set_ph({ ph }) {
      filled();
      if (typeof ph !== 'number' || !(ph >= LOW && ph <= HIGH)) throw new Error(`ph is a number from ${LOW} to ${HIGH}`);
      const none = acidNone(state.mol);
      if (none) throw new Error(none);
      const at = app.setPh(ph), moved = app.usePh();
      await rest();
      return { ph: at, protons_moved: moved, form: formText(formNow(state.mol)), ...describe() };
    },

    async set_view(a) {
      const names = { style: 'style', labels: 'labels', lone_pairs: 'pairs', polarity: 'polarity', surface: 'surface', hbonds: 'hbonds', symmetry: 'symmetry', stereo: 'stereo', hydrogens: 'hydrogens', theme: 'theme' };
      for (const [k, key] of Object.entries(names)) if (a[k] != null) app.saveSetting(key, a[k]);
      if (a.polarity || a.surface || a.symmetry) await rest();          // the view may move to show the arrow, the surface or an axis: zoom and turn go on from there
      if (a.reset || a.turn || a.zoom) {
        app.bounds();
        const to = a.reset ? { target: state.centre.slice(), q: app.bestView(), dist: app.fitDistance() } : camera.state();
        if (a.turn) [[1, 0, 0], [0, 1, 0], [0, 0, 1]].forEach((axis, k) => { to.q = V.qNorm(V.qMul(V.qFromAxis(axis, a.turn[k] / DEG), to.q)); });
        if (a.zoom) to.dist = Math.max(1.5, Math.min(600, to.dist / a.zoom));
        app.flyTo(to);
      }
      await rest();
      return Object.fromEntries(Object.entries(names).map(([k, key]) => [k, settings[key]]));
    },

    nmr_spectrum({ nucleus } = {}) {
      filled();
      if (nucleus != null && !NUCLEUS[nucleus]) throw new Error('nucleus is 1H or 13C, or left out for both');
      return Object.fromEntries(Object.entries(NUCLEUS).filter(([k]) => nucleus == null || k === nucleus).map(([k, n]) => [k, nmrOf(state.mol, n)]));
    },

    mass_spectrum() {
      filled();
      return msOf(state.mol);
    },

    uv_vis_spectrum() {
      filled();
      return uvOf(state.mol);
    },

    drug_likeness() {
      filled();
      return drugOf(state.mol);
    },

    stereochemistry() {
      filled();
      return stereoOf(state.mol);
    },

    ring_conformation() {
      filled();
      return ringsOf(state.mol);
    },

    async flip_ring({ ring }) {
      filled();
      const at = ringAt(ring), was = ringConformations(state.mol)[at].kind, why = app.flip(at);
      if (why) throw new Error(why);
      await rest();
      return { flipped: at + 1, was, ...ringsOf(state.mol), strain_energy_kj_mol: round(new ForceField(state.mol).energy() * KJ, 1) };
    },

    take_picture: () => ({ image: app.picture().toDataURL('image/png').split(',')[1] }),

    export_molecule({ format, atom, bond, dilute, nucleus, ring }) {
      filled();
      const title = state.name || formulaText(state.mol);
      const write = { mol: () => writeMol(state.mol, title), xyz: () => writeXyz(state.mol, title), smiles: () => toSmiles(state.mol), svg: () => skeletalSvg(state.mol, { title }), newman: () => newmanDrawing(bond, title), ir: () => irDrawing(!!dilute, title), nmr: () => nmrDrawing(nucleus, title), ms: () => msDrawing(title), uv: () => uvDrawing(title), druglike: () => drugDrawing(title), stereo: () => stereoDrawing(atom, bond, title), ring: () => ringSvg(ringConformations(state.mol)[ringAt(ring)], { title }), stl: () => textStl(state.mol, title, settings), link: () => app.linkTo(state.mol) }[format];
      if (!write) throw new Error('format is mol, xyz, smiles, svg, newman, ir, nmr, ms, uv, druglike, stereo, ring, stl or link');
      return { text: write() };
    },

    async identify_molecule() {
      filled();
      const { identify } = await import('./pubchem.js');
      const asked = toSmiles(state.mol), found = await identify(asked);
      if (toSmiles(state.mol) !== asked) throw new Error('The molecule was changed while PubChem looked for its name. Try again.');
      if (!found) return { found: false, note: 'PubChem does not have this structure' };
      state.name = found.name;
      app.remember(); app.refresh();
      return { found: true, name: found.name, iupac_name: found.iupac, pubchem_cid: found.cid, page: `https://pubchem.ncbi.nlm.nih.gov/compound/${found.cid}` };
    },

    async list_examples() {
      const lib = await app.loadLibrary();
      return {
        examples: Object.fromEntries(lib.EXAMPLES.map((s) => [s.title, s.items.map((m) => (m.note ? `${m.name}: ${m.note}` : m.name))])),
        groups: lib.GROUPS.map((g) => `${g.name}: ${g.text}`),
      };
    },

    saved_molecules({ action, name }) {
      const list = store.get('saved', []);
      if (action === 'save') { filled(); app.keep(String(name || '').trim()); }
      else if (action === 'delete') {
        if (!list.some((s) => s.name === name)) throw new Error(`Nothing is saved as "${name}"`);
        store.set('saved', list.filter((s) => s.name !== name));
      }
      return { saved: store.get('saved', []).map((s) => ({ name: s.name, formula: s.formula })) };
    },

    undo: ({ steps = 1 }) => step(-steps),
    redo: ({ steps = 1 }) => step(steps),
  };

  async function step(by) {
    const to = Math.max(0, Math.min(state.history.length - 1, state.at + by));
    if (to === state.at) throw new Error(by < 0 ? 'There is nothing to undo' : 'There is nothing to redo');
    app.travel(to);
    await rest();
    return describe();
  }

  const QUIET = ['get_molecule', 'list_examples', 'take_picture', 'nmr_spectrum', 'mass_spectrum', 'uv_vis_spectrum', 'drug_likeness', 'stereochemistry', 'ring_conformation', 'export_molecule'];      // these change nothing on the screen

  async function command(name, args) {
    const tool = tools.find((t) => t.name === name);
    try {
      if (!tool) throw new Error(`There is no tool called ${name}`);
      if (state.welcome) { state.welcome = false; state.room = 0; store.set('seen', true); app.refresh(); }
      if (!QUIET.includes(name)) { app.closeSheet(); app.toast(`AI agent: ${tool.title.toLowerCase()}`); }
      await rest();
      return { result: await commands[name](args) };
    } catch (e) {
      return { error: e.message };
    }
  }

  let queue = Promise.resolve();
  return (name, args, mayStart = () => true) => (queue = queue.then(async () => ((await mayStart()) ? command(name, args) : null)));
}

/** Takes commands from tools/mcp_server.py, which serves the page then: they come in as events and are answered by POST. */
export function listen(run) {
  const events = new EventSource('/agent/events');
  events.onmessage = async (e) => {
    const { id, name, args } = JSON.parse(e.data);
    fetch('/agent/answer', { method: 'POST', body: JSON.stringify({ id, ...(await run(name, args)) }) }).catch(() => {});
  };
  // the browser tries again by itself, except when it has given up
  events.onerror = () => { if (events.readyState === EventSource.CLOSED) setTimeout(listen, 2000, run); };
}
