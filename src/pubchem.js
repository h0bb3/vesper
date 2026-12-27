// PubChem (the open chemistry database of the US National Institutes of Health): a 3D structure for a
// name, a SMILES or a formula, and a name for a structure. These are the only requests the app makes about what you build,
// and only when you ask.
import { parseMol } from './formats.js';
import { fromDrawing, matchDrawing } from './builder.js';
import { stereoParts } from './stereo.js';
import { hillOrder } from './periodic.js';

const BASE = 'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound';

async function get(url, options) {
  let r;
  const ask = () => fetch(url, options);
  try {
    // when PubChem is asked too often its refusal looks to a page like no connection: wait a little and ask once more
    r = await ask().catch(() => new Promise((done) => setTimeout(done, 1200)).then(ask));
  } catch (e) {
    throw new Error('PubChem could not be reached: are you online?');
  }
  if (r.status === 503 || r.status === 429) throw new Error('PubChem is busy: try again in a moment');
  return r;
}

/** { mol, name, cid } for a name ('caffeine', 'L-alanine') or a PubChem number. */
export async function findMolecule(query) {
  const q = query.trim();
  if (!q) throw new Error('Type a name first');
  const where = /^\d+$/.test(q) ? `cid/${q}` : `name/${encodeURIComponent(q)}`;
  const r = await get(`${BASE}/${where}/SDF?record_type=3d`);
  if (!r.ok) {
    const known = await get(`${BASE}/${where}/property/Title/JSON`);
    if (known.ok) throw new Error('PubChem knows it, but has no 3D shape for it (salts, metals and very large molecules have none)');
    throw new Error(`PubChem has nothing called "${q}"`);
  }
  const text = await r.text();
  const { mol } = parseMol(text);
  const cid = (/<PUBCHEM_COMPOUND_CID>\s*\n(\d+)/.exec(text) || [])[1] || '';
  let name = q;
  try {
    const t = await get(`${BASE}/cid/${cid}/property/Title/JSON`);
    if (t.ok) name = (await t.json()).PropertyTable.Properties[0].Title || q;
  } catch (e) { /* the name typed will do */ }
  return { mol, name, cid };
}

const form = (smiles) => ({
  method: 'POST',
  headers: { 'Content-Type': 'application/x-www-form-urlencoded' },
  body: 'smiles=' + encodeURIComponent(smiles),
});

/** The 3D structure at an address of PubChem, or the drawing it has instead, made 3D here: { mol, drawn,
 *  unsure: the atoms whose R or S may not be what was asked for }. */
async function structure(where, options) {
  const r = await get(`${BASE}/${where}/SDF?record_type=3d`, options);
  if (r.ok) {
    const { mol, either } = parseMol(await r.text());
    // the computed shape may have E where Z is meant: the drawing says which it is
    if (!stereoParts(mol).bonds.length) return { mol, drawn: false, unsure: [] };
    const flat = await get(`${BASE}/${where}/SDF`, options);
    if (!flat.ok) throw new Error('PubChem did not send the drawing that tells E from Z: try again');
    const drawing = parseMol(await flat.text());
    // (a symmetric molecule may be numbered from the other end there, so what either of the two leaves open stays)
    if (matchDrawing(mol, drawing.mol, [...drawing.either, ...either])) return { mol, drawn: false, unsure: [] };
    // in a large ring a double bond cannot be turned by itself: make the shape from the drawing instead
    return { mol: drawing.mol, drawn: true, unsure: fromDrawing(drawing.mol, drawing.wedges) };
  }
  const flat = await get(`${BASE}/${where}/SDF`, options);
  if (!flat.ok) return null;
  const { mol, wedges } = parseMol(await flat.text());
  return { mol, drawn: true, unsure: fromDrawing(mol, wedges) };
}

/** As findMolecule, but what has no 3D structure (salts, metals) is made from its drawing: { mol, name, cid, drawn, unsure }. */
export async function fromName(query) {
  const q = query.trim();
  const r = await get(`${BASE}/${/^\d+$/.test(q) ? `cid/${q}` : `name/${encodeURIComponent(q)}`}/property/Title/JSON`);
  if (!r.ok) throw new Error(`PubChem has nothing called "${q}"`);
  const { CID: cid, Title: name } = (await r.json()).PropertyTable.Properties[0];
  const found = await structure(`cid/${cid}`);
  if (!found) throw new Error(`PubChem has no structure to show for "${q}"`);
  return { ...found, name: name || q, cid };
}

/** { mol, name, cid, drawn, unsure } for a SMILES, also of a molecule PubChem does not have (then without a name). */
export async function fromSmiles(smiles) {
  const found = await structure('smiles', form(smiles));
  if (!found) throw new Error(`PubChem cannot read the SMILES "${smiles}"`);
  const known = await identify(smiles).catch(() => null);
  return { ...found, name: known ? known.name : '', cid: known ? known.cid : null };
}

/** The molecules with a formula ('C2H6O', 'SO4 2-'), the best known first: { mol, name, cid, drawn, unsure, others: [{ cid, name }] }. */
export async function fromFormula(text) {
  const plain = text.replace(/[₀-₉]/g, (d) => '₀₁₂₃₄₅₆₇₈₉'.indexOf(d)).replace(/[⁰¹²³⁴-⁹]/g, (d) => ' ' + '⁰¹²³⁴⁵⁶⁷⁸⁹'.indexOf(d))
    .replace(/⁺/g, '+').replace(/[⁻−]/g, '-').trim();
  const m = /^((?:[A-Z][a-z]?\d*)+)(?:(?:\s+|\^)(\d*)([+-])|([+-])(\d*))?$/.exec(plain);
  if (!m) throw new Error(`"${text}" is not a formula: write it as C2H6O, NH4+ or SO4 2-`);
  // in Hill order: PubChem takes "SO4-2" for something else, and "O4S-2" for sulfate
  const counts = {};
  for (const [, sym, n] of m[1].matchAll(/([A-Z][a-z]?)(\d*)/g)) counts[sym] = (counts[sym] || 0) + (n === '' ? 1 : +n);
  const sign = m[3] || m[4] || '', size = m[2] || m[5] || '';
  const hill = hillOrder(counts).map((s) => s + (counts[s] > 1 ? counts[s] : '')).join('') + sign + (size === '1' ? '' : size);
  const r = await get(`${BASE}/fastformula/${encodeURIComponent(hill)}/cids/JSON?MaxRecords=10`);
  const cids = r.ok ? (await r.json()).IdentifierList?.CID || [] : [];
  if (!cids.length) throw new Error(`PubChem has nothing with the formula ${text}`);
  const t = await get(`${BASE}/cid/${cids.join(',')}/property/Title/JSON`);
  const titles = new Map(t.ok ? (await t.json()).PropertyTable.Properties.map((p) => [p.CID, p.Title || '']) : []);
  const found = await structure(`cid/${cids[0]}`);
  if (!found) throw new Error(`PubChem has no structure to show for ${text}`);
  const list = cids.map((cid) => ({ cid, name: titles.get(cid) || '' }));
  return { ...found, ...list[0], others: list.slice(1) };
}

/** What PubChem calls the structure a SMILES describes: { cid, name, iupac }, or null when it is not there. */
export async function identify(smiles) {
  const r = await get(`${BASE}/smiles/property/Title,IUPACName/JSON`, form(smiles));
  if (!r.ok) return null;
  const p = (await r.json()).PropertyTable?.Properties?.[0];
  if (!p || !p.CID) return null;
  return { cid: p.CID, name: p.Title || '', iupac: p.IUPACName || '' };
}
