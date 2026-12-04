// The elements as objects, and what the periodic table says about each: group, period, valence electrons.
import { TABLE } from './elements.js';

const hex = (h) => [parseInt(h.slice(0, 2), 16) / 255, parseInt(h.slice(2, 4), 16) / 255, parseInt(h.slice(4, 6), 16) / 255];

// Carbon is drawn darker than the usual grey, as in a model kit: it reads better beside white hydrogen.
const COLOUR = { C: '50555c', H: 'f7f7f5' };

/** EL[z] for atomic number z (EL[0] is a placeholder). */
export const EL = [null, ...TABLE.map((r, i) => ({
  z: i + 1, sym: r[0], name: r[1], mass: r[2], hex: COLOUR[r[0]] || r[3], color: hex(COLOUR[r[0]] || r[3]),
  en: r[4], vdw: r[5] ?? 2.0, cov: r[6] ?? r[7] ?? 1.5, r1: r[7] ?? r[6] ?? 1.5, r2: r[8], r3: r[9],
}))];

export const Z = Object.fromEntries(EL.slice(1).map((e) => [e.sym, e.z]));

export function period(z) {
  return z <= 2 ? 1 : z <= 10 ? 2 : z <= 18 ? 3 : z <= 36 ? 4 : z <= 54 ? 5 : z <= 86 ? 6 : 7;
}

/** Group 1 to 18; 0 for the lanthanides and actinides. */
export function group(z) {
  if (z === 1) return 1;
  if (z === 2) return 18;
  if (z <= 18) { const k = z <= 10 ? z - 2 : z - 10; return k <= 2 ? k : k + 10; }
  if (z <= 36) return z - 18;
  if (z <= 54) return z - 36;
  if (z <= 86) return z <= 56 ? z - 54 : z <= 71 ? (z === 71 ? 3 : 0) : z - 68;
  return z <= 88 ? z - 86 : z <= 103 ? (z === 103 ? 3 : 0) : z - 100;
}

/** Valence electrons of a main-group element; null for the d and f blocks, which this model does not count. */
export function valenceElectrons(z) {
  if (z === 2) return 2;
  const g = group(z);
  return g <= 2 && g > 0 ? g : g >= 13 ? g - 10 : null;
}

export const isMetal = (z) => {
  const g = group(z), p = period(z);
  if (z === 1) return false;
  if (g === 0 || (g >= 3 && g <= 12) || g <= 2) return true;
  // the stair between metals and non-metals
  return (g === 13 && p >= 3) || (g === 14 && p >= 5) || (g === 15 && p >= 6) || (g === 16 && p >= 7);
};

/** Where an element sits in the usual 18-column picture: [row, column] from 0; the f block is rows 8 and 9. */
export function tableCell(z) {
  const p = period(z), g = group(z);
  if (g) return [p - 1, g - 1];
  return z < 72 ? [8, z - 57 + 3] : [9, z - 89 + 3];
}

/** Hill order formula parts: carbon, hydrogen, then the rest by symbol. */
export function hillOrder(counts) {
  const syms = Object.keys(counts);
  const rest = syms.filter((s) => s !== 'C' && s !== 'H').sort();
  return counts.C ? ['C', ...(counts.H ? ['H'] : []), ...rest] : syms.sort();
}
