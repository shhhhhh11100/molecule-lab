/* semi/eht.js — 확장 휘켈(EHT, Hoffmann 1963). 브라우저·node 공용, 화면 글자 없음
   매개변수와 약속은 YAeHMOP(Copyright (C) 1995 Greg Landrum, BSD-2-Clause, 원문: src/semi/LICENSE-YAeHMOP.txt; RDKit rdEHTTools가 쓰는 것)의 기본값을 따른다:
     · 원자가 STO 하나씩(단일 ζ), H_ii = 원자가 상태 이온화 에너지(eV) — 표 EHT_PARAMS
     · 가중 Wolfsberg–Helmholz: H_ij = κ (H_ii + H_jj)/2 · S_ij,  κ = K + Δ² + Δ⁴(1 − K),  Δ = (H_ii − H_jj)/(H_ii + H_jj),  K = 1.75
     · 겹침 적분의 길이 변환 1 bohr = 0.5292 Å (YAeHMOP R_overlap_mat.c의 AUI = 1/0.5292)
   eht(mol) → { nbf, e(eV, 오름차순), C(열이 MO), occ, nel, homo, lumo, Etot(eV), charges(Mulliken), pops(원자쌍 겹침 밀도), S, shells, atoms } */
import { overlapMatrix } from './sto.js';
import { genEig } from './linalg.js';

// [주양자수, H_ss, ζ_s, H_pp, ζ_p, 원자가 전자]  (YAeHMOP eht_parms.h 기본값)
export const EHT_PARAMS = {
  H: [1, -13.6, 1.3, null, null, 1],
  C: [2, -21.4, 1.625, -11.4, 1.625, 4],
  N: [2, -26.0, 1.95, -13.4, 1.95, 5],
  O: [2, -32.3, 2.275, -14.8, 2.275, 6],
  F: [2, -40.0, 2.425, -18.1, 2.425, 7],
  P: [3, -18.6, 1.75, -14.0, 1.3, 5],
  S: [3, -20.0, 2.122, -11.0, 1.827, 6],
  Cl: [3, -26.3, 2.183, -14.2, 1.733, 7],
  Br: [4, -22.07, 2.588, -13.1, 2.131, 7],
  I: [5, -18.0, 2.679, -12.7, 2.322, 7],
};
export const EHT_K = 1.75;
const BOHR_YAEHMOP = 0.5292;

export function ehtShell(el) {
  const p = EHT_PARAMS[el];
  if (!p) return null;
  return { n: p[0], zs: p[2], zp: p[4] || 0, nf: p[3] == null ? 1 : 4, hs: p[1], hp: p[3], val: p[5] };
}

export function eht(mol) {
  const atoms = mol.atoms.map(a => {
    const sh = ehtShell(a.el);
    if (!sh) { const e = new Error(`EHT: no parameters for ${a.el}`); e.code = 'semiElement'; e.params = { el: a.el }; throw e; }
    return { el: a.el, c: a.p.map(x => x / BOHR_YAEHMOP), sh };
  });
  const charge = mol.atoms.reduce((s, a) => s + (a.q || 0), 0);
  const { S, off, nbf } = overlapMatrix(atoms);
  const Hd = new Float64Array(nbf), owner = new Int32Array(nbf);
  atoms.forEach((a, A) => { Hd[off[A]] = a.sh.hs; owner[off[A]] = A; for (let k = 1; k < a.sh.nf; k++) { Hd[off[A] + k] = a.sh.hp; owner[off[A] + k] = A; } });
  const H = new Float64Array(nbf * nbf);
  for (let i = 0; i < nbf; i++) {
    H[i * nbf + i] = Hd[i];
    for (let j = 0; j < i; j++) {
      const s = S[i * nbf + j]; if (!s) continue;
      const sum = Hd[i] + Hd[j];
      let d = (Hd[i] - Hd[j]) / sum; d *= d;
      const kappa = 0.5 * (EHT_K + d + d * d * (1 - EHT_K));
      H[i * nbf + j] = H[j * nbf + i] = kappa * sum * s;
    }
  }
  const { e, C } = genEig(H, S, nbf);
  const nel = atoms.reduce((s, a) => s + a.sh.val, 0) - charge;
  const occ = new Float64Array(nbf);
  let left = nel;
  for (let k = 0; k < nbf && left > 0; k++) { occ[k] = Math.min(2, left); left -= occ[k]; }
  let homo = -1; for (let k = 0; k < nbf; k++) if (occ[k] > 0) homo = k;
  const lumo = homo + 1 < nbf ? (occ[homo] < 2 ? homo : homo + 1) : -1;
  let Etot = 0; for (let k = 0; k < nbf; k++) Etot += occ[k] * e[k];
  // 밀도 P = Σ n C Cᵀ, Mulliken 전하, 원자쌍 겹침 밀도(2 Σ P S)
  const P = new Float64Array(nbf * nbf);
  for (let k = 0; k <= homo; k++) { const o = occ[k]; for (let i = 0; i < nbf; i++) { const ci = C[i * nbf + k] * o; if (!ci) continue; for (let j = 0; j < nbf; j++) P[i * nbf + j] += ci * C[j * nbf + k]; } }
  const gross = new Float64Array(atoms.length), pops = new Float64Array(atoms.length * atoms.length);
  for (let i = 0; i < nbf; i++) for (let j = 0; j < nbf; j++) {
    const v = P[i * nbf + j] * S[i * nbf + j]; if (!v) continue;
    gross[owner[i]] += v;
    if (owner[i] !== owner[j]) pops[owner[i] * atoms.length + owner[j]] += v;
  }
  const charges = atoms.map((a, A) => a.sh.val - gross[A]);
  return { nbf, e: Array.from(e), C, occ: Array.from(occ), nel, homo, lumo, Etot, charges, pops, S, P, off, atoms, charge };
}
