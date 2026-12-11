/* elements.js — 원소 표, 원자가, 결합 길이 */

export const EL = {
  H:  { z: 1,  m: 1.008,   v: 1, rc: 0.31, rv: 1.20, ko: '수소' },
  C:  { z: 6,  m: 12.011,  v: 4, rc: 0.76, rv: 1.70, ko: '탄소' },
  N:  { z: 7,  m: 14.007,  v: 3, rc: 0.71, rv: 1.55, ko: '질소' },
  O:  { z: 8,  m: 15.999,  v: 2, rc: 0.66, rv: 1.52, ko: '산소' },
  F:  { z: 9,  m: 18.998,  v: 1, rc: 0.57, rv: 1.47, ko: '플루오린' },
  P:  { z: 15, m: 30.974,  v: 3, rc: 1.07, rv: 1.80, ko: '인' },
  S:  { z: 16, m: 32.06,   v: 2, rc: 1.05, rv: 1.80, ko: '황' },
  Cl: { z: 17, m: 35.45,   v: 1, rc: 1.02, rv: 1.75, ko: '염소' },
  Br: { z: 35, m: 79.904,  v: 1, rc: 1.20, rv: 1.85, ko: '브로민' },
  I:  { z: 53, m: 126.904, v: 1, rc: 1.39, rv: 1.98, ko: '아이오딘' },
};
export const HALO = new Set(['F', 'Cl', 'Br', 'I']);
export function valence(a) {
  const e = EL[a.el]; if (!e) return 0;
  const q = a.q || 0;
  if (a.el === 'C') return 4 - Math.abs(q);
  if (a.el === 'N' || a.el === 'P' || a.el === 'O' || a.el === 'S') return e.v + q;
  return Math.max(0, e.v - Math.abs(q));
}
export const IDEAL = { sp: 180, sp2: 120, sp3: 109.5 };
export const BLT = {
  'C-C': [1.54, 1.34, 1.20, 1.39], 'C-H': [1.09], 'C-N': [1.47, 1.28, 1.16, 1.34], 'C-O': [1.43, 1.21, 1.13, 1.36],
  'H-N': [1.01], 'H-O': [0.96], 'C-F': [1.35], 'C-Cl': [1.77], 'C-Br': [1.94], 'C-I': [2.14], 'C-S': [1.82, 1.60],
  'H-S': [1.34], 'N-O': [1.40, 1.21], 'N-N': [1.45, 1.25, 1.10], 'O-O': [1.48], 'C-P': [1.84], 'H-P': [1.42],
  'Cl-H': [1.27], 'Br-H': [1.41], 'F-H': [0.92], 'H-I': [1.61], 'H-H': [0.74],
};
export function bondLen(a1, a2, o) {
  const k = [a1.el, a2.el].sort().join('-');
  if (k === 'N-O' && (a1.q || a2.q)) return 1.22;           // 나이트로기
  const t = BLT[k], idx = o === 1.5 ? 3 : o - 1;
  if (t && t[idx]) return t[idx];
  const r = (EL[a1.el] ? EL[a1.el].rc : 0.75) + (EL[a2.el] ? EL[a2.el].rc : 0.75);
  return r * (o === 2 ? 0.87 : o === 3 ? 0.78 : o === 1.5 ? 0.92 : 1);
}
