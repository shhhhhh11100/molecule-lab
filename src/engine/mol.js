/* mol.js — 분자 자료 구조: 원자·결합, 이웃 목록, 혼성, 원자가, 성분 */
import { HALO, valence } from './elements.js';

export const newMol = () => ({ atoms: [], bonds: [] });
export const clone = m => ({ atoms: m.atoms.map(a => ({ el: a.el, p: a.p.slice(), q: a.q || 0 })), bonds: m.bonds.map(b => ({ a: b.a, b: b.b, o: b.o })) });
export function addAtom(m, el, p, q) { m.atoms.push({ el, p: p ? p.slice() : [0, 0, 0], q: q || 0 }); return m.atoms.length - 1; }
export function addBond(m, a, b, o) { m.bonds.push({ a, b, o: o || 1 }); return m.bonds.length - 1; }
export function bondIndex(m, a, b) { return m.bonds.findIndex(x => (x.a === a && x.b === b) || (x.a === b && x.b === a)); }
export function adj(m) {
  const A = m.atoms.map(() => []);
  m.bonds.forEach((b, k) => { A[b.a].push({ j: b.b, o: b.o, k }); A[b.b].push({ j: b.a, o: b.o, k }); });
  return A;
}
export function usedValence(m, A, i) {
  let s = 0, nar = 0;
  for (const n of A[i]) { if (n.o === 1.5) nar++; else s += n.o; }
  // 방향족 고리의 피롤형 N, 퓨란·싸이오펜의 O·S는 비공유 전자쌍을 내놓아 이중 결합 몫이 없다
  const a = m.atoms[i], donor = nar >= 2 && ((a.el === 'N' && !a.q && A[i].length === 3) || ((a.el === 'O' || a.el === 'S') && A[i].length === 2));
  return s + (nar ? nar + (donor ? 0 : 1) : 0);
}
export const isH = (m, i) => m.atoms[i].el === 'H';
export const hCount = (m, A, i) => A[i].filter(n => isH(m, n.j)).length;
export const heavyNbrs = (m, A, i) => A[i].filter(n => !isH(m, n.j));
export function hyb(m, A, i) {
  const el = m.atoms[i].el;
  if (el === 'H' || HALO.has(el)) return null;
  let d = 0, t = 0, ar = 0;
  for (const n of A[i]) { if (n.o === 2) d++; else if (n.o === 3) t++; else if (n.o === 1.5) ar++; }
  if (t || d >= 2) return 'sp';
  if (d || ar) return 'sp2';
  if (el === 'C' && m.atoms[i].q > 0 && A[i].length === 3) return 'sp2';
  return 'sp3';
}
export function freeValence(m, A, i) { return Math.round(valence(m.atoms[i]) - usedValence(m, A, i)); }
export function removeAtoms(m, set) {
  const map = []; let k = 0;
  m.atoms.forEach((a, i) => { map[i] = set.has(i) ? -1 : k++; });
  m.atoms = m.atoms.filter((a, i) => !set.has(i));
  m.bonds = m.bonds.filter(b => !set.has(b.a) && !set.has(b.b)).map(b => ({ a: map[b.a], b: map[b.b], o: b.o }));
  return map;
}
export function hSet(m, A, list) { const s = new Set(); for (const i of list) for (const n of A[i]) if (isH(m, n.j)) s.add(n.j); return s; }
export function components(m, A) {
  A = A || adj(m);
  const c = new Array(m.atoms.length).fill(-1); let n = 0;
  for (let s = 0; s < m.atoms.length; s++) {
    if (c[s] >= 0) continue;
    const st = [s]; c[s] = n;
    while (st.length) { const u = st.pop(); for (const x of A[u]) if (c[x.j] < 0) { c[x.j] = n; st.push(x.j); } }
    n++;
  }
  return { id: c, n };
}
