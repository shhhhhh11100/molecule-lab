/* rings.js — 가장 작은 고리 묶음(SSSR) 찾기 */
import { bondIndex, adj, isH, components } from './mol.js';

export function rings(m, A) {
  A = A || adj(m);
  const N = m.atoms.length, cyc = m.bonds.length - N + components(m, A).n;
  if (cyc <= 0) return [];
  const cand = new Map();
  m.bonds.forEach((bd, k) => {
    const { a, b } = bd;
    if (isH(m, a) || isH(m, b)) return;
    const prev = new Array(N).fill(-1); prev[a] = a;
    const q = [a];
    while (q.length) {
      const u = q.shift(); if (u === b) break;
      for (const n of A[u]) { if (n.k === k || prev[n.j] !== -1 || isH(m, n.j)) continue; prev[n.j] = u; q.push(n.j); }
    }
    if (prev[b] === -1) return;
    const path = [b]; let u = b; while (u !== a) { u = prev[u]; path.push(u); }
    const key = [...path].sort((x, y) => x - y).join(',');
    if (!cand.has(key)) cand.set(key, path);
  });
  const list = [...cand.values()].sort((x, y) => x.length - y.length);
  const basis = [], out = [];
  for (const r of list) {
    let v = 0n;
    for (let t = 0; t < r.length; t++) v ^= 1n << BigInt(bondIndex(m, r[t], r[(t + 1) % r.length]));
    for (const [piv, vec] of basis) if ((v >> piv) & 1n) v ^= vec;
    if (v !== 0n) {
      basis.push([BigInt(v.toString(2).length - 1), v]); basis.sort((x, y) => (y[0] > x[0] ? 1 : y[0] < x[0] ? -1 : 0));
      out.push(r); if (out.length === cyc) break;
    }
  }
  return out;
}
