/* geom.js — 빈 자리 방향, 수소 채우기, 결합 한쪽 원자 찾기 */
import { add, sub, mul, dot, cross, len, norm, DEG, perp } from './vec.js';
import { bondLen } from './elements.js';
import { addAtom, addBond, adj, isH, hyb, freeValence } from './mol.js';

/* ---------- 빈 자리 방향 (혼성에 맞춘 이상적인 방향, 선호 순서) ---------- */
export const TET = Math.acos(-1 / 3);
export function slotDirs(m, A, i, placed) {
  const h = hyb(m, A, i), sn = h === 'sp' ? 2 : h === 'sp2' ? 3 : 4;
  const P = m.atoms[i].p;
  const nb = A[i].filter(n => !placed || placed[n.j]);
  const E = nb.map(n => norm(sub(m.atoms[n.j].p, P)));
  let ref = null;
  if (E.length === 1) {
    const j = nb[0].j, e0 = E[0];
    const cand = A[j].filter(n => n.j !== i && (!placed || placed[n.j]));
    cand.sort((x, y) => isH(m, x.j) - isH(m, y.j));
    for (const c of cand) {
      const v = sub(m.atoms[c.j].p, m.atoms[j].p), w = sub(v, mul(e0, dot(v, e0)));
      if (len(w) > 1e-3) { ref = norm(w); break; }
    }
  }
  const out = [];
  if (sn === 2) {
    if (E.length === 0) out.push([1, 0, 0], [-1, 0, 0]);
    else if (E.length === 1) out.push(mul(E[0], -1));
  } else if (sn === 3) {
    if (E.length === 0) out.push([1, 0, 0], [-0.5, Math.sqrt(3) / 2, 0], [-0.5, -Math.sqrt(3) / 2, 0]);
    else if (E.length === 1) {
      const e0 = E[0], w = ref || perp(e0), s3 = Math.sqrt(3) / 2;
      out.push(norm(add(mul(e0, -0.5), mul(w, -s3))), norm(add(mul(e0, -0.5), mul(w, s3))));
    } else if (E.length === 2) {
      const s = add(E[0], E[1]);
      out.push(len(s) > 1e-3 ? mul(norm(s), -1) : perp(E[0]));
    }
  } else {
    if (E.length === 0) [[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]].forEach(v => out.push(norm(v)));
    else if (E.length === 1) {
      const e0 = E[0], w = ref || perp(e0), v = cross(e0, w), c = Math.cos(TET), s = Math.sin(TET);
      for (const ph of [180, 300, 60]) { const r = ph / DEG; out.push(norm(add(mul(e0, c), mul(add(mul(w, Math.cos(r)), mul(v, Math.sin(r))), s)))); }
    } else if (E.length === 2) {
      const sm = add(E[0], E[1]), b = len(sm) > 1e-3 ? mul(norm(sm), -1) : perp(E[0]);
      let n = cross(E[0], E[1]); n = len(n) > 1e-3 ? norm(n) : perp(b);
      const ha = TET / 2;
      out.push(norm(add(mul(b, Math.cos(ha)), mul(n, Math.sin(ha)))), norm(add(mul(b, Math.cos(ha)), mul(n, -Math.sin(ha)))));
    } else if (E.length === 3) {
      const sm = add(add(E[0], E[1]), E[2]);
      out.push(len(sm) > 1e-3 ? mul(norm(sm), -1) : norm(cross(sub(E[1], E[0]), sub(E[2], E[0]))));
    }
  }
  return out;
}
export function anyDir(k) { const g = 2.399963 * (k + 1), z = 1 - 2 * ((k * 0.618034) % 1); const r = Math.sqrt(Math.max(0, 1 - z * z)); return [r * Math.cos(g), r * Math.sin(g), z]; }
export function fillH(m, i) {
  const A = adj(m), need = freeValence(m, A, i);
  if (need <= 0) return 0;
  const dirs = slotDirs(m, A, i);
  for (let k = 0; k < need; k++) {
    const d = dirs[k] || anyDir(k + i);
    const h = addAtom(m, 'H', add(m.atoms[i].p, mul(d, bondLen(m.atoms[i], { el: 'H' }, 1))));
    addBond(m, i, h, 1);
  }
  return need;
}
// from 쪽 원자들 (from–block 결합을 건너지 않고). 고리면 block도 들어간다.
export function sideOf(m, A, from, block) {
  const seen = new Set([from]), st = [from];
  while (st.length) { const u = st.pop(); for (const n of A[u]) { if (u === from && n.j === block) continue; if (!seen.has(n.j)) { seen.add(n.j); if (n.j !== block) st.push(n.j); } } }
  return seen;
}
