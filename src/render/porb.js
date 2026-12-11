/* render/porb.js — p 오비탈 방향 (π 결합에 참여하는 sp²·sp 원자). DOM·three.js 없이 node에서도 쓴다
   돌려주는 값: Map(원자 번호 → [단위 벡터, ...])  sp²는 1개(평면의 법선), sp는 서로 수직인 2개 */
import { sub, mul, dot, cross, norm, len, adj, hyb } from '../engine/index.js';

export function pOrbitals(m) {
  const A = adj(m), out = new Map();
  const piAtom = i => A[i].some(n => n.o > 1);
  m.atoms.forEach((a, i) => {
    if (!piAtom(i)) return;
    const h = hyb(m, A, i), P = a.p, E = A[i].map(n => norm(sub(m.atoms[n.j].p, P)));
    if (h === 'sp2') {
      let n = null;
      if (E.length >= 3) n = cross(sub(E[1], E[0]), sub(E[2], E[0]));
      else if (E.length === 2) n = cross(E[0], E[1]);
      if (n && len(n) > 1e-3) out.set(i, [norm(n)]);
    } else if (h === 'sp') {
      const ax = E[0] || [1, 0, 0], p1 = norm(cross(ax, Math.abs(ax[0]) < 0.9 ? [1, 0, 0] : [0, 1, 0]));
      out.set(i, [p1, norm(cross(ax, p1))]);
    }
  });
  // 끝 원자(C=O의 O 등): 짝 원자의 방향을 빌린다
  m.atoms.forEach((a, i) => {
    if (out.has(i) || !piAtom(i)) return;
    const n = A[i].find(x => x.o > 1 && out.has(x.j)); if (n) out.set(i, out.get(n.j).map(v => v.slice()));
  });
  // 이웃끼리 같은 쪽을 보도록 부호 맞추기
  const seen = new Set();
  for (const s of out.keys()) {
    if (seen.has(s)) continue; seen.add(s); const st = [s];
    while (st.length) {
      const u = st.pop();
      for (const n of A[u]) {
        if (!out.has(n.j) || seen.has(n.j) || n.o === 1 && !A[n.j].some(x => x.o > 1)) continue;
        const pu = out.get(u), pv = out.get(n.j);
        if (pu.length === 1 && pv.length === 1 && dot(pu[0], pv[0]) < 0) pv[0] = mul(pv[0], -1);
        if (pu.length === 2 && pv.length === 2) { pv[0] = pu[0].slice(); pv[1] = pu[1].slice(); }
        seen.add(n.j); st.push(n.j);
      }
    }
  }
  return out;
}
