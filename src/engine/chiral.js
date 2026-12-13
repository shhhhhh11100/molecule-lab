/* chiral.js — 사면체 중심의 손대칭 부호(parity)와 3D에서 뒤집기
   parity(m, c, [n1,n2,n3]) = 중심 c에서 n1·n2·n3로 가는 벡터의 삼중곱 부호. 음수면 n1→n2→n3가 (n4 반대편에서) 시계 방향이다. */
import { add, sub, mul, dot, cross, norm, len, rotAxis, perp } from './vec.js';
import { adj, isH } from './mol.js';

export function parity(m, c, nb) {
  const P = m.atoms[c].p, [a, b, d] = nb.map(j => sub(m.atoms[j].p, P));
  return dot(a, cross(b, d));
}
// 손대칭이 생길 수 있는 사면체 원자: 이웃 4개, H는 1개 이하, 이중·삼중 결합 없음
export function tetraAtoms(m, A) {
  A = A || adj(m);
  const out = [];
  m.atoms.forEach((a, i) => {
    if (A[i].length !== 4 || A[i].some(n => n.o !== 1)) return;
    if (A[i].filter(n => isH(m, n.j)).length > 1) return;
    out.push(i);
  });
  return out;
}
// c를 거치지 않고 다른 이웃으로 돌아오지 않는 가지(고리 밖 치환기)의 원자들. 고리면 null
export function branch(A, c, j) {
  const seen = new Set([c, j]), st = [j];
  while (st.length) {
    const u = st.pop();
    for (const n of A[u]) {
      if (n.j === c) { if (u !== j) return null; continue; }
      if (!seen.has(n.j)) { seen.add(n.j); st.push(n.j); }
    }
  }
  seen.delete(c);
  return [...seen];
}
// 고리 밖 치환기 두 개의 자리를 맞바꿔 중심 c의 배열을 뒤집는다 (치환기 안쪽 배열은 그대로)
export function invertCenter(m, c, A) {
  A = A || adj(m);
  const free = [];
  for (const n of A[c]) { const b = branch(A, c, n.j); if (b) free.push({ j: n.j, atoms: b }); }
  if (free.length < 2) return false;
  free.sort((x, y) => x.atoms.length - y.atoms.length);
  const [x, y] = free, O = m.atoms[c].p;
  const u = norm(sub(m.atoms[x.j].p, O)), v = norm(sub(m.atoms[y.j].p, O));
  let ax = add(u, v); ax = len(ax) > 1e-4 ? norm(ax) : perp(u);
  for (const i of [...x.atoms, ...y.atoms]) m.atoms[i].p = add(O, rotAxis(sub(m.atoms[i].p, O), ax, Math.PI));
  return true;
}
// 지금 모양의 배열 부호를 기록: [{ c, nb, s }] (거의 평평하면 뺀다)
export function recordParity(m) {
  const A = adj(m), out = [];
  for (const c of tetraAtoms(m, A)) {
    const nb = A[c].slice(0, 3).map(n => n.j), v = parity(m, c, nb);
    if (Math.abs(v) > 0.3) out.push({ c, nb, s: Math.sign(v) });
  }
  return out;
}
// 기록과 달라진 중심을 다시 뒤집는다. 뒤집은 것이 있으면 true
export function restoreParity(m, list) {
  const A = adj(m);
  let changed = false;
  for (const r of list) if (Math.sign(parity(m, r.c, r.nb)) !== r.s) changed = invertCenter(m, r.c, A) || changed;
  return changed;
}
