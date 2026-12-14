/* semi/huckel.js — 단순 휘켈 π 분자 궤도(HMO). 브라우저·node 공용, 화면 글자 없음
   π 계: 다중 결합(이중·삼중·방향족)을 가진 원자, 탄소 양·음이온(sp²), 그리고 그 옆의 비공유 전자쌍 원자(N·O·F·Cl·Br).
   에너지 E = α + xβ (β < 0 이므로 x가 클수록 낮은 에너지). 행렬 원소 H_ii = h_i, H_ij = k_ij (β 단위, α = 0).
   헤테로 원자 값은 Streitwieser(Molecular Orbital Theory for Organic Chemists, 1961, 표 5-3)의 표준값:
     N·(π 전자 1개, 피리딘형) h 0.5 k 1.0 · N:(2개, 피롤·아닐린형) h 1.5 k 0.8 · N⁺(1개) h 2.0 k 1.0
     O·(1개, 카보닐) h 1.0 k 1.0 · O:(2개, 에테르·퓨란·페놀) h 2.0 k 0.8 · O⁺ h 2.5 k 1.0
     F: h 3.0 k 0.7 · Cl: h 2.0 k 0.4 · Br: h 1.5 k 0.3
   O⁻(전자 2개, 카복실레이트·나이트로·페녹사이드)는 공명 짝인 카보닐 O와 같은 h 1.0 k 1.0을 쓴다(두 O가 같아지도록).
   S·P·I는 널리 쓰는 표준값이 없어 π 계에 넣지 않는다(skipped에 적는다). 삼중 결합은 π 결합 하나만 계에 넣는다(다른 하나는 직교).
   huckel(m) → { systems: [sys…], skipped: [원자…] }
     sys { atoms: [원자 번호], kinds: ['C'|'N1'|…], h, n(π 전자), x: [고윳값, 큰 것부터], C: [[계수…] 궤도마다], occ, homo, lumo,
           Epi: { a: π 전자 수, b: Σ n x }, deloc (탄화수소만, β 단위) | null, charges(π 전하, 합 = 계의 전하), bonds: [{ i, j, a, b, p }], free(자유 원자가, C만),
           degenerate: 부분 점유 겹친 준위 여부, ring: 단일 고리면 { size, aromatic: '4n+2'|'4n'|null } } */
import { adj } from '../engine/mol.js';
import { symEig } from '../ff/vib.js';

export const HUCKEL_PARAMS = {
  C: { h: 0, k: 1, n: 1 },
  'C+': { h: 0, k: 1, n: 0 }, 'C-': { h: 0, k: 1, n: 2 },
  N1: { h: 0.5, k: 1.0, n: 1 }, N2: { h: 1.5, k: 0.8, n: 2 }, 'N+': { h: 2.0, k: 1.0, n: 1 },
  O1: { h: 1.0, k: 1.0, n: 1 }, O2: { h: 2.0, k: 0.8, n: 2 }, 'O+': { h: 2.5, k: 1.0, n: 1 }, 'O-': { h: 1.0, k: 1.0, n: 2 },
  F: { h: 3.0, k: 0.7, n: 2 }, Cl: { h: 2.0, k: 0.4, n: 2 }, Br: { h: 1.5, k: 0.3, n: 2 },
};
const SQRT3 = Math.sqrt(3);
const multi = o => o > 1;

// 원자 하나의 π 종류. 다중 결합 원자는 바로 정하고, 비공유 전자쌍 원자는 π 원자 옆에 있을 때만(donor) 넣는다
function kindOf(m, A, i, isPi) {
  const a = m.atoms[i], q = a.q || 0, nb = A[i], hasMulti = nb.some(n => multi(n.o)), nSig = nb.length;
  const nextToPi = nb.some(n => isPi[n.j]);
  switch (a.el) {
    case 'C':
      if (hasMulti) return q > 0 ? 'C+' : q < 0 ? 'C-' : 'C';
      if (q > 0 && nSig === 3 && nextToPi) return 'C+';
      if (q < 0 && nSig === 3 && nextToPi) return 'C-';
      return null;
    case 'N':
      if (q > 0) return hasMulti || nextToPi ? 'N+' : null;
      if (hasMulti) {
        // 방향족 고리의 피롤형 N(σ 이웃 3개)은 전자 2개, 피리딘형(2개)은 1개
        const ar = nb.filter(n => n.o === 1.5).length;
        if (ar >= 2 && nSig === 3) return 'N2';
        return 'N1';
      }
      return nextToPi && q === 0 ? 'N2' : q < 0 && nextToPi ? 'N2' : null;
    case 'O':
      if (q > 0) return hasMulti ? 'O+' : null;
      if (hasMulti) return nb.some(n => n.o === 1.5) && nSig === 2 ? 'O2' : 'O1';
      if (q < 0) return nextToPi && nSig === 1 ? 'O-' : null;
      return nextToPi ? 'O2' : null;
    case 'F': case 'Cl': case 'Br':
      return nextToPi && nSig === 1 ? a.el : null;
    default: return null;
  }
}

// 최대 짝짓기 크기(국소화 구조의 π 결합 수). 작은 그래프라 되돌아가기로 정확히 구한다(시도 횟수 제한, 넘으면 탐욕)
function maxMatching(n, edges) {
  const nb = Array.from({ length: n }, () => []);
  for (const [a, b] of edges) { nb[a].push(b); nb[b].push(a); }
  const used = new Uint8Array(n);
  let best = 0, steps = 0;
  const go = (i, cnt) => {
    if (++steps > 2e5) return;
    while (i < n && used[i]) i++;
    if (i >= n) { if (cnt > best) best = cnt; return; }
    let rest = 0; for (let k = i; k < n; k++) if (!used[k]) rest++;
    if (cnt + Math.floor(rest / 2) <= best) return;
    used[i] = 1;
    for (const j of nb[i]) if (!used[j]) { used[j] = 1; go(i + 1, cnt + 1); used[j] = 0; }
    go(i + 1, cnt);
    used[i] = 0;
  };
  go(0, 0);
  return best;
}

export function huckel(m) {
  const A = adj(m), N = m.atoms.length;
  // 1) 다중 결합·탄소 이온부터, 2) 그 옆의 비공유 전자쌍 원자 (한 번 더 돌려 탄소 이온 옆 donor도 잡는다)
  const isPi = new Array(N).fill(false), kind = new Array(N).fill(null);
  for (let i = 0; i < N; i++) {
    const el = m.atoms[i].el, hasMulti = A[i].some(n => multi(n.o));
    if (hasMulti && (el === 'C' || el === 'N' || el === 'O')) { kind[i] = kindOf(m, A, i, isPi); isPi[i] = !!kind[i]; }
  }
  for (let pass = 0; pass < 2; pass++) for (let i = 0; i < N; i++) {
    if (isPi[i]) continue;
    const k = kindOf(m, A, i, isPi); if (k) { kind[i] = k; isPi[i] = true; }
  }
  const skipped = [];
  for (let i = 0; i < N; i++) {
    const el = m.atoms[i].el;
    if (!isPi[i] && (el === 'S' || el === 'P' || el === 'I') && (A[i].some(n => multi(n.o)) || A[i].some(n => isPi[n.j]))) skipped.push(i);
  }
  // 이어진 덩어리마다 따로. donor끼리(예: 두 O:)만 이어진 것은 π 결합이 없으므로 덩어리를 donor가 아닌 원자로 시작한다
  const seen = new Array(N).fill(false), systems = [];
  for (let s = 0; s < N; s++) {
    if (!isPi[s] || seen[s]) continue;
    const comp = [], st = [s]; seen[s] = true;
    while (st.length) { const u = st.pop(); comp.push(u); for (const n of A[u]) if (isPi[n.j] && !seen[n.j]) { seen[n.j] = true; st.push(n.j); } }
    if (comp.length < 2) continue;
    comp.sort((a, b) => a - b);
    systems.push(solve(m, A, comp, kind));
  }
  systems.sort((a, b) => b.atoms.length - a.atoms.length);
  return { systems, skipped };
}

function solve(m, A, atoms, kind) {
  const n = atoms.length, idx = new Map(atoms.map((a, i) => [a, i])), H = new Float64Array(n * n), kinds = atoms.map(a => kind[a]);
  const P = k => HUCKEL_PARAMS[k];
  const h = kinds.map(k => P(k).h);
  for (let i = 0; i < n; i++) H[i * n + i] = h[i];
  const edges = [];
  for (const b of m.bonds) {
    if (!idx.has(b.a) || !idx.has(b.b)) continue;
    const i = idx.get(b.a), j = idx.get(b.b);
    // 헤테로 원자 쪽 k를 쓴다(둘 다 헤테로면 작은 쪽)
    const ka = P(kinds[i]).k, kb = P(kinds[j]).k, k = Math.min(ka, kb);
    H[i * n + j] = H[j * n + i] = k;
    edges.push([i, j]);
  }
  const { d, V } = symEig(H, n);
  // 큰 x(낮은 에너지)부터
  const order = Array.from({ length: n }, (_, k) => n - 1 - k);
  const x = order.map(k => clean(d[k])), C = order.map(k => { const c = []; for (let i = 0; i < n; i++) c.push(V[i * n + k]); return fixSign(c); });
  const nel = kinds.reduce((s, k) => s + P(k).n, 0);
  // 채우기: 겹친 준위(차이 1e-6) 묶음에 고르게 나눈다(훈트 규칙의 평균)
  const occ = new Array(n).fill(0);
  let left = nel, degenerate = false;
  for (let k = 0; k < n && left > 0;) {
    let e = k; while (e + 1 < n && Math.abs(x[e + 1] - x[k]) < 1e-6) e++;
    const g = e - k + 1, put = Math.min(left, 2 * g);
    if (put < 2 * g && put > 0 && g > 1) degenerate = true;
    for (let t = k; t <= e; t++) occ[t] = put / g;
    left -= put; k = e + 1;
  }
  let homo = -1, lumo = -1;
  for (let k = 0; k < n; k++) { if (occ[k] > 1e-9) homo = k; }
  for (let k = 0; k < n; k++) if (occ[k] < 2 - 1e-9) { lumo = k; break; }
  if (lumo >= 0 && occ[lumo] > 1e-9 && lumo === homo) { /* 반쯤 찬 준위: HOMO = LUMO 자리 */ }
  const Eb = clean(occ.reduce((s, o, k) => s + o * x[k], 0));
  // π 전자 밀도, 전하, 결합 차수
  const dens = atoms.map((_, i) => occ.reduce((s, o, k) => s + o * C[k][i] * C[k][i], 0));
  // π 전하 = (중성 원자의 π 전자 수) − π 전자 밀도. 중성 원자 몫 = 내놓은 전자 수 + 형식 전하 (C⁺·C⁻도 1) → 합 = 전체 π 전하
  const charges = atoms.map((a, i) => clean(P(kinds[i]).n + (m.atoms[a].q || 0) - dens[i]));
  const bonds = edges.map(([i, j]) => ({ i, j, a: atoms[i], b: atoms[j], p: clean(occ.reduce((s, o, k) => s + o * C[k][i] * C[k][j], 0)) }));
  const free = atoms.map((a, i) => (m.atoms[a].el === 'C' ? clean(SQRT3 - bonds.filter(b => b.i === i || b.j === i).reduce((s, b) => s + b.p, 0)) : null));
  // 비편재화 에너지: 탄화수소(모두 h = 0, k = 1)만. 국소화 구조 = 짝지은 π 결합마다 2β (전자 쌍 수를 넘지 않게)
  const hydro = kinds.every(k => k === 'C' || k === 'C+' || k === 'C-');
  let deloc = null, nLoc = null;
  if (hydro) { nLoc = Math.min(maxMatching(n, edges), Math.floor(nel / 2)); deloc = clean(Eb - 2 * nLoc); }
  // 단일 고리(모든 원자가 고리 안, 결합 수 = 원자 수, 모두 차수 2)
  let ring = null;
  const deg = new Array(n).fill(0); edges.forEach(([i, j]) => { deg[i]++; deg[j]++; });
  if (edges.length === n && deg.every(v => v === 2)) ring = { size: n, aromatic: nel % 4 === 2 ? '4n+2' : nel % 4 === 0 ? '4n' : null };
  return { atoms, kinds, h, k: edges.map(([i, j]) => H[i * n + j]), n: nel, x, C, occ, homo, lumo, Epi: { a: nel, b: Eb }, deloc, nLoc, charges, dens, bonds, free, degenerate, ring };
}

const clean = v => (Math.abs(v) < 1e-12 ? 0 : v);
// 고유 벡터 부호: 가장 큰 성분(같으면 앞쪽)이 양수가 되게 → 실행마다 같은 그림
function fixSign(c) {
  let best = 0;
  for (let i = 1; i < c.length; i++) if (Math.abs(c[i]) > Math.abs(c[best]) + 1e-9) best = i;
  return c[best] < 0 ? c.map(v => clean(-v)) : c.map(clean);
}

// 3D 그림용 p 오비탈 방향: 이웃 σ 결합 평면의 법선. 이웃끼리 같은 쪽을 보게 맞춘다. 돌려주는 값: Map(원자 → 단위 벡터)
export function piNormals(m, atoms) {
  const A = adj(m), set = new Set(atoms), out = new Map();
  const sub = (a, b) => [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
  const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
  const nrm = v => { const l = Math.hypot(...v); return l > 1e-6 ? v.map(x => x / l) : null; };
  for (const i of atoms) {
    const P = m.atoms[i].p, E = A[i].map(n => nrm(sub(m.atoms[n.j].p, P))).filter(Boolean);
    let v = null;
    if (E.length >= 3) v = nrm(cross(sub(E[1], E[0]), sub(E[2], E[0])));
    if (!v && E.length >= 2) v = nrm(cross(E[0], E[1]));
    if (v) out.set(i, v);
  }
  // 이웃 둘 이하로 직선이거나 끝 원자(C=O의 O, 할로젠): 이웃 π 원자의 방향을 빌린다
  for (let pass = 0; pass < 3; pass++) for (const i of atoms) {
    if (out.has(i)) continue;
    const n = A[i].find(x => set.has(x.j) && out.has(x.j));
    if (n) out.set(i, out.get(n.j).slice());
  }
  for (const i of atoms) if (!out.has(i)) out.set(i, [0, 0, 1]);
  // 부호 맞추기 (너비 우선)
  const seen = new Set();
  for (const s of atoms) {
    if (seen.has(s)) continue; seen.add(s); const q = [s];
    while (q.length) {
      const u = q.shift(), pu = out.get(u);
      for (const n of A[u]) {
        if (!set.has(n.j) || seen.has(n.j)) continue;
        const pv = out.get(n.j);
        if (pu[0] * pv[0] + pu[1] * pv[1] + pu[2] * pv[2] < 0) out.set(n.j, pv.map(x => -x));
        seen.add(n.j); q.push(n.j);
      }
    }
  }
  return out;
}
