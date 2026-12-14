/* ab/opt.js — 비경험 계산의 구조 최적화: 중복 내부 좌표(결합·각·비틀림)의 BFGS, 처음 헤세는 모형 헤세(Lindh 1995)
   직교 좌표로 최적화하면 메틸 회전처럼 원자가 호를 그리며 움직이는 방향을 직선 걸음이 따라가지 못해(결합이 늘어남)
   수백 단계가 걸린다. Gaussian처럼 내부 좌표에서 걸음을 잡고 직교 좌표로 되돌린다.
   · 내부 좌표: 공유 반지름 합의 1.3배보다 가까운 원자쌍 = 결합, 결합 두 개가 만나는 각(175° 넘으면 뺌),
     결합 사슬 i–j–k–l의 비틀림, 이웃이 셋인 원자의 면 밖 비틀림. 좌표가 3N−6개 방향을 다 담지 못하면
     (조각이 둘 이상이거나 일직선 분자) 직교 좌표 BFGS(minimizeCart)를 쓴다.
   · 모형 헤세: R. Lindh, A. Bernhardsson, G. Karlström, P.-Å. Malmqvist, Chem. Phys. Lett. 241, 423 (1995)
     ρ_ij = exp(α_ij (r_ref,ij² − r_ij²)), 신축 0.45 ρ_ij, 굽힘 0.15 ρ_ij ρ_jk, 비틀림 0.005 ρ_ij ρ_jk ρ_kl (모든 원자 조합, bohr).
     직교 좌표 헤세를 H_q = G⁺ B H_x Bᵀ G⁺ (G = BBᵀ)로 내부 좌표로 옮긴다.
   · 걸음: Δq = −H⁻¹g_q (g_q = G⁺Bg_x, 고윳값은 1e-4 아래로 내려가지 않게), 가장 큰 성분이 신뢰 반경(처음 0.3 bohr·rad)을
     넘지 않게 줄이고, x ← x + BᵀG⁺(Δq − (q(x) − q₀))를 되풀이해 직교 좌표로 되돌린다.
     에너지가 올라가면 반경을 반으로(4번), 그래도 안 되면 헤세를 모형으로 되돌린다. BFGS 갱신은 yᵀs > 0일 때만.
   minimizeAb(f, x0, els, opt) → ff/opt.js minimize와 같은 모양 { x, E, gmax, grms, iter, converged, frames }
     f(x Å, g) → E (Promise 가능), g는 Eh/Å.  opt: { gtol (Eh/Å, 직교 좌표 기울기 성분 최댓값), maxIter, keep, log } */
import { symEig } from '../semi/linalg.js';
import { BOHR, zOfEl } from './basis.js';
import { PT } from '../engine/ptable.js';

const ROW = z => (z <= 2 ? 0 : z <= 10 ? 1 : 2);
const ALPHA = [[1.0, 0.3949, 0.3949], [0.3949, 0.28, 0.28], [0.3949, 0.28, 0.28]];
const RREF = [[1.35, 2.10, 2.53], [2.10, 2.87, 3.40], [2.53, 3.40, 3.40]];
const KR = 0.45, KF = 0.15, KT = 0.005, RHO_MIN = 1e-4;

const sub = (a, b) => [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
const norm = a => Math.sqrt(dot(a, a));

// x: bohr (3N) → 모형 헤세 (3N×3N, Eh/bohr²)
export function lindhHessian(x, els) {
  const N = els.length, n = 3 * N, H = new Float64Array(n * n), P = [], rw = els.map(e => ROW(zOfEl(e)));
  for (let i = 0; i < N; i++) P.push([x[3 * i], x[3 * i + 1], x[3 * i + 2]]);
  const rho = new Float64Array(N * N);
  for (let i = 0; i < N; i++) for (let j = 0; j < N; j++) if (i !== j) {
    const r2 = dot(sub(P[i], P[j]), sub(P[i], P[j])), a = ALPHA[rw[i]][rw[j]], r0 = RREF[rw[i]][rw[j]];
    rho[i * N + j] = Math.exp(a * (r0 * r0 - r2));
  }
  // H += k b bᵀ, b는 원자 목록 at과 그 원자의 3성분 미분 bv
  const add = (k, at, bv) => {
    for (let p = 0; p < at.length; p++) for (let q = 0; q < at.length; q++) for (let s = 0; s < 3; s++) for (let t = 0; t < 3; t++)
      H[(3 * at[p] + s) * n + 3 * at[q] + t] += k * bv[p][s] * bv[q][t];
  };
  // 신축
  for (let i = 0; i < N; i++) for (let j = i + 1; j < N; j++) {
    const r = rho[i * N + j]; if (r < RHO_MIN) continue;
    const u = sub(P[i], P[j]), d = norm(u), e = u.map(v => v / d);
    add(KR * r, [i, j], [e, e.map(v => -v)]);
  }
  // 굽힘 i–j–k (j 가운데)
  for (let j = 0; j < N; j++) for (let i = 0; i < N; i++) {
    if (i === j || rho[i * N + j] < RHO_MIN) continue;
    for (let k = i + 1; k < N; k++) {
      if (k === j) continue;
      const r = rho[i * N + j] * rho[j * N + k]; if (r < RHO_MIN) continue;
      const u = sub(P[i], P[j]), v = sub(P[k], P[j]), lu = norm(u), lv = norm(v), c = dot(u, v) / (lu * lv), s = Math.sqrt(Math.max(0, 1 - c * c));
      if (s < 1e-3) continue;   // 거의 일직선이면 굽힘 좌표를 쓰지 않는다
      const bi = [0, 1, 2].map(t => (c * u[t] / lu - v[t] / lv) / (lu * s)), bk = [0, 1, 2].map(t => (c * v[t] / lv - u[t] / lu) / (lv * s));
      add(KF * r, [i, j, k], [bi, bi.map((_, t) => -bi[t] - bk[t]), bk]);
    }
  }
  // 비틀림 i–j–k–l
  for (let j = 0; j < N; j++) for (let k = 0; k < N; k++) {
    if (j === k || rho[j * N + k] < RHO_MIN) continue;
    for (let i = 0; i < N; i++) {
      if (i === j || i === k || rho[i * N + j] < RHO_MIN) continue;
      for (let l = 0; l < N; l++) {
        if (l === i || l === j || l === k) continue;
        const r = rho[i * N + j] * rho[j * N + k] * rho[k * N + l]; if (r < RHO_MIN) continue;
        if (j > k) continue;   // 같은 비틀림을 한 번만 (i–j–k–l 과 l–k–j–i)
        const F = sub(P[i], P[j]), G = sub(P[j], P[k]), Hh = sub(P[l], P[k]);
        const A = cross(F, G), B = cross(Hh, G), A2 = dot(A, A), B2 = dot(B, B), lg = norm(G);
        if (A2 < 1e-6 || B2 < 1e-6 || lg < 1e-6) continue;
        const fg = dot(F, G), hg = dot(Hh, G);
        const bi = A.map(v => -lg / A2 * v), bl = B.map(v => lg / B2 * v);
        const bj = [0, 1, 2].map(t => lg / A2 * A[t] + fg / (A2 * lg) * A[t] - hg / (B2 * lg) * B[t]);
        const bk = [0, 1, 2].map(t => -lg / B2 * B[t] - fg / (A2 * lg) * A[t] + hg / (B2 * lg) * B[t]);
        add(KT * r, [i, j, k, l], [bi, bj, bk, bl]);
      }
    }
  }
  return H;
}

// 병진·회전 방향(정규 직교) 목록
function trVectors(x, N) {
  const c = [0, 0, 0]; for (let i = 0; i < N; i++) for (let t = 0; t < 3; t++) c[t] += x[3 * i + t] / N;
  const V = [];
  for (let t = 0; t < 3; t++) { const v = new Float64Array(3 * N); for (let i = 0; i < N; i++) v[3 * i + t] = 1; V.push(v); }
  for (let t = 0; t < 3; t++) {
    const v = new Float64Array(3 * N), ax = [0, 0, 0]; ax[t] = 1;
    for (let i = 0; i < N; i++) { const r = [x[3 * i] - c[0], x[3 * i + 1] - c[1], x[3 * i + 2] - c[2]], w = cross(ax, r); v[3 * i] = w[0]; v[3 * i + 1] = w[1]; v[3 * i + 2] = w[2]; }
    V.push(v);
  }
  const out = [];
  for (const v of V) {
    for (const u of out) { let p = 0; for (let i = 0; i < v.length; i++) p += u[i] * v[i]; for (let i = 0; i < v.length; i++) v[i] -= p * u[i]; }
    let s = 0; for (let i = 0; i < v.length; i++) s += v[i] * v[i];
    if (s > 1e-8) { s = Math.sqrt(s); for (let i = 0; i < v.length; i++) v[i] /= s; out.push(v); }
  }
  return out;
}


// 단계 기록(처음·끝 + 고르게 keep개)
function recorder(keep) {
  const all = [];
  return {
    snap(it, xA, E, gmax) { if (keep || !all.length) all.push({ it, x: Float64Array.from(xA), E, gmax }); else all[1] = { it, x: Float64Array.from(xA), E, gmax }; },
    frames() {
      if (keep && all.length > keep) {
        const pick = new Set([0, all.length - 1]);
        for (let k = 1; k < keep - 1; k++) pick.add(Math.round(k * (all.length - 1) / (keep - 1)));
        return [...pick].sort((p, r) => p - r).map(k => all[k]);
      }
      return all;
    },
  };
}
const gmaxOf = g => { let m = 0; for (const v of g) m = Math.max(m, Math.abs(v)); return m; };
const grmsOf = g => { let s = 0; for (const v of g) s += v * v; return Math.sqrt(s / Math.max(1, g.length)); };

// 직교 좌표 BFGS (모형 헤세 + 병진·회전 방향 고정). 내부 좌표를 쓸 수 없을 때
async function minimizeCart(fB, x, E, g, els, o, rec, it0) {
  const { gtolB, maxIter, trust = 0.3, log } = o;
  const N = els.length, n = 3 * N;
  const model = () => {
    const H = lindhHessian(x, els);
    for (const v of trVectors(x, N)) for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) H[i * n + j] += v[i] * v[j];
    return H;
  };
  let H = model(), it = it0, converged = gmaxOf(g) < gtolB, resets = 0;
  const xn = new Float64Array(n), gn = new Float64Array(n);
  while (!converged && it < maxIter) {
    it++;
    const { d, V } = symEig(Float64Array.from(H), n);
    const s = new Float64Array(n);
    for (let k = 0; k < n; k++) {
      let p = 0; for (let i = 0; i < n; i++) p += V[i * n + k] * g[i];
      const lam = Math.max(Math.abs(d[k]), 1e-4);
      for (let i = 0; i < n; i++) s[i] -= p / lam * V[i * n + k];
    }
    let md = 0; for (let i = 0; i < N; i++) md = Math.max(md, Math.hypot(s[3 * i], s[3 * i + 1], s[3 * i + 2]));
    let a = md > trust ? trust / md : 1, gs = 0;
    for (let i = 0; i < n; i++) gs += g[i] * s[i];
    let En = Infinity, ok = false;
    for (let ls = 0; ls < 5; ls++) {
      for (let i = 0; i < n; i++) xn[i] = x[i] + a * s[i];
      En = await fB(xn, gn);
      if (Number.isFinite(En) && En <= E + 1e-4 * a * gs) { ok = true; break; }
      a *= 0.5;
    }
    if (!ok) { if (resets++ < 3) { H = model(); continue; } break; }
    const sv = new Float64Array(n), y = new Float64Array(n);
    for (let i = 0; i < n; i++) { sv[i] = xn[i] - x[i]; y[i] = gn[i] - g[i]; }
    bfgs(H, sv, y, n);
    const dE = E - En;
    x.set(xn); g.set(gn); E = En;
    rec.snap(it, toA(x), E, gmaxOf(g) / BOHR);
    const gm = gmaxOf(g);
    if (log) log({ it, E, gmax: gm, mode: 'cart' });
    converged = gm < gtolB || (gm < 10 * gtolB && dE < 1e-11 && dE >= 0);
  }
  return { x, E, g, it, converged };
}

// 헤세 갱신: yᵀs > 0이면 BFGS, 아니면(곡률이 음수인 곳, 안장점 근처) Bofill(SR1과 PSB의 섞음)로 음의 곡률도 배운다
function bfgs(H, s, y, n, neg = false) {
  let ys = 0; for (let i = 0; i < n; i++) ys += y[i] * s[i];
  if (!(ys > 1e-10)) { if (neg) bofill(H, s, y, n); return; }
  const Hs = new Float64Array(n); let sHs = 0;
  for (let i = 0; i < n; i++) { let v = 0; for (let j = 0; j < n; j++) v += H[i * n + j] * s[j]; Hs[i] = v; sHs += s[i] * v; }
  if (sHs > 1e-12) for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) H[i * n + j] += y[i] * y[j] / ys - Hs[i] * Hs[j] / sHs;
}
function bofill(H, s, y, n) {
  const r = Float64Array.from(y); let ss = 0, rs = 0, rr = 0;
  for (let i = 0; i < n; i++) { let v = 0; for (let j = 0; j < n; j++) v += H[i * n + j] * s[j]; r[i] -= v; }
  for (let i = 0; i < n; i++) { ss += s[i] * s[i]; rs += r[i] * s[i]; rr += r[i] * r[i]; }
  if (ss < 1e-14 || rr < 1e-20) return;
  const phi = rs * rs / (rr * ss);
  for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) {
    const sr1 = Math.abs(rs) > 1e-12 ? r[i] * r[j] / rs : 0;
    const psb = (r[i] * s[j] + s[i] * r[j]) / ss - rs * s[i] * s[j] / (ss * ss);
    H[i * n + j] += phi * sr1 + (1 - phi) * psb;
  }
}
const toA = xb => Float64Array.from(xb, v => v * BOHR);

// ── 중복 내부 좌표 ──
const LIN = Math.cos(175 * Math.PI / 180);
const pos = (x, i) => [x[3 * i], x[3 * i + 1], x[3 * i + 2]];
function cosAng(x, a, j, b) { const u = sub(pos(x, a), pos(x, j)), v = sub(pos(x, b), pos(x, j)); return dot(u, v) / (norm(u) * norm(v)); }

// 좌표 목록 [{ t: 0 결합 | 1 각 | 2 비틀림, a: 원자 번호들 }] 또는 null(쓸 수 없음)
export function primitives(x, els) {
  const N = els.length, nb = Array.from({ length: N }, () => []), list = [];
  const rc = els.map(e => (PT[e] ? PT[e].rc : 1.5) / BOHR);
  for (let i = 0; i < N; i++) for (let j = i + 1; j < N; j++) {
    if (norm(sub(pos(x, i), pos(x, j))) < 1.3 * (rc[i] + rc[j])) { nb[i].push(j); nb[j].push(i); list.push({ t: 0, a: [i, j] }); }
  }
  // 한 조각인지
  const seen = new Uint8Array(N), st = [0]; seen[0] = 1;
  while (st.length) { const i = st.pop(); for (const j of nb[i]) if (!seen[j]) { seen[j] = 1; st.push(j); } }
  if (seen.some(v => !v)) return null;
  const okA = (a, j, b) => cosAng(x, a, j, b) > LIN;
  for (let j = 0; j < N; j++) for (let p = 0; p < nb[j].length; p++) for (let q = p + 1; q < nb[j].length; q++) {
    const a = nb[j][p], b = nb[j][q];
    if (okA(a, j, b)) list.push({ t: 1, a: [a, j, b] });
  }
  for (let j = 0; j < N; j++) for (const k of nb[j]) {
    if (k < j) continue;
    for (const i of nb[j]) {
      if (i === k || !okA(i, j, k)) continue;
      for (const l of nb[k]) if (l !== j && l !== i && okA(j, k, l)) list.push({ t: 2, a: [i, j, k, l] });
    }
  }
  // 이웃이 셋인 원자의 면 밖 비틀림 (a, b, j, c)
  for (let j = 0; j < N; j++) if (nb[j].length === 3) {
    const [a, b, c] = nb[j];
    if (okA(a, b, j) && okA(b, j, c) && cosAng(x, a, b, j) < -LIN) list.push({ t: 2, a: [a, b, j, c] });
  }
  return list;
}

// 좌표 값 q와 B 행렬 (m×3N, 행 우선)
export function evalPrims(x, list) {
  const m = list.length, n = x.length, q = new Float64Array(m), B = new Float64Array(m * n);
  const put = (r, i, v) => { B[r * n + 3 * i] += v[0]; B[r * n + 3 * i + 1] += v[1]; B[r * n + 3 * i + 2] += v[2]; };
  list.forEach((p, r) => {
    const A = p.a;
    if (p.t === 0) {
      const u = sub(pos(x, A[0]), pos(x, A[1])), d = norm(u), e = u.map(v => v / d);
      q[r] = d; put(r, A[0], e); put(r, A[1], e.map(v => -v));
    } else if (p.t === 1) {
      const [i, j, k] = A, u = sub(pos(x, i), pos(x, j)), v = sub(pos(x, k), pos(x, j)), lu = norm(u), lv = norm(v);
      const c = Math.max(-1, Math.min(1, dot(u, v) / (lu * lv))), s = Math.sqrt(Math.max(1e-12, 1 - c * c));
      q[r] = Math.acos(c);
      const bi = [0, 1, 2].map(t => (c * u[t] / lu - v[t] / lv) / (lu * s)), bk = [0, 1, 2].map(t => (c * v[t] / lv - u[t] / lu) / (lv * s));
      put(r, i, bi); put(r, k, bk); put(r, j, bi.map((_, t) => -bi[t] - bk[t]));
    } else {
      const [i, j, k, l] = A, F = sub(pos(x, i), pos(x, j)), G = sub(pos(x, j), pos(x, k)), H = sub(pos(x, l), pos(x, k));
      const Av = cross(F, G), Bv = cross(H, G), A2 = Math.max(1e-12, dot(Av, Av)), B2 = Math.max(1e-12, dot(Bv, Bv)), lg = norm(G);
      q[r] = Math.atan2(dot(cross(Bv, Av), G) / lg, dot(Av, Bv));
      const fg = dot(F, G), hg = dot(H, G);
      put(r, i, Av.map(v => -lg / A2 * v)); put(r, l, Bv.map(v => lg / B2 * v));
      put(r, j, [0, 1, 2].map(t => lg / A2 * Av[t] + fg / (A2 * lg) * Av[t] - hg / (B2 * lg) * Bv[t]));
      put(r, k, [0, 1, 2].map(t => -lg / B2 * Bv[t] - fg / (A2 * lg) * Av[t] + hg / (B2 * lg) * Bv[t]));
    }
  });
  return { q, B };
}

const wrap = v => { while (v > Math.PI) v -= 2 * Math.PI; while (v <= -Math.PI) v += 2 * Math.PI; return v; };
function qdiff(list, a, b) { const d = new Float64Array(list.length); for (let r = 0; r < d.length; r++) d[r] = list[r].t === 2 ? wrap(a[r] - b[r]) : a[r] - b[r]; return d; }

// G = BBᵀ 의 유사 역행렬과 투영 P = GG⁺, 계수(rank)
function ginv(B, m, n) {
  const G = new Float64Array(m * m);
  for (let a = 0; a < m; a++) for (let b = a; b < m; b++) { let s = 0; const oa = a * n, ob = b * n; for (let i = 0; i < n; i++) s += B[oa + i] * B[ob + i]; G[a * m + b] = G[b * m + a] = s; }
  const { d, V } = symEig(G, m), Gi = new Float64Array(m * m), P = new Float64Array(m * m);
  let rank = 0;
  for (let k = 0; k < m; k++) {
    if (d[k] < 1e-6) continue;
    rank++;
    const w = 1 / d[k];
    for (let a = 0; a < m; a++) { const va = V[a * m + k]; if (!va) continue; for (let b = 0; b < m; b++) { const t = va * V[b * m + k]; Gi[a * m + b] += w * t; P[a * m + b] += t; } }
  }
  return { Gi, P, rank };
}
const matVec = (M, v, m, n) => { const o = new Float64Array(m); for (let a = 0; a < m; a++) { let s = 0; for (let i = 0; i < n; i++) s += M[a * n + i] * v[i]; o[a] = s; } return o; };
const matTVec = (M, v, m, n) => { const o = new Float64Array(n); for (let a = 0; a < m; a++) { const w = v[a]; if (!w) continue; for (let i = 0; i < n; i++) o[i] += M[a * n + i] * w; } return o; };

// 내부 좌표 걸음 dq를 직교 좌표로: 되풀이(25번), 안 되면 1차 걸음
function backTransform(x0, q0, dq, list) {
  const m = list.length, n = x0.length;
  let x = Float64Array.from(x0), first = null, prev = Infinity;
  const target = Float64Array.from(q0, (v, r) => v + dq[r]);
  for (let it = 0; it < 25; it++) {
    const { q, B } = evalPrims(x, list), { Gi } = ginv(B, m, n);
    const dx = matTVec(B, matVec(Gi, qdiff(list, target, q), m, m), m, n);
    let rms = 0; for (let i = 0; i < n; i++) { x[i] += dx[i]; rms += dx[i] * dx[i]; }
    rms = Math.sqrt(rms / n);
    if (!first) first = Float64Array.from(x);
    if (rms < 1e-7) return x;
    if (rms > prev * 2 || !Number.isFinite(rms)) return first;
    prev = rms;
  }
  return first;
}

export async function minimizeAb(f, x0, els, opt = {}) {
  const { gtol = 4.5e-4 / BOHR, maxIter = 100, keep = 0, log = null } = opt;
  const N = els.length, n = 3 * N, gtolB = gtol * BOHR;
  const fB = async (xb, gb) => { const ga = new Float64Array(n), E = await f(toA(xb), ga); for (let i = 0; i < n; i++) gb[i] = ga[i] * BOHR; return E; };
  let x = Float64Array.from(x0, v => v / BOHR), g = new Float64Array(n), E = await fB(x, g);
  const rec = recorder(keep);
  rec.snap(0, toA(x), E, gmaxOf(g) / BOHR);
  const finish = (res) => ({ x: toA(res.x), E: res.E, gmax: gmaxOf(res.g) / BOHR, grms: grmsOf(res.g) / BOHR, iter: res.it, converged: res.converged, frames: rec.frames() });
  const need = N === 2 ? 1 : 3 * N - 6;
  let list = N >= 2 ? primitives(x, els) : null;
  const setup = () => {
    if (!list) return null;
    const m = list.length, { q, B } = evalPrims(x, list), gi = ginv(B, m, n);
    if (gi.rank < need) return null;
    return { m, q, B, ...gi, gq: matVec(gi.Gi, matVec(B, g, m, n), m, m) };
  };
  let S = setup();
  if (!S) return finish(await minimizeCart(fB, x, E, g, els, { gtolB, maxIter, log }, rec, 0));
  // 모형 헤세를 내부 좌표로: H_q = G⁺ B H_x Bᵀ G⁺, 그리고 P H P + 1000 (1 − P)
  const modelQ = () => {
    const { m, B, Gi } = S, Hx = lindhHessian(x, els);
    const GB = new Float64Array(m * n);   // G⁺B
    for (let a = 0; a < m; a++) for (let b = 0; b < m; b++) { const w = Gi[a * m + b]; if (!w) continue; for (let i = 0; i < n; i++) GB[a * n + i] += w * B[b * n + i]; }
    const T = new Float64Array(m * n);    // G⁺B H_x
    for (let a = 0; a < m; a++) for (let i = 0; i < n; i++) { const w = GB[a * n + i]; if (!w) continue; for (let j = 0; j < n; j++) T[a * n + j] += w * Hx[i * n + j]; }
    const H = new Float64Array(m * m);
    for (let a = 0; a < m; a++) for (let b = a; b < m; b++) { let s = 0; for (let j = 0; j < n; j++) s += T[a * n + j] * GB[b * n + j]; H[a * m + b] = H[b * m + a] = s; }
    return project(H);
  };
  const project = (H) => {
    const { m, P } = S, PH = new Float64Array(m * m), out = new Float64Array(m * m);
    for (let a = 0; a < m; a++) for (let c = 0; c < m; c++) { const w = P[a * m + c]; if (!w) continue; for (let b = 0; b < m; b++) PH[a * m + b] += w * H[c * m + b]; }
    for (let a = 0; a < m; a++) for (let b = 0; b < m; b++) { let s = 0; for (let c = 0; c < m; c++) s += PH[a * m + c] * P[c * m + b]; out[a * m + b] = s + 1000 * ((a === b ? 1 : 0) - P[a * m + b]); }
    return out;
  };
  let H = modelQ(), it = 0, converged = gmaxOf(g) < gtolB, trust = 0.3, fails = 0, resets = 0;
  const gn = new Float64Array(n);
  while (!converged && it < maxIter) {
    const { m } = S;
    // 걸음
    const { d, V } = symEig(Float64Array.from(H), m), dq = new Float64Array(m);
    for (let k = 0; k < m; k++) {
      let p = 0; for (let a = 0; a < m; a++) p += V[a * m + k] * S.gq[a];
      const lam = Math.max(Math.abs(d[k]), 1e-4);
      for (let a = 0; a < m; a++) dq[a] -= p / lam * V[a * m + k];
    }
    let mx = 0; for (const v of dq) mx = Math.max(mx, Math.abs(v));
    const sc = mx > trust ? trust / mx : 1;
    for (let a = 0; a < m; a++) dq[a] *= sc;
    let pred = 0; for (let a = 0; a < m; a++) { let s = 0; for (let b = 0; b < m; b++) s += H[a * m + b] * dq[b]; pred += S.gq[a] * dq[a] + 0.5 * dq[a] * s; }
    const xn = backTransform(x, S.q, dq, list);
    gn.fill(0);
    const En = await fB(xn, gn);
    if (!(Number.isFinite(En) && En < E + 1e-9)) {
      if (log) log({ it, E: En, rejected: true, trust });
      trust *= 0.5;
      if (++fails > 4) { if (resets++ < 2) { H = modelQ(); trust = 0.3; fails = 0; continue; } break; }
      continue;
    }
    it++; fails = 0;
    const dE = E - En, ratio = (En - E) / (pred || -1e-30);
    const old = S;
    x = Float64Array.from(xn); g.set(gn); E = En;
    // 좌표 목록이 그대로 쓸 만한지(각이 일직선에 가까워지면 다시 만든다)
    const stale = list.some(p => (p.t === 1 && cosAng(x, ...p.a) <= LIN) || (p.t === 2 && (cosAng(x, p.a[0], p.a[1], p.a[2]) <= LIN || cosAng(x, p.a[1], p.a[2], p.a[3]) <= LIN)));
    if (stale) {
      list = primitives(x, els); S = setup();
      if (!S) { rec.snap(it, toA(x), E, gmaxOf(g) / BOHR); return finish(await minimizeCart(fB, x, E, g, els, { gtolB, maxIter, log }, rec, it)); }
      H = modelQ();
    } else {
      S = setup();
      const s = qdiff(list, S.q, old.q), y = new Float64Array(S.m);
      for (let a = 0; a < S.m; a++) y[a] = S.gq[a] - old.gq[a];
      bfgs(H, s, y, S.m, true);
      H = project(H);
    }
    if (ratio > 0.75 && sc < 1) trust = Math.min(0.6, trust * 2); else if (ratio < 0.25) trust = Math.max(0.02, trust * 0.5);
    rec.snap(it, toA(x), E, gmaxOf(g) / BOHR);
    const gm = gmaxOf(g);
    if (log) log({ it, E, gmax: gm, dE, ratio, trust, m: S.m });
    converged = gm < gtolB || (gm < 10 * gtolB && dE < 1e-11 && dE >= 0);
  }
  return finish({ x, E, g, it, converged });
}
