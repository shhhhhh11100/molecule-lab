/* ff/mmff.js — MMFF94 역장: 항 목록 만들기(매개변수 + 경험식)와 에너지·기울기
   항과 식은 RDKit(ForceField/MMFF, GraphMol/ForceFieldHelpers/MMFF/Builder.cpp, BSD-3-Clause)과 같다.
   단위: 좌표 Å, 에너지 kcal/mol, 기울기 kcal/mol/Å.
   정한 것: 조각(이어지지 않은 분자)끼리의 비결합 상호작용은 넣지 않는다(RDKit 기본값 ignoreInterfragInteractions=true와 같음).
            유전 상수 1, 거리 비례 아님(MMFF 기본). 비결합 차단 거리 없음.
   build(m) → sys { n, types, charges, terms: { bond, angle, stbn, oop, tor, vdw, ele }, z, mass }
   energy(sys, x, g?) → { total, parts } : x는 Float64Array(3n), g가 있으면 기울기를 더해 넣는다 */
import { perceive } from './typing.js';
import { prop, covrad, bndk, hl, bondParams, angleParams, stbnParams, dfsbParams, oopParams, torParams, vdwOf, vdwHead } from './params.js';
import { components } from '../engine/mol.js';

export const KC = 143.9325;               // mdyn·Å → kcal/mol
const D2R = Math.PI / 180, R2D = 180 / Math.PI;
const MASS = { 1: 1.008, 6: 12.011, 7: 14.007, 8: 15.999, 9: 18.998, 15: 30.974, 16: 32.06, 17: 35.45, 35: 79.904, 53: 126.904 };
export const TERM_KEYS = ['bond', 'angle', 'stbn', 'oop', 'tor', 'vdw', 'ele'];

const row = z => (z >= 3 && z <= 10 ? 1 : z >= 11 && z <= 18 ? 2 : z >= 19 && z <= 36 ? 3 : z >= 37 && z <= 54 ? 4 : 0);
const rowHL = z => { let r = z === 2 ? 1 : z >= 3 && z <= 10 ? 2 : z >= 11 && z <= 18 ? 3 : z >= 19 && z <= 36 ? 4 : z >= 37 && z <= 54 ? 5 : 0; if ((z >= 21 && z <= 30) || (z >= 39 && z <= 48)) r *= 10; return r; };

export function build(m) {
  const P = perceive(m), { n, z, nb, types } = P;
  const has = (i, j) => P.bk(i, j) >= 0;

  // 결합 신축 매개변수 (표 → 경험식: Schomaker–Stevenson 길이, Badger 규칙 힘 상수)
  const bondCache = new Map();
  function bondPar(i, j) {
    const k = i < j ? i * n + j : j * n + i;
    if (bondCache.has(k)) return bondCache.get(k);
    const bt = P.bondType(i, j);
    let p = bondParams(bt, types[i], types[j]);
    if (!p) {
      const c1 = covrad(z[i]), c2 = covrad(z[j]);
      const c = z[i] === 1 || z[j] === 1 ? 0.05 : 0.085;
      const r0 = c1.r0 + c2.r0 - c * Math.pow(Math.abs(c1.chi - c2.chi), 1.4);
      const bk = bndk(z[i], z[j]);
      let kb;
      if (bk) kb = bk.kb * Math.pow(bk.r0 / r0, 6);
      else { const h = hl(rowHL(z[i]), rowHL(z[j])); kb = Math.pow(10, -(r0 - h.a) / h.d); }
      p = { kb, r0, empirical: true };
    }
    p = { ...p, bt };
    bondCache.set(k, p);
    return p;
  }
  // 3·4원 고리 안의 각인지
  function ring34(i, j, k) {
    if (!has(i, j) || !has(j, k)) return 0;
    if (has(k, i)) return 3;
    for (const a of nb[i]) if (a !== j && nb[k].includes(a)) return 4;
    return 0;
  }
  // 4·5원 고리 안의 비틀림인지 (RDKit: l–i 결합이면 4, i의 이웃(j 빼고)과 l의 이웃(k 빼고)이 겹치면 5)
  function ring45(i, j, k, l) {
    if (has(l, i)) return 4;
    const s1 = nb[i].filter(a => a !== j), s2 = new Set(nb[l].filter(a => a !== k));
    return s1.some(a => s2.has(a)) ? 5 : 0;
  }
  const angleType = (i, j, k) => {
    const s = P.bondType(i, j) + P.bondType(j, k), r = ring34(i, j, k);
    return r ? r + (s ? s + r - 2 : 0) : s;
  };
  // 각 굽힘 매개변수 (표 → 경험식). ka가 0인 표 값은 θ0만 쓰고 ka는 경험식
  function anglePar(i, j, k) {
    const at = angleType(i, j, k), pj = prop(types[j]);
    let p = angleParams(at, types[i], types[j], types[k]);
    if (!p || Math.abs(p.ka) < 1e-10) {
      const b1 = bondPar(i, j), b2 = bondPar(j, k), ringSize = ring34(i, j, k);
      let theta0;
      if (!p) {
        theta0 = 120;
        if (pj.crd === 4) theta0 = 109.45;
        else if (pj.crd === 2) { if (z[j] === 8) theta0 = 105; else if (pj.linh === 1) theta0 = 180; }
        else if (pj.crd === 3 && pj.val === 3 && pj.mltb === 0) theta0 = z[j] === 7 ? 107 : 92;
        if (ringSize === 3) theta0 = 60; else if (ringSize === 4) theta0 = 90;
      } else theta0 = p.theta0;
      const ZZ = { 1: 1.395, 6: 2.494, 7: 2.711, 8: 3.045, 9: 2.847, 14: 2.35, 15: 2.35, 16: 2.98, 17: 2.909, 35: 3.017, 53: 3.086 };
      const CC = { 6: 1.016, 7: 1.113, 8: 1.337, 14: 0.811, 15: 1.068, 16: 1.249, 17: 1.078 };
      const r1 = b1.r0, r2 = b2.r0, Dd = (r1 - r2) ** 2 / (r1 + r2) ** 2, th = theta0 * D2R;
      let beta = 1.75;
      if (ringSize === 4) beta *= 0.85; else if (ringSize === 3) beta *= 0.05;
      const ka = beta * (ZZ[z[i]] || 0) * (CC[z[j]] || 0) * (ZZ[z[k]] || 0) / ((r1 + r2) * th * th * Math.exp(2 * Dd));
      p = { ka, theta0, empirical: true };
    }
    return { ...p, at };
  }

  const T = { bond: [], angle: [], stbn: [], oop: [], tor: [], vdw: [], ele: [] };
  for (const b of m.bonds) {
    const p = bondPar(b.a, b.b);
    T.bond.push({ i: b.a, j: b.b, kb: p.kb, r0: p.r0 });
  }
  for (let j = 0; j < n; j++) {
    if (nb[j].length <= 1) continue;
    const pj = prop(types[j]), L = nb[j];
    for (let x = 0; x < L.length; x++) for (let y = x + 1; y < L.length; y++) {
      const i = L[x], k = L[y], a = anglePar(i, j, k);
      T.angle.push({ i, j, k, ka: a.ka, theta0: a.theta0, linear: !!pj.linh });
      if (pj.linh) continue;
      // 신축-굽힘
      const b1 = bondPar(i, j), b2 = bondPar(j, k), ti = types[i], tk = types[k];
      const bt1 = b1.bt, bt2 = b2.bt;
      const sbt = sbType(a.at, ti <= tk ? bt1 : bt2, ti < tk ? bt2 : bt1);
      let [swap, s] = stbnParams(sbt, bt1, bt2, ti, types[j], tk);
      if (!s) [swap, s] = dfsbParams(row(z[i]), row(z[j]), row(z[k]));
      if (!s || (Math.abs(s.kIJK) < 1e-10 && Math.abs(s.kKJI) < 1e-10)) continue;
      T.stbn.push({ i, j, k, kIJK: swap ? s.kKJI : s.kIJK, kKJI: swap ? s.kIJK : s.kKJI, r1: b1.r0, r2: b2.r0, theta0: a.theta0 });
    }
  }
  // 면 밖 굽힘: 이웃이 셋인 원자마다 세 방향
  for (let j = 0; j < n; j++) {
    if (nb[j].length !== 3) continue;
    const [i, k, l] = nb[j], ko = oopParams(types[i], types[j], types[k], types[l]);
    if (ko === null) continue;
    T.oop.push({ i, j, k, l, koop: ko }, { i, j, k: l, l: k, koop: ko }, { i: k, j, k: l, l: i, koop: ko });
  }
  // 비틀림: 가운데 결합의 두 원자가 말단이 아니고 삼중 결합에 없으며 sp2·sp3
  const inTriple = i => nb[i].some(a => P.bt(i, a) === 3);
  // RDKit 혼성: 이웃 수 + 비공유 전자쌍 수가 3(sp2)·4(sp3)일 때만. 알렌·CO₂의 가운데 원자(sp), 5·6배위(sp3d…)는 뺀다
  const VE = { 1: 1, 6: 4, 7: 5, 8: 6, 9: 7, 15: 5, 16: 6, 17: 7, 35: 7, 53: 7 };
  const sp2or3 = i => { const c = nb[i].length + Math.max(0, Math.floor((VE[z[i]] - P.q[i] - P.kval[i]) / 2)); return c === 3 || c === 4; };
  for (const b of m.bonds) {
    const j = b.a, k = b.b;
    if (nb[j].length < 2 || nb[k].length < 2 || inTriple(j) || inTriple(k) || !sp2or3(j) || !sp2or3(k)) continue;
    for (const i of nb[j]) {
      if (i === k) continue;
      for (const l of nb[k]) {
        if (l === j || l === i) continue;
        const p = torPar(i, j, k, l);
        if (p) T.tor.push({ i, j, k, l, V1: p.V1, V2: p.V2, V3: p.V3 });
      }
    }
  }
  function torPar(i, j, k, l) {
    const bjk = P.bondType(j, k), bij = P.bondType(i, j), bkl = P.bondType(k, l);
    let t1 = bjk, t2 = 0;
    if (bjk === 0 && P.bt(j, k) === 1 && (bij === 1 || bkl === 1)) t1 = 2;
    const size = ring45(i, j, k, l);
    if (size === 4 && !(has(i, k) || has(j, l))) { t2 = t1; t1 = 4; }
    else if (size === 5 && [i, j, k, l].some(a => types[a] === 1)) { t2 = t1; t1 = 5; }
    let [, p] = torParams(t1, t2, types[i], types[j], types[k], types[l]);
    if (!p) p = torEmpirical(j, k);
    if (Math.abs(p.V1) < 1e-10 && Math.abs(p.V2) < 1e-10 && Math.abs(p.V3) < 1e-10) return null;
    return p;
  }
  function torEmpirical(j, k) {
    const pj = prop(types[j]), pk = prop(types[k]), zz = [z[j], z[k]];
    const U = [0, 0], V = [0, 0], W = [0, 0];
    zz.forEach((Z, x) => {
      if (Z === 6) { U[x] = 2; V[x] = 2.12; } else if (Z === 7) { U[x] = 2; V[x] = 1.5; }
      else if (Z === 8) { U[x] = 2; V[x] = 0.2; W[x] = 2; } else if (Z === 14) { U[x] = 1.25; V[x] = 1.22; }
      else if (Z === 15) { U[x] = 1.25; V[x] = 2.4; } else if (Z === 16) { U[x] = 1.25; V[x] = 0.49; W[x] = 8; }
    });
    const N = (pj.crd - 1) * (pk.crd - 1), out = { V1: 0, V2: 0, V3: 0 }, kbo = P.bt(j, k), aromBond = P.aromBond[P.bk(j, k)];
    const sqU = Math.sqrt(U[0] * U[1]), v3 = () => Math.sqrt(V[0] * V[1]) / N;
    const zero = p => (p.crd === 3 && (p.val === 4 || p.val === 34 || p.mltb)) || (p.crd === 2 && (p.val === 3 || p.mltb));
    if (pj.linh || pk.linh) return out;
    if (P.isAromType(types[j]) && P.isAromType(types[k]) && aromBond) {
      const beta = (pj.val === 3 && pk.val === 4) || (pj.val === 4 && pk.val === 3) ? 3 : 6;
      out.V2 = beta * (!pj.pilp && !pk.pilp ? 0.5 : 0.3) * sqU;
    } else if (kbo === 2) out.V2 = 6 * (pj.mltb === 2 && pk.mltb === 2 ? 1 : 0.4) * sqU;
    else if (pj.crd === 4 && pk.crd === 4) out.V3 = v3();
    else if (pj.crd === 4 && pk.crd !== 4) { if (!zero(pk)) out.V3 = v3(); }
    else if (pk.crd === 4 && pj.crd !== 4) { if (!zero(pj)) out.V3 = v3(); }
    else if ((kbo === 1 && pj.mltb && pk.mltb) || (pj.mltb && pk.pilp) || (pj.pilp && pk.mltb)) {
      const both2 = row(zz[0]) === 2 && row(zz[1]) === 2;
      if (pj.pilp && pk.pilp) { /* 0 */ }
      else if (pj.pilp && pk.mltb) out.V2 = 6 * (pj.mltb === 1 ? 0.5 : both2 ? 0.3 : 0.15) * sqU;
      else if (pk.pilp && pj.mltb) out.V2 = 6 * (pk.mltb === 1 ? 0.5 : both2 ? 0.3 : 0.15) * sqU;
      else if ((pj.mltb === 1 || pk.mltb === 1) && (zz[0] !== 6 || zz[1] !== 6)) out.V2 = 6 * 0.4 * sqU;
      else out.V2 = 6 * 0.15 * sqU;
    } else {
      if ((zz[0] === 8 || zz[0] === 16) && (zz[1] === 8 || zz[1] === 16)) out.V2 = -Math.sqrt(W[0] * W[1]);
      else out.V3 = v3();
    }
    return out;
  }

  // 비결합: 1-4 이상(경로 3결합 이상), 같은 조각 안만. 1-4는 정전기만 0.75배
  const dist = new Array(n * n).fill(9);
  for (let s = 0; s < n; s++) {
    dist[s * n + s] = 0;
    let front = [s];
    for (let d = 1; d <= 3 && front.length; d++) {
      const nx = [];
      for (const u of front) for (const v of nb[u]) if (dist[s * n + v] > d) { dist[s * n + v] = d; nx.push(v); }
      front = nx;
    }
  }
  const frag = components(m).id, H = vdwHead(), q = P.pchg;
  for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) {
    const d = dist[i * n + j];
    if (d < 3 || frag[i] !== frag[j]) continue;
    const vi = vdwOf(types[i]), vj = vdwOf(types[j]);
    if (vi && vj) {
      const g = (vi.Rstar - vj.Rstar) / (vi.Rstar + vj.Rstar);
      let R = 0.5 * (vi.Rstar + vj.Rstar) * (1 + (vi.DA === 2 || vj.DA === 2 ? 0 : H.B * (1 - Math.exp(-H.Beta * g * g))));
      let eps = 181.16 * vi.G * vj.G * vi.alpha * vj.alpha / ((Math.sqrt(vi.alpha / vi.N) + Math.sqrt(vj.alpha / vj.N)) * R ** 6);
      if ((vi.DA === 2 && vj.DA === 1) || (vi.DA === 1 && vj.DA === 2)) { R *= H.DARAD; eps *= H.DAEPS; }
      T.vdw.push({ i, j, R, eps });
    }
    if (Math.abs(q[i]) >= 1e-10 && Math.abs(q[j]) >= 1e-10) T.ele.push({ i, j, qq: q[i] * q[j], s: d === 3 ? 0.75 : 1 });
  }

  return { n, z, el: P.el, types, charges: q, formal: P.fchg, terms: T, mass: z.map(Z => MASS[Z]), arom: P.arom };
}

function sbType(at, b1, b2) {
  switch (at) {
    case 1: return b1 || b1 === b2 ? 1 : 2;
    case 2: return 3;
    case 4: return 4;
    case 3: return 5;
    case 5: return b1 || b1 === b2 ? 6 : 7;
    case 6: return 8;
    case 7: return b1 || b1 === b2 ? 9 : 10;
    case 8: return 11;
  }
  return 0;
}

/* ---------- 에너지와 기울기 ---------- */
const CB = -0.006981317, C2 = KC * D2R * D2R, CS = -2, C3 = 7 / 12;

// 두 점 거리와 단위 벡터
function vec(x, i, j, o) { const dx = x[3 * i] - x[3 * j], dy = x[3 * i + 1] - x[3 * j + 1], dz = x[3 * i + 2] - x[3 * j + 2]; const r = Math.hypot(dx, dy, dz); o[0] = dx; o[1] = dy; o[2] = dz; return r; }
const add = (g, i, s, v) => { g[3 * i] += s * v[0]; g[3 * i + 1] += s * v[1]; g[3 * i + 2] += s * v[2]; };
const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];

// 각 θ(라디안)와 dθ/dp1, dθ/dp3 (p2는 둘의 합의 반대). sin은 1e-8 아래로 내리지 않는다
function angleAt(x, i, j, k) {
  const a = [0, 0, 0], b = [0, 0, 0], r1 = vec(x, i, j, a), r2 = vec(x, k, j, b);
  const u = a.map(v => v / r1), w = b.map(v => v / r2);
  let c = dot(u, w); c = Math.max(-1, Math.min(1, c));
  const s = Math.max(Math.sqrt(Math.max(0, 1 - c * c)), 1e-8);
  const d1 = [0, 1, 2].map(t => -(w[t] - c * u[t]) / (r1 * s)), d3 = [0, 1, 2].map(t => -(u[t] - c * w[t]) / (r2 * s));
  return { th: Math.acos(c), c, s, d1, d3, u, w, r1, r2 };
}

export function energy(sys, x, g) {
  const T = sys.terms, parts = { bond: 0, angle: 0, stbn: 0, oop: 0, tor: 0, vdw: 0, ele: 0 }, v = [0, 0, 0];
  for (const t of T.bond) {
    const r = vec(x, t.i, t.j, v), dr = r - t.r0;
    parts.bond += 0.5 * KC * t.kb * dr * dr * (1 + CS * dr + C3 * CS * CS * dr * dr);
    if (g && r > 0) { const de = KC * t.kb * dr * (1 + 1.5 * CS * dr + 2 * C3 * CS * CS * dr * dr) / r; add(g, t.i, de, v); add(g, t.j, -de, v); }
  }
  for (const t of T.angle) {
    const A = angleAt(x, t.i, t.j, t.k);
    if (t.linear) {
      parts.angle += KC * t.ka * (1 + A.c);
      if (g) {   // dE/dcos · dcos/dp
        const K = KC * t.ka, e1 = [0, 1, 2].map(q => K * (A.w[q] - A.c * A.u[q]) / A.r1), e3 = [0, 1, 2].map(q => K * (A.u[q] - A.c * A.w[q]) / A.r2);
        add(g, t.i, 1, e1); add(g, t.k, 1, e3); add(g, t.j, -1, e1); add(g, t.j, -1, e3);
      }
      continue;
    }
    const d = A.th * R2D - t.theta0;
    parts.angle += 0.5 * C2 * t.ka * d * d * (1 + CB * d);
    if (g) {
      const de = R2D * C2 * t.ka * d * (1 + 1.5 * CB * d);
      add(g, t.i, de, A.d1); add(g, t.k, de, A.d3); add(g, t.j, -de, A.d1); add(g, t.j, -de, A.d3);
    }
  }
  for (const t of T.stbn) {
    const A = angleAt(x, t.i, t.j, t.k), d = A.th * R2D - t.theta0, dr1 = A.r1 - t.r1, dr2 = A.r2 - t.r2, c5 = KC * D2R;
    const S = t.kIJK * dr1 + t.kKJI * dr2;
    parts.stbn += c5 * d * S;
    if (g) {
      const fa = c5 * S * R2D, f1 = c5 * d * t.kIJK, f2 = c5 * d * t.kKJI;
      add(g, t.i, fa, A.d1); add(g, t.k, fa, A.d3); add(g, t.j, -fa, A.d1); add(g, t.j, -fa, A.d3);
      add(g, t.i, f1, A.u); add(g, t.j, -f1, A.u); add(g, t.k, f2, A.w); add(g, t.j, -f2, A.w);
    }
  }
  for (const t of T.oop) {
    const a = [0, 0, 0], b = [0, 0, 0], c = [0, 0, 0];
    vec(x, t.i, t.j, a); vec(x, t.k, t.j, b); const rc = vec(x, t.l, t.j, c);
    const N = cross(a, b), nN = Math.hypot(N[0], N[1], N[2]);
    if (nN < 1e-12 || rc < 1e-12) continue;
    const ch = c.map(q => q / rc);
    let s = dot(N, ch) / nN; s = Math.max(-1, Math.min(1, s));
    const chi = Math.asin(s) * R2D;
    parts.oop += 0.5 * C2 * t.koop * chi * chi;
    if (g) {
      const cosChi = Math.max(Math.sqrt(Math.max(0, 1 - s * s)), 1e-8), de = C2 * t.koop * chi * R2D / cosChi;
      const bxc = cross(b, ch), bxN = cross(b, N), cxa = cross(ch, a), Nxa = cross(N, a);
      const ga = [0, 1, 2].map(q => (bxc[q] - s * bxN[q] / nN) / nN), gb = [0, 1, 2].map(q => (cxa[q] - s * Nxa[q] / nN) / nN);
      const gc = [0, 1, 2].map(q => (N[q] / nN - s * ch[q]) / rc);
      add(g, t.i, de, ga); add(g, t.k, de, gb); add(g, t.l, de, gc);
      add(g, t.j, -de, ga); add(g, t.j, -de, gb); add(g, t.j, -de, gc);
    }
  }
  for (const t of T.tor) {
    const D = dihedralGrad(x, t.i, t.j, t.k, t.l, !!g);
    if (!D) continue;
    const c1 = Math.cos(D.phi), c2 = Math.cos(2 * D.phi), c3 = Math.cos(3 * D.phi);
    parts.tor += 0.5 * (t.V1 * (1 + c1) + t.V2 * (1 - c2) + t.V3 * (1 + c3));
    if (g && D.g) {
      const de = 0.5 * (-t.V1 * Math.sin(D.phi) + 2 * t.V2 * Math.sin(2 * D.phi) - 3 * t.V3 * Math.sin(3 * D.phi));
      add(g, t.i, de, D.g[0]); add(g, t.j, de, D.g[1]); add(g, t.k, de, D.g[2]); add(g, t.l, de, D.g[3]);
    }
  }
  for (const t of T.vdw) {
    const r = vec(x, t.i, t.j, v), R = t.R, R7 = R ** 7, r7 = r ** 7;
    const A = Math.pow(1.07 * R / (r + 0.07 * R), 7), B = 1.12 * R7 / (r7 + 0.12 * R7) - 2;
    parts.vdw += t.eps * A * B;
    if (g && r > 0) {
      const dA = -7 * A / (r + 0.07 * R), dB = -1.12 * R7 * 7 * r ** 6 / (r7 + 0.12 * R7) ** 2, de = t.eps * (dA * B + A * dB) / r;
      add(g, t.i, de, v); add(g, t.j, -de, v);
    }
  }
  for (const t of T.ele) {
    const r = vec(x, t.i, t.j, v), k = 332.0716 * t.qq * t.s;
    parts.ele += k / (r + 0.05);
    if (g && r > 0) { const de = -k / ((r + 0.05) ** 2) / r; add(g, t.i, de, v); add(g, t.j, -de, v); }
  }
  let total = 0;
  for (const k of TERM_KEYS) total += parts[k];
  return { total, parts };
}

// 이면각 φ(라디안, IUPAC 부호)와 dφ/dp (Blondel–Karplus). 세 점이 한 줄이면 null
export function dihedralGrad(x, i, j, k, l, withGrad = true) {
  const p = a => [x[3 * a], x[3 * a + 1], x[3 * a + 2]];
  const P1 = p(i), P2 = p(j), P3 = p(k), P4 = p(l);
  const b1 = [P2[0] - P1[0], P2[1] - P1[1], P2[2] - P1[2]], b2 = [P3[0] - P2[0], P3[1] - P2[1], P3[2] - P2[2]], b3 = [P4[0] - P3[0], P4[1] - P3[1], P4[2] - P3[2]];
  const mv = cross(b1, b2), nv = cross(b2, b3), m2 = dot(mv, mv), n2 = dot(nv, nv), lb2 = Math.sqrt(dot(b2, b2));
  if (m2 < 1e-16 || n2 < 1e-16 || lb2 < 1e-12) return null;
  const phi = Math.atan2(lb2 * dot(b1, nv), dot(mv, nv));
  if (!withGrad) return { phi, g: null };
  const g1 = mv.map(q => -lb2 * q / m2), g4 = nv.map(q => lb2 * q / n2);
  const f1 = dot(b1, b2) / (lb2 * lb2), f3 = dot(b3, b2) / (lb2 * lb2);
  const g2 = [0, 1, 2].map(q => -(1 + f1) * g1[q] + f3 * g4[q]);
  const g3 = [0, 1, 2].map(q => f1 * g1[q] - (1 + f3) * g4[q]);
  return { phi, g: [g1, g2, g3, g4] };
}
