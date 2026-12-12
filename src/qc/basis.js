/* qc/basis.js — 가우스형 기저 함수: 껍질 만들기, 정규화, 점에서의 값, 격자 위 MO·밀도
   껍질 { atom, c:[x,y,z] bohr, l, pure, exps, coefs, order, nf }: coefs는 파일 그대로(정규화된 원시 함수 기준).
   함수 순서(파일과 같게):
     Cartesian  d: xx yy zz xy xz yz     f: xxx yyy zzz xyy xxy xxz xzz yzz yyz xyz
                g(Molden): xxxx yyyy zzzz xxxy xxxz xyyy yyyz xzzz yzzz xxyy xxzz yyzz xxyz xyyz xyzz
                g(fchk):   zzzz yzzz yyzz yyyz yyyy xzzz xyzz xyyz xyyy xxzz xxyz xxyy xxxz xxxy xxxx
     순수(구면) 함수: m = 0, +1, −1, +2, −2, … (c0 c1 s1 c2 s2 …), 부호는 Helgaker 등의 실수 고체 조화 함수
     (Molecular Electronic-Structure Theory, 식 6.4.47–6.4.50)
   정규화: 원시 함수는 x^l 꼴이 1이 되게, 묶음(contraction)도 다시 1로. Cartesian 함수는 성분마다 따로 1로(cartNorm 'each',
   Molden·PySCF·fchk 관례). 다른 관례(모든 성분이 x^l의 정규화 상수를 같이 쓰는 'xl')도 고를 수 있다 — 읽은 MO가
   정규 직교가 아니면 앱이 다른 쪽을 시험한다(qc/ints.js orthoCheck). */
import { engineError } from '../engine/errors.js';   // util.js(주기율표)를 끌어오지 않게: 계산 작업자 번들을 가볍게

const fact = n => { let r = 1; for (let k = 2; k <= n; k++) r *= k; return r; };
const dfact = n => { let r = 1; for (let k = n; k > 1; k -= 2) r *= k; return r; };   // n!!, (−1)!! = 1
const binom = (n, k) => (k < 0 || k > n ? 0 : fact(n) / (fact(k) * fact(n - k)));

const ORD = {
  0: [[0, 0, 0]],
  1: [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
  2: [[2, 0, 0], [0, 2, 0], [0, 0, 2], [1, 1, 0], [1, 0, 1], [0, 1, 1]],
  3: [[3, 0, 0], [0, 3, 0], [0, 0, 3], [1, 2, 0], [2, 1, 0], [2, 0, 1], [1, 0, 2], [0, 1, 2], [0, 2, 1], [1, 1, 1]],
  4: [[4, 0, 0], [0, 4, 0], [0, 0, 4], [3, 1, 0], [3, 0, 1], [1, 3, 0], [0, 3, 1], [1, 0, 3], [0, 1, 3], [2, 2, 0], [2, 0, 2], [0, 2, 2], [2, 1, 1], [1, 2, 1], [1, 1, 2]],
};
const ORD_G_FCHK = [[0, 0, 4], [0, 1, 3], [0, 2, 2], [0, 3, 1], [0, 4, 0], [1, 0, 3], [1, 1, 2], [1, 2, 1], [1, 3, 0], [2, 0, 2], [2, 1, 1], [2, 2, 0], [3, 0, 1], [3, 1, 0], [4, 0, 0]];
export const MAXL = 4;
export const cartOrder = (l, order) => (l === 4 && order === 'fchk' ? ORD_G_FCHK : ORD[l]);
export const mOrder = l => { const m = [0]; for (let k = 1; k <= l; k++) m.push(k, -k); return m; };

export function makeShell(atom, c, l, pure, exps, coefs, order) {
  if (!(l >= 0 && l <= MAXL)) throw engineError(`l = ${l}인 껍질은 아직 다룰 수 없어요 (g 함수, l = 4까지)`, 'qcShell', { l });
  pure = !!pure && l >= 2;
  return { atom, c: [+c[0], +c[1], +c[2]], l, pure, exps: Float64Array.from(exps), coefs: Float64Array.from(coefs), order: order || 'molden', nf: pure ? 2 * l + 1 : (l + 1) * (l + 2) / 2 };
}

// 각 성분의 '각도 겹침' M_kk' = Π (n_d − 1)!! / (2l − 1)!!  (n_d = a_d + a'_d, 하나라도 홀수면 0). 지수와 무관
export function angMetric(comps, l) {
  const n = comps.length, M = new Float64Array(n * n), d = dfact(2 * l - 1);
  for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) {
    const a = comps[i], b = comps[j];
    let v = 1;
    for (let k = 0; k < 3; k++) { const s = a[k] + b[k]; if (s % 2) { v = 0; break; } v *= dfact(s - 1); }
    M[i * n + j] = v / d;
  }
  return M;
}

// 실수 고체 조화 함수 → Cartesian 단항식 계수. 행: m 순서(0, +1, −1, …), 열: ORD[l]. 행마다 정규화
const PURE = new Map();
export function pureMatrix(l) {
  if (PURE.has(l)) return PURE.get(l);
  const comps = ORD[l], nc = comps.length, key = (a, b, c) => comps.findIndex(q => q[0] === a && q[1] === b && q[2] === c);
  const ms = mOrder(l), T = new Float64Array(ms.length * nc), M = angMetric(comps, l);
  ms.forEach((m, r) => {
    const am = Math.abs(m), vm = m < 0 ? 0.5 : 0;
    const N = Math.sqrt(2 * fact(l + am) * fact(l - am) / (m === 0 ? 2 : 1)) / (2 ** am * fact(l));
    for (let t = 0; t <= Math.floor((l - am) / 2); t++) for (let u = 0; u <= t; u++) {
      for (let v2 = 2 * vm; v2 <= 2 * (Math.floor(am / 2 - vm) + vm) + 1e-9; v2 += 2) {
        const v = v2 / 2;
        const C = (-1) ** Math.round(t + v - vm) * 0.25 ** t * binom(l, t) * binom(l - t, am + t) * binom(t, u) * binom(am, Math.round(v2));
        const ax = Math.round(2 * t + am - 2 * (u + v)), ay = Math.round(2 * (u + v)), az = l - 2 * t - am;
        T[r * nc + key(ax, ay, az)] += N * C;
      }
    }
    let s = 0;
    for (let i = 0; i < nc; i++) for (let j = 0; j < nc; j++) s += T[r * nc + i] * T[r * nc + j] * M[i * nc + j];
    const k = 1 / Math.sqrt(s);
    for (let i = 0; i < nc; i++) T[r * nc + i] *= k;
  });
  const out = { T, comps, nf: ms.length, nc };
  PURE.set(l, out);
  return out;
}

/* 껍질 준비: 반지름 쪽 무게 w(원시 정규화·묶음 정규화 포함), 단항식 목록 comps, 함수→단항식 행렬 U(nf×nc)
   cartNorm: 'each'(성분마다 1) | 'xl'(x^l 정규화를 같이 씀) */
export function prepShell(sh, cartNorm = 'each') {
  const l = sh.l, n = sh.exps.length, d2l = dfact(2 * l - 1);
  const N = Array.from(sh.exps, a => (2 * a / Math.PI) ** 0.75 * (4 * a) ** (l / 2) / Math.sqrt(d2l));
  let s = 0;
  for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) {
    const p = sh.exps[i] + sh.exps[j];
    s += sh.coefs[i] * sh.coefs[j] * N[i] * N[j] * d2l / (2 * p) ** l * (Math.PI / p) ** 1.5;
  }
  const k = s > 0 ? 1 / Math.sqrt(s) : 0;
  const w = Float64Array.from(N, (v, i) => v * sh.coefs[i] * k);
  let comps, U, nc;
  if (sh.pure) { const P = pureMatrix(l); comps = P.comps; U = P.T; nc = P.nc; }
  else {
    comps = cartOrder(l, sh.order); nc = comps.length; U = new Float64Array(nc * nc);
    const M = angMetric(comps, l);
    for (let i = 0; i < nc; i++) U[i * nc + i] = cartNorm === 'xl' ? 1 : 1 / Math.sqrt(M[i * nc + i]);
  }
  let amin = Infinity; for (const a of sh.exps) if (a < amin) amin = a;
  return { l, nf: sh.nf, nc, c: sh.c, a: sh.exps, w, comps, U, amin, atom: sh.atom, pure: sh.pure,
    cx: Int8Array.from(comps, q => q[0]), cy: Int8Array.from(comps, q => q[1]), cz: Int8Array.from(comps, q => q[2]) };
}

export function prepBasis(basis, cartNorm = 'each') {
  let off = 0;
  const shells = basis.shells.map(sh => { const p = prepShell(sh, cartNorm); p.off = off; off += p.nf; return p; });
  return { shells, nbf: off, cartNorm };
}

const CUT = 46;   // e^-46 ≈ 1e-20: 이보다 작으면 그 껍질은 0으로 본다

// 점 (x,y,z) bohr에서 모든 기저 함수 값 → out(Float64Array nbf). 돌려주는 값: 0이 아닌 껍질 목록(성능용)
const PX = new Float64Array(9), PY = new Float64Array(9), PZ = new Float64Array(9), MONO = new Float64Array(15);
export function evalAO(pb, x, y, z, out, live) {
  let nl = 0;
  for (let s = 0; s < pb.shells.length; s++) {
    const sh = pb.shells[s], dx = x - sh.c[0], dy = y - sh.c[1], dz = z - sh.c[2], r2 = dx * dx + dy * dy + dz * dz;
    if (sh.amin * r2 > CUT) { for (let f = 0; f < sh.nf; f++) out[sh.off + f] = 0; continue; }
    let R = 0;
    for (let i = 0; i < sh.a.length; i++) { const e = sh.a[i] * r2; if (e < CUT + 10) R += sh.w[i] * Math.exp(-e); }
    const l = sh.l;
    if (l === 0) { out[sh.off] = R; if (live) live[nl++] = s; continue; }
    if (l === 1 && !sh.pure) { out[sh.off] = R * dx * sh.U[0]; out[sh.off + 1] = R * dy * sh.U[4]; out[sh.off + 2] = R * dz * sh.U[8]; if (live) live[nl++] = s; continue; }
    PX[0] = PY[0] = PZ[0] = 1;
    for (let k = 1; k <= l; k++) { PX[k] = PX[k - 1] * dx; PY[k] = PY[k - 1] * dy; PZ[k] = PZ[k - 1] * dz; }
    for (let k = 0; k < sh.nc; k++) MONO[k] = PX[sh.cx[k]] * PY[sh.cy[k]] * PZ[sh.cz[k]];
    for (let f = 0; f < sh.nf; f++) {
      let v = 0;
      if (sh.pure) for (let k = 0; k < sh.nc; k++) v += sh.U[f * sh.nc + k] * MONO[k];
      else v = sh.U[f * sh.nc + f] * MONO[f];
      out[sh.off + f] = R * v;
    }
    if (live) live[nl++] = s;
  }
  return nl;
}

/* 격자: spec { origin:[x,y,z], axes:[[..],[..],[..]], n:[n1,n2,n3] } (bohr). 값의 순서는 cube 파일처럼 z가 가장 빨리 바뀐다.
   tick(분율)은 작업자에서 진행률·취소에 쓴다(없어도 된다) */
export function gridPoint(spec, i, j, k) {
  const o = spec.origin, a = spec.axes;
  return [o[0] + i * a[0][0] + j * a[1][0] + k * a[2][0], o[1] + i * a[0][1] + j * a[1][1] + k * a[2][1], o[2] + i * a[0][2] + j * a[1][2] + k * a[2][2]];
}

// MO 하나: coef(Float64Array nbf)
export async function orbitalGrid(pb, coef, spec, tick) {
  const [n1, n2, n3] = spec.n, out = new Float32Array(n1 * n2 * n3), ao = new Float64Array(pb.nbf), live = new Int32Array(pb.shells.length);
  for (let i = 0; i < n1; i++) {
    for (let j = 0; j < n2; j++) for (let k = 0; k < n3; k++) {
      const p = gridPoint(spec, i, j, k), nl = evalAO(pb, p[0], p[1], p[2], ao, live);
      let v = 0;
      for (let q = 0; q < nl; q++) { const sh = pb.shells[live[q]]; for (let f = sh.off; f < sh.off + sh.nf; f++) v += coef[f] * ao[f]; }
      out[(i * n2 + j) * n3 + k] = v;
    }
    if (tick) await tick((i + 1) / n1);
  }
  return out;
}

// 전자 밀도: sets = [{ C: Float64Array(nmo·nbf), occ: [..] }, …] (α, β 따로 넣어도 된다)
export function occupied(sets, nbf) {
  const rows = [], ws = [];
  for (const s of sets) if (s) s.occ.forEach((o, i) => { if (o > 1e-8) { rows.push(s.C.subarray(i * nbf, (i + 1) * nbf)); ws.push(o); } });
  return { rows, ws };
}
export async function densityGrid(pb, sets, spec, tick) {
  const [n1, n2, n3] = spec.n, out = new Float32Array(n1 * n2 * n3), ao = new Float64Array(pb.nbf), live = new Int32Array(pb.shells.length);
  const { rows, ws } = occupied(sets, pb.nbf);
  for (let i = 0; i < n1; i++) {
    for (let j = 0; j < n2; j++) for (let k = 0; k < n3; k++) {
      const p = gridPoint(spec, i, j, k), nl = evalAO(pb, p[0], p[1], p[2], ao, live);
      let rho = 0;
      for (let o = 0; o < rows.length; o++) {
        const C = rows[o];
        let v = 0;
        for (let q = 0; q < nl; q++) { const sh = pb.shells[live[q]]; for (let f = sh.off; f < sh.off + sh.nf; f++) v += C[f] * ao[f]; }
        rho += ws[o] * v * v;
      }
      out[(i * n2 + j) * n3 + k] = rho;
    }
    if (tick) await tick((i + 1) / n1);
  }
  return out;
}
