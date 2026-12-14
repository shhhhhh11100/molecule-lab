/* ff/vib.js — 수치 진동수와 간이 IR (역장)
   헤세 행렬: 해석적 기울기의 중심 차분.  질량 가중 → 병진·회전 6(직선 5)개를 투영해 빼고 → 대칭 고윳값 문제.
   IR 세기: 원자 전하를 고정한 쌍극자 μ = Σ qᵢ rᵢ 로 ∂μ/∂Q를 구한다(MMFF 부분 전하. 전하가 움직이며 바뀌는 효과는 없다 → 거친 근사). */

// 단위: 고윳값 kcal/(mol·Å²·amu) → 파수 cm⁻¹.  √(4184 J/kcal ÷ (N_A·1e-20 m²·u)) ÷ (2π c)
export const WAVENUMBER = Math.sqrt(4184 / (6.02214076e23 * 1e-20 * 1.66053906660e-27)) / (2 * Math.PI * 2.99792458e10);
const EA_TO_D = 4.80320471;     // e·Å → Debye
const IR_KM = 42.2561;          // (D/Å)²/amu → km/mol

// 중심 차분 헤세 (kcal/mol/Å²). grad(x, g)는 g에 기울기를 채운다. tick(frac)는 진행률·취소
export async function hessian(grad, x0, { h = 1e-3, tick = null } = {}) {
  const n = x0.length, H = new Float64Array(n * n), x = Float64Array.from(x0), gp = new Float64Array(n), gm = new Float64Array(n);
  for (let a = 0; a < n; a++) {
    x[a] = x0[a] + h; gp.fill(0); grad(x, gp);
    x[a] = x0[a] - h; gm.fill(0); grad(x, gm);
    x[a] = x0[a];
    for (let b = 0; b < n; b++) H[a * n + b] = (gp[b] - gm[b]) / (2 * h);
    if (tick && a % 6 === 5) await tick((a + 1) / n);
  }
  for (let a = 0; a < n; a++) for (let b = a + 1; b < n; b++) { const v = 0.5 * (H[a * n + b] + H[b * n + a]); H[a * n + b] = H[b * n + a] = v; }
  return H;
}

/* 대칭 행렬 고윳값·고유 벡터: Householder 삼중 대각화 + QL (JAMA/EISPACK tred2·tql2, 공용 영역 알고리즘)
   A: Float64Array(n·n) (바뀌지 않는다). 돌려주는 d는 오름차순, V는 열이 고유 벡터(V[i·n + k]) */
export function symEig(A, n) {
  const V = Float64Array.from(A), d = new Float64Array(n), e = new Float64Array(n);
  const at = (i, j) => V[i * n + j];
  for (let j = 0; j < n; j++) d[j] = at(n - 1, j);
  for (let i = n - 1; i > 0; i--) {
    let scale = 0, h = 0;
    for (let k = 0; k < i; k++) scale += Math.abs(d[k]);
    if (scale === 0) {
      e[i] = d[i - 1];
      for (let j = 0; j < i; j++) { d[j] = at(i - 1, j); V[i * n + j] = 0; V[j * n + i] = 0; }
    } else {
      for (let k = 0; k < i; k++) { d[k] /= scale; h += d[k] * d[k]; }
      let f = d[i - 1], g = Math.sqrt(h);
      if (f > 0) g = -g;
      e[i] = scale * g; h -= f * g; d[i - 1] = f - g;
      for (let j = 0; j < i; j++) e[j] = 0;
      for (let j = 0; j < i; j++) {
        f = d[j]; V[j * n + i] = f; g = e[j] + at(j, j) * f;
        for (let k = j + 1; k <= i - 1; k++) { g += at(k, j) * d[k]; e[k] += at(k, j) * f; }
        e[j] = g;
      }
      f = 0;
      for (let j = 0; j < i; j++) { e[j] /= h; f += e[j] * d[j]; }
      const hh = f / (h + h);
      for (let j = 0; j < i; j++) e[j] -= hh * d[j];
      for (let j = 0; j < i; j++) {
        f = d[j]; g = e[j];
        for (let k = j; k <= i - 1; k++) V[k * n + j] -= f * e[k] + g * d[k];
        d[j] = at(i - 1, j); V[i * n + j] = 0;
      }
    }
    d[i] = h;
  }
  for (let i = 0; i < n - 1; i++) {
    V[(n - 1) * n + i] = at(i, i); V[i * n + i] = 1;
    const h = d[i + 1];
    if (h !== 0) {
      for (let k = 0; k <= i; k++) d[k] = at(k, i + 1) / h;
      for (let j = 0; j <= i; j++) {
        let g = 0;
        for (let k = 0; k <= i; k++) g += at(k, i + 1) * at(k, j);
        for (let k = 0; k <= i; k++) V[k * n + j] -= g * d[k];
      }
    }
    for (let k = 0; k <= i; k++) V[k * n + i + 1] = 0;
  }
  for (let j = 0; j < n; j++) { d[j] = at(n - 1, j); V[(n - 1) * n + j] = 0; }
  V[(n - 1) * n + n - 1] = 1; e[0] = 0;
  // tql2
  for (let i = 1; i < n; i++) e[i - 1] = e[i];
  e[n - 1] = 0;
  let f = 0, tst1 = 0;
  const eps = 2 ** -52;
  for (let l = 0; l < n; l++) {
    tst1 = Math.max(tst1, Math.abs(d[l]) + Math.abs(e[l]));
    let m = l;
    while (m < n) { if (Math.abs(e[m]) <= eps * tst1) break; m++; }
    if (m > l) {
      let iter = 0;
      do {
        if (++iter > 60) break;
        let g = d[l], p = (d[l + 1] - g) / (2 * e[l]), r = Math.hypot(p, 1);
        if (p < 0) r = -r;
        d[l] = e[l] / (p + r); d[l + 1] = e[l] * (p + r);
        const dl1 = d[l + 1];
        let h = g - d[l];
        for (let i = l + 2; i < n; i++) d[i] -= h;
        f += h;
        p = d[m];
        let c = 1, c2 = c, c3 = c, el1 = e[l + 1], s = 0, s2 = 0;
        for (let i = m - 1; i >= l; i--) {
          c3 = c2; c2 = c; s2 = s;
          g = c * e[i]; h = c * p; r = Math.hypot(p, e[i]);
          e[i + 1] = s * r; s = e[i] / r; c = p / r;
          p = c * d[i] - s * g; d[i + 1] = h + s * (c * g + s * d[i]);
          for (let k = 0; k < n; k++) { h = V[k * n + i + 1]; V[k * n + i + 1] = s * V[k * n + i] + c * h; V[k * n + i] = c * V[k * n + i] - s * h; }
        }
        p = -s * s2 * c3 * el1 * e[l] / dl1; e[l] = s * p; d[l] = c * p;
      } while (Math.abs(e[l]) > eps * tst1);
    }
    d[l] += f; e[l] = 0;
  }
  // 오름차순 정렬
  const idx = [...d.keys()].sort((a, b) => d[a] - d[b]);
  const d2 = new Float64Array(n), V2 = new Float64Array(n * n);
  idx.forEach((k, c) => { d2[c] = d[k]; for (let r = 0; r < n; r++) V2[r * n + c] = V[r * n + k]; });
  return { d: d2, V: V2 };
}

// 질량 가중 좌표의 병진·회전 벡터(정규 직교, 직선 분자는 5개)
function trBasis(x, mass) {
  const N = mass.length, n = 3 * N, sq = mass.map(Math.sqrt), M = mass.reduce((a, b) => a + b, 0);
  const c = [0, 1, 2].map(k => mass.reduce((s, m, i) => s + m * x[3 * i + k], 0) / M);
  const raw = [];
  for (let k = 0; k < 3; k++) { const v = new Float64Array(n); for (let i = 0; i < N; i++) v[3 * i + k] = sq[i]; raw.push(v); }
  for (let k = 0; k < 3; k++) {
    const v = new Float64Array(n);
    for (let i = 0; i < N; i++) {
      const r = [x[3 * i] - c[0], x[3 * i + 1] - c[1], x[3 * i + 2] - c[2]];
      // 축 k에 대한 회전: e_k × r
      const w = k === 0 ? [0, -r[2], r[1]] : k === 1 ? [r[2], 0, -r[0]] : [-r[1], r[0], 0];
      for (let t = 0; t < 3; t++) v[3 * i + t] = w[t] * sq[i];
    }
    raw.push(v);
  }
  const out = [];
  for (const v of raw) {
    for (const u of out) { let s = 0; for (let a = 0; a < n; a++) s += u[a] * v[a]; for (let a = 0; a < n; a++) v[a] -= s * u[a]; }
    let s = 0; for (let a = 0; a < n; a++) s += v[a] * v[a];
    s = Math.sqrt(s);
    if (s > 1e-6 * Math.sqrt(M)) { for (let a = 0; a < n; a++) v[a] /= s; out.push(v); }
  }
  return out;
}

/* 진동 해석. H: 데카르트 헤세(kcal/mol/Å²), x: 좌표(Å), mass(amu), charges(e)
   → { freq: [cm⁻¹, 허수는 음수], ir: [km/mol], redMass: [amu], modes: [Float64Array(3N) 데카르트 변위], nTR, linear } */
export function normalModes(H, x, mass, charges) {
  const N = mass.length, n = 3 * N, inv = mass.map(m => 1 / Math.sqrt(m));
  const Hm = new Float64Array(n * n);
  for (let a = 0; a < n; a++) for (let b = 0; b < n; b++) Hm[a * n + b] = H[a * n + b] * inv[(a / 3) | 0] * inv[(b / 3) | 0];
  // 병진·회전 투영: P = I − Σ uuᵀ,  H' = P H P
  const B = trBasis(x, mass), nTR = B.length;
  const P = new Float64Array(n * n);
  for (let a = 0; a < n; a++) P[a * n + a] = 1;
  for (const u of B) for (let a = 0; a < n; a++) for (let b = 0; b < n; b++) P[a * n + b] -= u[a] * u[b];
  const T = new Float64Array(n * n), Hp = new Float64Array(n * n);
  for (let a = 0; a < n; a++) for (let k = 0; k < n; k++) { const p = P[a * n + k]; if (p === 0) continue; for (let b = 0; b < n; b++) T[a * n + b] += p * Hm[k * n + b]; }
  for (let a = 0; a < n; a++) for (let k = 0; k < n; k++) { const t = T[a * n + k]; if (t === 0) continue; for (let b = 0; b < n; b++) Hp[a * n + b] += t * P[k * n + b]; }
  const { d, V } = symEig(Hp, n);
  // 병진·회전과 가장 많이 겹치는 nTR개를 뺀다
  const over = [];
  for (let c = 0; c < n; c++) { let s = 0; for (const u of B) { let q = 0; for (let a = 0; a < n; a++) q += u[a] * V[a * n + c]; s += q * q; } over.push(s); }
  const drop = new Set([...over.keys()].sort((p, q) => over[q] - over[p]).slice(0, nTR));
  const freq = [], ir = [], redMass = [], modes = [];
  for (let c = 0; c < n; c++) {
    if (drop.has(c)) continue;
    const lam = d[c];
    freq.push(Math.sign(lam) * WAVENUMBER * Math.sqrt(Math.abs(lam)));
    const m = new Float64Array(n);
    let s2 = 0;
    for (let a = 0; a < n; a++) { m[a] = V[a * n + c] * inv[(a / 3) | 0]; s2 += m[a] * m[a]; }
    redMass.push(1 / s2);
    // ∂μ/∂Q = Σᵢ qᵢ · Lᵢ/√mᵢ  (e·Å/(Å·amu½)) → D
    const dmu = [0, 0, 0];
    for (let i = 0; i < N; i++) for (let t = 0; t < 3; t++) dmu[t] += charges[i] * m[3 * i + t];
    ir.push(IR_KM * EA_TO_D * EA_TO_D * (dmu[0] ** 2 + dmu[1] ** 2 + dmu[2] ** 2));
    const s = Math.sqrt(s2);
    for (let a = 0; a < n; a++) m[a] /= s;
    modes.push(m);
  }
  return { freq, ir, redMass, modes, nTR, linear: nTR === 5 };
}
