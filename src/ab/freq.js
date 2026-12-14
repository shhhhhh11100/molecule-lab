/* ab/freq.js — 비경험 계산의 진동수, IR 세기, 열화학
   헤세 행렬: 해석적 기울기를 직교 좌표로 중심 차분(0.005 bohr). DFT는 격자를 처음 구조의 것으로 고정한다
     (격자 무게 미분을 넣지 않은 기울기와 맞는 헤세가 된다 — PySCF 해석적 헤세의 기본값과 같은 뜻).
   IR 세기: 같은 변위 계산의 쌍극자로 ∂μ/∂x를 구해 정상 모드로 옮긴다. I = 974.8801 × |∂μ/∂Q|² km/mol (∂μ/∂Q: e/√amu)
   진동 해석: 질량 가중 → 병진·회전 투영 → 고윳값.  열화학: 강체 회전자·조화 진동자(RRHO), 이상 기체 (PySCF hessian/thermo.py와 같은 식)
   상수는 CODATA 2018. 질량은 표준 원자량(engine/ptable.js, PySCF의 isotope_avg 값과 같다). */
import { symEig } from '../semi/linalg.js';
import { PT } from '../engine/ptable.js';

export const C = {
  kB: 1.380649e-23, h: 6.62607015e-34, NA: 6.02214076e23, Eh: 4.3597447222071e-18, amu: 1.66053906660e-27, bohr: 0.529177210903e-10, c: 299792458,
};
// 고윳값 Eh/(bohr²·amu) → cm⁻¹
export const AU2CM = Math.sqrt(C.Eh / (C.amu * C.bohr * C.bohr)) / (2 * Math.PI * C.c * 100);
export const IR_KM = 974.8801;
export const massOf = el => PT[el].m;

/* 회전 대칭수 (점군 이름 → σ, cccbdb 규칙과 PySCF thermo.rotational_symmetry_number와 같다) */
export function symmetryNumber(group) {
  if (!group || ['C1', 'Ci', 'Cs', 'C∞v', 'Kh'].includes(group)) return 1;
  if (group === 'D∞h') return 2;
  if (group === 'T' || group === 'Td' || group === 'Th') return 12;
  if (group === 'O' || group === 'Oh') return 24;
  if (group === 'I' || group === 'Ih') return 60;
  const n = parseInt(group.replace(/\D/g, ''), 10) || 1;
  if (group[0] === 'C') return n;
  if (group[0] === 'D') return 2 * n;
  if (group[0] === 'S') return n / 2;
  return 1;
}

// 질량 가중 병진·회전 벡터 (정규 직교, 직선 분자는 5개)
function trBasis(x, mass) {
  const N = mass.length, n = 3 * N, sq = mass.map(Math.sqrt), M = mass.reduce((a, b) => a + b, 0);
  const c = [0, 1, 2].map(k => mass.reduce((s, m, i) => s + m * x[3 * i + k], 0) / M);
  const raw = [];
  for (let k = 0; k < 3; k++) { const v = new Float64Array(n); for (let i = 0; i < N; i++) v[3 * i + k] = sq[i]; raw.push(v); }
  for (let k = 0; k < 3; k++) {
    const v = new Float64Array(n);
    for (let i = 0; i < N; i++) {
      const r = [x[3 * i] - c[0], x[3 * i + 1] - c[1], x[3 * i + 2] - c[2]];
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
    if (s > 1e-5 * Math.sqrt(M)) { for (let a = 0; a < n; a++) v[a] /= s; out.push(v); }
  }
  return out;
}

/* 진동 해석. H: 직교 헤세(Eh/bohr², 대칭), x: 좌표(bohr), mass(amu), dmu: ∂μ/∂x (3N×3, e) 또는 null
   → { freq: [cm⁻¹, 허수는 음수](오름차순), ir: [km/mol]|null, redMass, modes: [Float64Array(3N) 데카르트 변위(정규화)], forceAu, linear } */
export function harmonic(H, x, mass, dmu) {
  const N = mass.length, n = 3 * N, inv = mass.map(m => 1 / Math.sqrt(m));
  const B = trBasis(x, mass), nTR = B.length;
  // 병진·회전의 여공간 기저 Q (n × (n − nTR))로 옮겨 푼다 (PySCF harmonic_analysis와 같은 방식)
  const P = new Float64Array(n * n);
  for (let a = 0; a < n; a++) P[a * n + a] = 1;
  for (const u of B) for (let a = 0; a < n; a++) for (let b = 0; b < n; b++) P[a * n + b] -= u[a] * u[b];
  const { d: pd, V: pv } = symEig(P, n), Q = [];
  for (let c = 0; c < n; c++) if (pd[c] > 0.5) { const v = new Float64Array(n); for (let a = 0; a < n; a++) v[a] = pv[a * n + c]; Q.push(v); }
  const m = Q.length, Hm = new Float64Array(n * n);
  for (let a = 0; a < n; a++) for (let b = 0; b < n; b++) Hm[a * n + b] = H[a * n + b] * inv[(a / 3) | 0] * inv[(b / 3) | 0];
  const HQ = Q.map(q => { const v = new Float64Array(n); for (let a = 0; a < n; a++) { let s = 0; for (let b = 0; b < n; b++) s += Hm[a * n + b] * q[b]; v[a] = s; } return v; });
  const Hs = new Float64Array(m * m);
  for (let i = 0; i < m; i++) for (let j = 0; j < m; j++) { let s = 0; for (let a = 0; a < n; a++) s += Q[i][a] * HQ[j][a]; Hs[i * m + j] = s; }
  for (let i = 0; i < m; i++) for (let j = 0; j < i; j++) { const v = 0.5 * (Hs[i * m + j] + Hs[j * m + i]); Hs[i * m + j] = Hs[j * m + i] = v; }
  const { d, V } = symEig(Hs, m);
  const freq = [], ir = dmu ? [] : null, redMass = [], modes = [], forceAu = [];
  for (let c = 0; c < m; c++) {
    const lam = d[c];
    forceAu.push(lam);
    freq.push(Math.sign(lam) * AU2CM * Math.sqrt(Math.abs(lam)));
    const L = new Float64Array(n);   // 질량 가중 고유 벡터
    for (let i = 0; i < m; i++) { const vi = V[i * m + c]; for (let a = 0; a < n; a++) L[a] += vi * Q[i][a]; }
    const dx = new Float64Array(n);
    let s2 = 0;
    for (let a = 0; a < n; a++) { dx[a] = L[a] * inv[(a / 3) | 0]; s2 += dx[a] * dx[a]; }
    redMass.push(1 / s2);
    if (dmu) {
      const q = [0, 0, 0];
      for (let a = 0; a < n; a++) for (let t = 0; t < 3; t++) q[t] += dmu[a * 3 + t] * dx[a];
      ir.push(IR_KM * (q[0] * q[0] + q[1] * q[1] + q[2] * q[2]));
    }
    const s = Math.sqrt(s2);
    for (let a = 0; a < n; a++) dx[a] /= s;
    modes.push(dx);
  }
  return { freq, ir, redMass, modes, forceAu, linear: nTR === 5, nTR };
}

/* 열화학 (RRHO). E0(Eh), freq(cm⁻¹, 음수는 빼고), x(bohr), mass(amu), mult, sigma(회전 대칭수), T(K), P(Pa)
   → { ZPE, E, H, G, S(Eh/K), Cv, rot:[A,B,C] GHz, sigma, parts } (E·H·G는 E0를 포함한 값) */
export function thermo(E0, freq, x, mass, mult, sigma, T = 298.15, Pres = 101325) {
  const { kB, h, NA, Eh } = C, R = kB / Eh, N = mass.length, M = mass.reduce((a, b) => a + b, 0);
  const cm = [0, 1, 2].map(k => mass.reduce((s, m, i) => s + m * x[3 * i + k], 0) / M);
  const S = { elec: R * Math.log(mult) }, E = { elec: E0 }, Cv = { elec: 0 };
  // 병진
  const mt = M * C.amu, qt = (2 * Math.PI * mt * kB * T / (h * h)) ** 1.5 * kB * T / Pres;
  S.trans = R * (2.5 + Math.log(qt)); E.trans = 1.5 * R * T; Cv.trans = 1.5 * R;
  // 회전: 관성 모멘트 (amu·bohr²) → 회전 상수 (GHz)
  const I = [[0, 0, 0], [0, 0, 0], [0, 0, 0]];
  for (let i = 0; i < N; i++) {
    const r = [x[3 * i] - cm[0], x[3 * i + 1] - cm[1], x[3 * i + 2] - cm[2]], r2 = r[0] * r[0] + r[1] * r[1] + r[2] * r[2];
    for (let a = 0; a < 3; a++) for (let b = 0; b < 3; b++) I[a][b] += mass[i] * ((a === b ? r2 : 0) - r[a] * r[b]);
  }
  const { d: Ip } = symEig(Float64Array.from(I.flat()), 3);
  const unitI = C.amu * C.bohr * C.bohr;
  const rot = Array.from(Ip).map(v => (v > 1e-8 ? h / (8 * Math.PI * Math.PI * v * unitI) / 1e9 : Infinity)).sort((a, b) => b - a);   // A ≥ B ≥ C
  const nInf = rot.filter(v => !Number.isFinite(v) || v > 1e8).length;
  let rotor = N === 1 ? 'atom' : nInf >= 1 ? 'linear' : 'nonlinear';
  if (rotor === 'atom') { S.rot = 0; E.rot = 0; Cv.rot = 0; }
  else if (rotor === 'linear') {
    const B = rot[1] * 1e9, qr = kB * T / (sigma * h * B);
    S.rot = R * (1 + Math.log(qr)); E.rot = R * T; Cv.rot = R;
  } else {
    const qr = (kB * T / h) ** 1.5 * Math.sqrt(Math.PI) / (sigma * Math.sqrt(rot[0] * rot[1] * rot[2] * 1e27));
    S.rot = R * (1.5 + Math.log(qr)); E.rot = 1.5 * R * T; Cv.rot = 1.5 * R;
  }
  // 진동 (실수 진동수만)
  const au2hz = Math.sqrt(Eh / (C.amu * C.bohr * C.bohr)) / (2 * Math.PI);
  let zpe = 0, ev = 0, sv = 0, cv = 0;
  for (const f of freq) {
    if (!(f > 0)) continue;
    const th = f / AU2CM * au2hz * h / kB, rt = th / Math.max(1e-14, T), e = Math.exp(-rt);
    zpe += R * 0.5 * th;
    ev += R * th * (0.5 + e / (1 - e));
    sv += R * (rt * e / (1 - e) - Math.log(1 - e));
    cv += R * e * rt * rt / ((1 - e) * (1 - e));
  }
  S.vib = sv; E.vib = ev; Cv.vib = cv;
  const Etot = E.elec + E.trans + E.rot + E.vib, Stot = S.elec + S.trans + S.rot + S.vib, Htot = Etot + R * T;
  return { ZPE: zpe, E0, E0K: E0 + zpe, E: Etot, H: Htot, G: Htot - T * Stot, S: Stot, Cv: Cv.elec + Cv.trans + Cv.rot + Cv.vib, T, P: Pres, sigma, rot, rotor, parts: { S, E, Cv } };
}
