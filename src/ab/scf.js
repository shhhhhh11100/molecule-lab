/* ab/scf.js — 비경험 SCF: RHF·UHF (그리고 ab/dft.js를 붙이면 RKS·UKS)
   scf(mol, opt) → 결과 { energy, eNuc, converged, iter, nbf, basis, mo: { alpha, beta }, P, PA, PB, s2, … }
     mol: { atoms: [{ el, p:[x,y,z] Å }] }
     opt: { basis: 'STO-3G'|'3-21G'|'6-31G(d)', charge, mult, uhf(다중도가 1이 아니면 늘 UHF), xc(없으면 HF),
            conv(에너지 변화, 기본 1e-10), convD(DIIS 오차, 기본 1e-7), maxIter(기본 128), P0(시작 밀도 {PA, PB}),
            tick(진행률 함수, async), incore(바이트 한계, 기본 256 MB), grid(DFT 격자를 고정할 때) }
   처음 밀도는 원자마다 같은 기저로 구면 평균(분수 점유) 원자 계산을 한 SAD(원자 밀도 합)다.
   수렴: DIIS(오차 FDS − SDF, 8개). 30번 넘게 안 되면 준위 이동(0.2 Eh)을 더한다.
   에너지 RHF: E = ½Tr[P(H + F)] + E_nuc, F = H + J − ½K.  UHF: F_σ = H + J − K_σ, E = ½Tr[P H] + ½Σ_σ Tr[P_σ F_σ] + E_nuc */
import { prepBasis } from '../qc/basis.js';
import { buildBasis, zOfEl, BOHR, abError } from './basis.js';
import { overlapMat, kineticMat, nuclearMat, nuclearRepulsion, eriEngine, buildJK } from './ints.js';
import { symEig } from '../semi/linalg.js';
import { makeXC } from './dft.js';

export const AB_INCORE = 256e6;

// 행렬 도구 (n×n 행 우선)
export const mm = (A, B, n) => { const C = new Float64Array(n * n); for (let i = 0; i < n; i++) for (let k = 0; k < n; k++) { const a = A[i * n + k]; if (!a) continue; const bo = k * n, co = i * n; for (let j = 0; j < n; j++) C[co + j] += a * B[bo + j]; } return C; };
const tr = (A, n) => { const T = new Float64Array(n * n); for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) T[j * n + i] = A[i * n + j]; return T; };
export const dot = (A, B) => { let s = 0; for (let i = 0; i < A.length; i++) s += A[i] * B[i]; return s; };

// 정준 직교화 X = U s^{-1/2} (작은 고윳값 1e-8 아래는 버린다) → { X(n×m), m }
function orthoX(S, n) {
  const { d, V } = symEig(S, n), keep = [];
  for (let k = 0; k < n; k++) if (d[k] > 1e-8) keep.push(k);
  const m = keep.length, X = new Float64Array(n * m);
  keep.forEach((k, c) => { const f = 1 / Math.sqrt(d[k]); for (let i = 0; i < n; i++) X[i * m + c] = V[i * n + k] * f; });
  return { X, m };
}
// F → (고윳값, 열이 MO인 C n×m)
function diagF(F, X, n, m, shift, Pocc, S) {
  // F' = Xᵀ F X (+ 준위 이동: 점유 공간 밖으로 −shift·S P S/2 대신 가상 쪽에 +shift)
  let Fs = F;
  if (shift && Pocc) {
    const SPS = mm(mm(S, Pocc, n), S, n);
    Fs = new Float64Array(n * n);
    for (let i = 0; i < n * n; i++) Fs[i] = F[i] + shift * (S[i] - SPS[i]);
  }
  const FX = new Float64Array(n * m);
  for (let i = 0; i < n; i++) for (let k = 0; k < n; k++) { const f = Fs[i * n + k]; if (!f) continue; for (let c = 0; c < m; c++) FX[i * m + c] += f * X[k * m + c]; }
  const Fp = new Float64Array(m * m);
  for (let i = 0; i < n; i++) for (let r = 0; r < m; r++) { const x = X[i * m + r]; if (!x) continue; for (let c = 0; c < m; c++) Fp[r * m + c] += x * FX[i * m + c]; }
  for (let r = 0; r < m; r++) for (let c = 0; c < r; c++) { const v = 0.5 * (Fp[r * m + c] + Fp[c * m + r]); Fp[r * m + c] = Fp[c * m + r] = v; }
  const { d, V } = symEig(Fp, m), C = new Float64Array(n * m);
  for (let i = 0; i < n; i++) for (let r = 0; r < m; r++) { const x = X[i * m + r]; if (!x) continue; for (let c = 0; c < m; c++) C[i * m + c] += x * V[r * m + c]; }
  return { e: d, C };
}
// 점유 occ(길이 m)로 밀도 P = Σ occ_k C_k C_kᵀ
function density(C, occ, n, m) {
  const P = new Float64Array(n * n);
  for (let k = 0; k < m; k++) { const o = occ[k]; if (!o) continue; for (let i = 0; i < n; i++) { const v = o * C[i * m + k]; if (!v) continue; for (let j = 0; j < n; j++) P[i * n + j] += v * C[j * m + k]; } }
  return P;
}
const aufbau = (nel, m, per) => { const o = new Float64Array(m); let r = nel; for (let k = 0; k < m && r > 1e-12; k++) { o[k] = Math.min(per, r); r -= o[k]; } return o; };

// DIIS
class Diis {
  constructor(max = 8) { this.max = max; this.F = []; this.E = []; }
  push(Fs, err) { this.F.push(Fs); this.E.push(err); if (this.F.length > this.max) { this.F.shift(); this.E.shift(); } }
  extrapolate() {
    const k = this.F.length;
    if (k < 2) return this.F[k - 1];
    const N = k + 1, B = new Float64Array(N * N), rhs = new Float64Array(N);
    for (let i = 0; i < k; i++) for (let j = 0; j <= i; j++) { const v = dot(this.E[i], this.E[j]); B[i * N + j] = B[j * N + i] = v; }
    for (let i = 0; i < k; i++) { B[i * N + k] = B[k * N + i] = -1; }
    rhs[k] = -1;
    const c = solve(B, rhs, N);
    if (!c) return this.F[k - 1];
    return this.F[0].map((_, s) => { const out = new Float64Array(this.F[0][s].length); for (let i = 0; i < k; i++) { const w = c[i], Fi = this.F[i][s]; for (let q = 0; q < out.length; q++) out[q] += w * Fi[q]; } return out; });
  }
}
export function solve(A, b, n) {
  const M = Float64Array.from(A), x = Float64Array.from(b), piv = [];
  for (let c = 0; c < n; c++) {
    let p = c; for (let r = c + 1; r < n; r++) if (Math.abs(M[r * n + c]) > Math.abs(M[p * n + c])) p = r;
    if (Math.abs(M[p * n + c]) < 1e-300) return null;
    if (p !== c) { for (let k = 0; k < n; k++) { const t = M[c * n + k]; M[c * n + k] = M[p * n + k]; M[p * n + k] = t; } const t = x[c]; x[c] = x[p]; x[p] = t; }
    for (let r = c + 1; r < n; r++) { const f = M[r * n + c] / M[c * n + c]; if (!f) continue; for (let k = c; k < n; k++) M[r * n + k] -= f * M[c * n + k]; x[r] -= f * x[c]; }
  }
  for (let c = n - 1; c >= 0; c--) { let s = x[c]; for (let k = c + 1; k < n; k++) s -= M[c * n + k] * x[k]; x[c] = s / M[c * n + c]; }
  return x;
}

// 원자 하나의 구면 평균 밀도(분수 점유 RHF). 같은 원소·기저면 다시 쓰려고 기억해 둔다
const ATOM_CACHE = new Map();
function atomDensity(el, basisName) {
  const key = el + '|' + basisName;
  if (ATOM_CACHE.has(key)) return ATOM_CACHE.get(key);
  const basis = buildBasis([{ el, p: [0, 0, 0] }], basisName), pb = prepBasis(basis), n = pb.nbf, Z = zOfEl(el);
  const S = overlapMat(pb), H = kineticMat(pb), V = nuclearMat(pb, [{ z: Z, c: [0, 0, 0] }]);
  for (let i = 0; i < n * n; i++) H[i] += V[i];
  const eng = eriEngine(pb), store = { blocks: new Map() }, { X, m } = orthoX(S, n);
  let F = H, P = new Float64Array(n * n), Eold = 0;
  for (let it = 0; it < 60; it++) {
    const { e, C } = diagF(F, X, n, m);
    // 분수 점유: 전자를 낮은 준위부터, 에너지가 같은(1e-4 안) 준위끼리는 고르게
    const occ = new Float64Array(m);
    let r = Z, k = 0;
    while (r > 1e-12 && k < m) {
      let j = k; while (j + 1 < m && Math.abs(e[j + 1] - e[k]) < 1e-3) j++;
      const g = j - k + 1, put = Math.min(2 * g, r);
      for (let q = k; q <= j; q++) occ[q] = put / g;
      r -= put; k = j + 1;
    }
    const Pn = density(C, occ, n, m);
    for (let i = 0; i < n * n; i++) P[i] = it ? 0.5 * P[i] + 0.5 * Pn[i] : Pn[i];
    const { J, K } = buildJK(eng, [P], true, { store });
    F = new Float64Array(n * n);
    for (let i = 0; i < n * n; i++) F[i] = H[i] + J[i] - 0.5 * K[0][i];
    let E = 0; for (let i = 0; i < n * n; i++) E += 0.5 * P[i] * (H[i] + F[i]);
    if (Math.abs(E - Eold) < 1e-7 && it > 3) break;
    Eold = E;
  }
  ATOM_CACHE.set(key, P);
  return P;
}

export function setupSystem(mol, opt) {
  const basisName = opt.basis || 'STO-3G';
  const atoms = mol.atoms.map(a => ({ el: a.el, p: a.p.slice() }));
  const basis = buildBasis(atoms, basisName), pb = prepBasis(basis), n = pb.nbf;
  const nuclei = atoms.map(a => ({ z: zOfEl(a.el), c: a.p.map(x => x / BOHR) }));
  const charge = opt.charge || 0, nel = nuclei.reduce((s, a) => s + a.z, 0) - charge;
  const mult = opt.mult || (nel % 2 ? 2 : 1);
  if (nel < 1 || (nel + mult - 1) % 2 || mult - 1 > nel) throw abError('bad charge/multiplicity', 'abMult', { nel, mult });
  const na = (nel + mult - 1) / 2, nb = nel - na;
  return { atoms, basis, basisName, pb, n, nuclei, charge, nel, mult, na, nb };
}

export function sadGuess(sys) {
  const n = sys.n, P = new Float64Array(n * n);
  let off = 0;
  sys.atoms.forEach(a => {
    const Pa = atomDensity(a.el, sys.basisName), na = Math.round(Math.sqrt(Pa.length));
    for (let i = 0; i < na; i++) for (let j = 0; j < na; j++) P[(off + i) * n + off + j] = Pa[i * na + j];
    off += na;
  });
  // 전하가 있으면 전자 수에 맞게 비율 조정
  const tot = sys.nuclei.reduce((s, a) => s + a.z, 0), f = sys.nel / tot;
  for (let i = 0; i < n * n; i++) P[i] *= f;
  return P;
}

/* 1전자 부분과 ERI 엔진 준비 (기울기·진동수도 쓴다) */
export function oneElectron(sys) {
  const pb = sys.pb, S = overlapMat(pb), T = kineticMat(pb), V = nuclearMat(pb, sys.nuclei), n = sys.n, H = new Float64Array(n * n);
  for (let i = 0; i < n * n; i++) H[i] = T[i] + V[i];
  return { S, T, V, H, eNuc: nuclearRepulsion(sys.nuclei) };
}

export async function scf(mol, opt = {}) {
  const sys = setupSystem(mol, opt), n = sys.n;
  const uhf = !!opt.uhf || sys.mult !== 1;
  const { S, H, eNuc } = oneElectron(sys);
  const { X, m } = orthoX(S, n);
  const eng = eriEngine(sys.pb);
  const xc = opt.xc ? makeXC(sys, opt.xc, opt.grid) : null;   // { hyb, eval(PA, PB, uhf) → { exc, VA, VB }, grad }
  const cx = xc ? xc.hyb : 1, needK = cx !== 0;
  // ERI를 담아 둘지: 고유 원소 수 × 8바이트로 어림
  const nn = n * (n + 1) / 2, est = nn * (nn + 1) / 2 * 8;
  const store = est < (opt.incore != null ? opt.incore : AB_INCORE) ? { blocks: new Map() } : null;
  const conv = opt.conv != null ? opt.conv : 1e-10, convD = opt.convD != null ? opt.convD : 1e-7, maxIter = opt.maxIter || 128;

  let PA, PB;
  if (opt.P0 && opt.P0.PA && opt.P0.PA.length === n * n) { PA = Float64Array.from(opt.P0.PA); PB = Float64Array.from(opt.P0.PB); }
  else { const P = sadGuess(sys); PA = P.map(x => x * sys.na / sys.nel); PB = P.map(x => x * sys.nb / sys.nel); }
  if (!uhf) { const P = PA.map((x, i) => x + PB[i]); PA = P.map(x => x / 2); PB = PA; }

  const diis = new Diis(8);
  let E = 0, Eold = 0, it = 0, converged = false, res = null, errMax = 1, shift = 0, FA, FB, eps;
  for (it = 1; it <= maxIter; it++) {
    const Pt = PA.map((x, i) => x + PB[i]);
    const jk = buildJK(eng, uhf ? [PA, PB] : [Pt], needK, { store });
    let vx = null;
    if (xc) vx = xc.eval(PA, PB, uhf);
    FA = new Float64Array(n * n); FB = uhf ? new Float64Array(n * n) : FA;
    E = eNuc;
    if (!uhf) {
      for (let i = 0; i < n * n; i++) FA[i] = H[i] + jk.J[i] - (needK ? 0.5 * cx * jk.K[0][i] : 0) + (vx ? vx.VA[i] : 0);
      for (let i = 0; i < n * n; i++) E += Pt[i] * (H[i] + 0.5 * jk.J[i] - (needK ? 0.25 * cx * jk.K[0][i] : 0));
    } else {
      for (let i = 0; i < n * n; i++) {
        FA[i] = H[i] + jk.J[i] - (needK ? cx * jk.K[0][i] : 0) + (vx ? vx.VA[i] : 0);
        FB[i] = H[i] + jk.J[i] - (needK ? cx * jk.K[1][i] : 0) + (vx ? vx.VB[i] : 0);
        E += Pt[i] * (H[i] + 0.5 * jk.J[i]) - (needK ? 0.5 * cx * (PA[i] * jk.K[0][i] + PB[i] * jk.K[1][i]) : 0);
      }
    }
    if (vx) E += vx.exc;
    // DIIS 오차: FPS − SPF (σ마다)
    const errs = [], sets = uhf ? [[FA, PA], [FB, PB]] : [[FA, PA]];
    errMax = 0;
    for (const [F, P] of sets) {
      const FPS = mm(mm(F, P, n), S, n), e = new Float64Array(n * n);
      for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) { const v = FPS[i * n + j] - FPS[j * n + i]; e[i * n + j] = v; if (Math.abs(v) > errMax) errMax = Math.abs(v); }
      errs.push(e);
    }
    const dE = Math.abs(E - Eold);
    if (it > 1 && dE < conv && errMax < convD) { converged = true; break; }
    Eold = E;
    const err = new Float64Array(errs.reduce((s, e) => s + e.length, 0)); let o = 0; for (const e of errs) { err.set(e, o); o += e.length; }
    diis.push(uhf ? [FA, FB] : [FA], err);
    if (it === 30 && errMax > 1e-3) shift = 0.2;
    const Fx = it > 1 ? diis.extrapolate() : (uhf ? [FA, FB] : [FA]);
    if (!uhf) {
      const r = diagF(Fx[0], X, n, m, shift, shift ? PA : null, S), occ = aufbau(sys.nel / 2, m, 1);
      PA = density(r.C, occ, n, m); PB = PA; res = { A: { ...r, occ: aufbau(sys.nel, m, 2) } };
    } else {
      const ra = diagF(Fx[0], X, n, m, shift, shift ? PA : null, S), rb = diagF(Fx[1], X, n, m, shift, shift ? PB : null, S);
      const oa = aufbau(sys.na, m, 1), ob = aufbau(sys.nb, m, 1);
      PA = density(ra.C, oa, n, m); PB = density(rb.C, ob, n, m); res = { A: { ...ra, occ: oa }, B: { ...rb, occ: ob } };
    }
    if (opt.tick) await opt.tick(Math.min(0.95, it / 25), { it, E, err: errMax });
  }
  // 마지막 F로 오비탈을 다시 구한다(준위 이동 없이) — 수렴했으면 밀도는 그대로다
  const ra = diagF(FA, X, n, m), rb = uhf ? diagF(FB, X, n, m) : null;
  const mo = uhf
    ? { alpha: { e: ra.e, C: ra.C, occ: aufbau(sys.na, m, 1) }, beta: { e: rb.e, C: rb.C, occ: aufbau(sys.nb, m, 1) } }
    : { alpha: { e: ra.e, C: ra.C, occ: aufbau(sys.nel, m, 2) }, beta: null };
  let s2 = null;
  if (uhf) {   // ⟨S²⟩ = S_z(S_z+1) + N_β − Σ_ij |⟨i_α|j_β⟩|²
    const SA = mm(mm(PA, S, n), PB, n); let ov = 0; for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) ov += SA[i * n + j] * S[j * n + i];
    const sz = (sys.na - sys.nb) / 2; s2 = sz * (sz + 1) + sys.nb - ov;
  }
  return { sys, energy: E, eNuc, converged, iter: it, errMax, n, m, uhf, mo, PA, PB, S, H, eng, store, xc, s2 };
}
