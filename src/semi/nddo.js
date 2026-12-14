/* semi/nddo.js — NDDO 반경험 계산: AM1·PM3 (RHF, 열린 껍질은 UHF). 브라우저·node 공용, 화면 글자 없음
   식과 상수는 MOPAC v23.2.5(Apache-2.0)의 구현을 따랐다(calpar 유도 매개변수, reppd 22개 국소 적분, spcore, ccrep, h1elec, dipole).
   분자 { atoms: [{ el, p:[x,y,z] Å, q }] }, 전하 = Σq (또는 opt.charge), 스핀 다중도 opt.mult (기본: 전자 수가 짝수면 1, 홀수면 2).
   nddo(mol, { method: 'AM1'|'PM3', charge, mult, P0 }) → {
     method, hof(kcal/mol), eElec, eNuc(eV), eTot(eV), nel, nalpha, nbeta, uhf, iter, converged,
     e(eV, 오름차순)·C(열이 MO, ZDO 기저) (UHF면 eA·CA, eB·CB), occ, homo, P(전체 밀도), PA·PB(UHF),
     charges(심부 전하 − 원자 위 밀도), dipole { v, tot, point, hybrid } (D), off(원자별 첫 함수), nbf, atoms }
   nddoGrad(mol, res) → Float64Array(3N) kcal/mol/Å : 밀도를 고정한 원자쌍 에너지의 중심 차분 (MOPAC과 같은 방식) */
import { NDDO_PARAMS, EHEAT, MASS } from './nddo-data.js';
import { overlapBlock } from './sto.js';
import { symEig } from './linalg.js';

// MOPAC funcon (CODATA 2018)
export const A0 = 0.529177210903, EV = 27.211386245988, EV_KCAL = 23.060547830619029, DEBYE_EA = 2.99792458 * 1.602176634;   // e·Å → D
const QN = { H: 1, C: 2, N: 2, O: 2, F: 2, P: 3, S: 3, Cl: 3, Br: 4, I: 5 };
const IOS = { H: 1, C: 2, N: 2, O: 2, F: 2, P: 2, S: 2, Cl: 2, Br: 2, I: 2 };
const IOP = { H: 0, C: 2, N: 3, O: 4, F: 5, P: 3, S: 4, Cl: 5, Br: 5, I: 5 };
export const NDDO_ELEMENTS = Object.keys(QN);

// 원소별 유도 매개변수 (MOPAC calpar.F90 그대로: 할선법 5번)
const CACHE = new Map();
export function elementParams(method, el) {
  const key = method + el;
  if (CACHE.has(key)) return CACHE.get(key);
  const row = NDDO_PARAMS[method] && NDDO_PARAMS[method][el];
  if (!row) return null;
  const [uss, upp, betas, betap, zs, zp0, alp, gss, gsp, gpp, gp2, hsp0, gues] = row;
  const ios = IOS[el], iop = IOP[el], nf = el === 'H' ? 1 : 4, qn = QN[el];
  const P = { el, uss, upp, betas, betap, zs, zp: zp0, alp, gss, gsp, gpp, gp2, hsp: hsp0, gues, ios, iop, tore: ios + iop, nf, qn, hpp: 0.5 * (gpp - gp2) };
  if (el === 'H') {
    P.eisol = uss; P.am = gss / EV; P.ad = P.am; P.aq = P.am; P.dd = 0; P.qq = 0;
  } else {
    const zp = Math.max(0.3, zp0); P.zp = zp;
    let hpp = Math.max(0.1, 0.5 * (gpp - gp2));
    const hsp = Math.max(1e-7, hsp0); P.hsp = hsp;
    const gssc = Math.max(ios - 1, 0), k = iop, gspc = ios * k, l = Math.min(k, 6 - k);
    const gp2c = (k * (k - 1)) / 2 + 0.5 * (l * (l - 1)) / 2, gppc = -0.5 * (l * (l - 1)) / 2, hspc = -k * ios * 0.5;
    P.eisol = uss * ios + upp * iop + gss * gssc + gpp * gppc + gsp * gspc + gp2 * gp2c + hsp * hspc;
    P.dd = (2 * qn + 1) * Math.pow(4 * zs * zp, qn + 0.5) / Math.pow(zs + zp, 2 * qn + 2) / Math.sqrt(3);
    P.qq = Math.sqrt((4 * qn * qn + 6 * qn + 2) / 20) / zp;
    const dd = P.dd, qq = P.qq;
    let d1 = Math.pow(hsp / (EV * dd * dd), 1 / 3), d2 = d1 + 0.04;
    for (let j = 0; j < 5; j++) {
      const df = d2 - d1;
      const h1 = 0.5 * d1 - 0.5 / Math.sqrt(4 * dd * dd + 1 / (d1 * d1));
      const h2 = 0.5 * d2 - 0.5 / Math.sqrt(4 * dd * dd + 1 / (d2 * d2));
      if (Math.abs(h2 - h1) < 1e-25) break;
      const d3 = d1 + df * (hsp / EV - h1) / (h2 - h1); d1 = d2; d2 = d3;
    }
    let q1 = Math.pow(16 * hpp / (EV * 48 * Math.pow(qq, 4)), 0.2), q2 = q1 + 0.04;
    for (let j = 0; j < 5; j++) {
      const qf = q2 - q1;
      const f = q => 0.25 * q - 0.5 / Math.sqrt(4 * qq * qq + 1 / (q * q)) + 0.25 / Math.sqrt(8 * qq * qq + 1 / (q * q));
      const h1 = f(q1), h2 = f(q2);
      if (Math.abs(h2 - h1) < 1e-25) break;
      const q3 = q1 + qf * (hpp / EV - h1) / (h2 - h1); q1 = q2; q2 = q3;
    }
    P.am = gss / EV; P.ad = d2; P.aq = q2;
  }
  P.sh = { n: qn, zs, zp: P.zp, nf };
  P.eheat = EHEAT[el]; P.mass = MASS[el];
  // 한 중심 2전자 적분 (μν|λσ), 4×4×4×4
  const G = new Float64Array(256), at = (a, b, c, d) => ((a * 4 + b) * 4 + c) * 4 + d;
  for (let a = 0; a < nf; a++) for (let b = 0; b < nf; b++) for (let c = 0; c < nf; c++) for (let d = 0; d < nf; d++) {
    let v = 0;
    if (a === b && c === d) v = a === 0 && c === 0 ? gss : a === 0 || c === 0 ? gsp : a === c ? gpp : gp2;
    else if (a !== b && c !== d && ((a === c && b === d) || (a === d && b === c))) v = (a === 0 || b === 0) ? P.hsp : P.hpp;
    G[at(a, b, c, d)] = v;
  }
  P.G1 = G;
  CACHE.set(key, P);
  return P;
}

// ── 두 중심 적분 ──
// MOPAC reppd: 22개 국소 적분(eV), 국소 z축은 A → B. 끝의 부호(nri)까지 적용한 값
function repp(A, B, r) {
  const ri = new Float64Array(23);   // 1부터
  const ev1 = EV / 2, ev2 = ev1 / 2, ev3 = ev2 / 2, ev4 = ev3 / 2, pp = 0.5, td = 2;
  const si = A.nf > 1, sj = B.nf > 1;
  const sq = Math.sqrt;
  let aee = pp / A.am + pp / B.am; aee *= aee;
  const rsq = r * r;
  if (!si && !sj) ri[1] = EV / sq(rsq + aee);
  else if (si && !sj) {
    const da = A.dd, qa = A.qq * td;
    let ade = pp / A.ad + pp / B.am; ade *= ade;
    let aqe = pp / A.aq + pp / B.am; aqe *= aqe;
    const s1 = sq(rsq + aee), s2 = sq((r + da) ** 2 + ade), s3 = sq((r - da) ** 2 + ade), s4 = sq((r + qa) ** 2 + aqe), s5 = sq((r - qa) ** 2 + aqe), s6 = sq(rsq + aqe), s7 = sq(rsq + aqe + qa * qa);
    const ee = EV / s1;
    ri[1] = ee; ri[2] = ev1 / s2 - ev1 / s3; ri[3] = ee + ev2 / s4 + ev2 / s5 - ev1 / s6; ri[4] = ee + ev1 / s7 - ev1 / s6;
  } else if (!si && sj) {
    const db = B.dd, qb = B.qq * td;
    let aed = pp / A.am + pp / B.ad; aed *= aed;
    let aeq = pp / A.am + pp / B.aq; aeq *= aeq;
    const s1 = sq(rsq + aee), s2 = sq((r - db) ** 2 + aed), s3 = sq((r + db) ** 2 + aed), s4 = sq((r - qb) ** 2 + aeq), s5 = sq((r + qb) ** 2 + aeq), s6 = sq(rsq + aeq), s7 = sq(rsq + aeq + qb * qb);
    const ee = EV / s1;
    ri[1] = ee; ri[5] = ev1 / s2 - ev1 / s3; ri[11] = ee + ev2 / s4 + ev2 / s5 - ev1 / s6; ri[12] = ee + ev1 / s7 - ev1 / s6;
  } else {
    const da = A.dd, db = B.dd;
    let qa = A.qq * td, qb = B.qq * td;
    const sqv = x => x * x;
    const ade = sqv(pp / A.ad + pp / B.am), aqe = sqv(pp / A.aq + pp / B.am), aed = sqv(pp / A.am + pp / B.ad), aeq = sqv(pp / A.am + pp / B.aq);
    const axx = sqv(pp / A.ad + pp / B.ad), adq = sqv(pp / A.ad + pp / B.aq), aqd = sqv(pp / A.aq + pp / B.ad), aqq = sqv(pp / A.aq + pp / B.aq);
    const g = new Float64Array(73);
    g[1] = rsq + aee; g[2] = sqv(r + da) + ade; g[3] = sqv(r - da) + ade; g[4] = sqv(r - qa) + aqe; g[5] = sqv(r + qa) + aqe;
    g[6] = rsq + aqe; g[7] = g[6] + qa * qa; g[8] = sqv(r - db) + aed; g[9] = sqv(r + db) + aed; g[10] = sqv(r - qb) + aeq; g[11] = sqv(r + qb) + aeq;
    g[12] = rsq + aeq; g[13] = g[12] + qb * qb; g[14] = rsq + axx + sqv(da - db); g[15] = rsq + axx + sqv(da + db);
    g[16] = sqv(r + da - db) + axx; g[17] = sqv(r - da + db) + axx; g[18] = sqv(r - da - db) + axx; g[19] = sqv(r + da + db) + axx;
    g[20] = sqv(r + da) + adq; g[21] = g[20] + qb * qb; g[22] = sqv(r - da) + adq; g[23] = g[22] + qb * qb;
    g[24] = sqv(r - db) + aqd; g[25] = g[24] + qa * qa; g[26] = sqv(r + db) + aqd; g[27] = g[26] + qa * qa;
    g[28] = sqv(r + da - qb) + adq; g[29] = sqv(r - da - qb) + adq; g[30] = sqv(r + da + qb) + adq; g[31] = sqv(r - da + qb) + adq;
    g[32] = sqv(r + qa - db) + aqd; g[33] = sqv(r + qa + db) + aqd; g[34] = sqv(r - qa - db) + aqd; g[35] = sqv(r - qa + db) + aqd;
    g[36] = rsq + aqq; g[37] = g[36] + sqv(qa - qb); g[38] = g[36] + sqv(qa + qb); g[39] = g[36] + qa * qa; g[40] = g[36] + qb * qb; g[41] = g[39] + qb * qb;
    g[42] = sqv(r - qb) + aqq; g[43] = g[42] + qa * qa; g[44] = sqv(r + qb) + aqq; g[45] = g[44] + qa * qa;
    g[46] = sqv(r + qa) + aqq; g[47] = g[46] + qb * qb; g[48] = sqv(r - qa) + aqq; g[49] = g[48] + qb * qb;
    g[50] = sqv(r + qa - qb) + aqq; g[51] = sqv(r + qa + qb) + aqq; g[52] = sqv(r - qa - qb) + aqq; g[53] = sqv(r - qa + qb) + aqq;
    qa = A.qq; qb = B.qq;
    let xxx = sqv(da - qb), yyy = sqv(r - qb), zzz = sqv(da + qb), www = sqv(r + qb);
    g[54] = xxx + yyy + adq; g[55] = xxx + www + adq; g[56] = zzz + yyy + adq; g[57] = zzz + www + adq;
    xxx = sqv(qa - db); yyy = sqv(qa + db); zzz = sqv(r + qa); www = sqv(r - qa);
    g[58] = zzz + xxx + aqd; g[59] = www + xxx + aqd; g[60] = zzz + yyy + aqd; g[61] = www + yyy + aqd;
    xxx = sqv(qa - qb); g[62] = g[36] + td * xxx; yyy = sqv(qa + qb); g[63] = g[36] + td * yyy; g[64] = g[36] + td * (qa * qa + qb * qb);
    zzz = sqv(r + qa - qb); g[65] = zzz + xxx + aqq; g[66] = zzz + yyy + aqq;
    zzz = sqv(r + qa + qb); g[67] = zzz + xxx + aqq; g[68] = zzz + yyy + aqq;
    zzz = sqv(r - qa - qb); g[69] = zzz + xxx + aqq; g[70] = zzz + yyy + aqq;
    zzz = sqv(r - qa + qb); g[71] = zzz + xxx + aqq; g[72] = zzz + yyy + aqq;
    const s = new Float64Array(73); for (let i = 1; i <= 72; i++) s[i] = sq(g[i]);
    const ee = EV / s[1];
    const dze = -ev1 / s[2] + ev1 / s[3], qzze = ev2 / s[4] + ev2 / s[5] - ev1 / s[6], qxxe = ev1 / s[7] - ev1 / s[6];
    const edz = -ev1 / s[8] + ev1 / s[9], eqzz = ev2 / s[10] + ev2 / s[11] - ev1 / s[12], eqxx = ev1 / s[13] - ev1 / s[12];
    const dxdx = ev1 / s[14] - ev1 / s[15], dzdz = ev2 / s[16] + ev2 / s[17] - ev2 / s[18] - ev2 / s[19];
    const dzqxx = ev2 / s[20] - ev2 / s[21] - ev2 / s[22] + ev2 / s[23], qxxdz = ev2 / s[24] - ev2 / s[25] - ev2 / s[26] + ev2 / s[27];
    const dzqzz = -ev3 / s[28] + ev3 / s[29] - ev3 / s[30] + ev3 / s[31] - ev2 / s[22] + ev2 / s[20];
    const qzzdz = -ev3 / s[32] + ev3 / s[33] - ev3 / s[34] + ev3 / s[35] + ev2 / s[24] - ev2 / s[26];
    const qxxqxx = ev3 / s[37] + ev3 / s[38] - ev2 / s[39] - ev2 / s[40] + ev2 / s[36];
    const qxxqyy = ev2 / s[41] - ev2 / s[39] - ev2 / s[40] + ev2 / s[36];
    const qxxqzz = ev3 / s[43] + ev3 / s[45] - ev3 / s[42] - ev3 / s[44] - ev2 / s[39] + ev2 / s[36];
    const qzzqxx = ev3 / s[47] + ev3 / s[49] - ev3 / s[46] - ev3 / s[48] - ev2 / s[40] + ev2 / s[36];
    const qzzqzz = ev4 / s[50] + ev4 / s[51] + ev4 / s[52] + ev4 / s[53] - ev3 / s[48] - ev3 / s[46] - ev3 / s[42] - ev3 / s[44] + ev2 / s[36];
    const dxqxz = -ev2 / s[54] + ev2 / s[55] + ev2 / s[56] - ev2 / s[57];
    const qxzdx = -ev2 / s[58] + ev2 / s[59] + ev2 / s[60] - ev2 / s[61];
    const qxzqxz = ev3 / s[65] - ev3 / s[67] - ev3 / s[69] + ev3 / s[71] - ev3 / s[66] + ev3 / s[68] + ev3 / s[70] - ev3 / s[72];
    ri[1] = ee; ri[2] = -dze; ri[3] = ee + qzze; ri[4] = ee + qxxe; ri[5] = -edz; ri[6] = dzdz; ri[7] = dxdx;
    ri[8] = -edz - qzzdz; ri[9] = -edz - qxxdz; ri[10] = -qxzdx; ri[11] = ee + eqzz; ri[12] = ee + eqxx;
    ri[13] = -dze - dzqzz; ri[14] = -dze - dzqxx; ri[15] = -dxqxz; ri[16] = ee + eqzz + qzze + qzzqzz;
    ri[17] = ee + eqzz + qxxe + qxxqzz; ri[18] = ee + eqxx + qzze + qzzqxx; ri[19] = ee + eqxx + qxxe + qxxqxx;
    ri[20] = qxzqxz; ri[21] = ee + eqxx + qxxe + qxxqyy; ri[22] = pp * (qxxqxx - qxxqyy);
  }
  const NRI = [0, 1, -1, 1, 1, -1, 1, 1, -1, -1, -1, 1, 1, -1, -1, -1, 1, 1, 1, 1, 1, 1, 1];
  for (let i = 1; i <= 22; i++) ri[i] *= NRI[i];
  return ri;
}

// 짝 번호: (a ≤ b) → b(b+1)/2 + a.  국소 함수 0 s, 1 x′(π), 2 y′(π), 3 z′(σ)
const PAIRS = []; for (let b = 0; b < 4; b++) for (let a = 0; a <= b; a++) PAIRS.push([a, b]);
const pidx = (a, b) => (a <= b ? (b * (b + 1)) / 2 + a : (a * (a + 1)) / 2 + b);
function kindOf(a, b) {
  if (a > b) [a, b] = [b, a];
  if (a === 0 && b === 0) return ['ax', 0];
  if (a === 0 && b === 3) return ['ax', 1];
  if (a === 3 && b === 3) return ['ax', 2];
  if (a === b) return ['pp', a];
  if (a === 0) return ['m1', 0, b];
  if (b === 3) return ['m1', 1, a];
  return ['m2'];
}
const AXAX = [[1, 5, 11], [2, 6, 13], [3, 8, 16]], PPAX = [4, 9, 17], AXPP = [12, 14, 18], M1 = [[7, 15], [10, 20]];
// LOC[pa][pb] = ri 번호(0이면 0)
const LOC = PAIRS.map(([a, b]) => PAIRS.map(([c, d]) => {
  const A = kindOf(a, b), B = kindOf(c, d);
  if (A[0] === 'ax' && B[0] === 'ax') return AXAX[A[1]][B[1]];
  if (A[0] === 'pp' && B[0] === 'ax') return PPAX[B[1]];
  if (A[0] === 'ax' && B[0] === 'pp') return AXPP[A[1]];
  if (A[0] === 'pp' && B[0] === 'pp') return A[1] === B[1] ? 19 : 21;
  if (A[0] === 'm1' && B[0] === 'm1') return A[2] === B[2] ? M1[A[1]][B[1]] : 0;
  if (A[0] === 'm2' && B[0] === 'm2') return 22;
  return 0;
}));

// 국소 짝 → 분자 좌표계 짝 변환 (nf·(nf+1)/2 × 10). T[i][k]: 분자 함수 i의 국소 함수 k 성분
function pairTransform(T, nf) {
  const np = (nf * (nf + 1)) / 2, C = new Float64Array(np * 10);
  for (let p = 0; p < np; p++) {
    const [m, n] = PAIRS[p];
    for (let q = 0; q < 10; q++) {
      const [a, b] = PAIRS[q];
      C[p * 10 + q] = a === b ? T[m][a] * T[n][a] : T[m][a] * T[n][b] + T[m][b] * T[n][a];
    }
  }
  return C;
}

// 원자쌍 하나: W(분자 좌표계 짝 × 짝), e1b(A 짝), e2a(B 짝), 심부 반발 enuc, 공명 블록 H(nfA × nfB). 거리 Å
export function pairIntegrals(A, B, pa, pb) {
  const dx = pb[0] - pa[0], dy = pb[1] - pa[1], dz = pb[2] - pa[2], R = Math.hypot(dx, dy, dz);
  const ez = [dx / R, dy / R, dz / R];
  const ref = Math.abs(ez[2]) < 0.9 ? [0, 0, 1] : [1, 0, 0];
  let ex = [ez[1] * ref[2] - ez[2] * ref[1], ez[2] * ref[0] - ez[0] * ref[2], ez[0] * ref[1] - ez[1] * ref[0]];
  const lx = Math.hypot(...ex); ex = ex.map(v => v / lx);
  const ey = [ez[1] * ex[2] - ez[2] * ex[1], ez[2] * ex[0] - ez[0] * ex[2], ez[0] * ex[1] - ez[1] * ex[0]];
  const T = [[1, 0, 0, 0], [0, ex[0], ey[0], ez[0]], [0, ex[1], ey[1], ez[1]], [0, ex[2], ey[2], ez[2]]];
  const r = R / A0, ri = repp(A, B, r);
  const npA = (A.nf * (A.nf + 1)) / 2, npB = (B.nf * (B.nf + 1)) / 2;
  const CA = pairTransform(T, A.nf), CB = pairTransform(T, B.nf);
  const L = new Float64Array(100);
  for (let p = 0; p < 10; p++) for (let q = 0; q < 10; q++) { const k = LOC[p][q]; L[p * 10 + q] = k ? ri[k] : 0; }
  // X = CA·L (npA × 10), W = X·CBᵀ (npA × npB)
  const X = new Float64Array(npA * 10);
  for (let p = 0; p < npA; p++) for (let q = 0; q < 10; q++) { const c = CA[p * 10 + q]; if (!c) continue; for (let s = 0; s < 10; s++) X[p * 10 + s] += c * L[q * 10 + s]; }
  const W = new Float64Array(npA * npB);
  for (let p = 0; p < npA; p++) for (let t = 0; t < npB; t++) { let v = 0; for (let s = 0; s < 10; s++) v += X[p * 10 + s] * CB[t * 10 + s]; W[p * npB + t] = v; }
  // 심부–전자 인력: −Z_B (μν|s_B s_B), −Z_A (s_A s_A|λσ)
  const e1b = new Float64Array(npA), e2a = new Float64Array(npB);
  for (let p = 0; p < npA; p++) { let v = 0; for (let q = 0; q < 10; q++) v += CA[p * 10 + q] * L[q * 10]; e1b[p] = -B.tore * v; }
  for (let t = 0; t < npB; t++) { let v = 0; for (let q = 0; q < 10; q++) v += L[q] * CB[t * 10 + q]; e2a[t] = -A.tore * v; }
  // 심부–심부 (MOPAC ccrep, AM1·PM3): γss = ri[1]
  const gab = ri[1], enucBase = A.tore * B.tore * gab;
  const eni = Math.exp(-A.alp * R), enj = Math.exp(-B.alp * R);
  let scale = eni + enj;
  const nt = (A.el === 'H' ? 1 : 0) + (B.el === 'H' ? 1 : 0);
  if (nt === 1) {
    if (A.el === 'N' || A.el === 'O') scale += (R - 1) * eni;
    if (B.el === 'N' || B.el === 'O') scale += (R - 1) * enj;
  }
  let enuc = Math.abs(scale * enucBase) + enucBase;
  for (const [K, Lg, M] of A.gues) { const ax = Lg * (R - M) ** 2; if (ax <= 25) enuc += A.tore * B.tore / R * K * Math.exp(-ax); }
  for (const [K, Lg, M] of B.gues) { const ax = Lg * (R - M) ** 2; if (ax <= 25) enuc += A.tore * B.tore / R * K * Math.exp(-ax); }
  // 공명 적분 H_μν = S_μν (β_μ + β_ν)/2 (MOPAC h1elec, 겹침은 15 Å 밖에서 0)
  const H = new Float64Array(A.nf * B.nf);
  if (R * R < 225) {
    const S = overlapBlock(A.sh, pa.map(v => v / A0), B.sh, pb.map(v => v / A0));
    for (let i = 0; i < A.nf; i++) for (let j = 0; j < B.nf; j++) H[i * B.nf + j] = S[i * B.nf + j] * 0.5 * ((i ? A.betap : A.betas) + (j ? B.betap : B.betas));
  }
  return { W, e1b, e2a, enuc, H, npA, npB };
}

// ── 준비: 원자, 기저 번호, 1전자 행렬, 쌍 적분 ──
function setup(mol, method) {
  const atoms = mol.atoms.map(a => {
    const P = elementParams(method, a.el);
    if (!P) { const e = new Error(`${method}: no parameters for ${a.el}`); e.code = 'semiElement'; e.params = { el: a.el }; throw e; }
    return P;
  });
  const N = atoms.length, off = []; let nbf = 0;
  for (const A of atoms) { off.push(nbf); nbf += A.nf; }
  const pos = mol.atoms.map(a => a.p.slice());
  const H = new Float64Array(nbf * nbf);
  atoms.forEach((A, i) => { const o = off[i]; H[o * nbf + o] = A.uss; for (let k = 1; k < A.nf; k++) H[(o + k) * (nbf + 1)] = A.upp; });
  const pairs = [];
  let enuc = 0;
  for (let i = 0; i < N; i++) for (let j = 0; j < i; j++) {
    // MOPAC처럼 뒤 원자 i를 A, 앞 원자 j를 B로 (값은 순서와 상관없다)
    const A = atoms[i], B = atoms[j], pi = pairIntegrals(A, B, pos[i], pos[j]);
    pi.i = i; pi.j = j; pairs.push(pi);
    enuc += pi.enuc;
    addPairH(H, nbf, off[i], A.nf, off[j], B.nf, pi, 1);
  }
  return { atoms, N, off, nbf, H, pairs, enuc, pos };
}
function addPairH(H, nbf, oa, nfa, ob, nfb, pi, sgn) {
  for (let p = 0; p < pi.npA; p++) { const [m, n] = PAIRS[p]; const v = sgn * pi.e1b[p]; H[(oa + m) * nbf + oa + n] += v; if (m !== n) H[(oa + n) * nbf + oa + m] += v; }
  for (let t = 0; t < pi.npB; t++) { const [m, n] = PAIRS[t]; const v = sgn * pi.e2a[t]; H[(ob + m) * nbf + ob + n] += v; if (m !== n) H[(ob + n) * nbf + ob + m] += v; }
  for (let a = 0; a < nfa; a++) for (let b = 0; b < nfb; b++) { const v = sgn * pi.H[a * nfb + b]; H[(oa + a) * nbf + ob + b] += v; H[(ob + b) * nbf + oa + a] += v; }
}

// 포크 행렬: F = H + J(Pt) − kfac·K(Px)   (RHF: Px = Pt, kfac = ½ / UHF: Px = Pα 또는 Pβ, kfac = 1)
function fock(S, Pt, Px, kfac) {
  const { atoms, off, nbf, H, pairs } = S, F = Float64Array.from(H);
  // 한 중심
  atoms.forEach((A, i) => {
    const o = off[i], nf = A.nf, G = A.G1;
    for (let m = 0; m < nf; m++) for (let n = 0; n < nf; n++) {
      let v = 0;
      for (let l = 0; l < nf; l++) for (let s = 0; s < nf; s++) {
        const pt = Pt[(o + l) * nbf + o + s], px = Px[(o + l) * nbf + o + s];
        v += pt * G[((m * 4 + n) * 4 + l) * 4 + s] - kfac * px * G[((m * 4 + l) * 4 + n) * 4 + s];
      }
      F[(o + m) * nbf + o + n] += v;
    }
  });
  // 두 중심
  for (const pi of pairs) {
    const oa = off[pi.i], ob = off[pi.j], A = atoms[pi.i], B = atoms[pi.j], npB = pi.npB, W = pi.W;
    // 쿨롱: F_A(μν) += Σ P_B(λσ) W, F_B(λσ) += Σ P_A(μν) W  (짝 λ≠σ는 두 번)
    for (let p = 0; p < pi.npA; p++) {
      const [m, n] = PAIRS[p], pA = Pt[(oa + m) * nbf + oa + n] * (m === n ? 1 : 2);
      let vA = 0;
      for (let t = 0; t < npB; t++) {
        const [l, s] = PAIRS[t], w = W[p * npB + t];
        vA += Pt[(ob + l) * nbf + ob + s] * (l === s ? 1 : 2) * w;
        const add = pA * w;
        F[(ob + l) * nbf + ob + s] += add; if (l !== s) F[(ob + s) * nbf + ob + l] += add;
      }
      F[(oa + m) * nbf + oa + n] += vA; if (m !== n) F[(oa + n) * nbf + oa + m] += vA;
    }
    // 교환: F_μλ −= kfac Σ_{ν∈A, σ∈B} P_νσ (μν|λσ)
    for (let m = 0; m < A.nf; m++) for (let l = 0; l < B.nf; l++) {
      let v = 0;
      for (let n = 0; n < A.nf; n++) for (let s = 0; s < B.nf; s++) v += Px[(oa + n) * nbf + ob + s] * W[pidx(m, n) * npB + pidx(l, s)];
      v *= kfac;
      F[(oa + m) * nbf + ob + l] -= v; F[(ob + l) * nbf + oa + m] -= v;
    }
  }
  return F;
}

function density(C, nbf, nocc, w = 1, D = new Float64Array(nbf * nbf)) {
  D.fill(0);
  for (let k = 0; k < nocc; k++) for (let i = 0; i < nbf; i++) { const ci = C[i * nbf + k] * w; if (!ci) continue; for (let j = 0; j < nbf; j++) D[i * nbf + j] += ci * C[j * nbf + k]; }
  return D;
}

const SHIFT_EV = 2.0, SHIFT_ERR = 0, DIIS_ERR = 0.05, DAMP = 0.3;
function shiftV(F, P, w, n, sig) {
  if (!sig) return;
  for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) F[i * n + j] += sig * ((i === j ? 1 : 0) - w * P[i * n + j]);
}

// DIIS (오차 = FP − PF)
class Diis {
  constructor(n, max = 8) { this.n = n; this.max = max; this.F = []; this.E = []; }
  push(F, P) {
    const n = this.n, E = new Float64Array(n * n);
    let err = 0;
    for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) {
      let a = 0, b = 0;
      for (let k = 0; k < n; k++) { a += F[i * n + k] * P[k * n + j]; b += P[i * n + k] * F[k * n + j]; }
      E[i * n + j] = a - b; err = Math.max(err, Math.abs(a - b));
    }
    this.F.push(Float64Array.from(F)); this.E.push(E);
    if (this.F.length > this.max) { this.F.shift(); this.E.shift(); }
    return err;
  }
  extrapolate() {
    const m = this.F.length; if (m < 2) return this.F[m - 1];
    const B = Array.from({ length: m + 1 }, () => new Float64Array(m + 1)), rhs = new Float64Array(m + 1);
    for (let i = 0; i < m; i++) for (let j = 0; j <= i; j++) { let s = 0; const a = this.E[i], b = this.E[j]; for (let k = 0; k < a.length; k++) s += a[k] * b[k]; B[i][j] = B[j][i] = s; }
    for (let i = 0; i < m; i++) { B[i][m] = B[m][i] = -1; } rhs[m] = -1;
    const c = solve(B, rhs); if (!c) return this.F[m - 1];
    const out = new Float64Array(this.F[0].length);
    for (let i = 0; i < m; i++) { const f = this.F[i]; for (let k = 0; k < out.length; k++) out[k] += c[i] * f[k]; }
    return out;
  }
}
function solve(A, b) {
  const n = b.length, M = A.map((r, i) => [...r, b[i]]);
  for (let c = 0; c < n; c++) {
    let p = c; for (let r = c + 1; r < n; r++) if (Math.abs(M[r][c]) > Math.abs(M[p][c])) p = r;
    if (Math.abs(M[p][c]) < 1e-14) return null;
    [M[c], M[p]] = [M[p], M[c]];
    for (let r = 0; r < n; r++) if (r !== c) { const f = M[r][c] / M[c][c]; for (let k = c; k <= n; k++) M[r][k] -= f * M[c][k]; }
  }
  return M.map((r, i) => r[n] / r[i]);
}

function eig(F, nbf) {
  const { d, V } = symEig(F, nbf);
  return { e: Array.from(d), C: V };
}
const traceE = (P, H, F, n) => { let s = 0; for (let i = 0; i < n * n; i++) s += P[i] * (H[i] + F[i]); return 0.5 * s; };

export function nddo(mol, opt = {}) {
  const method = opt.method || 'AM1';
  const S = setup(mol, method), { atoms, N, off, nbf, H } = S;
  const charge = opt.charge != null ? opt.charge : mol.atoms.reduce((s, a) => s + (a.q || 0), 0);
  const nel = atoms.reduce((s, A) => s + A.tore, 0) - charge;
  if (nel < 0 || nel > 2 * nbf) { const e = new Error('bad electron count'); e.code = 'semiElectrons'; throw e; }
  const mult = opt.mult || (nel % 2 ? 2 : 1);
  if ((nel + mult - 1) % 2 !== 0 || mult - 1 > nel) { const e = new Error('multiplicity does not fit'); e.code = 'semiMult'; e.params = { nel, mult }; throw e; }
  const na = (nel + mult - 1) / 2, nb = (nel - mult + 1) / 2, uhf = mult > 1 || !!opt.uhf;
  const maxIter = opt.maxIter || 500, tolE = opt.tolE || 1e-9, tolP = opt.tolP || 1e-7, tolErr = opt.tolErr || 1e-5;
  // 처음 밀도: 원자마다 심부 전자를 오비탈에 고르게, 전하만큼 고르게 줄인다
  const Pt = new Float64Array(nbf * nbf);
  const f = nel / atoms.reduce((s, A) => s + A.tore, 0);
  atoms.forEach((A, i) => { for (let k = 0; k < A.nf; k++) Pt[(off[i] + k) * (nbf + 1)] = f * A.tore / A.nf; });
  if (opt.P0 && opt.P0.length === nbf * nbf) Pt.set(opt.P0);
  let Pa = Pt.map(v => v * na / Math.max(nel, 1)), Pb = Pt.map(v => v * nb / Math.max(nel, 1));
  if (opt.PA0 && opt.PB0) { Pa = Float64Array.from(opt.PA0); Pb = Float64Array.from(opt.PB0); }
  let E = 0, Eold = Infinity, it = 0, converged = false, res = null;
  const dA = new Diis(nbf), dB = new Diis(nbf);
  // 수렴 돕기: DIIS 오차(FP − PF)가 0.05보다 큰 동안은 DIIS 대신 준위 이동(빈 오비탈을 σ = 2 eV 올림: F + σ(I − wP))과
  // 감쇠(옛 밀도 30%)로 천천히 다가가고, 작아지면 DIIS로 마무리한다. 수렴점은 바뀌지 않는다(안트라센·카페인·NO₂에서 DIIS만으로는 정체)
  const shiftOf = opt.shiftOf || (err => (err > SHIFT_ERR ? SHIFT_EV : 0));
  const diisErr = opt.diisErr != null ? opt.diisErr : DIIS_ERR, damp = opt.damp != null ? opt.damp : DAMP;
  if (uhf) for (let i = 0; i < Pt.length; i++) Pt[i] = Pa[i] + Pb[i];
  // 강한 진동을 막는 감쇠(처음 몇 번)
  for (it = 1; it <= maxIter; it++) {
    if (!uhf) {
      const F = fock(S, Pt, Pt, 0.5);
      E = traceE(Pt, H, F, nbf);
      const err = dA.push(F, Pt);
      const useD = it > 1 && err < diisErr;
      const Fx = useD ? dA.extrapolate() : Float64Array.from(F);
      shiftV(Fx, Pt, 0.5, nbf, useD ? 0 : shiftOf(err));
      const { e, C } = eig(Fx, nbf);
      const Pn = density(C, nbf, nel / 2, 2);
      let dP = 0; for (let i = 0; i < Pn.length; i++) dP = Math.max(dP, Math.abs(Pn[i] - Pt[i]));
      res = { e, C };
      if (Math.abs(E - Eold) < tolE && dP < tolP && err < tolErr) { converged = true; break; }
      Eold = E;
      const mix = it <= 2 || !useD ? damp : 0;
      for (let i = 0; i < Pn.length; i++) Pt[i] = mix * Pt[i] + (1 - mix) * Pn[i];
    } else {
      const Fa = fock(S, Pt, Pa, 1), Fb = fock(S, Pt, Pb, 1);
      let s = 0; for (let i = 0; i < nbf * nbf; i++) s += Pt[i] * H[i] + Pa[i] * Fa[i] + Pb[i] * Fb[i];
      E = 0.5 * s;
      const ea = dA.push(Fa, Pa), eb = dB.push(Fb, Pb);
      const useD = it > 1 && Math.max(ea, eb) < diisErr;
      const Fxa = useD ? dA.extrapolate() : Float64Array.from(Fa), Fxb = useD ? dB.extrapolate() : Float64Array.from(Fb);
      if (!useD) { shiftV(Fxa, Pa, 1, nbf, shiftOf(ea)); shiftV(Fxb, Pb, 1, nbf, shiftOf(eb)); }
      const ra = eig(Fxa, nbf), rb = eig(Fxb, nbf);
      const Pan = density(ra.C, nbf, na), Pbn = density(rb.C, nbf, nb);
      let dP = 0; for (let i = 0; i < Pan.length; i++) dP = Math.max(dP, Math.abs(Pan[i] - Pa[i]), Math.abs(Pbn[i] - Pb[i]));
      res = { eA: ra.e, CA: ra.C, eB: rb.e, CB: rb.C };
      if (Math.abs(E - Eold) < tolE && dP < tolP && Math.max(ea, eb) < tolErr) { converged = true; break; }
      Eold = E;
      const mix = it <= 2 || !useD ? damp : 0;
      for (let i = 0; i < Pan.length; i++) { Pa[i] = mix * Pa[i] + (1 - mix) * Pan[i]; Pb[i] = mix * Pb[i] + (1 - mix) * Pbn[i]; Pt[i] = Pa[i] + Pb[i]; }
    }
  }
  // 마지막 대각화의 오비탈로 밀도를 다시 만든다(전하·쌍극자·기울기가 내놓는 MO 계수와 꼭 맞게. 차이는 수렴 오차 안)
  if (!uhf) Pt.set(density(res.C, nbf, nel / 2, 2));
  else { Pa.set(density(res.CA, nbf, na)); Pb.set(density(res.CB, nbf, nb)); for (let i = 0; i < Pt.length; i++) Pt[i] = Pa[i] + Pb[i]; }
  const eNuc = S.enuc, eTot = E + eNuc;
  const atomTerm = atoms.reduce((s, A) => s + A.eheat - A.eisol * EV_KCAL, 0);
  const hof = eTot * EV_KCAL + atomTerm;
  // 전하, 쌍극자
  const charges = atoms.map((A, i) => { let s = 0; for (let k = 0; k < A.nf; k++) s += Pt[(off[i] + k) * (nbf + 1)]; return A.tore - s; });
  const dipole = dipoleOf(atoms, S.pos, off, nbf, Pt, charges);
  const out = { method, hof, eElec: E, eNuc, eTot, nel, nalpha: na, nbeta: nb, mult, charge, uhf, iter: it, converged, P: Pt, charges, dipole, off, nbf, atoms: mol.atoms.map(a => ({ el: a.el, p: a.p.slice() })) };
  if (!uhf) {
    out.e = res.e; out.C = res.C; out.occ = res.e.map((_, k) => (k < nel / 2 ? 2 : 0)); out.homo = nel / 2 - 1;
  } else {
    Object.assign(out, res); out.PA = Pa; out.PB = Pb;
    out.occA = res.eA.map((_, k) => (k < na ? 1 : 0)); out.occB = res.eB.map((_, k) => (k < nb ? 1 : 0));
  }
  return out;
}

// MOPAC dipole.F90: 점전하 + 혼성(sp) 항, 이온은 질량 중심 기준
function dipoleOf(atoms, pos, off, nbf, P, q) {
  const tot = q.reduce((s, v) => s + v, 0);
  let c = [0, 0, 0];
  if (Math.abs(tot) > 0.5) { const M = atoms.reduce((s, A) => s + A.mass, 0); c = [0, 1, 2].map(k => atoms.reduce((s, A, i) => s + A.mass * pos[i][k], 0) / M); }
  const point = [0, 0, 0], hybrid = [0, 0, 0];
  atoms.forEach((A, i) => {
    for (let k = 0; k < 3; k++) point[k] += q[i] * (pos[i][k] - c[k]) * DEBYE_EA;
    if (A.nf > 1) { const h = 2 * A.dd * A0 * DEBYE_EA, o = off[i]; for (let k = 0; k < 3; k++) hybrid[k] -= h * P[(o + 1 + k) * nbf + o]; }
  });
  const v = [0, 1, 2].map(k => point[k] + hybrid[k]);
  return { v, tot: Math.hypot(...v), point, hybrid };
}

// 원자쌍 에너지 (밀도 고정, eV): 공명 + 심부–전자 + 2전자 + 심부–심부
function pairEnergy(A, B, pa, pb, oa, ob, nbf, Pt, Pa, Pb) {
  const pi = pairIntegrals(A, B, pa, pb), W = pi.W, npB = pi.npB;
  let E = pi.enuc;
  for (let a = 0; a < A.nf; a++) for (let b = 0; b < B.nf; b++) E += 2 * Pt[(oa + a) * nbf + ob + b] * pi.H[a * B.nf + b];
  for (let p = 0; p < pi.npA; p++) { const [m, n] = PAIRS[p]; E += Pt[(oa + m) * nbf + oa + n] * (m === n ? 1 : 2) * pi.e1b[p]; }
  for (let t = 0; t < npB; t++) { const [m, n] = PAIRS[t]; E += Pt[(ob + m) * nbf + ob + n] * (m === n ? 1 : 2) * pi.e2a[t]; }
  for (let m = 0; m < A.nf; m++) for (let n = 0; n < A.nf; n++) for (let l = 0; l < B.nf; l++) for (let s = 0; s < B.nf; s++) {
    const w = W[pidx(m, n) * npB + pidx(l, s)]; if (!w) continue;
    const ex = Pa ? Pa[(oa + m) * nbf + ob + l] * Pa[(oa + n) * nbf + ob + s] + Pb[(oa + m) * nbf + ob + l] * Pb[(oa + n) * nbf + ob + s]
      : 0.5 * Pt[(oa + m) * nbf + ob + l] * Pt[(oa + n) * nbf + ob + s];
    E += w * (Pt[(oa + m) * nbf + oa + n] * Pt[(ob + l) * nbf + ob + s] - ex);
  }
  return E;
}

export function nddoGrad(mol, res, h = 1e-4) {
  const atoms = mol.atoms.map(a => elementParams(res.method, a.el)), N = atoms.length, g = new Float64Array(3 * N);
  const pos = mol.atoms.map(a => a.p), { off, nbf, P } = res, Pa = res.uhf ? res.PA : null, Pb = res.uhf ? res.PB : null;
  for (let i = 0; i < N; i++) for (let j = 0; j < i; j++) {
    for (let k = 0; k < 3; k++) {
      const pp = pos[i].slice(), pm = pos[i].slice(); pp[k] += h; pm[k] -= h;
      const d = (pairEnergy(atoms[i], atoms[j], pp, pos[j], off[i], off[j], nbf, P, Pa, Pb) - pairEnergy(atoms[i], atoms[j], pm, pos[j], off[i], off[j], nbf, P, Pa, Pb)) / (2 * h) * EV_KCAL;
      g[3 * i + k] += d; g[3 * j + k] -= d;
    }
  }
  return g;
}
