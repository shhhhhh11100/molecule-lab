// STO 겹침 적분과 확장 휘켈: 해석식, 직접 수치 적분 값, RDKit(YAeHMOP) 기준값(test/data/eht/ref.json)과 견준다
import fs from 'node:fs';
import path from 'node:path';
import { fileURLToPath } from 'node:url';
import { diatomicOverlap, overlapMatrix } from '../src/semi/sto.js';
import { eht, ehtShell } from '../src/semi/eht.js';
import { genEig, powSym } from '../src/semi/linalg.js';
import { readMOL } from './mmff.test.js';

const dir = path.dirname(fileURLToPath(import.meta.url));
const MOLS = JSON.parse(fs.readFileSync(path.join(dir, 'data/mmff/mols.json'), 'utf8'));
const REF = JSON.parse(fs.readFileSync(path.join(dir, 'data/eht/ref.json'), 'utf8'));

export default async function ({ ok }) {
  // 1s–1s: S = e^(−p)(1 + p + p²/3), p = ζR
  for (const R of [0.5, 1.4, 3, 7]) { const p = R; ok(Math.abs(diatomicOverlap(1, 0, 1, 1, 0, 1, R) - Math.exp(-p) * (1 + p + p * p / 3)) < 1e-14, `1s1s R=${R}`); }
  // 원통 좌표 격자(간격 0.02 bohr)로 직접 적분한 값 (핵 근처 뾰족점 때문에 격자 쪽 오차가 1e-5 정도)
  for (const [nA, lA, zA, nB, lB, zB, R, pi, v] of [
    [2, 0, 1.6, 2, 0, 1.9, 2.5, 0, 0.3936029], [2, 1, 1.6, 1, 0, 1.3, 2.0, 0, 0.5076621], [1, 0, 1.3, 2, 1, 1.6, 2.0, 0, -0.5076621],
    [2, 1, 1.6, 2, 1, 1.9, 2.5, 0, -0.3246767], [2, 1, 1.6, 2, 1, 1.9, 2.5, 1, 0.2329427], [3, 1, 1.8, 4, 1, 2.1, 3.5, 0, -0.3998733],
    [5, 0, 2.6, 3, 1, 1.7, 4.5, 0, -0.2527976], [5, 1, 2.3, 4, 1, 2.1, 4.8, 1, 0.0846166]]) {
    const s = diatomicOverlap(nA, lA, zA, nB, lB, zB, R, !!pi);
    ok(Math.abs(s - v) < 4e-5, `STO overlap ${nA}${'sp'[lA]}–${nB}${'sp'[lB]}${pi ? 'π' : 'σ'}: ${s} vs ${v}`);
  }
  // 같은 ζ, 아주 먼 거리 → 0, 큰 ζ 차이(q 큼)에서도 유한
  ok(Math.abs(diatomicOverlap(2, 1, 1.6, 2, 1, 1.6, 40)) < 1e-20, 'far → 0');
  ok(Number.isFinite(diatomicOverlap(5, 1, 3.0, 1, 0, 0.6, 9)), 'large q finite');
  // 겹침 행렬은 대칭 양의 정부호
  {
    const at = [['C', [0, 0, 0]], ['O', [2.3, 0, 0]], ['H', [-1, 1.8, 0]], ['H', [-1, -1.8, 0.1]]].map(([el, c]) => ({ c, sh: ehtShell(el) }));
    const { S, nbf } = overlapMatrix(at);
    let sym = 0; for (let i = 0; i < nbf; i++) for (let j = 0; j < nbf; j++) sym = Math.max(sym, Math.abs(S[i * nbf + j] - S[j * nbf + i]));
    ok(sym === 0 && nbf === 10, 'S symmetric');
    // 일반 고윳값 문제: Cᵀ S C = 1, S^(−½) S S^(−½) = 1
    const H = new Float64Array(nbf * nbf); for (let i = 0; i < nbf; i++) for (let j = 0; j < nbf; j++) H[i * nbf + j] = -(i + j + 1) * S[i * nbf + j];
    const { C } = genEig(H, S, nbf), X = powSym(S, nbf, -0.5);
    let e1 = 0, e2 = 0;
    for (let a = 0; a < nbf; a++) for (let b = 0; b < nbf; b++) {
      let s1 = 0, s2 = 0;
      for (let i = 0; i < nbf; i++) for (let j = 0; j < nbf; j++) { s1 += C[i * nbf + a] * S[i * nbf + j] * C[j * nbf + b]; s2 += X[a * nbf + i] * S[i * nbf + j] * X[j * nbf + b]; }
      e1 = Math.max(e1, Math.abs(s1 - (a === b))); e2 = Math.max(e2, Math.abs(s2 - (a === b)));
    }
    ok(e1 < 1e-10 && e2 < 1e-10, `CᵀSC = 1 (${e1}), S^-½ (${e2})`);
  }
  // RDKit(YAeHMOP) 기준값
  ok(REF.mols.length > 200, 'eht: reference count');
  let worst = { e: 0, q: 0, E: 0, S: 0 }, n = 0;
  for (const r of REF.mols) {
    ok(!r.error && MOLS[r.i].s === r.s, `eht ${r.s}: reference`);
    if (r.error) continue;
    const x = eht(readMOL(MOLS[r.i].mol));
    if (x.nbf !== r.e.length || x.nel !== r.nel) { ok(false, `eht ${r.s}: nbf ${x.nbf}/${r.e.length} nel ${x.nel}/${r.nel}`); continue; }
    const de = Math.max(...r.e.map((v, i) => Math.abs(v - x.e[i]))), dq = Math.max(...r.q.map((v, i) => Math.abs(v - x.charges[i]))), dE = Math.abs(r.E - x.Etot);
    let dS = 0;
    if (r.S) { let k = 0; for (let i = 0; i < x.nbf; i++) for (let j = i; j < x.nbf; j++) dS = Math.max(dS, Math.abs(r.S[k++] - x.S[i * x.nbf + j])); }
    ok(de < 1e-5 && dq < 1e-6 && dE < 1e-4 && dS < 1e-7, `eht ${r.s}: Δe ${de.toExponential(1)} Δq ${dq.toExponential(1)} ΔE ${dE.toExponential(1)} ΔS ${dS.toExponential(1)}`);
    worst = { e: Math.max(worst.e, de), q: Math.max(worst.q, dq), E: Math.max(worst.E, dE), S: Math.max(worst.S, dS) }; n++;
  }
  ok(n === REF.mols.length, `eht compared ${n}`);
  if (process.env.SEMI_VERBOSE) console.log('    eht worst', worst);
  // 성질: 전하의 합 = 전체 전하, 겹침 밀도는 대칭
  {
    const r = REF.mols.find(x => x.s === 'C[NH3+]'), x = eht(readMOL(MOLS[r.i].mol));
    ok(Math.abs(x.charges.reduce((s, v) => s + v, 0) - 1) < 1e-10 && x.charge === 1, 'charges sum to +1');
  }
}
