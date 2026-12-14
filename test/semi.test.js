// 반경험 결과 → 계산 결과 칸(qc/semi.js): 그림용 STO-6G 기저에서 MO가 정규 직교인지, 전자 수, Löwdin 밀도 = 원래 밀도, ESP
// (ESP·표면은 MOPAC과 견주지 않는다: ZDO 근사를 되돌린 그림이라 기준이 없다. 대신 위의 성질을 본다)
import fs from 'node:fs';
import path from 'node:path';
import { fileURLToPath } from 'node:url';
import { nddo } from '../src/semi/nddo.js';
import { eht } from '../src/semi/eht.js';
import { nddoResult, ehtResult } from '../src/qc/semi.js';
import { computeProps, basisCheck } from '../src/qc/props.js';
import { prepBasis } from '../src/qc/basis.js';
import { overlap, densityMatrix, espSetup, espAt } from '../src/qc/ints.js';
import { powSym } from '../src/semi/linalg.js';
import { STO6G } from '../src/semi/sto6g.js';
import { readMOL } from './mmff.test.js';

const dir = path.dirname(fileURLToPath(import.meta.url));
const MOLS = JSON.parse(fs.readFileSync(path.join(dir, 'data/mmff/mols.json'), 'utf8'));
const BOHR = 0.529177210903;

// Löwdin 전하: S^{1/2} P S^{1/2}의 대각을 원자별로
function loewdin(R, sets) {
  const pb = prepBasis(R.basis), n = pb.nbf, S = overlap(pb), H = powSym(S, n, 0.5), P = densityMatrix(sets, n);
  const T = new Float64Array(n * n);
  for (let i = 0; i < n; i++) for (let k = 0; k < n; k++) { const a = H[i * n + k]; if (a) for (let j = 0; j < n; j++) T[i * n + j] += a * P[k * n + j]; }
  const q = R.zeff.slice();
  for (const sh of pb.shells) for (let f = 0; f < sh.nf; f++) { const m = sh.off + f; let v = 0; for (let k = 0; k < n; k++) v += T[m * n + k] * H[k * n + m]; q[sh.atom] -= v; }
  return q;
}

export default async function ({ ok }) {
  // STO-6G 표: 원래 STO와의 겹침이 0.99999 이상
  for (const [k, t] of Object.entries(STO6G)) ok(t.overlap > 0.99999 && t.a.length === 6, `sto6g ${k}`);

  const pick = s => { const i = MOLS.findIndex(r => r.s === s); return readMOL(MOLS[i].mol); };
  const list = ['O', 'c1ccccc1', 'CI', 'CCO', 'C[NH3+]', 'CC(=O)[O-]', 'O=[N+]([O-])c1ccccc1'].map(s => [s, pick(s)]);
  // 열린 껍질: 메틸 라디칼(UHF)
  list.push(['[CH3]', { atoms: [['C', 0, 0, 0], ['H', 1.08, 0, 0], ['H', -0.54, 0.935, 0], ['H', -0.54, -0.935, 0.02]].map(([el, x, y, z]) => ({ el, p: [x, y, z], q: 0 })), bonds: [1, 2, 3].map(b => ({ a: 0, b, o: 1 })) }]);
  for (const [s, m] of list) {
    const charge = m.atoms.reduce((a, b) => a + (b.q || 0), 0);
    for (const method of ['AM1', 'PM3', 'EHT']) {
      if (method === 'EHT' && s === '[CH3]') continue;
      let out, R;
      try {
        if (method === 'EHT') { out = eht(m); R = ehtResult(m, out); }
        else { out = nddo(m, { method }); R = nddoResult(m, out); }
      } catch (e) { ok(false, `semi ${method} ${s}: ${e.message}`); continue; }
      const sets = R.mo.beta ? [R.mo.alpha, R.mo.beta] : [R.mo.alpha];
      const chk = basisCheck(R.basis, sets);
      ok(chk.ok && chk.err < 1e-8, `semi ${method} ${s}: CᵀSC = I (${chk.err.toExponential(1)})`);
      const nuclei = R.atoms.map((a, i) => ({ z: R.zeff[i], c: a.p.map(x => x / BOHR) }));
      const pr = computeProps({ basis: R.basis, sets, density: null, nuclei });
      ok(Math.abs(pr.ne - out.nel) < 1e-8, `semi ${method} ${s}: 전자 수 ${pr.ne}`);
      // Löwdin 전하 = 원래 방법의 원자 전하(NDDO: Coulson, EHT: STO 기저의 Löwdin)
      const qL = loewdin(R, sets);
      let ref = method === 'EHT' ? null : out.charges;
      if (method === 'EHT') {
        const n = out.nbf, H = powSym(out.S, n, 0.5), P = out.P;
        ref = R.zeff.slice();
        const own = []; out.atoms.forEach((a, A) => { for (let k = 0; k < a.sh.nf; k++) own.push(A); });
        for (let i = 0; i < n; i++) { let v = 0; for (let k = 0; k < n; k++) for (let l = 0; l < n; l++) v += H[i * n + k] * P[k * n + l] * H[l * n + i]; ref[own[i]] -= v; }
      }
      const dq = Math.max(...qL.map((v, i) => Math.abs(v - ref[i])));
      ok(dq < 1e-8, `semi ${method} ${s}: Löwdin 전하 = 원래 전하 (${dq.toExponential(1)})`);
      // ESP: 멀리서는 전체 전하/거리 (이온), 유한한 값
      const pb = prepBasis(R.basis), setup = espSetup(pb, densityMatrix(sets, pb.nbf));
      const far = 200, v = espAt(setup, nuclei, far, 0.3, 0.2);
      ok(Number.isFinite(v) && Math.abs(v * Math.hypot(far, 0.3, 0.2) - charge) < 0.03, `semi ${method} ${s}: 먼 곳 ESP ${v.toExponential(2)}`);
      ok(R.orbitals.alpha.length === pb.nbf && R.warnings.some(w => w.code === 'semiApprox'), `semi ${method} ${s}: 결과 모양`);
    }
  }
}
