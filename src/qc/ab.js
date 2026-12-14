/* qc/ab.js — 앱이 비경험법(HF·B3LYP, src/ab/)으로 계산한 값(ab/run.js abRun의 원자료)을 계산 결과 칸의 모양(qc/util.js newResult)으로 바꾼다
   단위: 에너지 Eh, 좌표 Å, 쌍극자 D, 진동수 cm⁻¹, IR km/mol. 기저는 계산에 쓴 Gaussian 기저 그대로라(그림용 기저가 아니다)
   오비탈 등치면·밀도·ESP·Mulliken 전하를 결과 칸이 같은 방식으로 다시 계산한다. */
import { newResult, warn, zOf, DEBYE } from './util.js';

// 열이 MO인 계수(n×m, C[i·m+k]) → MO 행 배열(C[k·n+i])
function toRows(C, n, m) {
  const R = new Float64Array(m * n);
  for (let k = 0; k < m; k++) for (let i = 0; i < n; i++) R[k * n + i] = C[i * m + k];
  return R;
}
const levels = (e, occ) => Array.from(e, (x, i) => ({ n: i + 1, e: x, occ: occ[i] }));

// mol: 계산을 보낸 분자 { atoms, bonds }, out: abRun 결과
export function abResult(mol, out) {
  const r = newResult('ab'), s = out.scf, uhf = s.uhf;
  const dft = out.method === 'B3LYP';
  r.method = (uhf ? 'U' : '') + (dft ? 'B3LYP' : 'HF');   // 닫힌 껍질은 'HF'·'B3LYP'(진동수 배율 표와 맞춘다)
  r.basisSet = out.basis;
  r.charge = out.charge; r.mult = out.mult;
  r.atoms = out.atoms.map(a => ({ el: a.el, z: zOf(a.el), p: a.p.slice() }));
  r.bonds = mol.bonds.map(b => ({ a: b.a, b: b.b, o: b.o }));
  r.formal = mol.atoms.map(a => a.q || 0);
  r.energy.total = s.energy;
  r.energy.scf = s.energy;
  r.ab = { method: out.method, basis: out.basis, task: out.task, energy: s.energy, eNuc: s.eNuc, iter: s.iter, converged: s.converged, uhf, s2: s.s2, nbf: s.n, nel: s.nel, grid: s.grid, gmax: out.opt ? out.opt.gmax : null, optIter: out.opt ? out.opt.iter : null, thermo: out.thermo || null };
  // 최적화 단계
  if (out.frames && out.frames.length) {
    const gtol = out.opt.gtol;
    r.frames = out.frames.map(f => ({ p: f.p.map(p => p.slice()), e: f.e, gnorm: null, conv: [{ key: 'maxF', value: Math.max(f.gmax, 1e-12), thr: gtol, ok: f.gmax < gtol }] }));
    r.frames[r.frames.length - 1].p = r.atoms.map(a => a.p.slice());
    r.opt = { done: true, converged: !!out.opt.converged };
  } else r.frames.push({ p: r.atoms.map(a => a.p.slice()), e: s.energy, conv: null });
  r.moFrame = { atoms: r.atoms.map(a => a.p.slice()), T: null };
  // 오비탈·기저
  r.basis = out.basisObj;
  r.zeff = r.atoms.map(a => a.z);
  const n = s.n, m = s.m, A = s.mo.alpha, B = s.mo.beta;
  r.mo = { alpha: { e: A.e.slice(), occ: A.occ.slice(), C: toRows(A.C, n, m) }, beta: B ? { e: B.e.slice(), occ: B.occ.slice(), C: toRows(B.C, n, m) } : null };
  r.orbitals = { alpha: levels(A.e, A.occ), beta: B ? levels(B.e, B.occ) : null };
  r.charges.ab = out.props.mulliken.slice();   // Mulliken (계산한 밀도 그대로)
  const v = out.props.dipole.map(x => x * DEBYE);
  r.dipole = { v, tot: Math.hypot(...v) };
  // 진동·열화학
  if (out.vib) {
    r.vib = { freq: out.vib.freq.slice(), ir: out.vib.ir.slice(), redMass: out.vib.redMass.slice(), sym: out.vib.freq.map(() => null), modes: out.vib.modes.map(x => Float64Array.from(x)) };
    const T = out.thermo;
    r.energy.zpe = T.ZPE; r.energy.zpeCorr = T.ZPE; r.energy.h = T.H; r.energy.g = T.G;
  }
  warn(r, 'abApprox', { m: r.method, b: out.basis });
  if (uhf && s.s2 != null) {
    const S = (out.mult - 1) / 2, ideal = S * (S + 1);
    if (s.s2 - ideal > 0.1) warn(r, 'abSpin', { s2: s.s2.toFixed(3), ideal: ideal.toFixed(2) });
  }
  if (out.opt && !out.opt.converged) warn(r, 'abOptNotConv', { g: out.opt.gmax.toExponential(1) });
  if (out.vib && out.nImag) warn(r, 'abImag', { n: out.nImag });
  if (out.pushed) warn(r, 'abPushed', { n: out.pushed });
  if (out.vib && !out.opt) warn(r, 'abFreqNoOpt');
  return r;
}
