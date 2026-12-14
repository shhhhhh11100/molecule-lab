/* qc/ff.js — 앱이 역장(MMFF94)으로 계산한 값(worker/ff.js의 결과)을 계산 결과 칸의 모양(qc/util.js newResult)으로 바꾼다
   에너지는 kcal/mol → Eh로 적고(다른 결과와 같은 단위), 원래 kcal/mol 값은 ff에 둔다. 결합은 계산한 분자의 것을 그대로 쓴다. */
import { newResult, warn, zOf } from './util.js';

const KCAL_PER_EH = 627.5094740631;
const EA_TO_D = 4.80320471;
const pts = x => { const P = []; for (let i = 0; i < x.length; i += 3) P.push([x[i], x[i + 1], x[i + 2]]); return P; };

// mol: 계산을 보낸 분자 { atoms, bonds }, out: 'ff.opt' 또는 'ff.freq'의 결과
export function ffResult(mol, out, kind, gtol = kind === 'freq' ? 1e-5 : 1e-4) {
  const r = newResult('mmff');
  r.program = null; r.method = 'MMFF94';
  r.charge = mol.atoms.reduce((s, a) => s + (a.q || 0), 0);
  const P = pts(out.x);
  r.atoms = mol.atoms.map((a, i) => ({ el: a.el, z: zOf(a.el), p: P[i] }));
  r.bonds = mol.bonds.map(b => ({ a: b.a, b: b.b, o: b.o }));
  r.formal = mol.atoms.map(a => a.q || 0);
  r.frames = (out.frames || []).map(f => ({ p: pts(f.x), e: f.E / KCAL_PER_EH, gnorm: null, conv: [{ key: 'maxF', value: Math.max(f.gmax, 1e-12), thr: gtol, ok: f.gmax < gtol }] }));
  if (!r.frames.length) r.frames.push({ p: P.map(p => p.slice()), e: out.E / KCAL_PER_EH, conv: null });
  else r.frames[r.frames.length - 1].p = P.map(p => p.slice());
  r.opt = { done: true, converged: !!out.converged };
  r.energy.total = out.E / KCAL_PER_EH;
  r.ff = { E: out.E, parts: out.parts, iter: out.iter, gmax: out.gmax, kind };
  r.charges.mmff = Array.from(out.charges);
  // 쌍극자: 고정 전하 Σ qᵢ rᵢ (전체 전하가 0일 때만 원점과 상관없다)
  if (Math.abs(r.charge) < 1e-9) {
    const v = [0, 1, 2].map(k => P.reduce((s, p, i) => s + out.charges[i] * p[k], 0) * EA_TO_D);
    r.dipole = { v, tot: Math.hypot(...v) };
  }
  if (out.freq) {
    // 탄화수소처럼 MMFF 전하가 모두 0이면 고정 전하로는 세기를 구할 수 없다 → 세기 없이(위치만) 보여 준다
    const zero = !out.ir.length || Math.max(...out.ir) < 1e-3;
    r.vib = { freq: out.freq.slice(), ir: zero ? null : out.ir.slice(), redMass: out.redMass.slice(), sym: out.freq.map(() => null), modes: out.modes.map(m => Float64Array.from(m)) };
    if (zero) warn(r, 'ffIrZero');
  }
  warn(r, 'ffApprox');
  if (!out.converged) warn(r, 'ffNotConv', { g: out.gmax.toExponential(1) });
  if (out.stereoChanged) warn(r, 'ffStereo');
  return r;
}
