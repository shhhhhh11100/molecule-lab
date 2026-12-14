/* qc/semi.js — 앱이 반경험법(EHT, AM1·PM3: semi/eht.js·semi/nddo.js)으로 계산한 값을 계산 결과 칸의 모양(qc/util.js newResult)으로 바꾼다
   에너지: 오비탈은 eV → Eh(다른 결과와 같은 단위). 생성열(kcal/mol)과 원래 eV 값은 semi에 둔다.
   표면(MO·밀도·ESP)을 그리려면 공간 함수가 필요하다. 반경험법의 기저는 Slater 오비탈(STO)이라, 원자의 ζ로 늘인
   STO-6G(가우스 6개 근사, semi/sto6g.js)를 '그림용 기저'로 쓴다:
     · NDDO(ZDO 근사)의 MO는 직교 기저의 계수다 → C = S^{-1/2} C_ZDO (S: 그림용 기저의 겹침)로 바꾸면 CᵀSC = I이고
       Löwdin 밀도가 NDDO 밀도와 같다(근사를 '되돌린' 그림일 뿐, MOPAC과 비교한 값은 아니다).
     · EHT의 MO는 STO 겹침 S_STO로 정규 직교 → C = S^{-1/2} S_STO^{1/2} C_EHT (같은 방식, 상수 차이까지 맞춘다)
   유효 핵전하(zeff)는 원자의 원자가 전자 수(심부 전하): ESP는 원자가 전자 + 심부로 계산한다. */
import { newResult, warn, zOf } from './util.js';
import { makeShell, prepBasis } from './basis.js';
import { overlap } from './ints.js';
import { STO6G } from '../semi/sto6g.js';
import { powSym } from '../semi/linalg.js';
import { elementParams } from '../semi/nddo.js';
import { ehtShell } from '../semi/eht.js';

const BOHR = 0.529177210903, EV = 27.211386245988, KCAL_EH = 627.5094740631;

// 그림용 기저: 원자마다 [{ n, l, zeta }] (s 다음 p) → basis { shells, nbf }
export function stoBasis(atoms, shellsOf) {
  const shells = [];
  atoms.forEach((a, i) => {
    const c = a.p.map(x => x / BOHR);
    for (const s of shellsOf(i)) {
      const t = STO6G[s.n + (s.l ? 'p' : 's')];
      shells.push(makeShell(i, c, s.l, false, t.a.map(x => x * s.zeta * s.zeta), t.c, 'molden'));
    }
  });
  return { shells, nbf: shells.reduce((a, s) => a + s.nf, 0), source: 'sto6g' };
}

// 열이 MO인 계수 V(nbf×nbf, V[i·n+k]) → 그림용 기저의 MO 행 배열(C[k·n+i]). X는 바꿀 행렬(없으면 그대로)
function toRows(V, n, X) {
  const C = new Float64Array(n * n);
  for (let k = 0; k < n; k++) for (let i = 0; i < n; i++) {
    let v = 0;
    if (X) for (let j = 0; j < n; j++) v += X[i * n + j] * V[j * n + k]; else v = V[i * n + k];
    C[k * n + i] = v;
  }
  return C;
}
const matMul = (A, B, n) => { const C = new Float64Array(n * n); for (let i = 0; i < n; i++) for (let k = 0; k < n; k++) { const a = A[i * n + k]; if (!a) continue; for (let j = 0; j < n; j++) C[i * n + j] += a * B[k * n + j]; } return C; };

const levels = (e, occ) => e.map((x, i) => ({ n: i + 1, e: x / EV, occ: occ[i] }));

function common(mol, method) {
  const r = newResult('semi');
  r.method = method;
  r.charge = mol.atoms.reduce((s, a) => s + (a.q || 0), 0);
  r.atoms = mol.atoms.map(a => ({ el: a.el, z: zOf(a.el), p: a.p.slice() }));
  r.bonds = mol.bonds.map(b => ({ a: b.a, b: b.b, o: b.o }));
  r.formal = mol.atoms.map(a => a.q || 0);
  r.frames.push({ p: r.atoms.map(a => a.p.slice()), e: null, conv: null });
  r.moFrame = { atoms: r.atoms.map(a => a.p.slice()), T: null };
  return r;
}

/* NDDO(AM1·PM3): out = semi/nddo.js nddo()의 결과. opt.frames: 최적화 단계 [{ p, hof }] (있으면) */
export function nddoResult(mol, out, opt = {}) {
  const r = common(mol, out.method);
  r.charge = out.charge; r.mult = out.mult;
  r.semi = { kind: 'nddo', method: out.method, hof: out.hof, eElec: out.eElec, eNuc: out.eNuc, eTot: out.eTot, iter: out.iter, converged: out.converged, nel: out.nel, uhf: out.uhf, gmax: opt.gmax != null ? opt.gmax : null, optIter: opt.iter != null ? opt.iter : null };
  r.energy.total = out.eTot / EV;   // 원자가 전자 + 심부의 전체 에너지(Eh) — 생성열은 semi.hof
  if (opt.frames && opt.frames.length) {
    r.frames = opt.frames.map(f => ({ p: f.p.map(p => p.slice()), e: r.energy.total + (f.hof - out.hof) / KCAL_EH, gnorm: null, conv: f.gmax != null ? [{ key: 'maxF', value: Math.max(f.gmax, 1e-12), thr: opt.gtol, ok: f.gmax < opt.gtol }] : null }));
    r.opt = { done: true, converged: !!opt.converged };
  }
  r.charges.nddo = out.charges.slice();
  r.dipole = { v: out.dipole.v.slice(), tot: out.dipole.tot };
  const par = r.atoms.map(a => elementParams(out.method, a.el));
  r.zeff = par.map(A => A.tore);
  // 그림용 기저(원자 ζs·ζp)와 S^{-1/2}
  r.basis = stoBasis(r.atoms, i => {
    const A = par[i], sh = [{ n: A.qn, l: 0, zeta: A.zs }];
    if (A.nf > 1) sh.push({ n: A.qn, l: 1, zeta: A.zp });
    return sh;
  });
  const n = r.basis.nbf, X = powSym(overlap(prepBasis(r.basis)), n, -0.5);
  if (!out.uhf) {
    r.mo = { alpha: { e: out.e.map(x => x / EV), occ: out.occ.slice(), C: toRows(out.C, n, X) }, beta: null };
    r.orbitals = { alpha: levels(out.e, out.occ), beta: null };
  } else {
    r.mo = { alpha: { e: out.eA.map(x => x / EV), occ: out.occA.slice(), C: toRows(out.CA, n, X) }, beta: { e: out.eB.map(x => x / EV), occ: out.occB.slice(), C: toRows(out.CB, n, X) } };
    r.orbitals = { alpha: levels(out.eA, out.occA), beta: levels(out.eB, out.occB) };
  }
  warn(r, 'semiApprox', { m: out.method });
  if (!out.converged) warn(r, 'semiNotConv', { n: out.iter });
  if (opt.frames && opt.frames.length && !opt.converged) warn(r, 'ffNotConv', { g: (opt.gmax || 0).toExponential(1) });
  return r;
}

/* EHT: out = semi/eht.js eht()의 결과 */
export function ehtResult(mol, out) {
  const r = common(mol, 'EHT');
  r.charge = out.charge; r.mult = null;
  r.semi = { kind: 'eht', method: 'EHT', Etot: out.Etot, nel: out.nel };
  r.charges.eht = out.charges.slice();
  r.zeff = r.atoms.map(a => ehtShell(a.el).val);
  r.basis = stoBasis(r.atoms, i => {
    const s = ehtShell(r.atoms[i].el), sh = [{ n: s.n, l: 0, zeta: s.zs }];
    if (s.nf > 1) sh.push({ n: s.n, l: 1, zeta: s.zp });
    return sh;
  });
  const n = r.basis.nbf;
  if (n !== out.nbf) throw new Error('basis size');
  const X = matMul(powSym(overlap(prepBasis(r.basis)), n, -0.5), powSym(out.S, n, 0.5), n);
  r.mo = { alpha: { e: out.e.map(x => x / EV), occ: out.occ.slice(), C: toRows(out.C, n, X) }, beta: null };
  r.orbitals = { alpha: levels(out.e, out.occ), beta: null };
  warn(r, 'semiApprox', { m: 'EHT' });
  return r;
}
