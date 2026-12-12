/* qc/props.js — MO 계수가 있는 결과에서 직접 구하는 것(계산 작업자에서 돈다)
   · basisCheck: 읽은 MO가 정규 직교인지(max|CᵀSC − I|) 본다. Cartesian d·f·g의 정규화 약속은 프로그램마다 달라서
     ('each' 성분마다 1 | 'xl' x^l의 상수를 함께 씀) 맞는 쪽을 고른다. 어느 쪽도 맞지 않으면 ok = false:
     부호·순서 약속을 모르는 파일이므로 표면·전하·쌍극자·ESP를 그리지 않는다(틀린 로브보다 안 그리는 편이 낫다).
   · computeProps: 전자 수 tr(PS), Mulliken 전하, 쌍극자(e·bohr, 좌표 원점 기준) */
import { prepBasis } from './basis.js';
import { overlap, orthoError, densityMatrix, fromLower, traceProduct, mulliken, dipole } from './ints.js';

export const ORTHO_TOL = 1e-4;

export function basisCheck(basis, sets) {
  const one = cartNorm => { const pb = prepBasis(basis, cartNorm), S = overlap(pb); return { pb, S, cartNorm, err: orthoError(S, sets, pb.nbf) }; };
  let best = one('each');
  if (best.err > ORTHO_TOL && basis.shells.some(s => !s.pure && s.l >= 2)) { const alt = one('xl'); if (alt.err < best.err) best = alt; }
  best.ok = best.err <= ORTHO_TOL;
  return best;
}

// a: { basis, sets: [{C, occ}], density: 아래 삼각(Float64Array)|null, nuclei: [{ z(유효 핵전하), c:[x,y,z] bohr }] }
export function computeProps(a) {
  const chk = basisCheck(a.basis, a.sets);
  if (!chk.ok) return { ok: false, err: chk.err };
  const n = chk.pb.nbf;
  const P = a.density && a.density.length === n * (n + 1) / 2 ? fromLower(a.density, n) : densityMatrix(a.sets, n);
  return {
    ok: true, err: chk.err, cartNorm: chk.cartNorm,
    ne: traceProduct(P, chk.S, n),
    mulliken: Array.from(mulliken(chk.pb, P, chk.S, a.nuclei.map(x => x.z))),
    dipole: dipole(chk.pb, P, a.nuclei),
  };
}
