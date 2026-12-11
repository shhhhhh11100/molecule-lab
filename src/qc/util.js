/* qc/util.js — 계산 결과 파일 읽기에 함께 쓰는 단위, 글자 다루기, 결과 틀
   결과(result)의 단위: 좌표 Å, 에너지 Eh(하트리), 진동수 cm⁻¹, IR 세기 km/mol, 쌍극자 Debye.
   격자(cube)와 기저 함수 중심은 계산 프로그램처럼 bohr로 둔다(그릴 때 Å로 바꾼다). */
import { engineError } from '../engine/errors.js';
import { PT, symOf } from '../engine/ptable.js';

export const BOHR = 0.529177210903;      // 1 bohr = 0.529 Å (CODATA 2018)
export const DEBYE = 2.541746473;        // 1 e·bohr = 2.5417 D
export const EV = 27.211386245988;       // 1 Eh = 27.211 eV
export const KCAL = 627.5094740631;      // 1 Eh = 627.51 kcal/mol
export { symOf };

// 줄 나누기: Windows(CRLF)·옛 Mac(CR) 줄 끝도 같게
export const lines = text => String(text).replace(/\r\n?/g, '\n').split('\n');
// 포트란 지수(1.0D-03)도 읽는다
export const num = s => parseFloat(String(s).replace(/[dD]/, 'E'));
// 한 줄의 수를 모두: 붙어 찍힌 수(-10.01922-10.01915)도 나눠 읽는다
const NUM = /[-+]?(?:\d+\.?\d*|\.\d+)(?:[EeDd][-+]?\d+)?/g;
export const nums = s => (String(s).match(NUM) || []).map(num);
// 원소 기호 다듬기('CL' → 'Cl', 'C1' → 'C'). 모르는 기호는 ''
export function sym(s) {
  const t = String(s).replace(/[^A-Za-z]/g, '');
  if (!t) return '';
  const two = t[0].toUpperCase() + (t[1] ? t[1].toLowerCase() : '');
  if (t.length >= 2 && PT[two]) return two;
  const one = t[0].toUpperCase();
  return PT[one] ? one : '';
}
export const zOf = s => { const e = sym(s); return e ? PT[e].z : 0; };

// 결과 틀: 파서는 이것을 채워 돌려준다. 없는 것은 null
export function newResult(format, file) {
  return {
    kind: 'result', format, files: file ? [file] : [],
    program: null, version: null, title: null, route: null, method: null, basisSet: null, charge: null, mult: null,
    atoms: null,        // [{ el, z, p:[x,y,z] Å }] — 대표(마지막) 구조
    frames: [],         // 최적화·궤적 단계 [{ p:[[x,y,z]…] Å, e: Eh|null, conv: [{ key, value, thr, ok }]|null, gnorm }]
    opt: null,          // { done, converged } 구조 최적화였다면
    stationary: null,   // 진동수 계산 끝의 정류점 확인(Gaussian): true/false
    energy: {},         // { total, scf, mp2, zpe, h, g } Eh
    normal: null,       // 정상 종료 true / 오류 종료 false / 모름 null
    orbitals: null,     // { alpha: [{ n, e, occ }], beta: [...]|null } e: Eh, n: 1부터
    charges: {},        // { mulliken: [...], loewdin: [...], apt, esp, hirshfeld, cm5, gfn2 }
    dipole: null,       // { v: [x,y,z] D, tot }
    propFrame: null,    // 오비탈·전하·쌍극자를 계산한 구조(frames 번호). null이면 마지막 구조
    vib: null,          // { freq: [cm⁻¹], ir: [km/mol]|null, redMass, sym, modes: [Float64Array(3N)]|null }
    basis: null,        // 기저 함수 (qc/basis.js 모양)
    mo: null,           // { alpha: { e, occ, C: Float64Array(nmo·nbf) }, beta }
    density: null,      // 전체 밀도 행렬(아래 삼각) Float64Array|null
    zeff: null,         // 유효 핵전하(ECP를 쓰면 Z보다 작다)
    grids: [],          // [{ kind: 'orbital'|'density'|'potential'|'field', label, origin, axes, n, values, mo }] bohr
    warnings: [],       // [{ code, params }] — 화면이 'res.warn.' + code 로 글자를 찾는다
  };
}
export const warn = (r, code, params) => { if (!r.warnings.some(w => w.code === code)) r.warnings.push({ code, params: params || {} }); };
export const atomsOf = (Z, P) => Z.map((z, i) => ({ el: symOf(z), z, p: P[i] }));
// 원자 목록을 결과에 넣고 frames가 비어 있으면 한 단계로 만든다
export function setAtoms(r, atoms) {
  r.atoms = atoms;
  if (!r.frames.length) r.frames.push({ p: atoms.map(a => a.p.slice()), e: r.energy.total != null ? r.energy.total : null, conv: null });
}
export const fail = (msg, code, params) => engineError(msg, code, params);
export const sameGeom = (a, b, tol = 1e-4) => a && b && a.length === b.length && a.every((p, i) => Math.abs(p[0] - b[i][0]) < tol && Math.abs(p[1] - b[i][1]) < tol && Math.abs(p[2] - b[i][2]) < tol);
// 오비탈 점유 수로 HOMO 번호(0부터): 점유가 0.5보다 큰 마지막 오비탈
export function homoIndex(list) { let h = -1; list.forEach((o, i) => { if (o.occ > 0.5) h = i; }); return h; }
