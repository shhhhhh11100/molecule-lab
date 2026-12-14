/* ab/basis.js — 비경험 계산용 기저: 분자(좌표 Å) + 기저 이름 → basis { shells, nbf, name } (qc/basis.js makeShell 모양)
   모든 함수는 Cartesian(6D·10F)이고 성분마다 정규화한다('each'). 6-31G(d)도 Gaussian·Pople 관례대로 6D다.
   결과 칸(qc)의 격자·표면 코드가 이 기저를 그대로 쓴다. */
import { makeShell } from '../qc/basis.js';
import { AB_BASIS } from './basis-data.js';

export const BOHR = 0.529177210903;            // Å (CODATA 2018, 앱 전체와 같은 값)
export const BASIS_NAMES = Object.keys(AB_BASIS);
const Z = { H: 1, He: 2, Li: 3, Be: 4, B: 5, C: 6, N: 7, O: 8, F: 9, Ne: 10, Na: 11, Mg: 12, Al: 13, Si: 14, P: 15, S: 16, Cl: 17, Ar: 18, Br: 35, I: 53 };
export const zOfEl = el => Z[el] || 0;

function abError(msg, code, params) { const e = new Error(msg); e.code = code; e.params = params || {}; return e; }
export { abError };

export function hasBasis(name, el) { return !!(AB_BASIS[name] && AB_BASIS[name][el]); }

// atoms: [{ el, p:[x,y,z] Å }] → { shells, nbf, name }
export function buildBasis(atoms, name) {
  const tab = AB_BASIS[name];
  if (!tab) throw abError('unknown basis ' + name, 'abBasis', { b: name });
  const shells = [];
  atoms.forEach((a, i) => {
    const sh = tab[a.el];
    if (!sh) throw abError(`${a.el} has no ${name} basis`, 'abNoBasis', { el: a.el, b: name });
    const c = a.p.map(x => x / BOHR);
    for (const [l, exps, coefs] of sh) shells.push(makeShell(i, c, l, false, exps, coefs, 'molden'));
  });
  return { shells, nbf: shells.reduce((s, x) => s + x.nf, 0), name };
}

// 방법·작업별 기저 함수 수 한계와 원자 수 한계 (화면이 계산 전에 확인한다). B3LYP는 격자 때문에 최적화·진동수를 더 작게
export const AB_LIMIT = { HF: { sp: 250, opt: 160, freq: 90 }, B3LYP: { sp: 250, opt: 110, freq: 60 } };
export const abLimit = (method, task) => (AB_LIMIT[method] || AB_LIMIT.HF)[task === 'optfreq' ? 'freq' : task] || AB_LIMIT.HF.sp;
// 대강 걸리는 시간(초, 이 앱을 만든 PC의 Node 기준, 몇 배 틀릴 수 있다)
//   HF 한 점 ≈ 7.6 s·(n/102)^3.3, B3LYP 격자 ≈ 34 s·(원자/12)·(n/102)², 기울기 ≈ 9.7 s·(n/102)^2.3 (+ B3LYP 격자의 0.22배)
//   최적화는 20단계(진동수와 함께면 엄격한 기준이라 25단계), 진동수는 6N번의 (앞 밀도에서 시작한 SCF + 기울기)
export function abCost(method, task, n, nat) {
  const x = n / 102, grid = method === 'B3LYP' ? 34 * (nat / 12) * x * x : 0;
  const sp = 7.6 * x ** 3.3 + grid, step = 0.5 * sp + 9.7 * x ** 2.3 + 0.22 * grid;
  let t = sp;
  if (task === 'opt') t += 20 * step;
  if (task === 'optfreq') t += 25 * step;
  if (task === 'freq' || task === 'optfreq') t += 6 * nat * step;
  return t;
}

export const AB_MAX_ATOMS = 40;
// 기저 함수 수 세기 — 기저가 없는 원소면 abNoBasis 오류
export const countBasis = (atoms, basis) => buildBasis(atoms, basis).nbf;
