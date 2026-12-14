/* ab/run.js — 비경험 계산 작업: 한 점(sp), 구조 최적화(opt), 진동수·열화학(freq), 최적화 뒤 진동수(optfreq)
   abRun(mol, o, tick) → 원자료 { kind, method, basis, charge, mult, atoms(Å), scf, props, frames, opt, vib, thermo }
     mol: { atoms: [{ el, p }] } (Å),  o: { method: 'HF'|'B3LYP', basis, charge, mult, task, gtol }
     tick(frac, info): async — 진행률과 취소(작업자 ctx)
   구조 최적화: 중복 내부 좌표 BFGS(ab/opt.js), 기울기 성분 최댓값 < 4.5e-4 Eh/bohr(Gaussian 기본 기준의 최대 힘; 최적화 뒤 진동수면 1.5e-5, opt=tight), 100단계까지.
     앞 구조의 밀도에서 SCF를 시작한다.
   진동수: ab/freq.js (해석적 기울기의 중심 차분, 0.005 bohr). 열화학 298.15 K, 1 atm, 회전 대칭수는 지금 구조의 점군(허용 오차 0.01 Å).
   최적화 + 진동수에서 허수 진동(−20 cm⁻¹ 아래)이 남으면 그 모드 방향으로 0.2 Å 밀고 다시 최적화·진동수(2번까지, 역장 M3과 같은 방식). */
import { scf } from './scf.js';
import { gradient } from './grad.js';
import { harmonic, thermo, symmetryNumber, massOf } from './freq.js';
import { BOHR, abError, AB_LIMIT, AB_MAX_ATOMS, countBasis, abLimit } from './basis.js';
import { minimizeAb } from './opt.js';
import { pointGroup } from '../engine/symmetry.js';
import { dipole as dipoleOf, mulliken } from '../qc/ints.js';

export const AB_GTOL = 4.5e-4;                 // Eh/bohr (Gaussian 기본 기준의 최대 힘)
export const AB_GTOL_FREQ = 1.5e-5;            // 최적화 뒤 진동수: Gaussian opt=tight의 최대 힘(메틸 회전처럼 무른 방향까지 맞춘다)
export { AB_LIMIT, AB_MAX_ATOMS, countBasis, abLimit };

const cloneAtoms = atoms => atoms.map(a => ({ el: a.el, p: a.p.slice() }));

export function props(r) {
  const { sys } = r, n = r.n, Pt = r.PA.map((x, i) => x + r.PB[i]);
  const pb = sys.pb, S = r.S;
  const q = Array.from(mulliken(pb, Pt, S, sys.nuclei.map(a => a.z)));
  const mu = dipoleOf(pb, Pt, sys.nuclei);   // e·bohr
  return { mulliken: q, dipole: mu, nbf: n };
}

// 결과에 넣을 SCF 요약(행렬 빼고)
function scfSummary(r) {
  return {
    energy: r.energy, eNuc: r.eNuc, converged: r.converged, iter: r.iter, uhf: r.uhf, s2: r.s2, n: r.n, m: r.m,
    nel: r.sys.nel, na: r.sys.na, nb: r.sys.nb, mult: r.sys.mult, charge: r.sys.charge,
    mo: { alpha: { e: Array.from(r.mo.alpha.e), occ: Array.from(r.mo.alpha.occ), C: r.mo.alpha.C }, beta: r.mo.beta ? { e: Array.from(r.mo.beta.e), occ: Array.from(r.mo.beta.occ), C: r.mo.beta.C } : null },
    grid: r.xc ? r.xc.grid.n : null,
  };
}

export const AB_PUSH = 2;                      // 최적화 뒤 허수 진동이 남으면 그 방향으로 밀고 다시 최적화하는 횟수
export const AB_PUSH_STEP = 0.2;               // 밀 때 가장 많이 움직이는 원자의 거리 (Å)

export async function abRun(mol, o = {}, tick = async () => {}) {
  const method = o.method || 'HF', basis = o.basis || 'STO-3G', task = o.task || 'sp', xc = method === 'B3LYP' ? 'B3LYP' : null;
  if (mol.atoms.length > AB_MAX_ATOMS) throw abError('too many atoms', 'abTooBig', { n: mol.atoms.length, max: AB_MAX_ATOMS });
  const nbf = countBasis(mol.atoms, basis), lim = abLimit(method, task);
  if (nbf > lim) throw abError('too many basis functions', 'abTooBigBasis', { n: nbf, max: lim });
  const base = { basis, charge: o.charge || 0, mult: o.mult || 0, xc }, gtol = o.gtol || (task === 'optfreq' ? AB_GTOL_FREQ : AB_GTOL);
  const N = mol.atoms.length, n3 = 3 * N;
  // 단계별 진행률 몫. 다시 최적화할 때는 [lo, lo + span] 안에서 다시 센다
  const wOpt = task === 'opt' || task === 'optfreq' ? (task === 'optfreq' ? 0.5 : 0.95) : 0, wFreq = task === 'freq' || task === 'optfreq' ? (task === 'optfreq' ? 0.45 : 0.9) : 0;
  let last = null, frac = 0, lo = 0, span = 1;
  const at = f => lo + span * f;
  // SCF 반복마다 양보(취소가 들어오게) — 진행률은 단계 몫 그대로
  const hold = async () => tick(frac);
  const run1 = async (ats, extra = {}) => scf({ atoms: ats }, { ...base, P0: last ? { PA: last.PA, PB: last.PB } : null, tick: hold, ...extra });

  async function optimize(atoms) {
    const cur = cloneAtoms(atoms);
    let calls = 0;
    const f = async (x, g) => {
      for (let i = 0; i < N; i++) cur[i].p = [x[3 * i], x[3 * i + 1], x[3 * i + 2]];
      const r = await run1(cur);
      calls++;
      if (!r.converged) return NaN;
      last = r;
      const gr = gradient(r);
      let gm = 0;
      for (let i = 0; i < n3; i++) { g[i] = gr[i] / BOHR; gm = Math.max(gm, Math.abs(gr[i])); }   // Eh/Å
      frac = at(wOpt * Math.min(0.95, calls / 40));
      await tick(frac, { stage: 'opt', k: calls, e: r.energy, gmax: gm });
      return r.energy;
    };
    const x0 = Float64Array.from(atoms.flatMap(a => a.p));
    const res = await minimizeAb(f, x0, atoms.map(a => a.el), { gtol: gtol / BOHR, maxIter: o.maxIter || 100, keep: 60, log: o.optLog });
    return {
      atoms: Array.from({ length: N }, (_, i) => ({ el: atoms[i].el, p: [res.x[3 * i], res.x[3 * i + 1], res.x[3 * i + 2]] })),
      frames: res.frames.map(fr => ({ p: Array.from({ length: N }, (_, i) => [fr.x[3 * i], fr.x[3 * i + 1], fr.x[3 * i + 2]]), e: fr.E, gmax: fr.gmax * BOHR })),
      info: { converged: res.converged, iter: res.iter, gmax: res.gmax * BOHR, gtol, calls },
    };
  }
  // 마지막 구조에서 한 번 더(밀도·오비탈을 그 구조의 것으로)
  async function final(atoms) {
    const r = await run1(atoms, { conv: 1e-10, convD: 1e-7, tick: wOpt || wFreq ? hold : async (p) => tick(p * 0.9) });
    if (!r.converged) throw abError('SCF did not converge', 'abNoConv', { n: r.iter });
    last = r;
    return r;
  }
  // 헤세(기울기의 중심 차분, DFT 격자는 기준 구조의 것으로 고정)와 쌍극자 미분 → 조화 진동
  async function frequencies(atoms, r) {
    const x0 = atoms.flatMap(a => a.p.map(v => v / BOHR)), h = 0.005;
    const H = new Float64Array(n3 * n3), dmu = new Float64Array(n3 * 3), grid = r.xc ? r.xc.grid : null;
    for (let a = 0; a < n3; a++) {
      const gs = [], mus = [];
      for (const sg of [1, -1]) {
        const ats = cloneAtoms(atoms);
        ats[(a / 3) | 0].p[a % 3] = (x0[a] + sg * h) * BOHR;
        const rr = await scf({ atoms: ats }, { ...base, P0: { PA: r.PA, PB: r.PB }, grid, conv: 1e-11, convD: 1e-8, tick: hold });
        if (!rr.converged) throw abError('SCF did not converge', 'abNoConv', { n: rr.iter });
        gs.push(gradient(rr));
        mus.push(props(rr).dipole);
      }
      for (let b = 0; b < n3; b++) H[a * n3 + b] = (gs[0][b] - gs[1][b]) / (2 * h);
      for (let t = 0; t < 3; t++) dmu[a * 3 + t] = (mus[0][t] - mus[1][t]) / (2 * h);
      frac = at((wOpt ? 0.5 : 0) + wFreq * (a + 1) / n3);
      await tick(frac, { stage: 'freq', k: a + 1, n: n3 });
    }
    for (let a = 0; a < n3; a++) for (let b = 0; b < a; b++) { const v = 0.5 * (H[a * n3 + b] + H[b * n3 + a]); H[a * n3 + b] = H[b * n3 + a] = v; }
    const mass = atoms.map(a => massOf(a.el)), hv = harmonic(H, x0, mass, dmu);
    return { hv, x0, mass, nImag: hv.freq.filter(f => f < -20).length };
  }

  let atoms = cloneAtoms(mol.atoms), frames = null, optInfo = null, pushed = 0;
  if (wOpt) ({ atoms, frames, info: optInfo } = await optimize(atoms));
  let r = await final(atoms), fq = wFreq ? await frequencies(atoms, r) : null;
  // 최적화 뒤 허수 진동이 남으면(대칭인 출발 구조가 안장점에 머문 경우 등) 허수 모드를 더한 방향으로 밀고 다시 최적화·진동수
  while (task === 'optfreq' && fq.nImag && pushed < AB_PUSH) {
    pushed++;
    const d = new Float64Array(n3);
    fq.hv.freq.forEach((f, k) => { if (f < -20) for (let i = 0; i < n3; i++) d[i] += fq.hv.modes[k][i]; });
    let mx = 0; for (let i = 0; i < N; i++) mx = Math.max(mx, Math.hypot(d[3 * i], d[3 * i + 1], d[3 * i + 2]));
    if (!(mx > 0)) break;
    atoms = atoms.map((a, i) => ({ el: a.el, p: a.p.map((x, k) => x + AB_PUSH_STEP * d[3 * i + k] / mx) }));
    lo = 0.5; span = 0.5;
    const o2 = await optimize(atoms);
    atoms = o2.atoms; frames = frames.concat(o2.frames);
    optInfo = { ...o2.info, iter: optInfo.iter + o2.info.iter, calls: optInfo.calls + o2.info.calls };
    r = await final(atoms); fq = await frequencies(atoms, r);
  }

  const out = { kind: 'ab', method, basis, task, charge: r.sys.charge, mult: r.sys.mult, atoms: cloneAtoms(atoms), scf: scfSummary(r), props: props(r), frames, opt: optInfo, vib: null, thermo: null, basisObj: r.sys.basis, pushed };
  if (wOpt) out.grad = Array.from(gradient(r));
  if (fq) {
    const hv = fq.hv;
    out.vib = { freq: hv.freq, ir: hv.ir, redMass: hv.redMass, modes: hv.modes.map(m => Array.from(m)), linear: hv.linear };
    const pg = pointGroup({ atoms: atoms.map(a => ({ el: a.el, p: a.p })) }, 0.01);
    out.thermo = { ...thermo(r.energy, hv.freq, fq.x0, fq.mass, r.sys.mult, symmetryNumber(pg && pg.group)), group: pg ? pg.group : null };
    out.nImag = fq.nImag;
  }
  return out;
}
