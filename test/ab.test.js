// 비경험 계산(M5): PySCF 2.15.1 기준값(test/data/pyscf-ab/ref.json)과 견준다
//   에너지 1e-6 Eh(완료 기준), 오비탈 에너지 1e-6 Eh, Mulliken 전하 1e-5, 쌍극자 성분 1e-5 e·bohr, 기울기 성분 1e-6 Eh/bohr, ⟨S²⟩ 1e-6
//   기본은 일부만(시간), AB_FULL=1 이면 전부. AB_VERBOSE=1 이면 가장 큰 차이를 보여 준다.
import fs from 'node:fs';
import path from 'node:path';
import { fileURLToPath } from 'node:url';
import { scf } from '../src/ab/scf.js';
import { gradient } from '../src/ab/grad.js';
import { abRun, props, countBasis, AB_LIMIT } from '../src/ab/run.js';
import { thermo, symmetryNumber, massOf } from '../src/ab/freq.js';
import { BOHR, buildBasis, hasBasis } from '../src/ab/basis.js';
import { FUNCTIONALS } from '../src/ab/xc.js';
import { primitives, evalPrims } from '../src/ab/opt.js';
import { fromSmiles } from '../src/engine/embed.js';

const dir = path.dirname(fileURLToPath(import.meta.url));
const MOLS = JSON.parse(fs.readFileSync(path.join(dir, 'data/pyscf-ab/mols.json'), 'utf8'));
const REF = JSON.parse(fs.readFileSync(path.join(dir, 'data/pyscf-ab/ref.json'), 'utf8'));
export const TOL = { e: 1e-6, mo: 1e-6, q: 1e-5, dip: 1e-5, g: 1e-6, s2: 1e-6 };
// OH 라디칼 B3LYP/STO-3G: 반쯤 찬 π 두 개가 거의 겹쳐 SCF 해가 아주 평평하다(앱 에너지가 7.5e−8 Eh 낮다). 오비탈·기울기만 느슨하게
const LOOSE = { 'B3LYP/STO-3G [OH]': { mo: 1e-5, g: 1e-5 } };
const maxDiff = (a, b) => { let m = a.length === b.length ? 0 : Infinity; for (let i = 0; i < a.length; i++) m = Math.max(m, Math.abs(a[i] - b[i])); return m; };
const toMol = m => ({ atoms: m.atoms.map(([el, x, y, z]) => ({ el, p: [x, y, z] })) });

// 기본으로 돌릴 것(npm test가 오래 걸리지 않게): HF/STO-3G 전부(기울기는 원자 6개까지), 원자 3개까지의 HF 전부,
// B3LYP는 물·OH 라디칼(모든 기저)과 HCl·O₂ 삼중항(STO-3G·3-21G). 나머지는 AB_FULL=1
function inDefault(rec, m) {
  if (rec.method === 'HF') return rec.basis === 'STO-3G' || m.atoms.length <= 3;
  return m.s === 'O' || m.s === '[OH]' || (rec.basis !== '6-31G(d)' && (m.s === 'Cl' || m.s === '[O][O]'));
}
const gradDefault = (rec, m) => m.atoms.length <= 3 || (rec.method === 'HF' && rec.basis === 'STO-3G' && m.atoms.length <= 6);

export default async function ({ ok }) {
  const FULL = process.env.AB_FULL, worst = {}, T0 = Date.now(), lap = msg => process.env.AB_VERBOSE && console.log('    ab time', msg, Date.now() - T0, 'ms');
  ok(REF.calc.length > 200 && REF.bohr === BOHR, 'ab: reference count and bohr');
  ok(Math.abs(FUNCTIONALS.B3LYP.hyb - 0.2) < 1e-15, 'B3LYP hybrid fraction');
  let nRun = 0;
  for (const rec of REF.calc) {
    const m = MOLS[rec.k];
    ok(m.s === rec.s, `ab ${rec.s}: index`);
    if (!FULL && !inDefault(rec, m)) continue;
    nRun++;
    const tc = Date.now();
    const tag = `ab ${rec.method}/${rec.basis} ${rec.s}`;
    let r;
    try { r = await scf(toMol(m), { basis: rec.basis, charge: m.charge, mult: m.mult, xc: rec.method === 'B3LYP' ? 'B3LYP' : null }); } catch (e) { ok(false, `${tag}: ${e.message}`); continue; }
    ok(r.n === rec.nbf, `${tag}: nbf ${r.n} vs ${rec.nbf}`);
    const p = props(r), d = { e: Math.abs(r.energy - rec.e), q: maxDiff(p.mulliken, rec.mulliken), dip: maxDiff(p.dipole, rec.dipole) };
    d.mo = maxDiff(r.mo.alpha.e, rec.moA);
    if (rec.moB) { d.mo = Math.max(d.mo, maxDiff(r.mo.beta.e, rec.moB)); d.s2 = Math.abs(r.s2 - rec.s2); }
    if (FULL || gradDefault(rec, m)) d.g = maxDiff(gradient(r), rec.grad);
    const tol = { ...TOL, ...LOOSE[`${rec.method}/${rec.basis} ${rec.s}`] };
    const bad = Object.keys(d).filter(k => !(d[k] <= tol[k]));
    ok(r.converged && !bad.length, `${tag}: ${bad.map(k => `Δ${k} ${d[k].toExponential(2)}`).join(' ')}${r.converged ? '' : ' (not converged)'}`);
    for (const k in d) worst[k] = Math.max(worst[k] || 0, d[k]);
    if (process.env.AB_VERBOSE > 1 && Date.now() - tc > 400) console.log('   ', tag, Date.now() - tc, 'ms');
  }
  if (process.env.AB_VERBOSE) console.log('    ab worst', worst, 'calcs', nRun);
  lap('calc');

  // 진동수·IR·열화학 (PySCF: 해석적 헤세; 앱: 해석적 기울기의 중심 차분)
  for (const fr of REF.freq) {
    const m = MOLS[fr.k], tag = `ab freq ${fr.method}/${fr.basis} ${fr.s}`;
    ok(m.s === fr.s, `${tag}: index`);
    // 질량은 같은 표준 원자량(F는 앱 표가 18.9984, PySCF가 18.998403163)
    ok(maxDiff(m.atoms.map(a => massOf(a[0])), fr.masses) < 1e-5, `${tag}: masses`);
    // 열화학 식만: PySCF 진동수·대칭수를 그대로 넣으면 같은 값이 나와야 한다(PySCF는 CODATA 2014, 앱은 2018 상수라 1e−8 Eh 안팎 차이)
    const x = m.atoms.flatMap(a => a.slice(1).map(v => v / BOHR));
    const t0 = thermo(fr.thermo.E0, fr.freq, x, fr.masses, m.mult, fr.sym_number);
    const dT = Math.max(Math.abs(t0.ZPE - fr.thermo.ZPE), Math.abs(t0.E - fr.thermo.E_tot), Math.abs(t0.H - fr.thermo.H_tot), Math.abs(t0.G - fr.thermo.G_tot), Math.abs(t0.S - fr.thermo.S_tot), Math.abs(t0.Cv - fr.thermo.Cv_tot));
    ok(dT < 2e-8, `${tag}: thermo formulas ${dT.toExponential(2)}`);
    if (!FULL && (fr.method === 'B3LYP' || m.atoms.length > 3)) continue;
    const r = await abRun(toMol(m), { method: fr.method, basis: fr.basis, charge: m.charge, mult: m.mult, task: 'freq' });
    const f = r.vib.freq, df = maxDiff(f, fr.freq);
    ok(df < 0.5, `${tag}: frequencies Δ ${df.toFixed(3)} cm⁻¹ (${f.map(v => v.toFixed(1)).join(' ')})`);
    // IR: 세기 1 % + 0.05 km/mol
    const dIr = Math.max(...r.vib.ir.map((v, i) => Math.abs(v - fr.ir[i]) - 0.01 * Math.abs(fr.ir[i])));
    ok(dIr < 0.05, `${tag}: IR ${r.vib.ir.map(v => v.toFixed(2)).join(' ')} vs ${fr.ir.map(v => v.toFixed(2)).join(' ')}`);
    const t1 = thermo(fr.thermo.E0, f, x, fr.masses, m.mult, fr.sym_number);
    ok(Math.abs(t1.ZPE - fr.thermo.ZPE) < 1e-5 && Math.abs(t1.G - fr.thermo.G_tot) < 2e-5, `${tag}: ZPE ${t1.ZPE} vs ${fr.thermo.ZPE}, G ${t1.G} vs ${fr.thermo.G_tot}`);
    if (process.env.AB_VERBOSE) console.log('   ', tag, 'Δfreq', df.toFixed(4), 'ΔZPE', (t1.ZPE - fr.thermo.ZPE).toExponential(2));
  }

  lap('freq');
  // 회전 대칭수
  const sig = { C1: 1, Cs: 1, Ci: 1, C2v: 2, C3v: 3, D2h: 4, D3h: 6, D6h: 12, Td: 12, Oh: 24, 'D∞h': 2, 'C∞v': 1 };
  for (const g in sig) ok(symmetryNumber(g) === sig[g], `symmetry number ${g}`);

  // 기울기 = 에너지의 수치 미분 (B3LYP, 격자 고정, UKS)
  {
    const mol = { atoms: [{ el: 'O', p: [0.02, 0, 0.11] }, { el: 'H', p: [0, 0.78, -0.46] }] };
    const r0 = await scf(mol, { basis: 'STO-3G', mult: 2, xc: 'B3LYP' }), g = gradient(r0), grid = r0.xc.grid, h = 1e-4;
    let err = 0;
    for (const [a, k] of [[0, 2], [1, 1]]) {
      const e = [];
      for (const s of [1, -1]) {
        const mm = structuredClone(mol); mm.atoms[a].p[k] += s * h * BOHR;
        e.push((await scf(mm, { basis: 'STO-3G', mult: 2, xc: 'B3LYP', grid, P0: { PA: r0.PA, PB: r0.PB }, conv: 1e-12 })).energy);
      }
      err = Math.max(err, Math.abs((e[0] - e[1]) / (2 * h) - g[3 * a + k]));
    }
    ok(err < 1e-6, 'B3LYP UKS gradient vs finite difference ' + err.toExponential(2));
  }

  lap('fd grad');
  // 원자 순서를 바꿔도 에너지가 같다
  {
    const at = [{ el: 'N', p: [0, 0, 0.1] }, { el: 'H', p: [0.95, 0, -0.3] }, { el: 'H', p: [-0.45, 0.85, -0.3] }, { el: 'H', p: [-0.5, -0.8, -0.25] }];
    const a = (await scf({ atoms: at }, { basis: '3-21G' })).energy, b = (await scf({ atoms: [at[2], at[0], at[3], at[1]] }, { basis: '3-21G' })).energy;
    ok(Math.abs(a - b) < 1e-9, 'atom order invariance');
  }

  // 기저가 없는 원소, 한계
  ok(!hasBasis('6-31G(d)', 'I') && hasBasis('3-21G', 'I') && hasBasis('STO-3G', 'Ar'), 'basis availability');
  let err = null;
  try { buildBasis([{ el: 'I', p: [0, 0, 0] }], '6-31G(d)'); } catch (e) { err = e; }
  ok(err && err.code === 'abNoBasis', 'missing basis error');
  ok(countBasis([{ el: 'C', p: [0, 0, 0] }], '6-31G(d)') === 15 && countBasis([{ el: 'H', p: [0, 0, 0] }], '3-21G') === 2, 'basis function count');
  err = null;
  try { await abRun({ atoms: Array.from({ length: 12 }, (_, i) => ({ el: 'C', p: [1.4 * i, 0, 0] })) }, { basis: '6-31G(d)', task: 'freq' }); } catch (e) { err = e; }
  ok(err && err.code === 'abTooBigBasis' && err.params.max === AB_LIMIT.HF.freq, 'basis limit for frequencies');

  // 최적화: 물 HF/STO-3G (문헌 값 R(OH) 0.989 Å, ∠HOH 100.0°)
  {
    const r = await abRun({ atoms: [{ el: 'O', p: [0, 0, 0.1] }, { el: 'H', p: [0, 0.8, -0.45] }, { el: 'H', p: [0, -0.75, -0.5] }] }, { method: 'HF', basis: 'STO-3G', task: 'opt' });
    const [O, H1, H2] = r.atoms.map(a => a.p), d = (u, v) => Math.hypot(u[0] - v[0], u[1] - v[1], u[2] - v[2]);
    const ang = Math.acos(((H1[0] - O[0]) * (H2[0] - O[0]) + (H1[1] - O[1]) * (H2[1] - O[1]) + (H1[2] - O[2]) * (H2[2] - O[2])) / (d(O, H1) * d(O, H2))) * 180 / Math.PI;
    ok(r.opt.converged && Math.abs(d(O, H1) - 0.989) < 2e-3 && Math.abs(d(O, H2) - 0.989) < 2e-3 && Math.abs(ang - 100.0) < 0.3, `water STO-3G opt ${d(O, H1).toFixed(4)} ${ang.toFixed(2)}`);
    ok(Math.abs(r.scf.energy - -74.965901) < 2e-6, 'water STO-3G optimized energy ' + r.scf.energy);
  }
  const smiMol = smi => ({ atoms: fromSmiles(smi).atoms.map(a => ({ el: a.el, p: a.p })) });
  // 내부 좌표: B 행렬(결합·각·비틀림)이 수치 미분과 같은지 (아세트산, 흔든 구조)
  {
    const m = smiMol('CC(=O)O'), els = m.atoms.map(a => a.el);
    const x = Float64Array.from(m.atoms.flatMap((a, i) => a.p.map((v, k) => (v + 0.05 * Math.sin(7 * i + 3 * k)) / BOHR)));
    const list = primitives(x, els), n = x.length, { B } = evalPrims(x, list), worstB = [0, 0, 0], h = 1e-5;
    for (let i = 0; i < n; i++) {
      const xp = Float64Array.from(x), xm = Float64Array.from(x); xp[i] += h; xm[i] -= h;
      const qp = evalPrims(xp, list).q, qm = evalPrims(xm, list).q;
      list.forEach((p, r) => { let dq = qp[r] - qm[r]; if (p.t === 2) dq = Math.atan2(Math.sin(dq), Math.cos(dq)); worstB[p.t] = Math.max(worstB[p.t], Math.abs(dq / (2 * h) - B[r * n + i])); });
    }
    ok(list.length && worstB.every(v => v < 1e-8), 'internal coordinate B matrix vs finite difference ' + worstB.map(v => v.toExponential(1)));
    const lin = primitives(Float64Array.from([0, 0, 0, 0, 0, 2.2, 0, 0, -2.2]), ['C', 'O', 'O']);
    ok(lin && lin.length === 2 && lin.every(p => p.t === 0), 'linear CO2: bonds only (bend left out)');
    ok(primitives(Float64Array.from([0, 0, 0, 0, 0, 1.8, 0, 0, 9, 0, 0, 10.8]), ['O', 'H', 'O', 'H']) === null, 'two fragments: no internal coordinates');
  }
  // 최적화가 몇 단계에 끝나는지: 에탄올(내부 좌표), CO₂(일직선 → 직교 좌표)
  for (const [smi, maxIt] of [['CCO', 15], ['O=C=O', 10]]) {
    const r = await abRun(smiMol(smi), { method: 'HF', basis: 'STO-3G', task: 'opt' });
    ok(r.opt.converged && r.opt.iter <= maxIt, `${smi} STO-3G opt in ${r.opt.iter} steps`);
  }
  // 시스-2-뷰텐: SMILES 구조는 메틸이 안장점 방향(C2v) → 허수 진동을 따라 밀고 다시 최적화해 최저점에 닿아야 한다(약 2분)
  if (FULL) {
    const r = await abRun(smiMol('C/C=C\\C'), { method: 'HF', basis: 'STO-3G', task: 'optfreq' });
    ok(r.nImag === 0 && r.pushed >= 1 && Math.abs(r.scf.energy - -154.243612) < 2e-6, `cis-2-butene optfreq: nImag ${r.nImag}, pushed ${r.pushed}, E ${r.scf.energy}`);
    lap('butene');
  }
}
