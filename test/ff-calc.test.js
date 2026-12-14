// test/ff-calc.test.js — 역장으로 하는 계산(M3): 최적화, 진동수, 이면각 스캔, 형태 찾기, 계산 결과 칸으로 넘기기
//   기준: RDKit 최적화 에너지(test/data/mmff/ref.json의 eopt), 뷰테인·사이클로헥세인 교과서 값과 같은 자리의 숫자
import fs from 'node:fs';
import path from 'node:path';
import { fileURLToPath } from 'node:url';
import { fromSmiles } from '../src/engine/index.js';
import { build, energy } from '../src/ff/mmff.js';
import { minimize } from '../src/ff/opt.js';
import { hessian, normalModes, symEig, WAVENUMBER } from '../src/ff/vib.js';
import { optimize, frequencies, scan, conformers, stereoKey, xyzOf } from '../src/ff/conf.js';
import { ffResult, resultMol } from '../src/qc/index.js';
import { readMOL } from './mmff.test.js';

const dir = path.dirname(fileURLToPath(import.meta.url));
const near = (a, b, tol) => Math.abs(a - b) <= tol;
const carbons = m => m.atoms.map((a, i) => i).filter(i => m.atoms[i].el === 'C');

async function freqOf(s) {
  const m = fromSmiles(s), sys = build(m), f = (x, g) => energy(sys, x, g).total;
  const r = await minimize(f, xyzOf(m), { gtol: 1e-6, maxIter: 5000 });
  return { m, sys, r, v: normalModes(await hessian(f, r.x), r.x, sys.mass, sys.charges) };
}

export default async function ({ ok }) {
  // 대칭 고윳값: A·V = V·D, VᵀV = I
  {
    const n = 7, A = new Float64Array(n * n);
    let s = 7;
    const rnd = () => { s = (s * 16807) % 2147483647; return s / 2147483647 - 0.5; };
    for (let i = 0; i < n; i++) for (let j = i; j < n; j++) A[i * n + j] = A[j * n + i] = rnd();
    const { d, V } = symEig(A, n);
    let err = 0, orth = 0;
    for (let i = 0; i < n; i++) for (let k = 0; k < n; k++) {
      let av = 0, vv = 0;
      for (let j = 0; j < n; j++) { av += A[i * n + j] * V[j * n + k]; vv += V[j * n + i] * V[j * n + k]; }
      err = Math.max(err, Math.abs(av - V[i * n + k] * d[k])); orth = Math.max(orth, Math.abs(vv - (i === k ? 1 : 0)));
    }
    ok(err < 1e-12 && orth < 1e-12 && [...d].every((v, i) => i === 0 || v >= d[i - 1]), `symEig: A·V = V·D ${err.toExponential(1)}, orthonormal ${orth.toExponential(1)}`);
    ok(near(WAVENUMBER, 108.59, 0.01), 'eigenvalue → cm⁻¹ factor ' + WAVENUMBER);
  }

  // 최적화: RDKit이 같은 출발점에서 찾은 극소 에너지와 같다(작은 분자 몇 개. 사이클로펜테인처럼 바닥이 평평하면 0.002쯤 달라 0.01까지)
  {
    const MOLS = JSON.parse(fs.readFileSync(path.join(dir, 'data/mmff/mols.json'), 'utf8'));
    const REF = JSON.parse(fs.readFileSync(path.join(dir, 'data/mmff/ref.json'), 'utf8'));
    let n = 0, bad = [];
    for (let t = 0; t < MOLS.length && n < 40; t++) {
      if (MOLS[t].mol.split('\n').length > 40) continue;
      const m = readMOL(MOLS[t].mol), sys = build(m), f = (x, g) => energy(sys, x, g).total;
      const r = await minimize(f, xyzOf(m), { gtol: 1e-4 });
      n++;
      if (!r.converged || r.E > REF[t].eopt + 0.01) bad.push(`${MOLS[t].s} ${r.E.toFixed(4)} vs ${REF[t].eopt.toFixed(4)}`);
    }
    ok(n === 40 && !bad.length, `optimizer reaches RDKit minima (${n}) · ${bad.join('; ')}`);
  }
  // 최적화는 R/S를 바꾸지 않고, 단계를 남긴다
  {
    const m = fromSmiles('C[C@H](O)CC'), o = await optimize(m, { keep: 20 });
    ok(o.r.converged && !o.stereoChanged && stereoKey(m, o.r.x) === stereoKey(m) && o.r.frames.length >= 2 && o.r.frames.length <= 20 && o.r.frames[0].E >= o.r.E, 'optimize: converged, stereo kept, frames ' + o.r.frames.length);
  }

  // 진동수: 물 3개, CO₂ 4개(직선: 병진·회전 5개), 굽힘 2개가 겹친다
  {
    const w = await freqOf('O');
    ok(w.v.freq.length === 3 && w.v.nTR === 6 && w.v.freq.every(f => f > 1000) && w.v.ir.every(i => i > 1), 'water: 3 real modes, all IR-active ' + w.v.freq.map(f => f.toFixed(0)));
    const c = await freqOf('O=C=O');
    ok(c.v.freq.length === 4 && c.v.linear && near(c.v.freq[0], c.v.freq[1], 0.5) && c.v.ir[2] < 1e-6, 'CO2: 4 modes, degenerate bend, symmetric stretch IR-inactive ' + c.v.freq.map(f => f.toFixed(0)));
    const b = await freqOf('CCCC');
    ok(b.v.freq.length === 36 && b.v.freq.every(f => f > 50) && Math.max(...b.v.ir) < 1e-6, 'butane: 36 real modes, zero MMFF charges → zero IR');
    // 계산 결과 칸 모양으로: 세기가 모두 0이면 세기 없이 + 경고
    const rb = ffResult(b.m, { ...b.r, parts: energy(b.sys, b.r.x).parts, charges: b.sys.charges, iter: b.r.iter, converged: true, frames: [], freq: b.v.freq, ir: b.v.ir, redMass: b.v.redMass, modes: b.v.modes }, 'freq');
    ok(rb.format === 'mmff' && rb.vib.ir === null && rb.warnings.some(x => x.code === 'ffIrZero') && rb.warnings.some(x => x.code === 'ffApprox') && rb.vib.modes.length === 36, 'ffResult: zero IR → positions only + warning');
    const rw = ffResult(w.m, { ...w.r, parts: energy(w.sys, w.r.x).parts, charges: w.sys.charges, converged: true, frames: [], freq: w.v.freq, ir: w.v.ir, redMass: w.v.redMass, modes: w.v.modes }, 'freq');
    ok(rw.vib.ir && rw.dipole && near(rw.dipole.tot, 2.1, 0.6) && near(rw.energy.total * 627.5094740631, w.r.E, 1e-9), 'ffResult: water IR, dipole ' + rw.dipole.tot.toFixed(2) + ' D, energy in Eh');
  }
  // CO₂: MMFF94는 O를 형식 32(카복실산 이온형 O)로 두어 C–O가 단일 결합 길이(1.405 Å)·힘 상수(5.13 mdyn/Å)가 된다.
  //   그래서 진동수가 실험보다 많이 낮다(MMFF94 자체의 한계). RDKit 2026.09.3과 같은 값인지만 확인(굽힌 구조의 에너지·기울기)
  {
    const m = fromSmiles('O=C=O'), sys = build(m), x = Float64Array.from([-1.3, 0.15, 0, 0, 0, 0.02, 1.25, 0.2, -0.05]), g = new Float64Array(9);
    const E = energy(sys, x, g).total, ref = [96.066168, 6.664727, -3.122991, 56.754137, -0.672734, -0.649977, -152.820305, -5.991993, 3.772968];
    ok(sys.types.join() === '32,4,32' && near(sys.terms.bond[0].r0, 1.405, 1e-9) && near(E, 16.69249395, 1e-7) && ref.every((v, i) => near(g[i], v, 1e-5)), 'CO2 matches RDKit MMFF94 (types 32,4,32, r0 1.405)');
  }
  // 대칭인 출발 구조(아세톤: 메틸기가 가려진 안장점)에서도 허수 진동 없이 극소점까지
  {
    const o = await frequencies(fromSmiles('CC(=O)C'));
    ok(o.v.freq.length === 24 && o.v.freq.every(f => f > 0) && o.r.frames.length >= 2 && o.r.frames.length <= 60, 'acetone frequencies: no imaginary mode ' + o.v.freq.slice(0, 3).map(f => f.toFixed(0)));
  }
  // 결과 → 분자: 계산한 분자의 결합·형식 전하를 그대로
  {
    const m = fromSmiles('C[NH3+]'), o = await optimize(m, { keep: 10 });
    const R = ffResult(m, { x: o.r.x, E: o.r.E, parts: o.parts, iter: o.r.iter, converged: o.r.converged, gmax: o.r.gmax, frames: o.r.frames, charges: o.sys.charges }, 'opt');
    const back = resultMol(R);
    ok(back.bonds.length === m.bonds.length && back.bonds.every((b, k) => b.a === m.bonds[k].a && b.b === m.bonds[k].b && b.o === m.bonds[k].o) && back.atoms.reduce((s, a) => s + a.q, 0) === 1 && R.dipole === null && R.frames.length === o.r.frames.length, 'resultMol keeps bonds and formal charge; no dipole for an ion');
  }

  // 이면각 스캔: 뷰테인 anti 0, gauche ≈ 0.8, syn ≈ 5.2 kcal/mol
  {
    const m = fromSmiles('CCCC'), r = await scan(m, carbons(m), { step: 60 });
    const at = d => r.points.find(p => near(p.target, d, 0.1));
    ok(!r.ring && r.points.length === 7 && near(at(180).dE, 0, 0.02) && near(at(60).dE, 0.84, 0.15) && near(at(-60).dE, 0.84, 0.15) && near(at(0).dE, 5.2, 0.3) && r.points.every(p => near(((p.phi - p.target + 540) % 360) - 180, 0, 2)), 'butane scan ' + r.points.map(p => `${p.target}:${p.dE.toFixed(2)}`).join(' '));
  }
  // 사이클로헥세인 고리 결합: 의자형 → 반의자형(≈ 10.6) → 꼬인 보트형(≈ 6)
  {
    const m = fromSmiles('C1CCCCC1'), r = await scan(m, carbons(m).slice(0, 4), { step: 10 });
    const top = Math.max(...r.points.map(p => p.dE)), last = r.points[r.points.length - 1];
    ok(r.ring && near(top, 10.6, 0.8) && near(r.points[0].dE, 0, 0.05) && near(last.dE, 6, 1) && near(last.phi, -r.points[0].phi, 3), `cyclohexane ring scan: barrier ${top.toFixed(2)}, end ${last.dE.toFixed(2)}`);
    let e; try { await scan(fromSmiles('c1ccccc1'), carbons(fromSmiles('c1ccccc1')).slice(0, 4)); } catch (x) { e = x; }
    ok(e && e.code === 'ffScanRing', 'aromatic ring bond is not scanned');
  }

  // 형태 찾기: 뷰테인 anti + gauche 2개(anti ≈ 65%), 메틸사이클로헥세인 적도·축(ΔE ≈ 1.4)
  {
    const b = await conformers(fromSmiles('CCCC'));
    ok(b.systematic && b.conformers.length === 3 && near(b.conformers[1].dE, 0.78, 0.1) && near(b.conformers[1].dE, b.conformers[2].dE, 0.01) && near(b.conformers[0].pop, 0.65, 0.05), 'butane conformers ' + b.conformers.map(c => c.dE.toFixed(2) + '/' + (c.pop * 100).toFixed(0) + '%'));
    const c = await conformers(fromSmiles('CC1CCCCC1'));
    ok(c.nRing === 1 && c.conformers.length === 2 && near(c.conformers[1].dE, 1.37, 0.2), 'methylcyclohexane: equatorial/axial ' + c.conformers.map(x => x.dE.toFixed(2)));
    const k = fromSmiles('C[C@@H]1CC[C@H](C)CC1'), ck = await conformers(k);
    ok(ck.conformers.every(x => stereoKey(k, x.x) === stereoKey(k)), 'conformers keep R/S (trans-1,4-dimethylcyclohexane)');
  }
}
