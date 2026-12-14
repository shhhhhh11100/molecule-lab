// test/mmff.test.js — MMFF94 역장(src/ff)을 RDKit 기준값(test/data/mmff/ref.json)과 견준다
//   원자 형식은 모두 같아야 하고, 부분 전하·항별 에너지·기울기는 작은 허용 오차 안에서 같아야 한다.
//   기울기는 유한 차분과도 견준다(부호 실수를 잡으려고).
import fs from 'node:fs';
import path from 'node:path';
import { fileURLToPath } from 'node:url';
import { fromMOL } from '../src/engine/io.js';
import { build, energy, TERM_KEYS } from '../src/ff/mmff.js';

const dir = path.dirname(fileURLToPath(import.meta.url));
const MOLS = JSON.parse(fs.readFileSync(path.join(dir, 'data/mmff/mols.json'), 'utf8'));
const REF = JSON.parse(fs.readFileSync(path.join(dir, 'data/mmff/ref.json'), 'utf8'));
export const xyz = m => Float64Array.from(m.atoms.flatMap(a => a.p));
// fromMOL은 수소가 없는 분자(CCl₄ 등)를 다시 정리하므로, 좌표는 MOL 글자에서 그대로 읽어 넣는다
export function readMOL(text) {
  const m = fromMOL(text), L = text.split(/\r?\n/);
  m.atoms.forEach((a, i) => { const t = L[4 + i]; a.p = [+t.slice(0, 10), +t.slice(10, 20), +t.slice(20, 30)]; });
  return m;
}

export default async function ({ ok }) {
  ok(MOLS.length === REF.length && MOLS.length > 200, 'mmff: 기준 분자 수');
  let nType = 0, nE = 0, worstE = 0, worstG = 0, worstQ = 0;
  for (let t = 0; t < MOLS.length; t++) {
    const rec = MOLS[t], ref = REF[t], s = rec.s;
    ok(ref.s === s && !ref.error, `mmff ${s}: 기준값`);
    const m = readMOL(rec.mol);
    let sys;
    try { sys = build(m); } catch (e) { ok(false, `mmff ${s}: 만들기 실패 ${e.message}`); continue; }
    const tOk = sys.types.every((v, i) => v === ref.types[i]);
    ok(tOk, `mmff ${s}: 원자 형식 ${sys.types.join(',')} ≠ ${ref.types.join(',')}`);
    if (tOk) nType++; else continue;
    const dq = Math.max(...sys.charges.map((q, i) => Math.abs(q - ref.charges[i])));
    worstQ = Math.max(worstQ, dq);
    ok(dq < 2e-6, `mmff ${s}: 부분 전하 차이 ${dq}`);
    const x = xyz(m), g = new Float64Array(x.length), E = energy(sys, x, g);
    for (const k of TERM_KEYS) {
      const d = Math.abs(E.parts[k] - ref.parts[k]), tol = 1e-5 * Math.max(1, Math.abs(ref.parts[k]));
      worstE = Math.max(worstE, d / Math.max(1, Math.abs(ref.parts[k])));
      ok(d < tol, `mmff ${s}: ${k} ${E.parts[k].toFixed(5)} ≠ ${ref.parts[k]}`);
    }
    const dg = Math.max(...Array.from(g, (v, i) => Math.abs(v - ref.grad[i]) / Math.max(1, Math.abs(ref.grad[i]))));
    worstG = Math.max(worstG, dg);
    ok(dg < 1e-5, `mmff ${s}: 기울기 차이 ${dg}`);
    if (dg < 1e-5) nE++;
  }
  // 유한 차분: 몇 분자만(느리다)
  for (const t of [3, 40, 120, MOLS.length - 5]) {
    const m = readMOL(MOLS[t].mol), sys = build(m), x = xyz(m), g = new Float64Array(x.length);
    energy(sys, x, g);
    let worst = 0;
    for (let q = 0; q < x.length; q++) {
      const h = 1e-5, xp = x.slice(), xm = x.slice(); xp[q] += h; xm[q] -= h;
      worst = Math.max(worst, Math.abs((energy(sys, xp).total - energy(sys, xm).total) / (2 * h) - g[q]));
    }
    ok(worst < 1e-5, `mmff ${MOLS[t].s}: 유한 차분 기울기 차이 ${worst}`);
  }
  if (process.env.MMFF_VERBOSE) console.log(`    형식 일치 ${nType}/${MOLS.length}, 에너지·기울기 일치 ${nE}, 최대 상대 차이 E ${worstE.toExponential(1)} g ${worstG.toExponential(1)} q ${worstQ.toExponential(1)}`);
}
