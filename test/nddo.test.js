// AM1·PM3(NDDO): MOPAC v23.2.5 기준값(test/data/mopac/ref.json)과 견준다
//   생성열 1e-3 kcal/mol, 원자 전하 1e-5, 쌍극자 성분 1e-3 D, 오비탈 에너지 1e-4 eV, 기울기 성분 2e-3 kcal/mol/Å
import fs from 'node:fs';
import path from 'node:path';
import { fileURLToPath } from 'node:url';
import { nddo, nddoGrad, elementParams } from '../src/semi/nddo.js';
import { readMOL } from './mmff.test.js';

const dir = path.dirname(fileURLToPath(import.meta.url));
const MOLS = JSON.parse(fs.readFileSync(path.join(dir, 'data/mmff/mols.json'), 'utf8'));
const REF = JSON.parse(fs.readFileSync(path.join(dir, 'data/mopac/ref.json'), 'utf8'));
export const TOL = { hof: 1e-3, q: 1e-5, dip: 1e-3, e: 1e-4, g: 2e-3 };
const maxDiff = (a, b) => { let m = 0; for (let i = 0; i < a.length; i++) m = Math.max(m, Math.abs(a[i] - b[i])); return m; };

export default async function ({ ok }) {
  ok(REF.mols.length > 200, 'nddo: reference count');
  ok(elementParams('AM1', 'Xe') === null, 'unknown element → null');
  const worst = {}, slow = process.env.SEMI_FULL;   // 기울기는 시간이 걸려 기본은 일부만
  let nGrad = 0;
  for (const rec of REF.mols) {
    const mol = rec.i >= 0 ? readMOL(MOLS[rec.i].mol) : { atoms: rec.atoms.map(([el, x, y, z]) => ({ el, p: [x, y, z], q: 0 })) };
    if (rec.i >= 0) ok(MOLS[rec.i].s === rec.s, `nddo ${rec.s}: index`);
    for (const method of ['AM1', 'PM3']) {
      const ref = rec[method];
      if (!ref || ref.error) { ok(false, `nddo ${method} ${rec.s}: reference error`); continue; }
      let r;
      try { r = nddo(mol, { method, charge: rec.charge, mult: rec.mult }); } catch (e) { ok(false, `nddo ${method} ${rec.s}: ${e.message}`); continue; }
      const d = { hof: Math.abs(r.hof - ref.hof), q: maxDiff(r.charges, ref.q), dip: maxDiff(r.dipole.v, ref.dip) };
      if (ref.e) d.e = maxDiff(r.e.slice(ref.e0, ref.e0 + ref.e.length), ref.e);
      else d.e = Math.max(maxDiff(r.eA, ref.eA), maxDiff(r.eB, ref.eB));
      const doGrad = slow || mol.atoms.length <= 12 || rec.i % 7 === 0;
      if (doGrad) { d.g = maxDiff(nddoGrad(mol, r), ref.g); nGrad++; }
      const bad = Object.keys(d).filter(k => !(d[k] <= TOL[k]));
      ok(r.converged && !bad.length, `nddo ${method} ${rec.s}: ${bad.map(k => `Δ${k} ${d[k].toExponential(2)}`).join(' ')}${r.converged ? '' : ' (not converged)'}`);
      for (const k in d) worst[k] = Math.max(worst[k] || 0, d[k]);
    }
  }
  if (process.env.SEMI_VERBOSE) console.log('    nddo worst', worst, 'gradients', nGrad);
  // 생성열은 원자 순서와 상관없다
  {
    const m = { atoms: [{ el: 'C', p: [0, 0, 0] }, { el: 'O', p: [1.22, 0, 0] }, { el: 'H', p: [-0.55, 0.94, 0] }, { el: 'H', p: [-0.55, -0.94, 0] }] };
    const a = nddo(m, { method: 'PM3' }).hof, b = nddo({ atoms: [m.atoms[3], m.atoms[1], m.atoms[0], m.atoms[2]] }, { method: 'PM3' }).hof;
    ok(Math.abs(a - b) < 1e-8, 'atom order invariance');
  }
  // 기울기 = 에너지의 수치 미분 (SCF를 다시 푼다)
  {
    const m = { atoms: [{ el: 'N', p: [0, 0, 0.1] }, { el: 'H', p: [0.95, 0, -0.3] }, { el: 'H', p: [-0.45, 0.85, -0.3] }, { el: 'H', p: [-0.5, -0.8, -0.25] }] };
    const r = nddo(m, { method: 'AM1' }), g = nddoGrad(m, r), h = 1e-4;
    let err = 0;
    for (let a = 0; a < 4; a++) for (let k = 0; k < 3; k++) {
      const mp = structuredClone(m), mm = structuredClone(m); mp.atoms[a].p[k] += h; mm.atoms[a].p[k] -= h;
      const num = (nddo(mp, { method: 'AM1' }).hof - nddo(mm, { method: 'AM1' }).hof) / (2 * h);
      err = Math.max(err, Math.abs(num - g[3 * a + k]));
    }
    ok(err < 1e-3, 'gradient vs finite difference of ΔHf ' + err);
  }
}
