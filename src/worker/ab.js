/* worker/ab.js — 비경험 계산 작업(src/ab/). 분자는 { atoms: [{ el, p, q }], bonds }, 좌표 Å
     'ab.run' { mol, method: 'HF'|'B3LYP', basis, charge, mult, task: 'sp'|'opt'|'freq'|'optfreq' } → 계산 결과(qc/ab.js abResult 모양)
     'ab.size' { atoms, basis } → { nbf } (기저가 없는 원소면 abNoBasis 오류) */
import { abRun, countBasis } from '../ab/run.js';
import { abResult } from '../qc/ab.js';

export const AB_TASKS = {
  async 'ab.run'({ mol, method = 'HF', basis = 'STO-3G', charge, mult, task = 'sp' }, ctx) {
    const q = charge != null ? charge : mol.atoms.reduce((s, a) => s + (a.q || 0), 0);
    const out = await abRun({ atoms: mol.atoms.map(a => ({ el: a.el, p: a.p.slice() })) }, { method, basis, charge: q, mult, task }, async f => { ctx.progress(Math.min(0.99, f)); await ctx.tick(); });
    return abResult(mol, out);
  },
  'ab.size': ({ atoms, basis }) => ({ nbf: countBasis(atoms, basis) }),
};
