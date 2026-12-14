/* worker/semi.js — 반경험 양자 계산 작업. 분자는 { atoms: [{ el, p, q }], bonds: [{ a, b, o }] }, 좌표 Å
     'semi.huckel' { mol }                            → { systems, skipped, normals: [[i, [x,y,z]]…] }   (semi/huckel.js)
     'semi.eht'    { mol }                            → 계산 결과(qc/semi.js ehtResult 모양)
     'semi.nddo'   { mol, method, charge, mult, opt } → 계산 결과(qc/semi.js nddoResult 모양)
        opt: true면 AM1·PM3 기울기로 구조를 최적화한 뒤(L-BFGS, 최대 힘 < 0.5 kcal/mol/Å, 300단계까지) 그 구조에서 한 번 더 계산한다 */
import { huckel, piNormals } from '../semi/huckel.js';
import { eht } from '../semi/eht.js';
import { nddo, nddoGrad } from '../semi/nddo.js';
import { nddoResult, ehtResult } from '../qc/semi.js';
import { minimize } from '../ff/opt.js';

export const SEMI_GTOL = 0.5;   // kcal/mol/Å (기울기 성분 최댓값. 생성열 오차는 0.01 kcal/mol보다 훨씬 작다)
export const SEMI_MAX_ATOMS = 60;

function tooBig(mol) {
  if (mol.atoms.length > SEMI_MAX_ATOMS) { const e = new Error('too many atoms'); e.code = 'semiTooBig'; e.params = { n: mol.atoms.length, max: SEMI_MAX_ATOMS }; throw e; }
}

export const SEMI_TASKS = {
  'semi.huckel'({ mol }) {
    const r = huckel(mol);
    const atoms = [...new Set(r.systems.flatMap(s => s.atoms))];
    const N = piNormals(mol, atoms);
    return { ...r, normals: [...N.entries()] };
  },

  'semi.eht'({ mol }) {
    tooBig(mol);
    return ehtResult(mol, eht(mol));
  },

  async 'semi.nddo'({ mol, method = 'AM1', charge, mult, opt = false }, ctx) {
    tooBig(mol);
    const o = { method, charge, mult };
    if (!opt) { ctx.progress(0.1); await ctx.tick(); return nddoResult(mol, nddo(mol, o)); }
    const N = mol.atoms.length, m = { atoms: mol.atoms.map(a => ({ ...a, p: a.p.slice() })), bonds: mol.bonds };
    let last = null, nCalls = 0;
    const f = (x, g) => {
      for (let i = 0; i < N; i++) m.atoms[i].p = [x[3 * i], x[3 * i + 1], x[3 * i + 2]];
      const r = nddo(m, last ? { ...o, P0: last.uhf ? null : last.P, PA0: last.uhf ? last.PA : null, PB0: last.uhf ? last.PB : null } : o);
      nCalls++;
      if (!r.converged) return NaN;
      last = r;
      if (g) g.set(nddoGrad(m, r));
      return r.hof;
    };
    const x0 = Float64Array.from(mol.atoms.flatMap(a => a.p));
    const res = await minimize(f, x0, { gtol: SEMI_GTOL, maxIter: 300, maxStep: 0.2, keep: 60, tick: async p => { ctx.progress(p); await ctx.tick(); } });
    for (let i = 0; i < N; i++) m.atoms[i].p = [res.x[3 * i], res.x[3 * i + 1], res.x[3 * i + 2]];
    const out = nddo(m, o);
    const frames = res.frames.map(fr => ({ p: Array.from({ length: N }, (_, i) => [fr.x[3 * i], fr.x[3 * i + 1], fr.x[3 * i + 2]]), hof: fr.E, gmax: fr.gmax }));
    return nddoResult(m, out, { frames, gtol: SEMI_GTOL, converged: res.converged, gmax: res.gmax, iter: res.iter, calls: nCalls });
  },
};
