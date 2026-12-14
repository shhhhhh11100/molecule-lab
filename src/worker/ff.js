/* worker/ff.js — 역장(MMFF94) 계산 작업. 분자는 { atoms: [{ el, p, q }], bonds: [{ a, b, o }] }, 좌표 Å, 에너지 kcal/mol
     'ff.opt'   { mol, keep }       → { x, E, parts, iter, converged, gmax, frames: [{ x, E, gmax }], charges, stereoChanged }
     'ff.freq'  { mol }             → 위 + { freq, ir, redMass, modes, nImag, pushed }  (꼼꼼히 최적화 → 수치 헤세. 허수 진동이면 밀고 다시)
     'ff.conf'  { mol, window }     → { conformers: [{ E, dE, pop, hits, x }], nStart, nFound, rejected, systematic, nRot, nRing }
     'ff.scan'  { mol, quad, step } → { ring, points: [{ phi, target, E, dE, x }], Emin } */
import { energy } from '../ff/mmff.js';
import { optimize, frequencies, conformers, scan } from '../ff/conf.js';

const ticker = (ctx, p0 = 0, p1 = 1) => async f => { ctx.progress(p0 + (p1 - p0) * f); await ctx.tick(); };

export const FF_TASKS = {
  async 'ff.opt'({ mol, keep = 60 }, ctx) {
    const { sys, r, parts, stereoChanged } = await optimize(mol, { keep, tick: ticker(ctx) });
    return { x: r.x, E: r.E, parts, iter: r.iter, converged: r.converged, gmax: r.gmax, frames: r.frames, charges: sys.charges, stereoChanged };
  },

  async 'ff.freq'({ mol }, ctx) {
    const { sys, r, v, push, stereoChanged } = await frequencies(mol, { tick: ticker(ctx) });
    return {
      x: r.x, E: r.E, parts: energy(sys, r.x).parts, iter: r.iter, converged: r.converged, gmax: r.gmax, frames: r.frames,
      charges: sys.charges, stereoChanged, pushed: push,
      freq: v.freq, ir: v.ir, redMass: v.redMass, modes: v.modes, nImag: v.freq.filter(q => q < 0).length,
    };
  },

  'ff.conf': ({ mol, window = 10 }, ctx) => conformers(mol, { window, tick: ticker(ctx) }),

  'ff.scan': ({ mol, quad, step = 10 }, ctx) => scan(mol, quad, { step, tick: ticker(ctx) }),
};
