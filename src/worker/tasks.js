/* worker/tasks.js — 작업자가 할 수 있는 일: 이름 → (args, ctx) => 결과(또는 Promise)
   args와 결과는 structuredClone 되는 값만(함수·DOM 안 됨). 분자는 { atoms, bonds } 그대로 보내면 된다.
   M0: 뼈대를 시험하는 작업. M1: 계산 결과 파일의 격자·등치면·ESP·전하·쌍극자(worker/qc.js)
   M3: 역장(MMFF94) 최적화·진동수·형태 찾기·이면각 스캔(worker/ff.js)
   M4: 반경험 양자 계산 — 휘켈, 확장 휘켈, AM1·PM3(worker/semi.js)
   M5: 비경험 계산 — HF·B3LYP 한 점·최적화·진동수(worker/ab.js) */
import { QC_TASKS } from './qc.js';
import { FF_TASKS } from './ff.js';
import { SEMI_TASKS } from './semi.js';
import { AB_TASKS } from './ab.js';

export const TASKS = {
  ...QC_TASKS,
  ...FF_TASKS,
  ...SEMI_TASKS,
  ...AB_TASKS,

  // 왕복 확인: 받은 값을 그대로 돌려준다
  ping: args => ({ echo: args === undefined ? null : args }),

  // 진행률·취소 시험: 1..n을 더하면서 steps번 진행률을 보낸다(보낼 때마다 양보)
  async count({ n = 1e6, steps = 10 } = {}, ctx) {
    const every = Math.max(1, Math.floor(n / steps));
    let sum = 0;
    for (let i = 1; i <= n; i++) {
      sum += i;
      if (i % every === 0 || i === n) { ctx.progress(i / n); await ctx.tick(0); }
    }
    return { n, sum };
  },

  // 양보하지 않는 계산: 협조 취소가 안 들어가서 작업자를 끝내야 하는 경우를 시험
  spin({ ms = 1000 } = {}) {
    const end = Date.now() + ms;
    let k = 0;
    while (Date.now() < end) k++;
    return { ms, loops: k > 0 };
  },

  // 오류 전달 시험
  fail({ code = 'testFail', message = 'test failure' } = {}) { throw Object.assign(new Error(message), { code }); },
};
