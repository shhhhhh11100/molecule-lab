/* worker/host.js — 계산 작업자 쪽: 요청을 받아 작업을 돌리고 진행률·결과·오류·취소를 돌려보낸다
   본 화면 → 작업자:  { id, task, args }          취소: { id, cancel: true }
   작업자 → 본 화면:  { type: 'ready' }            (처음 한 번: 작업자가 떴다)
                      { id, type: 'progress', value, note }   value는 0–1
                      { id, type: 'done', result }
                      { id, type: 'error', error: { code, message, params } }
                      { id, type: 'cancelled' }
   port는 postMessage와 onmessage가 있는 것: 작업자의 self, MessageChannel의 port, 시험용 껍데기
   작업 함수는 (args, ctx)를 받는다. 오래 걸리면 자주 await ctx.tick() 해서 취소 요청이 끼어들 수 있게 한다 */

export class Cancelled extends Error { constructor() { super('cancelled'); this.code = 'cancelled'; } }

// 다른 메시지(취소 등)가 먼저 처리되도록 잠깐 양보한다. setTimeout(0)은 4 ms로 늘어날 수 있어 MessageChannel을 쓴다.
// 다만 node는 한 통로에 쌓인 메시지를 한 번에 1000개까지 몰아 처리해서, 양보 사이 계산이 긴 작업(격자 한 판 수십 ms)에서는
// 그동안 들어온 취소 요청이 끝까지 밀린다 → 타이머 양보(TIMER_MS마다 한 번)를 섞어 다른 통로의 메시지도 받게 한다
const TIMER_MS = 40;
const timerYield = () => new Promise(r => setTimeout(r, 0));
const yieldNow = (() => {
  if (typeof MessageChannel === 'undefined') return () => new Promise(r => setTimeout(r, 0));
  const ch = new MessageChannel(), q = [];
  ch.port1.onmessage = () => { const r = q.shift(); if (r) r(); };
  if (ch.port1.unref) { ch.port1.unref(); ch.port2.unref(); }   // node: 이 통로 때문에 프로세스가 안 끝나는 일이 없게
  return () => new Promise(r => { q.push(r); ch.port2.postMessage(0); });
})();

export function serve(port, tasks) {
  const running = new Map();   // id → { cancelled }
  port.onmessage = e => {
    const m = e && e.data;
    if (!m || m.id == null) return;
    if (m.cancel) { const c = running.get(m.id); if (c) c.cancelled = true; return; }
    run(m);
  };
  async function run({ id, task, args }) {
    const fn = typeof task === 'string' && Object.prototype.hasOwnProperty.call(tasks, task) ? tasks[task] : null;
    if (!fn) { port.postMessage({ id, type: 'error', error: { code: 'unknownTask', message: `unknown task: ${task}`, params: { task: String(task) } } }); return; }
    const c = { cancelled: false };
    running.set(id, c);
    let last = Date.now(), lastTimer = last;
    const ctx = {
      get cancelled() { return c.cancelled; },
      progress(value, note) { if (!c.cancelled) port.postMessage({ id, type: 'progress', value, note }); },
      // budget(ms)만큼 지났으면 양보한다. 취소됐으면 Cancelled를 던진다
      async tick(budget = 12) {
        if (c.cancelled) throw new Cancelled();
        if (Date.now() - last < budget) return;
        if (Date.now() - lastTimer >= TIMER_MS) { await timerYield(); lastTimer = Date.now(); } else await yieldNow();
        last = Date.now();
        if (c.cancelled) throw new Cancelled();
      },
    };
    try {
      const result = await fn(args, ctx);
      port.postMessage(c.cancelled ? { id, type: 'cancelled' } : { id, type: 'done', result });
    } catch (err) {
      if (err instanceof Cancelled || c.cancelled) port.postMessage({ id, type: 'cancelled' });
      else port.postMessage({ id, type: 'error', error: { code: (err && err.code) || 'taskError', message: String((err && err.message) || err), params: err && err.params } });
    } finally { running.delete(id); }
  }
  port.postMessage({ type: 'ready' });
}
