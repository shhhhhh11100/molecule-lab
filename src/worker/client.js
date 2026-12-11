/* worker/client.js — 본 화면 쪽: 계산 작업자에게 일을 맡기고 결과를 Promise로 받는다
     const C = createCompute();
     const job = C.run('count', { n: 1e7 }, { onProgress: (v, note) => … });   // v: 0–1
     job.done.then(result => …).catch(e => { if (e.code === 'cancelled') … });
     job.cancel();
   · 작업자는 처음 run 때 띄운다. 번들 안의 작업자 코드(__WORKER_SRC__)를 Blob URL로 띄우므로 HTML 파일 하나로도 동작한다
   · 작업자를 못 띄우면(보안 정책, 오래된 브라우저) 같은 스레드에서 MessageChannel로 돌린다 — 결과는 같고, 화면이 잠깐 멈출 수 있다
   · 취소: 먼저 작업에 멈추라고 알린다(협조). hardMs 안에 멈추지 않으면 작업자를 끝내고 새로 띄운 뒤,
     함께 돌던 다른 작업은 새 작업자에게 다시 보낸다(그 작업의 진행률은 처음부터 다시 온다)
   · 오류는 Error에 code(그리고 params)를 붙여 돌려준다: unknownTask, cancelled, crashed, terminated, 작업이 던진 code */
import { serve } from './host.js';
import { TASKS } from './tasks.js';

const cerr = (code, message, params) => Object.assign(new Error(message || code), { code, params });

export class Compute {
  constructor({ make = null, inline = null, hardMs = 1500 } = {}) {
    this.make = make; this.inline = inline; this.hardMs = hardMs;
    this.jobs = new Map(); this.seq = 0;
    this.w = null; this.kind = null; this.ready = false;
    this.noWorker = !make; this.why = make ? null : 'no worker factory';
  }
  // 'worker'(따로 도는 작업자) | 'inline'(같은 스레드) | null(아직 안 띄움)
  get mode() { return this.kind; }
  get pending() { return this.jobs.size; }

  spawn() {
    if (this.w) return this.w;
    let w = null, kind = 'worker';
    if (!this.noWorker) {
      try { w = this.make(); } catch (e) { this.noWorker = true; this.why = String((e && e.message) || e); }
    }
    if (!w) {
      if (!this.inline) throw cerr('noBackend', 'no compute backend');
      w = this.inline(); kind = 'inline';
    }
    this.w = w; this.kind = kind; this.ready = false;
    w.onmessage = e => { if (this.w === w) this.onMessage(e && e.data); };
    w.onerror = e => { if (this.w === w) this.onCrash(e); };
    return w;
  }

  run(task, args, opt = {}) {
    const id = ++this.seq;
    const job = { id, msg: { id, task, args }, onProgress: opt.onProgress || null, cancelling: false, hard: 0 };
    job.done = new Promise((res, rej) => { job.res = res; job.rej = rej; });
    this.jobs.set(id, job);
    try { this.spawn().postMessage(job.msg); } catch (e) { this.finish(job, e.code ? e : cerr('postFailed', String(e && e.message || e))); }
    return { id, done: job.done, cancel: () => this.cancel(id) };
  }

  onMessage(m) {
    if (!m) return;
    if (m.type === 'ready') { this.ready = true; return; }
    const job = this.jobs.get(m.id);
    if (!job) return;
    if (m.type === 'progress') { if (job.onProgress && !job.cancelling) job.onProgress(m.value, m.note); return; }
    if (m.type === 'done') this.finish(job, null, m.result);
    else if (m.type === 'cancelled') this.finish(job, cerr('cancelled'));
    else { const e = m.error || {}; this.finish(job, cerr(e.code || 'taskError', e.message, e.params)); }
  }

  finish(job, err, result) {
    if (!this.jobs.has(job.id)) return;
    this.jobs.delete(job.id); clearTimeout(job.hard);
    if (err) job.rej(err); else job.res(result);
  }

  cancel(id) {
    const job = this.jobs.get(id);
    if (!job || job.cancelling) return false;
    job.cancelling = true;
    try { this.w.postMessage({ id, cancel: true }); } catch (e) { /* 작업자가 이미 없다 */ }
    job.hard = setTimeout(() => {
      if (!this.jobs.has(id)) return;
      if (this.kind === 'worker') this.restart();
      else this.finish(job, cerr('cancelled'));   // 같은 스레드에서는 끝낼 수 없으니 결과만 버린다
    }, this.hardMs);
    return true;
  }

  // 작업자를 끝내고 새로 띄운다: 취소 중이던 작업은 cancelled, 나머지는 새 작업자에게 다시 보낸다
  restart() {
    const old = this.w; this.w = null;
    try { if (old) old.terminate(); } catch (e) { /* 이미 끝남 */ }
    for (const job of [...this.jobs.values()]) if (job.cancelling) this.finish(job, cerr('cancelled'));
    this.resend();
  }
  resend() {
    if (!this.jobs.size) return;
    const w = this.spawn();
    for (const job of this.jobs.values()) w.postMessage(job.msg);
  }

  onCrash(e) {
    const msg = (e && (e.message || e.type)) || 'worker error';
    if (e && e.preventDefault) e.preventDefault();
    const old = this.w; this.w = null;
    try { if (old) old.terminate(); } catch (x) { /* 이미 끝남 */ }
    if (this.kind === 'worker' && !this.ready) {
      // 작업자를 띄우지 못했다(파일 열기 제한 등) → 같은 스레드로 바꿔 다시 보낸다
      this.noWorker = true; this.why = msg;
      for (const job of [...this.jobs.values()]) if (job.cancelling) this.finish(job, cerr('cancelled'));
      this.resend();
      return;
    }
    for (const job of [...this.jobs.values()]) this.finish(job, cerr('crashed', msg));
  }

  terminate() {
    const old = this.w; this.w = null; this.kind = null;
    try { if (old) old.terminate(); } catch (e) { /* 이미 끝남 */ }
    for (const job of [...this.jobs.values()]) this.finish(job, cerr('terminated'));
  }
}

// 같은 스레드에서 도는 '작업자': MessageChannel 양쪽 끝에 본 화면과 host를 붙인다
export function inlineWorker() {
  const ch = new MessageChannel(), p = ch.port1;
  serve(ch.port2, TASKS);
  return {
    postMessage: m => p.postMessage(m),
    set onmessage(f) { p.onmessage = f; },
    set onerror(f) { /* 같은 스레드의 예외는 host가 잡아 error로 보낸다 */ },
    terminate() { p.close(); ch.port2.close(); },
  };
}

// 문자열로 된 작업자 코드를 Blob URL로 띄운다. 막혀 있으면 예외 → Compute가 같은 스레드로 바꾼다
export function blobWorker(src) {
  const url = URL.createObjectURL(new Blob([src], { type: 'text/javascript' }));
  let w;
  try { w = new Worker(url); } catch (e) { URL.revokeObjectURL(url); throw e; }
  const revoke = () => { try { URL.revokeObjectURL(url); } catch (e) { /* 이미 해제 */ } };
  w.addEventListener('message', revoke, { once: true });
  w.addEventListener('error', revoke, { once: true });
  return w;
}

/* global __WORKER_SRC__ */
// 번들(build.js)에서는 __WORKER_SRC__가 작업자 코드 문자열로 바뀐다. node에서 그냥 부르면 같은 스레드 방식
export function createCompute(opt = {}) {
  const src = typeof __WORKER_SRC__ === 'string' ? __WORKER_SRC__ : null;
  const canWorker = !!src && typeof Worker !== 'undefined' && typeof Blob !== 'undefined' && typeof URL !== 'undefined' && !!URL.createObjectURL;
  return new Compute({ make: canWorker ? () => blobWorker(src) : null, inline: inlineWorker, ...opt });
}
