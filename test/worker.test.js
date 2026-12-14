// 계산 작업자 뼈대 검사: 왕복, 진행률, 동시 요청, 오류, 협조 취소, 강제 취소(작업자 끝내고 다시 띄우기), 못 띄울 때 같은 스레드로
// 세 가지로 돌린다: 같은 스레드(MessageChannel), node 작업자 스레드(src 그대로), node 작업자 스레드(빌드된 작업자 번들)
import { Worker } from 'node:worker_threads';
import { Compute, inlineWorker, createCompute } from '../src/worker/client.js';
import { buildWorker } from '../build.js';

// node의 Worker를 브라우저 Worker처럼(onmessage/onerror에 { data }) 감싼다
function wrap(w) {
  return {
    postMessage: m => w.postMessage(m),
    terminate: () => w.terminate(),
    set onmessage(f) { w.on('message', d => f({ data: d })); },
    set onerror(f) { w.on('error', e => f(e)); },
  };
}
const threadWorker = () => wrap(new Worker(new URL('./node-worker.js', import.meta.url)));
// 빌드된 번들은 브라우저 작업자처럼 self를 쓴다 → self를 parentPort로 이어 주는 머리말을 붙여 eval로 띄운다
const SHIM = "const { parentPort } = require('node:worker_threads'); globalThis.self = { postMessage: m => parentPort.postMessage(m), set onmessage(f) { parentPort.on('message', d => f({ data: d })); } };\n";
const wait = ms => new Promise(r => setTimeout(r, ms));
const settle = p => p.then(v => ({ v }), e => ({ e }));

export default async function ({ ok }) {
  const bundle = await buildWorker();
  // M3부터 MMFF94 매개변수 표(약 105 KB)와 역장 코드가 들어간다
  ok(bundle.js.length > 200 && bundle.js.length < 300000, 'worker bundle built ' + bundle.js.length + ' B');
  ok(!/<\/script|<!--/i.test(bundle.js), 'worker bundle can sit inside <script>');

  const backends = [
    ['inline', () => new Compute({ inline: inlineWorker, hardMs: 400 })],
    ['thread', () => new Compute({ make: threadWorker, inline: inlineWorker, hardMs: 400 })],
    ['bundle', () => new Compute({ make: () => wrap(new Worker(SHIM + bundle.js, { eval: true })), inline: inlineWorker, hardMs: 400 })],
  ];
  for (const [name, mk] of backends) {
    const C = mk();
    // 왕복 (한글·배열도 그대로)
    const r = await C.run('ping', { a: [1, 2], s: '뷰테인' }).done;
    ok(r && r.echo && r.echo.s === '뷰테인' && r.echo.a[1] === 2, name + ': ping round trip');
    ok(C.mode === (name === 'inline' ? 'inline' : 'worker'), name + ': mode ' + C.mode);
    // 진행률: 늘어나다가 1에서 끝나고, 그다음 결과
    const prog = [];
    const res = await C.run('count', { n: 200000, steps: 8 }, { onProgress: v => prog.push(v) }).done;
    ok(res.sum === 200000 * 200001 / 2, name + ': count result');
    ok(prog.length === 8 && prog.every((v, i) => i === 0 || v > prog[i - 1]) && prog[prog.length - 1] === 1, name + ': progress rises to 1 ' + prog.map(v => v.toFixed(2)));
    // 동시 요청은 id로 짝을 맞춘다
    const [x, y, z] = await Promise.all([C.run('count', { n: 50000, steps: 5 }).done, C.run('ping', 1).done, C.run('ping', 2).done]);
    ok(x.n === 50000 && y.echo === 1 && z.echo === 2, name + ': concurrent replies matched by id');
    // 오류
    const e1 = await C.run('nope').done.catch(e => e);
    ok(e1.code === 'unknownTask' && e1.params && e1.params.task === 'nope', name + ': unknown task → unknownTask');
    const e2 = await C.run('fail', { code: 'boom', message: 'bad input' }).done.catch(e => e);
    ok(e2.code === 'boom' && e2.message === 'bad input', name + ': task error keeps code and message');
    // 협조 취소: 첫 진행률이 오면 취소 → cancelled, 그 뒤 요청은 그대로 된다
    let job; const first = new Promise(res2 => { job = C.run('count', { n: 1e9, steps: 1e5 }, { onProgress: () => res2() }); });
    await first; const t0 = Date.now(); job.cancel();
    const e3 = await job.done.catch(e => e);
    ok(e3 && e3.code === 'cancelled' && Date.now() - t0 < 400, name + ': cooperative cancel ' + (Date.now() - t0) + ' ms');
    ok((await C.run('ping', 'again').done).echo === 'again', name + ': works after cancel');
    // 역장 작업(M3): Float64Array 단계와 오류 코드가 작업자를 건너온다
    {
      const mol = { atoms: [{ el: 'O', p: [0, 0, 0], q: 0 }, { el: 'H', p: [1.0, 0.1, 0], q: 0 }, { el: 'H', p: [-0.3, 0.95, 0], q: 0 }], bonds: [{ a: 0, b: 1, o: 1 }, { a: 0, b: 2, o: 1 }] };
      const o = await C.run('ff.opt', { mol, keep: 10 }).done;
      ok(o.converged && o.x instanceof Float64Array && o.x.length === 9 && o.frames.length >= 2 && o.frames[0].x instanceof Float64Array && o.charges.length === 3, name + ': ff.opt round trip');
      const e6 = await C.run('ff.opt', { mol: { atoms: [{ el: 'Xe', p: [0, 0, 0], q: 0 }], bonds: [] } }).done.catch(e => e);
      ok(e6.code === 'ffElement' && e6.params && e6.params.el === 'Xe', name + ': ff error keeps code ' + e6.code);
      // 반경험 작업(M4): 계산 결과 모양(기저·MO 계수)이 작업자를 건너온다
      const r = await C.run('semi.nddo', { mol, method: 'PM3' }).done;
      ok(r.format === 'semi' && r.mo.alpha.C instanceof Float64Array && r.basis.nbf === 6 && Math.abs(r.semi.hof + 51) < 5 && r.charges.nddo.length === 3, name + ': semi.nddo round trip ' + (r.semi && r.semi.hof));
      const h = await C.run('semi.huckel', { mol: { atoms: [['C', 0, 0], ['C', 1.34, 0], ['H', -0.6, 0.9], ['H', -0.6, -0.9], ['H', 1.94, 0.9], ['H', 1.94, -0.9]].map(([el, x, y]) => ({ el, p: [x, y, 0], q: 0 })), bonds: [{ a: 0, b: 1, o: 2 }, { a: 0, b: 2, o: 1 }, { a: 0, b: 3, o: 1 }, { a: 1, b: 4, o: 1 }, { a: 1, b: 5, o: 1 }] } }).done;
      ok(h.systems.length === 1 && Math.abs(h.systems[0].x[0] - 1) < 1e-9 && h.normals.length === 2, name + ': semi.huckel round trip');
      const e7 = await C.run('semi.eht', { mol: { atoms: [{ el: 'Xe', p: [0, 0, 0], q: 0 }], bonds: [] } }).done.catch(e => e);
      ok(e7.code === 'semiElement' && e7.params && e7.params.el === 'Xe', name + ': semi error keeps code ' + e7.code);
      // 비경험 작업(M5): 실제 기저·MO 계수·진동이 작업자를 건너온다
      const a = await C.run('ab.run', { mol, method: 'HF', basis: 'STO-3G', task: 'freq' }).done;
      ok(a.format === 'ab' && a.mo.alpha.C instanceof Float64Array && a.basis.nbf === 7 && a.ab.converged && a.vib.freq.length === 3 && a.vib.modes[0] instanceof Float64Array && a.energy.zpeCorr > 0.01 && a.charges.ab.length === 3, name + ': ab.run round trip ' + (a.ab && a.ab.energy));
      const e8 = await C.run('ab.run', { mol: { atoms: [{ el: 'I', p: [0, 0, 0], q: 0 }, { el: 'H', p: [1.6, 0, 0], q: 0 }], bonds: [] }, basis: '6-31G(d)' }).done.catch(e => e);
      ok(e8.code === 'abNoBasis' && e8.params && e8.params.el === 'I', name + ': ab error keeps code ' + e8.code);
    }
    // 강제 취소: 양보하지 않는 작업은 작업자를 끝내고 새로 띄운다. 뒤에 줄 선 작업은 새 작업자가 한다
    if (name !== 'inline') {
      const t1 = Date.now(), spin = C.run('spin', { ms: 6000 }), queued = C.run('ping', 'queued');
      await wait(60); spin.cancel();
      const e4 = await spin.done.catch(e => e);
      ok(e4.code === 'cancelled' && Date.now() - t1 < 2500, name + ': hard cancel stops a busy worker ' + (Date.now() - t1) + ' ms');
      const q = await settle(queued.done);
      ok(q.v && q.v.echo === 'queued', name + ': queued job re-sent to the new worker');
      ok(C.mode === 'worker', name + ': still a real worker after restart');
    }
    C.terminate();
    const e5 = await settle(C.run('ping', 0).done);   // terminate 뒤에도 새로 띄워서 동작
    ok(e5.v && e5.v.echo === 0, name + ': usable again after terminate');
    C.terminate();
  }

  // 작업자를 못 띄우면 같은 스레드로 (바로 예외 / 뜨다가 오류)
  {
    const C = new Compute({ make: () => { throw new Error('blocked by policy'); }, inline: inlineWorker });
    const r = await C.run('ping', 'x').done;
    ok(r.echo === 'x' && C.mode === 'inline' && /blocked/.test(C.why), 'spawn throws → inline fallback');
    C.terminate();
  }
  {
    const fake = () => ({ postMessage() {}, terminate() {}, set onmessage(f) {}, set onerror(f) { setTimeout(() => f({ message: 'load failed' }), 20); } });
    const C = new Compute({ make: fake, inline: inlineWorker });
    const r = await C.run('ping', 'y').done;
    ok(r.echo === 'y' && C.mode === 'inline' && C.why === 'load failed', 'worker fails to load → jobs re-sent inline');
    C.terminate();
  }
  // 떠 있던 작업자가 죽으면 기다리던 작업은 crashed
  {
    let fire;
    const fake = () => ({ postMessage() {}, terminate() {}, set onmessage(f) { setTimeout(() => f({ data: { type: 'ready' } }), 5); }, set onerror(f) { fire = f; } });
    const C = new Compute({ make: fake, inline: inlineWorker });
    const p = settle(C.run('ping', 1).done);
    await wait(30); fire({ message: 'out of memory' });
    const r = await p;
    ok(r.e && r.e.code === 'crashed' && r.e.message === 'out of memory', 'worker crash after ready → crashed');
    C.terminate();
  }
  // node에서 createCompute()는 작업자 코드가 없으니 같은 스레드
  {
    const C = createCompute();
    ok((await C.run('ping', 3).done).echo === 3 && C.mode === 'inline', 'createCompute() without bundle → inline');
    C.terminate();
  }
}
