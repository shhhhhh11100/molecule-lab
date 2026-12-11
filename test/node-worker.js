// 시험용: node의 worker_threads 안에서 작업자 쪽(host)을 돌린다 (worker.test.js가 띄움)
import { parentPort } from 'node:worker_threads';
import { serve } from '../src/worker/host.js';
import { TASKS } from '../src/worker/tasks.js';

serve({ postMessage: m => parentPort.postMessage(m), set onmessage(f) { parentPort.on('message', d => f({ data: d })); } }, TASKS);
