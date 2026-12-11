/* worker/entry.js — 작업자 번들의 입구. build.js가 따로 묶어 본 번들 안에 문자열(__WORKER_SRC__)로 넣고,
   본 화면은 그 문자열을 Blob URL로 띄운다(파일 하나·오프라인에서도 동작) */
import { serve } from './host.js';
import { TASKS } from './tasks.js';

serve(self, TASKS);
