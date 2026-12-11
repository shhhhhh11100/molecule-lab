// test/run.js — v2에서 더한 검사(3D 그릴 목록, 계산 작업자, 언어 표): node test/run.js
// 화학 계산 검사는 test.js. 둘 다 돌리려면 npm test
// 이 폴더의 *.test.js 파일은 export default async function ({ ok }) { ... } 꼴이다
import { readdirSync } from 'node:fs';
import { fileURLToPath, pathToFileURL } from 'node:url';
import { dirname, join } from 'node:path';

const dir = dirname(fileURLToPath(import.meta.url));
let passes = 0, fails = 0;
const ok = (c, msg) => { if (c) passes++; else { fails++; console.log('FAIL:', msg); } };
const files = readdirSync(dir).filter(f => f.endsWith('.test.js')).sort();
for (const f of files) {
  const before = fails, mod = await import(pathToFileURL(join(dir, f)).href);
  try { await mod.default({ ok }); } catch (e) { fails++; console.log('FAIL:', f, '예외', e && e.stack || e); }
  console.log(`  ${f}: ${fails === before ? 'ok' : (fails - before) + '개 실패'}`);
}
console.log(`${passes} passed, ${fails} failed`);
process.exit(fails ? 1 : 0);
