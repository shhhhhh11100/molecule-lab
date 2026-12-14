// tools/make-mmff-params.js — RDKit의 Params.cpp(MMFF94 매개변수 표가 C++ 문자열로 들어 있음)에서
// src/ff/mmff-data.js(앱이 읽는 압축 표)를 만든다. 표를 고칠 일은 없고, 출처를 다시 확인할 때만 돌린다.
//   node tools/make-mmff-params.js 경로/Params.cpp [RDKit 커밋]
// 출처: https://github.com/rdkit/rdkit/blob/<커밋>/Code/ForceField/MMFF/Params.cpp (BSD-3-Clause)
//   표 자체는 MMFF94(T. A. Halgren, Merck, J. Comput. Chem. 17, 490–641 (1996))의 매개변수 파일이며
//   'Copyright (c) Merck and Co., Inc., 1994, 1995, 1996' 고지를 달고 RDKit에 실려 배포된다.
// 표마다 주석(*로 시작하는 줄)과 줄 끝 출처 표시(C94, E94 …)를 버리고 수만 남긴다. MMFF94s 표는 쓰지 않는다.
import fs from 'node:fs';
import path from 'node:path';
import { fileURLToPath } from 'node:url';

const dir = path.dirname(fileURLToPath(import.meta.url));
const src = process.argv[2], commit = process.argv[3] || '057d181669e921cd431cba56c067293264145bcb';
if (!src) { console.error('사용법: node tools/make-mmff-params.js Params.cpp [커밋]'); process.exit(1); }
const cpp = fs.readFileSync(src, 'utf8');

// C++ 문자열 상수 하나(또는 배열)를 이어 붙인 실제 글자로
function literal(name) {
  const at = cpp.search(new RegExp(`const std::string ${name}(\\[\\])?\\s*=`));
  if (at < 0) throw new Error(name + ' 없음');
  // 문자열 안의 ';'에서 끊기지 않게: 따옴표 짝을 맞춰 끝을 찾는다
  let i = cpp.indexOf('=', at) + 1, s = '';
  for (;;) {
    const c = cpp[i];
    if (c === '"') {
      i++;
      while (cpp[i] !== '"') { if (cpp[i] === '\\') { const e = cpp[i + 1]; s += e === 'n' ? '\n' : e === 't' ? '\t' : e; i += 2; } else s += cpp[i++]; }
      i++;
    } else if (c === ';') break;
    else i++;
  }
  return s;
}
const rows = (name, n, keep = r => r) => {
  let text = literal(name).replace(/EOS$/, '');   // 각 표(defaultMMFFAngleData[])의 끝 표시
  // RDKit은 줄 바꿈으로 끝나지 않는 마지막 줄을 읽지 않는다(eof 검사 순서). 같게 맞춘다
  if (!text.endsWith('\n')) { console.log(`  ${name}: 줄 바꿈 없는 마지막 줄은 버림`); text = text.slice(0, text.lastIndexOf('\n') + 1); }
  const L = text.split('\n').filter(l => l.trim() && l[0] !== '*');
  return L.map(l => l.trim().split(/\s+/)).map(t => keep(t.slice(0, n)));
};
const numRows = (name, n) => rows(name, n).map(t => t.map(x => { const v = Number(x); if (!isFinite(v)) throw new Error(`${name}: 수가 아님 ${x}`); return v; }));

// 같은 열쇠가 두 번 나오면 RDKit(정렬 벡터 + equal_range)처럼 앞의 것을 쓴다
function dedupe(name, list, nk) {
  const seen = new Set(), out = [];
  let dup = 0;
  for (const r of list) { const k = r.slice(0, nk).join(','); if (seen.has(k)) { dup++; continue; } seen.add(k); out.push(r); }
  if (dup) console.log(`  ${name}: 겹친 줄 ${dup}개는 앞의 것을 씀`);
  return out;
}

const T = {};
// MMFFDEF: 기호, 형식, 단계 1–4 (RDKit eqLevel[0..3])
T.def = dedupe('def', rows('defaultMMFFDef', 6).map(t => t.slice(1).map(Number)), 1);
// MMFFPROP: 형식, 원자 번호, crd, val, pilp, mltb, arom, lin, sbmb
T.prop = dedupe('prop', numRows('defaultMMFFProp', 9), 1);
// MMFFPBCI: (자리표시 0), 형식, pbci, fcadj
T.pbci = dedupe('pbci', numRows('defaultMMFFPBCI', 4).map(t => t.slice(1)), 1);
// MMFFCHG: 결합 형식, i, j, bci
T.chg = dedupe('chg', numRows('defaultMMFFChg', 4), 3);
// MMFFBOND: 결합 형식, i, j, kb, r0
T.bond = dedupe('bond', numRows('defaultMMFFBond', 5), 3);
// MMFFBNDK: Zi, Zj, r0, kb
T.bndk = dedupe('bndk', numRows('defaultMMFFBndk', 4), 2);
// Herschbach–Laurie: 행 i, 행 j, a, d, dp
T.hl = dedupe('hl', numRows('defaultMMFFHerschbachLaurie', 5), 2);
// 공유 반지름·Pauling 전기음성도: Z, r0, chi
T.covrad = dedupe('covrad', numRows('defaultMMFFCovRadPauEle', 3), 1);
// MMFFANG: 각 형식, i, j, k, ka, theta0
T.angle = dedupe('angle', numRows('defaultMMFFAngleData', 6), 4);
// MMFFSTBN: 신축-굽힘 형식, i, j, k, kIJK, kKJI
T.stbn = dedupe('stbn', numRows('defaultMMFFStbn', 6), 4);
// MMFFDFSB: 주기율표 행 i, j, k, kIJK, kKJI
T.dfsb = dedupe('dfsb', numRows('defaultMMFFDfsb', 5), 3);
// MMFFOOP: i, j, k, l, koop
T.oop = dedupe('oop', numRows('defaultMMFFOop', 5), 4);
// MMFFTOR: 비틀림 형식, i, j, k, l, V1, V2, V3
T.tor = dedupe('tor', numRows('defaultMMFFTor', 8), 5);
// MMFFVDW: 첫 줄 power B Beta DARAD DAEPS, 그다음 형식, alpha, N, A, G, DA(-·A·D → 0·1·2)
{
  const r = rows('defaultMMFFVdW', 6);
  T.vdwHead = r[0].slice(0, 5).map(Number);
  T.vdw = dedupe('vdw', r.slice(1).map(t => [...t.slice(0, 5).map(Number), t[5] === 'D' ? 2 : t[5] === 'A' ? 1 : 0]), 1);
}

const fmt = v => (Number.isInteger(v) ? String(v) : String(+v.toPrecision(10)));
const pack = list => list.map(r => r.map(fmt).join(' ')).join(';');
const out = [
  '/* ff/mmff-data.js — MMFF94 매개변수 표 (자동 생성: node tools/make-mmff-params.js, 고치지 마세요)',
  '   출처: RDKit Code/ForceField/MMFF/Params.cpp, 커밋 ' + commit,
  '         (RDKit은 BSD-3-Clause, Copyright (c) 2006-2015 Rational Discovery LLC, Greg Landrum, and Julie Penzotti and others)',
  '   표 원본: MMFF94 매개변수 파일, Copyright (c) Merck and Co., Inc., 1994, 1995, 1996. All Rights Reserved.',
  '         T. A. Halgren, J. Comput. Chem. 17, 490–641 (1996). RDKit이 배포하는 것과 같은 값을 그대로 옮겼습니다.',
  '   한 줄(;로 나눔)이 표의 한 행이고, 열의 뜻은 tools/make-mmff-params.js 주석에 있습니다. MMFF94s 표는 넣지 않았습니다. */',
  ...Object.entries(T).map(([k, v]) => `export const ${k} = ${k === 'vdwHead' ? JSON.stringify(v) : "'" + pack(v) + "'"};`),
  '',
].join('\n');
const dest = path.join(dir, '..', 'src', 'ff', 'mmff-data.js');
fs.mkdirSync(path.dirname(dest), { recursive: true });
fs.writeFileSync(dest, out, 'utf8');
console.log('wrote', dest, (Buffer.byteLength(out) / 1024).toFixed(1) + ' KB', Object.fromEntries(Object.entries(T).map(([k, v]) => [k, v.length])));
