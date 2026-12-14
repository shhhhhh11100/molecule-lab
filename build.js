// build.js — src/를 esbuild로 묶어 오프라인에서 동작하는 HTML 파일 하나를 만든다
//   node build.js              → index.html
//   node build.js 경로.html    → 그 경로에 만든다
//   node build.js --check      → 커밋된 index.html이 지금 소스로 만든 결과와 같은지만 검사한다 (CI)
import fs from 'node:fs';
import path from 'node:path';
import { fileURLToPath } from 'node:url';
import * as esbuild from 'esbuild';

const dir = path.dirname(fileURLToPath(import.meta.url));
const lf = s => s.replace(/\r\n?/g, '\n');
const read = f => lf(fs.readFileSync(path.join(dir, f), 'utf8'));

// esbuild 공통 설정: 결과는 메모리로 받고, 같은 입력이면 어느 OS에서든 같은 바이트가 나오게 한다
const common = {
  bundle: true, write: false, format: 'iife', target: 'es2022', charset: 'utf8',
  minify: true, legalComments: 'none', absWorkingDir: dir, logLevel: 'warning', metafile: true,
};

// 묶인 npm 패키지의 라이선스 고지 (three.js 등). metafile에서 실제로 들어간 패키지만 고른다
function notices(metas) {
  const pk = new Set();
  for (const meta of metas) for (const f of Object.keys(meta.inputs)) {
    const m = f.replace(/\\/g, '/').match(/(?:^|\/)node_modules\/((?:@[^/]+\/)?[^/]+)\//);
    if (m) pk.add(m[1]);
  }
  return [...pk].sort().map(name => {
    const base = path.join(dir, 'node_modules', name);
    const pj = JSON.parse(fs.readFileSync(path.join(base, 'package.json'), 'utf8'));
    const lic = ['LICENSE', 'LICENSE.md', 'LICENSE.txt'].map(f => path.join(base, f)).find(f => fs.existsSync(f));
    if (!lic) throw new Error(`${name}의 LICENSE 파일을 찾을 수 없어요`);
    return { name, version: pj.version, license: pj.license, text: lf(fs.readFileSync(lic, 'utf8')).trim() };
  });
}

// MMFF94 매개변수 표(src/ff/mmff-data.js)의 출처: RDKit Params.cpp에서 옮겼다 → RDKit 라이선스 원문과 Merck 저작권 줄
function ffNotice() {
  const head = read('src/ff/mmff-data.js').split('\n').slice(0, 6).join('\n');
  const sha = (head.match(/커밋 ([0-9a-f]{40})/) || [])[1];
  if (!sha) throw new Error('mmff-data.js 머리말에서 RDKit 커밋을 찾을 수 없어요');
  return ['', `  이 파일의 MMFF94 매개변수 표는 RDKit(Code/ForceField/MMFF/Params.cpp, 커밋 ${sha})에서 옮겼습니다.`,
    '  표 원본: MMFF94 parameter files, Copyright (c) Merck and Co., Inc., 1994, 1995, 1996. All Rights Reserved.',
    '  T. A. Halgren, J. Comput. Chem. 17, 490-641 (1996).', '  RDKit 라이선스:', '',
    ...lf(read('src/ff/LICENSE-RDKit.txt')).trim().split('\n').map(s => s ? '  ' + s : '')];
}

// 반경험 계산(M4)의 출처: AM1·PM3 매개변수와 식은 MOPAC(Apache-2.0), 확장 휘켈 매개변수는 YAeHMOP(BSD-2-Clause)
function semiNotice() {
  const head = read('src/semi/nddo-data.js').split('\n').slice(0, 6).join('\n');
  const sha = (head.match(/커밋 ([0-9a-f]{40})/) || [])[1];
  if (!sha) throw new Error('nddo-data.js 머리말에서 MOPAC 커밋을 찾을 수 없어요');
  const lic = f => lf(read(f)).trim().split('\n').map(s => (s ? '  ' + s : ''));
  return ['', `  이 파일의 AM1·PM3 매개변수(src/semi/nddo-data.js)는 MOPAC(https://github.com/openmopac/mopac, 커밋 ${sha}, v23.2.5)에서 옮겼고,`,
    '  반경험 계산 코드(src/semi/nddo.js)도 MOPAC 구현을 따랐습니다. Copyright 2021 Virginia Polytechnic Institute and State University.',
    '  MOPAC 라이선스 (Apache License 2.0):', '', ...lic('src/semi/LICENSE-MOPAC.txt'),
    '', '  확장 휘켈 매개변수(src/semi/eht.js)는 YAeHMOP(https://github.com/greglandrum/yaehmop)의 기본값을 따랐습니다.',
    '  YAeHMOP 라이선스:', '', ...lic('src/semi/LICENSE-YAeHMOP.txt')];
}

// 비경험 계산(M5)의 출처: 기저 함수 값과 Lebedev 각도 격자는 PySCF 2.15.1(Apache-2.0)에서 옮겼다
function abNotice() {
  const lic = f => lf(read(f)).trim().split('\n').map(s => (s ? '  ' + s.replace(/-{2,}/g, m => '‒'.repeat(m.length)) : ''));
  return ['', '  이 파일의 기저 함수 값(src/ab/basis-data.js: STO-3G, 3-21G, 6-31G(d))과 Lebedev 각도 격자(src/ab/lebedev.js)는',
    '  PySCF 2.15.1(https://github.com/pyscf/pyscf)에서 옮겼습니다(기저 파일은 EMSL Basis Set Exchange에서 온 것).',
    '  비경험 계산 코드(src/ab/)는 PySCF의 계산 방식(B3LYP 정의, DFT 격자)을 따랐습니다. Copyright 2014-2024 The PySCF Developers.',
    '  PySCF 라이선스 (Apache License 2.0):', '', ...lic('src/ab/LICENSE-PySCF.txt'), '', '  PySCF NOTICE:', '', ...lic('src/ab/NOTICE-PySCF.txt')];
}

// 계산 작업자 번들: 본 번들 안에 문자열로 들어가 Blob URL로 뜬다 (src/worker/client.js)
export async function buildWorker() {
  const r = await esbuild.build({ ...common, entryPoints: ['src/worker/entry.js'] });
  return { js: lf(r.outputFiles[0].text).trim(), meta: r.metafile };
}

export async function build() {
  const worker = await buildWorker();
  const app = await esbuild.build({ ...common, entryPoints: ['src/app/main.js'], define: { __WORKER_SRC__: JSON.stringify(worker.js) } });
  const js = lf(app.outputFiles[0].text).trim();
  const css = read('src/style.css').trim();
  if (/<\/script|<!--/i.test(js)) throw new Error('JS 안에 </script 나 <!-- 가 있어요');
  if (/<\/style/i.test(css)) throw new Error('CSS 안에 </style 가 있어요');
  const libs = notices([app.metafile, worker.meta]);
  const notice = ['<!--',
    '  분자 실험실 (Molecule Lab) · MIT License · https://github.com/shhhhhh11100/molecule-lab',
    '  이 파일은 빌드 결과물입니다. 원본은 저장소의 src/ 에 있어요.',
    ...libs.flatMap(l => ['', `  이 파일에는 ${l.name} ${l.version} (${l.license})이 들어 있습니다:`, '', ...l.text.split('\n').map(s => s ? '  ' + s : '')]),
    ...ffNotice(),
    ...semiNotice(),
    ...abNotice(),
    '-->'].join('\n');
  if (notice.slice(4, -3).includes('--')) throw new Error('라이선스 고지에 -- 가 있어 HTML 주석에 넣을 수 없어요');
  let html = read('src/shell.html');
  for (const k of ['<!--@NOTICE-->', '/*@CSS*/', '/*@JS*/']) if (!html.includes(k)) throw new Error(`shell.html에 ${k} 자리표시가 없어요`);
  html = html.replace('<!--@NOTICE-->', () => notice).replace('/*@CSS*/', () => css).replace('/*@JS*/', () => js);
  return { html, libs };
}

const isMain = process.argv[1] && path.resolve(process.argv[1]) === fileURLToPath(import.meta.url);
if (isMain) {
  const args = process.argv.slice(2), check = args.includes('--check');
  const outArg = args.find(a => !a.startsWith('--'));
  const out = outArg ? path.resolve(outArg) : path.join(dir, 'index.html');
  const { html } = await build();
  if (check) {
    const now = fs.existsSync(out) ? lf(fs.readFileSync(out, 'utf8')) : '';
    if (now !== html) {
      console.error(`${path.relative(dir, out)}이(가) 지금 소스로 빌드한 결과와 달라요. node build.js 로 다시 만들어 커밋하세요.`);
      process.exit(1);
    }
    console.log('ok', path.relative(dir, out), '= 빌드 결과');
  } else {
    fs.writeFileSync(out, html, 'utf8');
    console.log('wrote', out, (Buffer.byteLength(html) / 1024).toFixed(1) + ' KB');
  }
}
