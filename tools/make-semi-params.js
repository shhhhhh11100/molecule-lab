// tools/make-semi-params.js — MOPAC 소스의 AM1·PM3 매개변수 파일에서 src/semi/nddo-data.js(앱이 읽는 표)를 만든다.
// 표를 고칠 일은 없고, 출처를 다시 확인할 때만 돌린다.
//   node tools/make-semi-params.js 경로/mopac/src [MOPAC 커밋]
// 출처: https://github.com/openmopac/mopac (Apache-2.0, Copyright 2021 Virginia Polytechnic Institute and State University)
//   src/models/parameters_for_AM1_C.F90, parameters_for_PM3_C.F90, parameters_C.F90(eheat·ams·ios·iop)
//   값은 원 논문(AM1: Dewar 등 1985와 그 뒤 원소별 논문, PM3: Stewart 1989·1991)과 같고, MOPAC v23.2.5에 실린 그대로 옮긴다.
// 원소는 앱이 다루는 H C N O F P S Cl Br I만 넣는다.
import fs from 'node:fs';
import path from 'node:path';
import { fileURLToPath } from 'node:url';

const dir = path.dirname(fileURLToPath(import.meta.url));
const src = process.argv[2], commit = process.argv[3] || '052691223d19935a89f0fe18cd12301bd83e4201';
if (!src) { console.error('사용법: node tools/make-semi-params.js 경로/mopac/src [커밋]'); process.exit(1); }
const Z = { H: 1, C: 6, N: 7, O: 8, F: 9, P: 15, S: 16, Cl: 17, Br: 35, I: 53 };
const read = f => fs.readFileSync(path.join(src, f), 'utf8');
const num = s => Number(s.replace(/d/i, 'e'));

// 'data name( z)/ value/' 또는 'data name( z,k)/ value/'
function table(text) {
  const out = {};
  for (const m of text.matchAll(/data\s+(\w+)\(\s*(\d+)\s*(?:,\s*(\d))?\s*\)\s*\/\s*([-+0-9.dDeE]+)\s*\//g)) {
    const [, name, z, k, v] = m;
    (out[name] ||= {})[k ? `${z},${k}` : z] = num(v);
  }
  return out;
}
// 이름 바꾸기: 파일마다 변수 이름이 다르다
const NAMES = {
  AM1: { file: 'models/parameters_for_AM1_C.F90', uss: 'ussam1', upp: 'uppam1', betas: 'betasa', betap: 'betapa', zs: 'zsam1', zp: 'zpam1', alp: 'alpam1', gss: 'gssam1', gsp: 'gspam1', gpp: 'gppam1', gp2: 'gp2am1', hsp: 'hspam1', g1: 'guesa1', g2: 'guesa2', g3: 'guesa3', zd: 'zdam1' },
  PM3: { file: 'models/parameters_for_PM3_C.F90', uss: 'usspm3', upp: 'upppm3', betas: 'betasp', betap: 'betapp', zs: 'zspm3', zp: 'zppm3', alp: 'alppm3', gss: 'gsspm3', gsp: 'gsppm3', gpp: 'gpppm3', gp2: 'gp2pm3', hsp: 'hsppm3', g1: 'guesp1', g2: 'guesp2', g3: 'guesp3', zd: 'zdpm3' },
};
const KEYS = ['uss', 'upp', 'betas', 'betap', 'zs', 'zp', 'alp', 'gss', 'gsp', 'gpp', 'gp2', 'hsp'];
const methods = {};
for (const [meth, N] of Object.entries(NAMES)) {
  const T = table(read(N.file)), out = {};
  for (const [el, z] of Object.entries(Z)) {
    if (T[N.zd] && T[N.zd][z]) throw new Error(`${meth} ${el}: d 오비탈 매개변수가 있어요(다룰 수 없음)`);
    const row = KEYS.map(k => (T[N[k]] && T[N[k]][z] != null ? T[N[k]][z] : 0));
    const gues = [];
    for (let k = 1; k <= 4; k++) { const a = T[N.g1] && T[N.g1][`${z},${k}`]; if (a != null && a !== 0) gues.push([a, T[N.g2][`${z},${k}`], T[N.g3][`${z},${k}`]]); }
    if (!row[0]) throw new Error(`${meth} ${el}: 매개변수 없음`);
    out[el] = [...row, gues];
  }
  methods[meth] = out;
}
// 원자 생성열(kcal/mol), 질량, 바닥 상태 s·p 전자 수
const P = read('models/parameters_C.F90');
const eheat = {}; for (const m of P.matchAll(/data eheat\(\s*(\d+)\s*\)\s*\/\s*([-0-9.d]+)\s*\//g)) eheat[+m[1]] = num(m[2]);
const amsText = P.slice(P.indexOf('data ams'), P.indexOf('/', P.indexOf('data ams') + 12) + 1);
const ams = [...amsText.matchAll(/([0-9]+\.[0-9]+)d0/g)].map(m => +m[1]);
const pick = (o, f) => Object.fromEntries(Object.entries(Z).map(([el, z]) => [el, f(z)]));
const lines = [
  `/* semi/nddo-data.js — AM1·PM3 매개변수 (자동 생성: node tools/make-semi-params.js, 고치지 마세요)`,
  `   출처: MOPAC (https://github.com/openmopac/mopac) 커밋 ${commit} (v23.2.5)`,
  `         src/models/parameters_for_AM1_C.F90, parameters_for_PM3_C.F90, parameters_C.F90`,
  `         MOPAC은 Apache-2.0, Copyright 2021 Virginia Polytechnic Institute and State University. 라이선스 원문: src/semi/LICENSE-MOPAC.txt`,
  `   원 논문: AM1 — M. J. S. Dewar, E. G. Zoebisch, E. F. Healy, J. J. P. Stewart, J. Am. Chem. Soc. 107, 3902 (1985) 외 원소별 논문`,
  `            PM3 — J. J. P. Stewart, J. Comput. Chem. 10, 209, 221 (1989); 12, 320 (1991)`,
  `   원소마다 [Uss, Upp, βs, βp, ζs, ζp, α, Gss, Gsp, Gpp, Gp2, Hsp, [[K, L, M] …가우스 심부 항]]  (eV, Å⁻¹, Å) */`,
  `export const NDDO_PARAMS = ${JSON.stringify(methods)};`,
  `// 원자의 기체 생성열(kcal/mol)과 원자 질량(MOPAC 표, 이온의 쌍극자 원점에 쓴다)`,
  `export const EHEAT = ${JSON.stringify(pick(eheat, z => eheat[z]))};`,
  `export const MASS = ${JSON.stringify(pick(ams, z => ams[z - 1]))};`,
  '',
];
const out = path.join(dir, '..', 'src', 'semi', 'nddo-data.js');
fs.writeFileSync(out, lines.join('\n'));
console.log('썼어요:', out, fs.statSync(out).size, 'bytes');
