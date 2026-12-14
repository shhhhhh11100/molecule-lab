// test/data/mmff/export.js — MMFF94 기준값을 만들 분자 목록(mols.json)을 앱 엔진으로 만든다
//   node test/data/mmff/export.js        → test/data/mmff/mols.json
// 그다음 RDKit이 있는 Python에서: python test/data/mmff/make_ref.py → ref.json
// 분자는 앱이 만든 3D 구조를 MOL(V2000, 케쿨레, 수소 포함)로 적어 두므로, 앱과 RDKit이 같은 원자·결합·좌표를 본다.
// 좌표를 조금 흔들어(정해진 씨앗) 평형에서 벗어난 구조에서도 에너지·기울기를 견준다.
import fs from 'node:fs';
import path from 'node:path';
import { fileURLToPath } from 'node:url';
import { fromSmiles } from '../../../src/engine/embed.js';
import { toMOL } from '../../../src/engine/io.js';
import { LIB, CHAL } from '../../../src/data/library.js';

const dir = path.dirname(fileURLToPath(import.meta.url));
// 원자 형식을 고루 덮으려고 더한 분자 (도감에 없는 작용기·고리)
const EXTRA = [
  'CC#N', 'C#C', 'C=C=C', 'CC(=O)N', 'CN(C)C=O', 'CC(=O)OC(C)=O', 'CC(=O)Cl', 'NC(=O)N', 'NC(N)=[NH2+]', 'C[NH3+]', 'CC(=O)[O-]',
  'c1ccncc1', 'c1ccoc1', 'c1ccsc1', 'c1c[nH]cn1', 'c1ccc2[nH]ccc2c1', 'c1ccc2ccccc2c1', 'c1cnc[nH]1', 'c1cc[nH]n1', 'c1ncncn1', 'c1ccc(cc1)c1ccccc1',
  'O=c1cc[nH]cc1', 'Oc1ccccc1', 'Nc1ccccc1', 'O=[N+]([O-])c1ccccc1', 'C[N+](=O)[O-]', 'CS(=O)C', 'CS(=O)(=O)C', 'CS(=O)(=O)N', 'CSSC', 'CS', 'CSC',
  'CC=NO', 'CN=NC', 'C1CC1', 'C1CCC1', 'C1=CCC1', 'C1CCO1', 'C1CCCC1', 'C1CCNCC1', 'C1CCOC1', 'O=C1CCCCC1', 'C1CC2CCC1C2', 'C1CCC2CCCCC2C1',
  'OP(=O)(O)O', 'CP(C)C', 'COP(=O)(OC)OC', 'FC(F)(F)C(=O)O', 'BrCCBr', 'ICI', 'ClC(Cl)=C(Cl)Cl', 'OO', 'NN', 'O', 'N', 'C[O-]', 'c1cc[n+](C)cc1', 'C[n+]1ccccc1',
  'O=C(O)c1ccccc1O', 'CC(C)(C)OC(=O)N', 'OC(=O)C(N)Cc1ccccc1', 'CC(=O)Nc1ccc(O)cc1', 'CC(C)Cc1ccc(cc1)C(C)C(=O)O', 'Cn1cnc2c1c(=O)n(C)c(=O)n2C',
  'C=CC=C', 'C=CC=O', 'C/C=C/C', 'C/C=C\\C', 'CC(C)=O', 'C=O', 'CO', 'COC', 'CCOC(=O)C', 'OC=O', 'NC=O', 'CC(=O)C=C', 'N#CC#N', 'CN=C=O', 'S=C=S',
];

const out = [], seen = new Set();
function addOne(s, opt, src) {
  const k = s + JSON.stringify(opt || {});
  if (seen.has(k)) return;
  seen.add(k);
  let m;
  try { m = fromSmiles(s, opt); } catch (e) { console.log('건너뜀(만들 수 없음):', s, e.message); return; }
  // 정해진 씨앗으로 0.04 Å 안팎 흔들기
  let seed = out.length * 7919 + 17;
  const rnd = () => { seed = (seed * 1103515245 + 12345) % 2147483648; return seed / 2147483648 - 0.5; };
  m.atoms.forEach(a => { a.p = a.p.map(v => v + 0.08 * rnd()); });
  out.push({ s, src, mol: toMOL(m, s) });
}
for (const sec of LIB) for (const it of sec.items || sec.list || []) addOne(it.s, it.boat ? { boat: true, noClean: true } : undefined, 'lib');
for (const c of CHAL) for (const s of c.ans) addOne(s, undefined, 'chal');
for (const s of EXTRA) addOne(s, undefined, 'extra');
fs.writeFileSync(path.join(dir, 'mols.json'), JSON.stringify(out, null, 0).replace(/\},\{/g, '},\n{'), 'utf8');
console.log('wrote mols.json', out.length, '분자');
