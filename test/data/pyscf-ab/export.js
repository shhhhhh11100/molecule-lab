// test/data/pyscf-ab/export.js — 비경험 계산(M5) 기준값을 만들 분자 목록(mols.json)을 앱 엔진으로 만든다
//   node test/data/pyscf-ab/export.js        → test/data/pyscf-ab/mols.json
// 그다음 PySCF가 있는 Python에서: python test/data/pyscf-ab/make_ref.py → ref.json
// 좌표는 앱이 만든 3D 구조(Å)를 정해진 씨앗으로 조금 흔든 것이다(평형이 아닌 곳에서도 기울기를 견주려고).
import fs from 'node:fs';
import path from 'node:path';
import { fileURLToPath } from 'node:url';
import { fromSmiles } from '../../../src/engine/embed.js';

const dir = path.dirname(fileURLToPath(import.meta.url));
// [SMILES, 다중도] — 전하는 SMILES의 형식 전하 합
const LIST = [
  ['[H][H]', 1], ['O', 1], ['N', 1], ['C', 1], ['F', 1], ['N#N', 1], ['[C-]#[O+]', 1], ['C#N', 1], ['C#C', 1], ['C=C', 1], ['CC', 1],
  ['C=O', 1], ['CO', 1], ['CF', 1], ['CC#N', 1], ['O=C=O', 1], ['OC=O', 1], ['CC=O', 1], ['CCO', 1], ['NC(=O)N', 1], ['NCC(=O)O', 1],
  ['C1CC1', 1], ['CC(C)=O', 1], ['c1ccccc1', 1], ['c1ccncc1', 1], ['S', 1], ['P', 1], ['Cl', 1], ['CCl', 1], ['CS', 1], ['CBr', 1], ['CI', 1],
  ['[OH-]', 1], ['[NH4+]', 1], ['FC(F)(F)F', 1], ['OO', 1],
  ['[CH3]', 2], ['[OH]', 2], ['[NH2]', 2], ['[O][O]', 3], ['[CH2]', 3], ['C=[CH]', 2],
];

const out = [];
LIST.forEach(([s, mult], k) => {
  const m = fromSmiles(s);
  let seed = k * 7919 + 101;
  const rnd = () => { seed = (seed * 1103515245 + 12345) % 2147483648; return seed / 2147483648 - 0.5; };
  const atoms = m.atoms.map(a => [a.el, ...a.p.map(v => +(v + 0.06 * rnd()).toFixed(6))]);
  const charge = m.atoms.reduce((t, a) => t + (a.q || 0), 0);
  out.push({ s, charge, mult, atoms });
});
fs.writeFileSync(path.join(dir, 'mols.json'), JSON.stringify(out, null, 0).replace(/\},\{/g, '},\n{'), 'utf8');
console.log('wrote mols.json', out.length, 'molecules');
