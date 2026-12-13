import * as M from '../src/engine/index.js';

const mol = s => M.fromSmiles(s);
const rs = m => M.stereoLabels(m).centers.map(c => c.rs).join('');
const ez = m => M.stereoLabels(m).bonds.map(c => c.ez).join('');

export default async function ({ ok }) {
  // SMILES @/@@ → 3D → CIP
  const RS = [
    ['N[C@@H](C)C(=O)O', 'S', 'L-alanine'], ['N[C@H](C)C(=O)O', 'R', 'D-alanine'], ['N[C@@H](CS)C(=O)O', 'R', 'L-cysteine'],
    ['N[C@@H](CO)C(=O)O', 'S', 'L-serine'], ['C[C@H](O)CC', 'S', '(S)-2-butanol'], ['F[C@](Cl)(Br)I', 'S', 'CFClBrI'],
    ['O=C[C@H](O)CO', 'R', 'D-glyceraldehyde'], ['C1CC[C@@H](C)NC1', null, 'ring'],
    ['CC(C)Cc1ccc(cc1)[C@H](C)C(=O)O', 'S', '(S)-ibuprofen'],
  ];
  for (const [s, want, name] of RS) {
    const m = mol(s);
    if (want) ok(rs(m) === want, `R/S ${name}: ${rs(m)} ≠ ${want}`);
    const before = rs(m);
    ok(before.length === 1, `${name}: 중심 1개 (${before})`);
    M.clean(m, { iters: 2000 });
    ok(rs(m) === before, `${name}: 구조 정리 뒤에도 같은 배열`);
    ok(rs(M.mirrorMol(m)) === (before === 'R' ? 'S' : 'R'), `${name}: 거울상은 반대`);
  }
  ok(rs(mol('C[C@@H]1CCCC[C@H]1C')).length === 2, '고리 중심 2개');
  ok(rs(mol('CCC(C)C')) === '' && rs(mol('CC(N)O')).length === 1, '중심이 아닌 것/맞는 것');
  // E/Z (cis/trans와 다른 경우 포함)
  ok(ez(mol('C/C=C\\C')) === 'Z' && ez(mol('C/C=C/C')) === 'E', '2-butene E/Z');
  ok(ez(mol('F/C=C/F')) === 'E', '1,2-difluoroethene E');
  {
    // (E)-2-chlorobut-2-ene: 메틸끼리는 cis지만 E
    const m = mol('C/C(Cl)=C/C'), l = M.stereoLabels(m).bonds[0];
    const me = m.bonds.find(b => b.o === 2);
    const A = M.adj(m), cme = i => A[i].find(n => m.atoms[n.j].el === 'C' && !(n.j === me.a || n.j === me.b)).j;
    const cis = Math.abs(M.dihedral(m.atoms[cme(me.a)].p, m.atoms[me.a].p, m.atoms[me.b].p, m.atoms[cme(me.b)].p)) < 90;
    ok(cis ? l.ez === 'E' : l.ez === 'Z', `cis ≠ Z: 메틸 ${cis ? 'cis' : 'trans'}, ${l.ez}`);
  }
  // 관계
  const rel = (a, b) => M.relation(mol(a), mol(b));
  ok(rel('N[C@@H](C)C(=O)O', 'N[C@H](C)C(=O)O') === 'enantiomer', 'Ala 거울상');
  ok(rel('N[C@@H](C)C(=O)O', 'OC(=O)[C@H](C)N') === 'same', '적는 순서만 다른 같은 분자');
  ok(rel('C/C=C\\C', 'C/C=C/C') === 'diastereomer', 'cis/trans는 부분입체');
  ok(rel('CCCC', 'CC(C)C') === 'constitutional' && rel('CC', 'CCC') === 'different', '구조 이성질체/다른 분자');
  ok(rel('O[C@H](C(=O)O)[C@@H](O)C(=O)O', 'O[C@@H](C(=O)O)[C@H](O)C(=O)O') === 'same', 'meso 타타르산');
  ok(rel('O[C@H](C(=O)O)[C@H](O)C(=O)O', 'O[C@@H](C(=O)O)[C@@H](O)C(=O)O') === 'enantiomer', '타타르산 거울상 쌍');
  ok(rel('O[C@H](C(=O)O)[C@H](O)C(=O)O', 'O[C@H](C(=O)O)[C@@H](O)C(=O)O') === 'diastereomer', '타타르산 부분입체');
  // 세기·메소
  const sum = s => M.stereoSummary(mol(s));
  const eq = (s, total, chiral, meso, name) => { const r = sum(s); ok(r && r.total === total && r.chiral === chiral && r.meso === meso, `${name}: ${JSON.stringify(r)}`); };
  eq('O[C@H](C(=O)O)[C@@H](O)C(=O)O', 3, false, true, 'meso-타타르산');
  eq('O[C@H](C(=O)O)[C@H](O)C(=O)O', 3, true, false, '(R,R)-타타르산');
  eq('C[C@H](Br)[C@@H](C)Br', 3, false, true, 'meso-2,3-dibromobutane');
  eq('C[C@H]1CCCC[C@H]1C', 3, sum('C[C@H]1CCCC[C@H]1C').chiral, sum('C[C@H]1CCCC[C@H]1C').meso, '1,2-dimethylcyclohexane');
  ok([sum('C[C@H]1CCCC[C@H]1C'), sum('C[C@H]1CCCC[C@@H]1C')].filter(r => r.meso).length === 1, '1,2-dimethylcyclohexane: cis만 메소');
  eq('C[C@H]1CC[C@H](C)CC1', 2, false, false, '1,4-dimethylcyclohexane (cis/trans)');
  eq('CCCC', 1, false, false, 'butane');
  eq('CC(O)CC', 2, true, false, '2-butanol');
  eq('C/C=C/C', 2, false, false, '2-butene');
  eq('CC=CC(O)C', 4, true, false, 'pent-3-en-2-ol');
}
