// test.js — 화학 계산 검사: node test.js
import * as M from './src/engine/index.js';
import * as D from './src/data/library.js';
let fails = 0, passes = 0;
const ok = (c, msg) => { if (c) passes++; else { fails++; console.log('FAIL:', msg); } };
const near = (a, b, t) => Math.abs(a - b) < (t || 0.05);
const mol = s => M.fromSmiles(s);
const nameKo = s => { const r = M.nameOf(mol(s)); return r.ok ? r.ko : '(없음: ' + r.why + ')'; };

// ---- SMILES와 분자식 ----
const F = s => M.formula(mol(s)).hill;
ok(F('C') === 'CH4', 'methane CH4');
ok(F('CCCC') === 'C4H10', 'butane');
ok(F('c1ccccc1') === 'C6H6', 'benzene C6H6 ' + F('c1ccccc1'));
ok(F('c1ccc2ccccc2c1') === 'C10H8', 'naphthalene');
ok(F('c1ccc2c(c1)cc1ccc3cccc4ccc2c1c34') === 'C20H12', 'benzo[a]pyrene ' + F('c1ccc2c(c1)cc1ccc3cccc4ccc2c1c34'));
ok(F('[O-][N+](=O)c1ccccc1') === 'C6H5NO2', 'nitrobenzene');
ok(F('C#C') === 'C2H2' && F('C=C') === 'C2H4', 'ethyne/ethene');
ok(near(M.formula(mol('CCO')).mass, 46.07, 0.01), 'ethanol mass');

// ---- 기하 ----
function geo(s) { const m = mol(s), A = M.adj(m); return { m, A }; }
{
  const { m } = geo('C');
  const a = M.angle(m.atoms[1].p, m.atoms[0].p, m.atoms[2].p);
  ok(near(a, 109.47, 0.5), 'CH4 angle ' + a);
  ok(near(M.dist(m.atoms[0].p, m.atoms[1].p), 1.09, 0.02), 'C-H length');
}
{
  const { m } = geo('C=C');
  const a = M.angle(m.atoms[1].p, m.atoms[0].p, m.atoms[2].p);
  ok(near(a, 120, 1.5), 'ethene angle ' + a);
  ok(near(M.dist(m.atoms[0].p, m.atoms[1].p), 1.34, 0.02), 'C=C length');
  const d = Math.abs(M.dihedral(m.atoms[2].p, m.atoms[0].p, m.atoms[1].p, m.atoms[4].p));
  ok(d < 3 || d > 177, 'ethene planar ' + d);
}
{
  const { m } = geo('C#C');
  ok(near(M.angle(m.atoms[2].p, m.atoms[0].p, m.atoms[1].p), 180, 1), 'ethyne linear');
}
{
  const { m } = geo('c1ccccc1');
  const r = M.rings(m); ok(r.length === 1 && r[0].length === 6, 'benzene ring');
  const ds = r[0].map((x, t) => M.dist(m.atoms[x].p, m.atoms[r[0][(t + 1) % 6]].p));
  ok(ds.every(d => near(d, 1.39, 0.03)), 'benzene equal bonds ' + ds.map(d => d.toFixed(2)));
  const an = M.analyze(m); ok(an.pi === 3 && an.sigma === 12, 'benzene σ12 π3 ' + an.sigma + ' ' + an.pi);
}
{
  const ch = M.analyze(mol('C1CCCCC1')).rings[0].shape; ok(ch && ch.key === 'chair', 'chair ' + (ch && ch.key));
  const b = M.analyze(M.fromSmiles('C1CCCCC1', { boat: true, noClean: true })).rings[0].shape; ok(b && b.key === 'boat', 'boat ' + (b && b.key));
  const cm = mol('C1CCCCC1'), rr = M.rings(cm)[0]; ok(M.toggleChair(cm, rr).ok && M.ringShape(cm, rr).key === 'boat', 'chair→boat');
  ok(M.toggleChair(cm, rr).ok && M.ringShape(cm, rr).key === 'chair', 'boat→chair');
  const cs = mol('CC1CCCCC1'), rs2 = M.rings(cs)[0]; ok(M.toggleChair(cs, rs2).ok, 'substituted chair flip');
  const cp = M.analyze(mol('C1CC1')).rings[0]; ok(near(cp.angle, 60, 2), 'cyclopropane 60 ' + cp.angle);
}
// 시스·트랜스
{
  const c = M.analyze(mol('C/C=C\\C')).stereo[0], t = M.analyze(mol('C/C=C/C')).stereo[0];
  ok(c.possible && c.cis, 'cis-2-butene'); ok(t.possible && !t.cis, 'trans-2-butene');
  ok(!M.analyze(mol('C=CCC')).stereo[0].possible, '1-butene no isomer');
  ok(M.canonKey(mol('C/C=C\\C')) !== M.canonKey(mol('C/C=C/C')), 'cis/trans keys differ');
  ok(M.canonKey(mol('CC(C)CC')) === M.canonKey(mol('CCC(C)C')), 'same molecule same key');
  ok(M.canonKey(mol('CCC(C)CC')) !== M.canonKey(mol('CC(C)CCC')), '2- vs 3-methylpentane');
}
// σ, π, 혼성
{
  const a = M.analyze(mol('C#CC=C'));
  ok(a.pi === 3 && a.sigma === 7, 'vinylacetylene σ7 π3 ' + a.sigma + ' ' + a.pi);
  ok(a.cCount.sp === 2 && a.cCount.sp2 === 2, 'hyb counts');
}
// 작용기
{
  const g = s => M.analyze(mol(s)).groups.map(x => x.key + (x.deg != null ? x.deg : '')).sort().join(',');
  ok(g('CCC(C)O') === 'alcohol2', '2-butanol 2° ' + g('CCC(C)O'));
  ok(g('CC(C)(O)CCCCBr') === 'alcohol3,halo', '3° ' + g('CC(C)(O)CCCCBr'));
  ok(g('CN(C)C') === 'amine3', '3° amine');
  ok(g('CCC(C)N') === 'amine1', '1° amine');
  ok(g('CCOC(C)=O') === 'ester', 'ester ' + g('CCOC(C)=O'));
  ok(g('CC(=O)O') === 'acid', 'acid');
  ok(g('CCCC=O') === 'ald', 'aldehyde');
  ok(g('CC(C)=O') === 'ketone', 'ketone');
  ok(g('COC') === 'ether', 'ether');
}
// 조립
{
  const m = mol('C'); const A = M.adj(m); const h = A[0].find(n => m.atoms[n.j].el === 'H').j;
  ok(M.replaceH(m, h, 'C').ok && M.formula(m).hill === 'C2H6', 'replaceH → ethane');
  const k = m.bonds.findIndex(b => m.atoms[b.a].el === 'C' && m.atoms[b.b].el === 'C');
  ok(M.setBondOrder(m, k, 2).ok && M.formula(m).hill === 'C2H4', 'bond → ethene');
  const k2 = m.bonds.findIndex(b => m.atoms[b.a].el === 'C' && m.atoms[b.b].el === 'C');
  ok(M.setBondOrder(m, k2, 3).ok && M.formula(m).hill === 'C2H2', 'bond → ethyne');
  M.clean(m);
  const c0 = m.atoms.findIndex(a => a.el === 'C'), hh = M.adj(m)[c0].find(n => m.atoms[n.j].el === 'H').j;
  ok(near(M.angle(m.atoms[hh].p, m.atoms[c0].p, m.atoms[M.adj(m)[c0].find(n => m.atoms[n.j].el === 'C').j].p), 180, 2), 'ethyne linear after edit');
  ok(!M.changeElement(m, c0, 'O').ok, 'O cannot have triple');
  const e = mol('CC'); const r = M.changeElement(e, 0, 'O'); ok(r.ok && M.formula(e).hill === 'CH4O', 'C→O methanol ' + M.formula(e).hill);
  const p = mol('CCC'); const r2 = M.deleteAtom(p, 2); ok(r2.ok && M.formula(p).hill === 'C2H6', 'delete → ethane');
  const b = mol('C'); const hb = M.adj(b)[0].find(n => b.atoms[n.j].el === 'H').j;
  ok(M.attach(b, hb, M.makeFrag('c1ccccc1')).ok && M.formula(b).hill === 'C7H8', 'attach phenyl → toluene');
  const t = mol('CCCC'); const kk = M.bondIndex(t, 1, 2);
  ok(M.canRotate(t, kk).ok, 'can rotate butane C2–C3');
  M.setTorsion(t, kk, 60); ok(near(M.bondTorsion(t, kk).deg, 60, 1), 'set torsion 60 ' + M.bondTorsion(t, kk).deg);
  M.setTorsion(t, kk, -120); ok(near(M.bondTorsion(t, kk).deg, -120, 1), 'set torsion -120');
  const db = mol('C/C=C/C'), kd = db.bonds.findIndex(x => x.o === 2);
  ok(!M.canRotate(db, kd).ok, 'double bond cannot rotate');
  M.flipDouble(db, kd); ok(M.analyze(db).stereo[0].cis, 'flip trans → cis');
  ok(M.nameOf(db).ko === '시스-2-뷰텐', 'flipped name ' + M.nameOf(db).ko);
}
// 이름 (줌달 22장 예제)
const NAMES = [
  ['CCCC(C)CC', '3-메틸헥세인'], ['CC(C)CC', '2-메틸뷰테인'], ['CC(C)(C)C', '2,2-다이메틸프로페인'], ['CC(C)C(C)C', '2,3-다이메틸뷰테인'],
  ['CC(CC)CC', '3-메틸펜테인'], ['CCC(C)C(CC)CCC', '4-에틸-3-메틸헵테인'], ['CCC(C)C(CC)C(C)CCCC', '4-에틸-3,5-다이메틸노네인'],
  ['CCCC(C(C)(C)C)CCC', '4-tert-뷰틸헵테인'], ['CC(C)C1CCCC(C)C1', '1-아이소프로필-3-메틸사이클로헥세인'], ['CCCC1CCC1CC', '1-에틸-2-프로필사이클로뷰테인'],
  ['C=CCC', '1-뷰텐'], ['C/C=C/C', '트랜스-2-뷰텐'], ['C/C=C\\C', '시스-2-뷰텐'], ['C1=CCCCC1', '사이클로헥센'], ['CC1CC=CC1', '4-메틸사이클로펜텐'],
  ['C/C=C/C(C)CC', '트랜스-4-메틸-2-헥센'], ['CCC#CC(CC)CC', '5-에틸-3-헵타인'], ['CC#CCCCC', '2-헵타인'], ['C=C', '에텐'], ['C#C', '에타인'], ['C=CC', '프로펜'],
  ['C=C(C)C', '2-메틸프로펜'], ['C=CC=C', '1,3-뷰타다이엔'], ['BrCC(Br)CCC', '1,2-다이브로모펜테인'],
  ['CO', '메탄올'], ['CCO', '에탄올'], ['CCCO', '1-프로판올'], ['CC(O)C', '2-프로판올'], ['CC(O)CC', '2-뷰탄올'], ['ClCCCO', '3-클로로-1-프로판올'],
  ['CC(C)(O)CCCCBr', '6-브로모-2-메틸-2-헥산올'], ['OCCO', '1,2-에테인다이올'], ['C=O', '메탄알'], ['CC=O', '에탄알'], ['CCCC=O', '뷰탄알'], ['CC(=O)C', '프로판온'],
  ['CC(=O)CCC', '2-펜탄온'], ['CC(=O)O', '에탄산'], ['CCCC(=O)O', '뷰탄산'], ['CC(Br)CCC(=O)O', '4-브로모펜탄산'], ['OC(=O)C(Cl)(Cl)Cl', '트라이클로로에탄산'],
  ['CCOC(=O)C', '에탄산 에틸'], ['CCCCCCCCOC(C)=O', '에탄산 옥틸'], ['CN', '아미노메테인'], ['CNC', '다이메틸아민'], ['CN(C)C', '트라이메틸아민'], ['CC(N)CC', '2-아미노뷰테인'],
  ['COC', '다이메틸 에테르'], ['CCOC', '에틸 메틸 에테르'], ['CI', '아이오도메테인'], ['ClC(Cl)Cl', '트라이클로로메테인'], ['CCl', '클로로메테인'], ['CCCl', '클로로에테인'], ['ClCCCl', '1,2-다이클로로에테인'], ['CC(Cl)Cl', '1,1-다이클로로에테인'],
  ['c1ccccc1', '벤젠'], ['Clc1ccccc1', '클로로벤젠'], ['Cc1ccccc1', '메틸벤젠'], ['Clc1ccccc1Cl', '1,2-다이클로로벤젠'], ['Brc1cccc([N+](=O)[O-])c1', '1-브로모-3-나이트로벤젠'],
  ['OC(=O)c1ccccc1', '벤조산'], ['OC(=O)c1ccc(Cl)cc1', '4-클로로벤조산'], ['C1CCCCC1', '사이클로헥세인'], ['OC1CCCCC1', '사이클로헥산올'], ['CC1CCCCC1', '메틸사이클로헥세인'],
  ['c1ccc2ccccc2c1', '나프탈렌'], ['CCCCC(C)C(C)(C)CC', '3,3,4-트라이메틸옥테인'], ['CC(C)CC(C)(C)C', '2,2,4-트라이메틸펜테인'],
];
for (const [s, n] of NAMES) { const g = nameKo(s); ok(g === n, `name ${s}: ${g} ≠ ${n}`); }
ok(M.nameOf(mol('Clc1ccccc1Cl')).alt.ko === 'o-다이클로로벤젠', 'o- alt');
ok(M.nameOf(mol('Brc1cccc([N+](=O)[O-])c1')).alt.ko === 'm-브로모나이트로벤젠', 'm- alt');
ok(M.nameOf(mol('Cc1ccccc1')).alt.ko === '톨루엔', 'toluene');
ok(M.nameOf(mol('CN')).alt.ko === '메틸아민', 'methylamine alt');
ok(M.nameOf(mol('CCC(C)C(CC)CCC')).en === '4-ethyl-3-methylheptane', 'english name ' + M.nameOf(mol('CCC(C)C(CC)CCC')).en);
ok(M.nameOf(mol('CCOC(=O)C')).en === 'ethyl ethanoate', 'ester english');
ok(!M.nameOf(mol('CC(=O)Oc1ccccc1C(=O)O')).ok, 'aspirin out of scope');

// ---- 도감 이름이 엔진 이름과 같은가 ----
for (const g of D.LIB) for (const it of g.items) {
  if (it.nm) continue;
  const m = M.fromSmiles(it.s, it.boat ? { boat: true, noClean: true } : undefined);
  const r = M.nameOf(m);
  ok(r.ok && r.ko === it.n, `LIB ${it.s}: ${r.ok ? r.ko : r.why} ≠ ${it.n}`);
}
// ---- 이성질체 찾기: 답끼리 서로 다르고 분자식이 맞는가 ----
for (const c of D.CHAL) {
  const keys = c.ans.map(s => M.canonKey(mol(s)));
  ok(new Set(keys).size === c.ans.length, `CHAL ${c.id} distinct`);
  c.ans.forEach(s => ok(M.formula(mol(s)).hill === c.f, `CHAL ${c.id} ${s} formula ${M.formula(mol(s)).hill}`));
  c.ans.forEach(s => ok(M.nameOf(mol(s)).ok, `CHAL ${c.id} ${s} has name`));
}
// ---- 파일 왕복 ----
{
  const m = mol('CC(=O)O'), x = M.fromXYZ(M.toXYZ(m));
  ok(M.canonKey(x) === M.canonKey(m), 'xyz round trip acetic acid');
  const b = mol('[O-][N+](=O)c1ccccc1'), xb = M.fromXYZ(M.toXYZ(b));
  ok(M.canonKey(xb) === M.canonKey(b), 'xyz round trip nitrobenzene');
  const mm = M.fromMOL(M.toMOL(b)); ok(M.canonKey(mm) === M.canonKey(b), 'mol round trip');
  const nap = mol('c1ccc2ccccc2c1'); ok(M.canonKey(M.fromMOL(M.toMOL(nap))) === M.canonKey(nap), 'mol round trip naphthalene');
  const g = M.fromGJF(M.toGJF(mol('C=CC'), { route: '# hf/sto-3g' }));
  ok(M.canonKey(g) === M.canonKey(mol('C=CC')), 'gjf round trip');
  ok(/^# opt freq b3lyp\/6-31g\(d\)$/m.test(M.toGJF(mol('C'))) && /^0 1$/m.test(M.toGJF(mol('C'))), 'gjf header');
  ok(/^0 2$/m.test(M.toGJF(mol('[CH3]'))), 'radical multiplicity 2');
}
// ---- 실행 시간 ----
{
  const t0 = Date.now(); for (let i = 0; i < 5; i++) M.analyze(mol('c1ccc2c(c1)cc1ccc3cccc4ccc2c1c34')); const dt = (Date.now() - t0) / 5;
  ok(dt < 400, 'benzopyrene build+analyze ms ' + dt);
}
console.log(`${passes} passed, ${fails} failed`);
process.exit(fails ? 1 : 0);
