import * as M from '../src/engine/index.js';

export default async function ({ ok }) {
  const list = ['C', 'CCCC', 'CC(C)(C)C', 'C/C=C\\C', 'C/C=C/CC', 'C#CC', 'C1CCCCC1', 'c1ccccc1', 'Cc1ccccc1O', 'c1ccc2ccccc2c1',
    'N[C@@H](C)C(=O)O', 'N[C@H](C)C(=O)O', 'N[C@@H](CS)C(=O)O', 'O[C@H](C(=O)O)[C@@H](O)C(=O)O', 'C[C@H]1CCCC[C@H]1C', 'C[C@H]1CCCC[C@@H]1C',
    'O=C[C@H](O)[C@@H](O)[C@H](O)[C@H](O)CO', 'OC[C@H]1O[C@@H](O)[C@H](O)[C@@H](O)[C@@H]1O', 'CC(C)Cc1ccc(cc1)[C@H](C)C(=O)O', 'F/C=C/F', 'C=O', '[O-][N+](=O)C'];
  for (const s of list) {
    const m = M.fromSmiles(s), d = M.depict(m);
    let min = 9; d.atoms.forEach((a, i) => d.atoms.forEach((b, j) => { if (i < j) min = Math.min(min, Math.hypot(a.x - b.x, a.y - b.y)); }));
    ok(d.atoms.length < 2 || min > 0.45, `${s}: 2D 원자가 겹치지 않음 (${min.toFixed(2)})`);
    const back = M.from2D(d);
    ok(M.relation(m, back) === 'same', `${s}: 3D → 2D → 3D 같은 분자 (${M.relation(m, back)})`);
  }
  // 손으로 그린 그림
  const d = { atoms: [{ el: 'C', x: 0, y: 0 }, { el: 'C', x: 1, y: 0 }, { el: 'O', x: 2, y: 0 }], bonds: [{ a: 0, b: 1, o: 1 }, { a: 1, b: 2, o: 1 }] };
  ok(M.formula(M.from2D(d)).hill === 'C2H6O', 'ethanol from drawing');
  let code = null; try { M.from2D({ atoms: d.atoms, bonds: [{ a: 0, b: 1, o: 3 }, { a: 1, b: 2, o: 2 }] }); } catch (e) { code = e.code; }
  ok(code === 'overValence', 'valence error');
}
