import * as M from '../src/engine/index.js';

export default async function ({ ok }) {
  const built = s => { const m = M.fromSmiles(s); M.clean(m, { iters: 3000 }); return M.pointGroup(m).group; };
  // 앱에서 만든(정리한) 좌표
  for (const [s, want] of [['O', 'C2v'], ['N', 'C3v'], ['C', 'Td'], ['C=C', 'D2h'], ['c1ccccc1', 'D6h'], ['CC', 'D3d'], ['Cl/C=C/Cl', 'C2h'], ['Cl/C=C\\Cl', 'C2v'],
    ['F[C@H](Cl)Br', 'C1'], ['O=C=O', 'D∞h'], ['C#N', 'C∞v'], ['C=C=C', 'D2d'], ['C1CCCCC1', 'D3d'], ['CCl', 'C3v'], ['C#C', 'D∞h']]) {
    const g = built(s); ok(g === want, `${s}: ${g} ≠ ${want}`);
  }
  // 회전-반사축의 차수
  for (const [s, n] of [['CC', 6], ['C', 4], ['C=C=C', 4], ['C1CCCCC1', 6], ['c1ccccc1', 6]]) {
    const m = M.fromSmiles(s); M.clean(m, { iters: 3000 });
    const orders = [...new Set(M.pointGroup(m).sAxes.map(a => a.n))];
    ok(orders.join() === String(n), `${s}: S${orders} ≠ S${n}`);
  }
  // 이상적인 모양
  for (const [n, want] of [['H2O', 'C2v'], ['NH3', 'C3v'], ['BF3', 'D3h'], ['CH4', 'Td'], ['CHFClBr', 'C1'], ['PCl5', 'D3h'], ['SF4', 'C2v'], ['ClF3', 'C2v'], ['XeF2', 'D∞h'], ['SF6', 'Oh'], ['BrF5', 'C4v'], ['XeF4', 'D4h']]) {
    const g = M.pointGroup(M.shapeMol(n)).group; ok(g === want, `${n}: ${g} ≠ ${want}`);
  }
}
