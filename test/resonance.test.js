import * as M from '../src/engine/index.js';

export default async function ({ ok }) {
  const res = s => M.resonance(M.fromSmiles(s));
  const majors = s => res(s).list.filter(x => x.rank === 'major').length;
  for (const [s, n] of [['[O-][O+]=O', 2], ['[O-][N+](=O)[O-]', 3], ['[O-]C([O-])=O', 3], ['CC(=O)[O-]', 2], ['C=C[CH2+]', 2], ['c1ccccc1', 2]]) ok(majors(s) === n, `${s}: 주 기여 ${majors(s)} ≠ ${n}`);
  // 주 기여 1개 + 작은 기여
  for (const s of ['CC(N)=O', 'C=C[O-]', 'O=C=O']) { const r = res(s); ok(r.list.length > 1 && majors(s) === 1, `${s}: ${r.list.length}개, 주 ${majors(s)}`); }
  {
    const m = M.fromSmiles('C=C[O-]'), r = M.resonance(m), top = r.list[0];
    ok(m.atoms[top.q.indexOf(-1)].el === 'O', '엔올레이트의 주 기여는 O⁻');
    ok(r.list.some(x => m.atoms[x.q.indexOf(-1)].el === 'C'), '탄소 음이온 형태도 있음');
  }
  ok(M.resonance(M.fromSmiles('[O-]c1ccccc1')).list.length >= 5, 'phenoxide');
  ok(res('CCCC').list.length === 1, 'butane: no resonance');
  for (const [, s] of M.RESONANCE_EXAMPLES) ok(res(s) && res(s).start >= 0, 'example ' + s);
  {
    const m = M.fromSmiles('C=C[CH2+]'), c = m.atoms.findIndex(a => a.q === 1);
    ok(M.hyb(m, M.adj(m), c) === 'sp2', 'carbocation sp2');
  }
}
