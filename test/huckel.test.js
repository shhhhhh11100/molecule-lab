// 단순 휘켈 π MO: 교과서 해석값(β 단위)과 견준다
import * as M from '../src/engine/index.js';
import { huckel, piNormals } from '../src/semi/huckel.js';

const near = (a, b, t = 1e-9) => Math.abs(a - b) < t;
const sys = s => huckel(M.fromSmiles(s)).systems[0];
const sameList = (a, b, t = 1e-9) => a.length === b.length && a.every((v, i) => near(v, b[i], t));

export default async function ({ ok }) {
  const r5 = Math.sqrt(5), g = (1 + r5) / 2;
  // 고윳값 x (E = α + xβ)
  const cases = [
    ['C=C', [1, -1]],
    ['C=CC=C', [g, g - 1, 1 - g, -g]],
    ['c1ccccc1', [2, 1, 1, -1, -1, -2]],
    ['C1=CC=C1', [2, 0, 0, -2]],
    ['C=C[CH2+]', [Math.SQRT2, 0, -Math.SQRT2]],
    ['C=C[CH2-]', [Math.SQRT2, 0, -Math.SQRT2]],
    ['[cH-]1cccc1', [2, g - 1, g - 1, -g, -g]],
    ['C=CC=CC=C', [1.80193773580484, 1.24697960371747, 0.445041867912629, -0.445041867912629, -1.24697960371747, -1.80193773580484]],
  ];
  for (const [s, x] of cases) { const y = sys(s); ok(y && sameList(y.x, x, 1e-9), `${s}: x = ${y && y.x.map(v => v.toFixed(4))}`); }
  // π 에너지·비편재화 에너지
  for (const [s, Eb, de] of [['c1ccccc1', 8, 2], ['C=CC=C', 4.47213595499958, 0.47213595499958], ['C1=CC=C1', 4, 0], ['C=C[CH2+]', 2 * Math.SQRT2, 2 * Math.SQRT2 - 2],
    ['C=C[CH2-]', 2 * Math.SQRT2, 2 * Math.SQRT2 - 2], ['[cH-]1cccc1', 6.47213595499958, 2.47213595499958], ['c1ccc2ccccc2c1', 13.6832385, 3.6832385]]) {
    const y = sys(s);
    ok(near(y.Epi.b, Eb, 1e-6) && near(y.deloc, de, 1e-6), `${s}: Eπ ${y.Epi.b} DE ${y.deloc}`);
  }
  // 결합 차수·전하
  {
    const y = sys('c1ccccc1');
    ok(y.bonds.length === 6 && y.bonds.every(b => near(b.p, 2 / 3, 1e-9)), 'benzene p = 2/3');
    ok(y.charges.every(q => near(q, 0, 1e-9)), 'benzene q = 0');
    ok(y.free.every(f => near(f, Math.sqrt(3) - 2 * 2 / 3 - 0, 1e-9)) || y.free.every(f => near(f, Math.sqrt(3) - 4 / 3, 1e-9)), 'benzene free valence');
    ok(y.ring && y.ring.size === 6 && y.ring.aromatic === '4n+2', 'benzene 4n+2');
  }
  {
    const y = sys('C=CC=C'), ps = y.bonds.map(b => b.p).sort((a, b) => a - b);
    ok(near(ps[0], 0.4472135955, 1e-9) && near(ps[1], 0.894427191, 1e-9) && near(ps[2], 0.894427191, 1e-9), 'butadiene bond orders ' + ps);
    ok(y.homo === 1 && y.lumo === 2 && near(y.x[y.homo] - y.x[y.lumo], 2 * (g - 1), 1e-9), 'butadiene HOMO–LUMO 1.236β');
  }
  {
    const y = sys('C=C[CH2+]');
    const q = y.charges.slice().sort((a, b) => a - b);
    ok(near(q[0], 0, 1e-9) && near(q[1], 0.5, 1e-9) && near(q[2], 0.5, 1e-9), 'allyl cation: +½ at both ends ' + y.charges);
    ok(near(y.charges.reduce((s, v) => s + v, 0), 1, 1e-9), 'allyl cation total +1');
  }
  {
    const y = sys('[cH-]1cccc1');
    ok(y.charges.every(q => near(q, -0.2, 1e-9)) && y.ring.aromatic === '4n+2', 'Cp⁻: −0.2 each, aromatic');
  }
  {
    const y = sys('C1=CC=C1');
    ok(y.degenerate && sameList(y.occ, [2, 1, 1, 0]) && y.ring.aromatic === '4n', 'cyclobutadiene: two singly occupied degenerate MOs');
  }
  // 교대 탄화수소: 고윳값이 ±쌍, 전하 0
  for (const s of ['c1ccc2ccccc2c1', 'c1ccc2cc3ccccc3cc2c1', 'C=Cc1ccccc1']) {
    const y = sys(s), x = y.x;
    ok(x.every((v, k) => near(v, -x[x.length - 1 - k], 1e-9)) && y.charges.every(q => near(q, 0, 1e-9)), `${s}: pairing theorem`);
  }
  // 헤테로 원자
  {
    const y = sys('c1ccncc1'), iN = y.kinds.indexOf('N1');
    ok(iN >= 0 && y.n === 6 && y.charges[iN] < -0.1, 'pyridine N1, negative N');
    const p = sys('c1cc[nH]c1'), jN = p.kinds.indexOf('N2');
    ok(jN >= 0 && p.n === 6 && p.charges[jN] > 0.1 && p.ring.aromatic === '4n+2', 'pyrrole N2 donates 2e, positive N');
    const f = sys('c1ccoc1');
    ok(f.kinds.includes('O2') && f.n === 6, 'furan O2');
    const a = sys('CC(=O)[O-]'), o = a.kinds.map((k, i) => (k === 'O1' || k === 'O-' ? a.charges[i] : null)).filter(v => v != null);
    ok(o.length === 2 && near(o[0], o[1], 1e-9) && near(a.charges.reduce((s, v) => s + v, 0), -1, 1e-9), 'acetate: equal O charges, total −1');
    const n = sys('[O-][N+](=O)C'), on = n.kinds.map((k, i) => (k[0] === 'O' ? n.charges[i] : null)).filter(v => v != null);
    ok(on.length === 2 && near(on[0], on[1], 1e-9), 'nitro: equal O charges');
    const c = sys('Clc1ccccc1');
    ok(c.kinds.includes('Cl') && c.n === 8, 'chlorobenzene: Cl donates 2e');
    const am = sys('Nc1ccccc1');
    ok(am.kinds.includes('N2') && am.n === 8, 'aniline N2');
    ok(sys('C=CC=O').kinds.includes('O1'), 'acrolein O1');
  }
  // S는 넣지 않고 알린다
  {
    const r = huckel(M.fromSmiles('c1ccsc1'));
    ok(r.skipped.length === 1 && r.systems[0].atoms.length === 4, 'thiophene: S skipped');
  }
  // π 계가 둘이면 따로, 큰 것 먼저
  {
    const r = huckel(M.fromSmiles('C=CCCc1ccccc1'));
    ok(r.systems.length === 2 && r.systems[0].atoms.length === 6 && r.systems[1].atoms.length === 2, 'two π systems');
    ok(huckel(M.fromSmiles('CCCC')).systems.length === 0, 'butane: no π system');
  }
  // 계수는 정규 직교, 실행마다 같은 부호
  {
    const y = sys('c1ccc2ccccc2c1'), n = y.atoms.length;
    let err = 0;
    for (let a = 0; a < n; a++) for (let b = 0; b < n; b++) { let s = 0; for (let i = 0; i < n; i++) s += y.C[a][i] * y.C[b][i]; err = Math.max(err, Math.abs(s - (a === b ? 1 : 0))); }
    ok(err < 1e-10, 'naphthalene coefficients orthonormal ' + err);
    ok(JSON.stringify(sys('c1ccc2ccccc2c1').C) === JSON.stringify(y.C), 'same signs every run');
  }
  // p 오비탈 방향: 벤젠은 모두 고리 평면의 법선, 같은 쪽
  {
    const m = M.fromSmiles('c1ccccc1'), y = huckel(m).systems[0], N = piNormals(m, y.atoms);
    const v0 = N.get(y.atoms[0]);
    ok(y.atoms.every(a => { const v = N.get(a); return v[0] * v0[0] + v[1] * v0[1] + v[2] * v0[2] > 0.99; }), 'benzene normals parallel');
    const ac = sys('C=CC=O'); const mm = M.fromSmiles('C=CC=O'), NN = piNormals(mm, ac.atoms);
    ok(ac.atoms.every(a => NN.has(a)), 'acrolein: terminal O borrows a normal');
  }
}
