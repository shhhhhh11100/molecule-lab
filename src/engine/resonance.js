/* resonance.js — Lewis 구조: 비공유 전자, 형식 전하, 공명 구조 만들기와 기여도 순위
   전자 두 개의 이동(π→비공유 쌍, 비공유 쌍→π, 알릴 자리 옮기기, 고리 케쿨레 바꾸기)을 반복해 가능한 구조를 모은다.
   순위는 교과서 기준의 간단한 점수(옥텟, 형식 전하 수, 전기음성도, 이웃한 같은 전하)라 정량값이 아니다. */
import { adj } from './mol.js';
import { rings } from './rings.js';
import { kekulize } from './stereo.js';

export const VE = { H: 1, B: 3, C: 4, N: 5, O: 6, F: 7, Si: 4, P: 5, S: 6, Cl: 7, Br: 7, I: 7, Xe: 8 };
const EN = { H: 2.2, B: 2.0, C: 2.5, N: 3.0, O: 3.5, F: 4.0, Si: 1.9, P: 2.2, S: 2.6, Cl: 3.2, Br: 3.0, I: 2.7, Xe: 2.6 };
const ROW2 = new Set(['B', 'C', 'N', 'O', 'F']);

// st = { order: 결합 차수[], q: 형식 전하[] }
export function lewisCounts(m, A, st) {
  return m.atoms.map((a, i) => {
    const bonds = A[i].reduce((s, n) => s + st.order[n.k], 0), lone = VE[a.el] - st.q[i] - bonds;
    return { bonds, lone, total: lone + 2 * bonds };
  });
}
function valid(m, A, st) {
  return lewisCounts(m, A, st).every((c, i) => {
    const el = m.atoms[i].el;
    return c.lone >= 0 && Math.abs(st.q[i]) <= 1 && c.total <= (el === 'H' ? 2 : ROW2.has(el) ? 8 : 12);
  });
}
export function score(m, A, st) {
  const c = lewisCounts(m, A, st);
  let s = 0;
  m.atoms.forEach((a, i) => {
    const q = st.q[i];
    if (ROW2.has(a.el) && c[i].total < 8) s += 10 + (q > 0 ? Math.max(0, EN[a.el] - 2.5) * 6 : 0);
    if (q) s += 2 + (q < 0 ? (4 - EN[a.el]) * 1.5 : (EN[a.el] - 2) * 1.5);
  });
  for (const b of m.bonds) if (st.q[b.a] * st.q[b.b] > 0) s += 8;
  return s;
}
function moves(m, A, st, cyc) {
  const out = [], c = lewisCounts(m, A, st);
  const make = (bonds, charges) => {
    const x = { order: st.order.slice(), q: st.q.slice() };
    for (const [k, d] of bonds) x.order[k] += d;
    for (const [i, d] of charges) x.q[i] += d;
    if (valid(m, A, x)) out.push(x);
  };
  m.bonds.forEach((bd, k) => {
    if (st.order[k] < 1) return;
    for (const [x, y] of [[bd.a, bd.b], [bd.b, bd.a]]) {
      // π 전자쌍이 y의 비공유 전자쌍으로
      if (st.order[k] >= 2) make([[k, -1]], [[x, 1], [y, -1]]);
      // y의 비공유 전자쌍이 x–y π 결합으로 (x는 전자가 모자란 원자)
      if (c[y].lone >= 2 && c[x].total < 8 && st.order[k] < 3) make([[k, 1]], [[y, 1], [x, -1]]);
      // x–y=z: x의 비공유 쌍(또는 빈 궤도)과 π 결합의 자리 옮기기
      if (st.order[k] < 3) for (const n of A[y]) {
        const z = n.j; if (z === x || st.order[n.k] < 2) continue;
        if (c[x].lone >= 2) make([[k, 1], [n.k, -1]], [[x, 1], [z, -1]]);
        if (c[x].total < 8) make([[k, 1], [n.k, -1]], [[x, -1], [z, 1]]);
      }
    }
  });
  // 고리의 단일·이중 번갈아 배치 바꾸기
  for (const ks of cyc) if (ks.every((k, t) => st.order[k] + st.order[ks[(t + 1) % ks.length]] === 3)) make(ks.map(k => [k, st.order[k] === 2 ? -1 : 1]), []);
  return out;
}
/* 반환: { list: [{ order, q, score, rank: 'major'|'minor'|'trace' }] 점수 순, start: 지금 구조의 목록 위치, atoms: 비공유 전자 계산용 인접 } 못 하면 null */
export function resonance(m) {
  if (!m.atoms.length || m.atoms.length > 60 || m.atoms.some(a => VE[a.el] == null)) return null;
  const A = adj(m), order = kekulize(m, A);
  if (order.includes(1.5)) return null;
  const start = { order, q: m.atoms.map(a => a.q || 0) };
  if (!valid(m, A, start)) return null;
  const cyc = rings(m, A).filter(r => r.length % 2 === 0).map(r => r.map((x, t) => A[x].find(n => n.j === r[(t + 1) % r.length]).k));
  const key = s => s.order.join('') + '|' + s.q.join(',');
  const seen = new Map([[key(start), start]]), queue = [start];
  const charges = s => s.q.reduce((t, q) => t + Math.abs(q), 0), limit = charges(start) + 2;
  for (let t = 0; t < queue.length && queue.length < 400; t++) {
    for (const x of moves(m, A, queue[t], cyc)) {
      const k = key(x);
      if (!seen.has(k) && charges(x) <= limit) { seen.set(k, x); queue.push(x); }
    }
  }
  const all = queue.map(s => ({ ...s, score: score(m, A, s) })).sort((a, b) => a.score - b.score);
  const best = all[0].score, k0 = key(start);
  const list = all.filter(s => s.score <= best + 14 || key(s) === k0).slice(0, 12);
  list.forEach(s => { s.rank = s.score <= best + 0.5 ? 'major' : s.score <= best + 7 ? 'minor' : 'trace'; });
  return { list, start: list.findIndex(s => key(s) === k0) };
}
export const RESONANCE_EXAMPLES = [
  ['O₃', '[O-][O+]=O'], ['NO₃⁻', '[O-][N+](=O)[O-]'], ['CO₃²⁻', '[O-]C([O-])=O'], ['CH₃COO⁻', 'CC(=O)[O-]'], ['C₃H₅⁺', 'C=C[CH2+]'], ['CH₂CHO⁻', 'C=C[O-]'],
  ['CH₃CONH₂', 'CC(N)=O'], ['C₆H₆', 'c1ccccc1'], ['C₆H₅O⁻', '[O-]c1ccccc1'], ['CO₂', 'O=C=O'], ['N₂O', '[N-]=[N+]=O'], ['CO', '[C-]#[O+]'],
];
