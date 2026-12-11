/* analyze.js — 분석: 분자식, 작용기, 혼성·σ/π·고리 요약, 고른 원자 정보 */
import { sub, dist, angle } from './vec.js';
import { EL, HALO, IDEAL } from './elements.js';
import { PT } from './ptable.js';
import { adj, isH, hCount, heavyNbrs, hyb, components } from './mol.js';
import { rings } from './rings.js';
import { wl, doubleStereo, canonKey, ringShape } from './canon.js';
import { nameOf } from './name.js';

export const SUBS = '₀₁₂₃₄₅₆₇₈₉';
export const subN = n => String(n).split('').map(d => SUBS[+d]).join('');
export function formula(m) {
  const c = {}; let mass = 0, q = 0;
  m.atoms.forEach(a => { c[a.el] = (c[a.el] || 0) + 1; mass += EL[a.el] ? EL[a.el].m : PT[a.el] ? PT[a.el].m : 0; q += a.q || 0; });
  const keys = Object.keys(c).sort();
  const order = c.C ? ['C', ...(c.H ? ['H'] : []), ...keys.filter(k => k !== 'C' && k !== 'H')] : keys;
  const text = order.map(k => k + (c[k] > 1 ? subN(c[k]) : '')).join('');
  const html = order.map(k => k + (c[k] > 1 ? `<sub>${c[k]}</sub>` : '')).join('');
  const qs = q ? (Math.abs(q) > 1 ? Math.abs(q) : '') + (q > 0 ? '+' : '−') : '';
  return { counts: c, text: text + (qs ? qs.replace(/\d/g, d => '⁰¹²³⁴⁵⁶⁷⁸⁹'[+d]).replace('+', '⁺').replace('−', '⁻') : ''), html: html + (qs ? `<sup>${qs}</sup>` : ''), mass, charge: q, hill: order.map(k => k + (c[k] > 1 ? c[k] : '')).join('') };
}
export function functionalGroups(m, A) {
  A = A || adj(m);
  const out = [], heavy = (i) => heavyNbrs(m, A, i).map(n => n.j), C = i => m.atoms[i].el === 'C';
  const isArom = i => A[i].some(n => n.o === 1.5);
  const carbonylO = c => A[c].find(n => n.o === 2 && m.atoms[n.j].el === 'O');
  const seenC = new Set();
  m.atoms.forEach((a, i) => {
    if (a.el === 'C' && !seenC.has(i)) {
      const dO = carbonylO(i); if (!dO) return;
      const sO = A[i].filter(n => n.o === 1 && m.atoms[n.j].el === 'O');
      const nN = A[i].filter(n => m.atoms[n.j].el === 'N');
      const cN = A[i].filter(n => C(n.j)).length;
      const acidO = sO.find(n => hCount(m, A, n.j) === 1);
      const estO = sO.find(n => heavy(n.j).length === 2);
      seenC.add(i);
      if (acidO) out.push({ key: 'acid', ko: '카복실산', atoms: [i, dO.j, acidO.j, ...A[acidO.j].filter(n => isH(m, n.j)).map(n => n.j)], suf: '-oic acid (~산)' });
      else if (estO) { const r = heavy(estO.j).find(j => j !== i); out.push({ key: 'ester', ko: '에스터', atoms: [i, dO.j, estO.j, r], suf: '-oate (~산 ~일)' }); }
      else if (nN.length) out.push({ key: 'amide', ko: '아마이드', atoms: [i, dO.j, nN[0].j], out: true });
      else if (cN <= 1) out.push({ key: 'ald', ko: '알데하이드', atoms: [i, dO.j, ...A[i].filter(n => isH(m, n.j)).map(n => n.j)], suf: '-al (~알)' });
      else out.push({ key: 'ketone', ko: '케톤', atoms: [i, dO.j], suf: '-one (~온)' });
    }
  });
  m.atoms.forEach((a, i) => {
    if (a.el === 'O') {
      const hv = heavy(i), nH = hCount(m, A, i);
      if (A[i].some(n => n.o === 2)) return;
      if (hv.length === 1 && nH === 1 && C(hv[0])) {
        const c = hv[0]; if (carbonylO(c)) return;
        const hs = A[i].filter(n => isH(m, n.j)).map(n => n.j);
        if (isArom(c)) { out.push({ key: 'phenol', ko: '페놀', atoms: [i, c, ...hs], out: true }); return; }
        if (hyb(m, A, c) !== 'sp3') { out.push({ key: 'enol', ko: '엔올', atoms: [i, c, ...hs], out: true }); return; }
        const r = A[c].filter(n => C(n.j)).length;
        out.push({ key: 'alcohol', ko: '알코올', atoms: [i, c, ...hs], deg: r, suf: '-ol (~올)' });
      } else if (hv.length === 2 && hv.every(C) && !hv.some(c => carbonylO(c))) {
        out.push({ key: 'ether', ko: '에테르', atoms: [i, ...hv] });
      }
    } else if (a.el === 'N') {
      const hv = heavy(i);
      const os = hv.filter(j => m.atoms[j].el === 'O');
      if (os.length === 2 && a.q === 1) { out.push({ key: 'nitro', ko: '나이트로기', atoms: [i, ...os] }); return; }
      if (A[i].some(n => n.o > 1 && n.o !== 1.5)) return;
      if (hv.some(c => C(c) && carbonylO(c))) return;
      const cs = hv.filter(C);
      if (cs.length && cs.length === hv.length) out.push({ key: 'amine', ko: '아민', atoms: [i, ...cs, ...A[i].filter(n => isH(m, n.j)).map(n => n.j)], deg: cs.length });
    } else if (HALO.has(a.el)) {
      const hv = heavy(i); if (hv.length === 1 && C(hv[0])) out.push({ key: 'halo', ko: '할로젠 (할로탄화수소)', atoms: [i, hv[0]], el: a.el });
    }
  });
  m.bonds.forEach(b => {
    if (!C(b.a) || !C(b.b)) return;
    if (b.o === 2) out.push({ key: 'alkene', ko: 'C=C (알켄)', atoms: [b.a, b.b] });
    if (b.o === 3) out.push({ key: 'alkyne', ko: 'C≡C (알카인)', atoms: [b.a, b.b] });
  });
  rings(m, A).forEach(r => { if (r.length === 6 && r.every(i => C(i) && isArom(i))) out.push({ key: 'benzene', ko: '벤젠 고리', atoms: r.slice() }); });
  return out;
}
export function analyze(m) {
  const A = adj(m), N = m.atoms.length;
  const f = formula(m), comp = components(m, A), rs = rings(m, A);
  const hy = m.atoms.map((a, i) => hyb(m, A, i));
  const cnt = { sp3: 0, sp2: 0, sp: 0 };
  m.atoms.forEach((a, i) => { if (a.el === 'C' && hy[i]) cnt[hy[i]]++; });
  let pi = 0, arAtoms = new Set();
  const bt = { CC1: 0, CC2: 0, CC3: 0, CCar: 0 };
  m.bonds.forEach(b => {
    if (b.o === 1.5) { arAtoms.add(b.a); arAtoms.add(b.b); } else pi += b.o - 1;
    if (m.atoms[b.a].el === 'C' && m.atoms[b.b].el === 'C') bt[b.o === 1.5 ? 'CCar' : 'CC' + b.o]++;
  });
  pi += Math.floor(arAtoms.size / 2);
  const W = wl(m, A), stereo = doubleStereo(m, A, W);
  const groups = functionalGroups(m, A);
  const c = f.counts, nC = c.C || 0, nH = c.H || 0;
  const onlyCH = Object.keys(c).every(k => k === 'C' || k === 'H');
  let cls = null;
  if (N && nC && onlyCH) {
    const nring = rs.length, ar = bt.CCar > 0, d = bt.CC2, t = bt.CC3;
    if (ar) cls = { key: 'arom', ko: '방향족 탄화수소', note: '벤젠 고리: 평면 육각형, 120°, π 전자 비편재화 → 첨가 대신 치환 반응' };
    else if (t) cls = { key: 'alkyne', ko: '알카인', gen: 'CₙH₂ₙ₋₂', ok: !nring && t === 1 && !d && nH === 2 * nC - 2, note: 'C≡C: σ 1개 + π 2개, sp 탄소 180° 직선' };
    else if (d) cls = { key: 'alkene', ring: nring > 0, ko: nring ? '고리형 알켄' : '알켄', gen: nring ? null : 'CₙH₂ₙ', ok: !nring && d === 1 && nH === 2 * nC, note: 'C=C: σ 1개 + π 1개, sp² 탄소 120° 평면, 첨가 반응' };
    else if (nring) cls = { key: 'cyclo', ko: '사이클로알케인', gen: 'CₙH₂ₙ', ok: nring === 1 && nH === 2 * nC, note: '고리형 알케인: 같은 C 수의 알케인보다 H가 2개 적어요' };
    else cls = { key: 'alkane', ko: '알케인', gen: 'CₙH₂ₙ₊₂', ok: nH === 2 * nC + 2, note: '포화 탄화수소: 단일 결합만, sp³ 탄소 109.5°' };
    if (cls.gen) cls.n = nC;
  } else if (N && nC) cls = { key: 'deriv', ko: '탄화수소 유도체', note: '탄화수소에 O, N, 할로젠 같은 원자가 들어간 작용기가 있어요' };
  const ringInfo = rs.map(r => {
    const arom = r.every(i => A[i].some(n => n.o === 1.5));
    const o = { atoms: r, size: r.length, arom, shape: (!arom && r.every(i => hy[i] === 'sp3')) ? ringShape(m, r) : null };
    o.angle = r.reduce((s, x, t) => s + angle(m.atoms[r[(t + r.length - 1) % r.length]].p, m.atoms[x].p, m.atoms[r[(t + 1) % r.length]].p), 0) / r.length;
    return o;
  });
  return {
    n: N, heavy: m.atoms.filter(a => a.el !== 'H').length, formula: f, comps: comp.n, hyb: hy, cCount: cnt,
    sigma: m.bonds.length, pi, bt, rings: ringInfo, cls, groups, stereo, name: N ? nameOf(m) : null, key: canonKey(m),
  };
}
export function atomInfo(m, i) {
  const A = adj(m), a = m.atoms[i], h = hyb(m, A, i);
  const nb = A[i].map(n => ({ j: n.j, el: m.atoms[n.j].el, o: n.o, d: dist(a.p, m.atoms[n.j].p) }));
  const angs = [];
  for (let x = 0; x < nb.length; x++) for (let y = x + 1; y < nb.length; y++) angs.push({ x: nb[x].j, y: nb[y].j, deg: angle(m.atoms[nb[x].j].p, a.p, m.atoms[nb[y].j].p) });
  const lp = h ? ({ sp: 2, sp2: 3, sp3: 4 }[h] - A[i].length) : 0;
  return { i, el: a.el, q: a.q || 0, hyb: h, ideal: h ? IDEAL[h] : null, nb, angs, lp: Math.max(0, lp), hN: hCount(m, A, i) };
}
