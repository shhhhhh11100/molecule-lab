/* conform.js — 형태: 치환기 이름, Newman 투영 각도, 의자형의 축/적도 위치, 고리 뒤집기, A값 */
import { add, sub, mul, dot, cross, norm, len, DEG, rotFromTo, perp } from './vec.js';
import { adj, isH, clone } from './mol.js';
import { rings } from './rings.js';
import { branch } from './chiral.js';

const N2 = ['', '', '₂', '₃', '₄', '₅', '₆', '₇', '₈', '₉'];
const small = n => String(n).split('').map(d => '₀₁₂₃₄₅₆₇₈₉'[+d]).join('');
// from에 붙은 원자 j에서 시작하는 치환기의 짧은 화학식 (CH₃, C₂H₅, CH(CH₃)₂, COOH, C₆H₅ …)
export function groupLabel(m, A, j, from, depth) {
  A = A || adj(m); depth = depth || 0;
  const el = m.atoms[j].el, rest = A[j].filter(n => n.j !== from);
  const hs = rest.filter(n => isH(m, n.j)).length, hv = rest.filter(n => !isH(m, n.j));
  const H = hs ? 'H' + (hs > 1 ? N2[hs] : '') : '';
  const q = m.atoms[j].q || 0, charge = q > 0 ? '⁺' : q < 0 ? '⁻' : '';
  if (!hv.length) return el === 'H' ? 'H' : el + H + charge;
  if (el === 'C') {
    if (rest.some(n => n.o === 1.5)) {
      const b = branch(A, from, j);
      return b && b.length === 11 ? 'C₆H₅' : 'Ar';
    }
    const dO = hv.find(n => n.o === 2 && m.atoms[n.j].el === 'O');
    if (dO) {
      const o = hv.find(n => n !== dO);
      if (!o) return 'CHO';
      if (m.atoms[o.j].el === 'O') { const r = A[o.j].find(n => n.j !== j); return r && isH(m, r.j) ? 'COOH' : !r ? 'COO⁻' : 'COO' + groupLabel(m, A, r.j, o.j, depth + 1); }
      if (m.atoms[o.j].el === 'C') return 'CO' + groupLabel(m, A, o.j, j, depth + 1);
      return 'CO' + m.atoms[o.j].el;
    }
    if (hv.some(n => n.o === 3)) { const t = hv[0]; return m.atoms[t.j].el === 'N' ? 'CN' : 'C≡C' + (A[t.j].some(n => isH(m, n.j)) ? 'H' : 'R'); }
    if (hv.some(n => n.o === 2)) { const t = hv.find(n => n.o === 2); return hs === 1 && m.atoms[t.j].el === 'C' && A[t.j].filter(n => isH(m, n.j)).length === 2 ? 'CH=CH₂' : 'R'; }
  }
  if (el === 'N' && q === 1 && hv.filter(n => m.atoms[n.j].el === 'O').length === 2) return 'NO₂';
  if (depth >= 3 || !branch(A, from, j)) return el + H + 'R';
  const subs = hv.map(n => groupLabel(m, A, n.j, j, depth + 1));
  if (el === 'C' && subs.length === 1 && subs[0] === 'CH₃') return 'C₂H₅';
  const count = new Map(); for (const s of subs) count.set(s, (count.get(s) || 0) + 1);
  const list = [...count];
  if (list.length === 1 && list[0][1] === 1) return el + H + charge + list[0][0];
  return el + H + charge + list.map(([s, n]) => '(' + s + ')' + (n > 1 ? small(n) : '')).join('');
}
// 치환기의 크기 (큰 것부터 고를 때): 무거운 원자 수, 원자 번호
function weight(m, A, j, from) {
  const b = branch(A, from, j);
  return (b ? b.filter(i => !isH(m, i)).length : 99) * 100 + (isH(m, j) ? 0 : 10) + (m.atoms[j].el === 'C' ? 1 : 2);
}
// Newman 투영도를 그릴 수 있는 결합: 양쪽에 다른 결합이 2개 이상 있는 단일 결합
export function newmanBonds(m, A) {
  A = A || adj(m);
  const out = [];
  m.bonds.forEach((b, k) => { if (b.o === 1 && !isH(m, b.a) && !isH(m, b.b) && A[b.a].length >= 3 && A[b.b].length >= 3) out.push(k); });
  return out;
}
/* 앞 원자 a에서 b 방향으로 본 모양. 각도는 위(0°)에서 시계 방향.
   { a, b, front: [{ j, deg, label }], back, staggered, dihedral(양쪽 가장 큰 치환기의 이면각), conf } */
export function newman(m, k, swap) {
  const A = adj(m), bd = m.bonds[k];
  const a = swap ? bd.b : bd.a, b = swap ? bd.a : bd.b;
  const u = norm(sub(m.atoms[b].p, m.atoms[a].p));
  const subsOf = (c, other) => A[c].filter(n => n.j !== other).map(n => ({ j: n.j, label: groupLabel(m, A, n.j, c), w: weight(m, A, n.j, c) })).sort((x, y) => y.w - x.w);
  const front = subsOf(a, b), back = subsOf(b, a);
  const flat = (j, c) => { const v = sub(m.atoms[j].p, m.atoms[c].p); return sub(v, mul(u, dot(v, u))); };
  let up = flat(front[0].j, a); up = len(up) > 1e-3 ? norm(up) : perp(u);
  const right = cross(u, up);
  const deg = (j, c) => { const v = flat(j, c); return Math.atan2(dot(v, right), dot(v, up)) * DEG; };
  front.forEach(s => { s.deg = deg(s.j, a); }); back.forEach(s => { s.deg = deg(s.j, b); });
  const wrap = d => ((d % 360) + 540) % 360 - 180;
  let minSep = 180;
  for (const f of front) for (const g of back) minSep = Math.min(minSep, Math.abs(wrap(g.deg - f.deg)));
  const big = wrap(back[0].deg - front[0].deg), x = Math.abs(big);
  const staggered = minSep > 30;
  const conf = staggered ? (x > 150 ? 'anti' : x < 90 ? 'gauche' : 'staggered') : (x < 30 ? 'syn' : 'eclipsed');
  return { a, b, front, back, staggered, dihedral: big, conf };
}

/* ---------- 의자형 ---------- */
// 1,3-이축 상호작용의 자유 에너지(A값, kcal/mol, 근삿값). Eliel & Wilen, Stereochemistry of Organic Compounds (1994)의 표 값
export const AVALUE = { 'CH₃': 1.74, 'C₂H₅': 1.79, 'CH(CH₃)₂': 2.21, 'C(CH₃)₃': 4.9, 'C₆H₅': 2.8, F: 0.25, Cl: 0.53, Br: 0.48, I: 0.47, OH: 0.87, 'OCH₃': 0.75, 'NH₂': 1.4, 'NO₂': 1.1, CN: 0.2, COOH: 1.4, 'COOCH₃': 1.3, CHO: 0.7, 'CH=CH₂': 1.6, 'C≡CH': 0.5 };
// 6원 고리의 평균 평면: 중심 c, 법선 n (고리 순서가 위에서 볼 때 시계 반대)
export function ringPlane(m, r) {
  let c = [0, 0, 0]; r.forEach(i => { c = add(c, m.atoms[i].p); }); c = mul(c, 1 / r.length);
  let n = [0, 0, 0];
  r.forEach((i, t) => { n = add(n, cross(sub(m.atoms[i].p, c), sub(m.atoms[r[(t + 1) % r.length]].p, c))); });
  return { c, n: norm(n) };
}
// 의자형 고리의 자리: [{ i, puck(±1), subs: [{ j, label, axial, up }] }]
export function chairSites(m, r) {
  const A = adj(m), { c, n } = ringPlane(m, r);
  return r.map(i => {
    const P = m.atoms[i].p;
    const subs = A[i].filter(x => !r.includes(x.j)).map(x => ({ j: x.j, label: groupLabel(m, A, x.j, i), cos: dot(norm(sub(m.atoms[x.j].p, P)), n) }));
    const top = Math.max(...subs.map(s => s.cos));
    subs.forEach(s => { s.axial = Math.abs(s.cos) > 0.75; s.up = subs.length > 1 ? s.cos === top : s.cos > 0; });
    return { i, puck: Math.sign(dot(sub(P, c), n)) || 1, subs };
  });
}
// 고리 뒤집기(의자 → 다른 의자): 치환기는 위/아래 면을 지키고 축 ↔ 적도가 바뀐다. 겹친 고리면 null
export function ringFlip(m, r) {
  const A = adj(m), out = clone(m), { c, n } = ringPlane(m, r);
  const moves = [];
  for (const i of r) {
    for (const x of A[i]) {
      if (r.includes(x.j)) continue;
      const b = branch(A, i, x.j); if (!b) return null;
      moves.push({ i, j: x.j, atoms: b });
    }
  }
  for (const i of r) { const p = m.atoms[i].p; out.atoms[i].p = sub(p, mul(n, 2 * dot(sub(p, c), n))); }
  const half = 54.75 / DEG;
  for (const i of r) {
    const mine = moves.filter(x => x.i === i); if (!mine.length) continue;
    const t = r.indexOf(i), P = out.atoms[i].p;
    const u1 = norm(sub(out.atoms[r[(t + 1) % r.length]].p, P)), u2 = norm(sub(out.atoms[r[(t + r.length - 1) % r.length]].p, P));
    const back = norm(mul(add(u1, u2), -1)), w = norm(cross(u1, u2));
    const dirs = [add(mul(back, Math.cos(half)), mul(w, Math.sin(half))), add(mul(back, Math.cos(half)), mul(w, -Math.sin(half)))].sort((a, b) => dot(b, n) - dot(a, n));
    const P0 = m.atoms[i].p;
    const byFace = mine.map(x => ({ ...x, d: norm(sub(m.atoms[x.j].p, P0)) })).sort((a, b) => dot(b.d, n) - dot(a.d, n));
    byFace.forEach((x, k) => {
      const want = byFace.length > 1 ? dirs[k] : (dot(x.d, n) > 0 ? dirs[0] : dirs[1]);
      const rot = rotFromTo(x.d, want);
      for (const a of x.atoms) out.atoms[a].p = add(P, rot(sub(m.atoms[a].p, P0)));
    });
  }
  return out;
}
// 축 방향 치환기의 A값 합. 표에 없는 것이 있으면 unknown에
export function axialStrain(sites) {
  let sum = 0; const unknown = [];
  for (const s of sites) for (const x of s.subs) {
    if (!x.axial || x.label === 'H') continue;
    if (AVALUE[x.label] == null) unknown.push(x.label); else sum += AVALUE[x.label];
  }
  return { sum, unknown };
}
// 도감의 당처럼: 두 의자형 중 축 치환기가 덜 붐비는 쪽 (6원 고리 하나일 때)
export function relaxedChair(m) {
  const r = rings(m).find(x => x.length === 6); if (!r) return m;
  const f = ringFlip(m, r); if (!f) return m;
  const bulk = x => chairSites(x, r).reduce((s, a) => s + a.subs.filter(y => y.axial && y.label !== 'H').reduce((t, y) => t + (AVALUE[y.label] == null ? 1.5 : AVALUE[y.label]), 0), 0);
  return bulk(f) < bulk(m) ? f : m;
}
// 298 K에서 ΔG(kcal/mol)만큼 낮은 쪽의 비율
export const population = dG => 1 / (1 + Math.exp(-dG / (0.0019872 * 298.15)));
