/* edit.js — 조립 연산: 수소 바꾸기, 원소 바꾸기, 결합 차수, 조각 붙이기, 지우기, 결합 회전, 의자형↔보트형 */
import { add, sub, mul, dot, cross, norm, dist, DEG, rotAxis, rotFromTo, dihedral } from './vec.js';
import { valence, bondLen } from './elements.js';
import { clone, addBond, bondIndex, adj, usedValence, isH, hCount, heavyNbrs, removeAtoms, hSet } from './mol.js';
import { rings } from './rings.js';
import { fillH, sideOf } from './geom.js';
import { fromSmiles } from './embed.js';
import { ringShape } from './canon.js';

// msg: 한국어 문장. code·params: 화면이 언어에 맞는 문장을 고르는 열쇠 (i18n 표의 'eng.' + code)
export const fail = (msg, code, params) => ({ ok: false, msg, code, params });
export function replaceH(m, hIdx, el) {
  const A = adj(m);
  if (!isH(m, hIdx) || A[hIdx].length !== 1) return fail('수소 원자를 눌러 주세요', 'needH');
  const p = A[hIdx][0].j, P = m.atoms[p].p, a = m.atoms[hIdx];
  const u = norm(sub(a.p, P));
  a.el = el; a.q = 0; a.p = add(P, mul(u, bondLen(m.atoms[p], a, 1)));
  fillH(m, hIdx);
  return { ok: true, focus: hIdx };
}
export function changeElement(m, i, el) {
  const A = adj(m), a = m.atoms[i];
  if (a.el === el) return fail(`이미 ${el}이에요`, 'sameElement', { el });
  if (a.el === 'H') return replaceH(m, i, el);
  const usedHeavy = usedValence(m, A, i) - hCount(m, A, i);
  const nv = valence({ el, q: 0 });
  if (usedHeavy > nv) return fail(`${el}은(는) 결합을 ${nv}개까지만 만들 수 있어요. 지금 결합이 ${usedHeavy}개라 바꿀 수 없어요`, 'valenceLimit', { el, nv, used: usedHeavy });
  const map = removeAtoms(m, hSet(m, A, [i]));
  const ni = map[i]; m.atoms[ni].el = el; m.atoms[ni].q = 0;
  fillH(m, ni);
  return { ok: true, focus: ni };
}
export function setBondOrder(m, k, o) {
  const A = adj(m), b = m.bonds[k]; if (!b) return fail('결합을 찾을 수 없어요', 'noBond');
  if (b.o === 1.5) return fail('방향족 고리의 결합은 π 전자가 고리 전체에 퍼져 있어 하나만 바꿀 수 없어요', 'aromaticOrder');
  if (isH(m, b.a) || isH(m, b.b)) return fail('수소는 결합을 하나만 만들어요', 'hSingle');
  for (const i of [b.a, b.b]) {
    const usedHeavy = usedValence(m, A, i) - hCount(m, A, i) - b.o + o, v = valence(m.atoms[i]);
    if (usedHeavy > v) return fail(`${m.atoms[i].el}의 결합이 ${v}개를 넘어요 (원자가 초과)`, 'overValence', { el: m.atoms[i].el, v });
  }
  const ring = rings(m, A).find(r => r.includes(b.a) && r.includes(b.b));
  if (ring && o === 3 && ring.length < 8) return fail('작은 고리 안에는 삼중 결합(180°)이 들어갈 수 없어요', 'smallRingTriple');
  const map = removeAtoms(m, hSet(m, A, [b.a, b.b]));
  const a2 = map[b.a], b2 = map[b.b];
  m.bonds[bondIndex(m, a2, b2)].o = o;
  fillH(m, a2); fillH(m, b2);
  return { ok: true, focus: a2 };
}
export function deleteAtom(m, i) {
  const A = adj(m);
  if (isH(m, i)) return fail('수소는 지울 수 없어요. 원자가를 채우려고 다시 붙어요. 다른 원자로 바꿔 보세요', 'eraseH');
  const nb = heavyNbrs(m, A, i).map(n => n.j);
  const del = hSet(m, A, [i]); del.add(i);
  const map = removeAtoms(m, del);
  nb.forEach(j => fillH(m, map[j]));
  return { ok: true };
}
export function deleteBond(m, k) {
  const b = m.bonds[k]; if (!b) return fail('결합을 찾을 수 없어요', 'noBond');
  if (isH(m, b.a) || isH(m, b.b)) return fail('C–H 결합은 지울 수 없어요', 'eraseCH');
  if (b.o === 1.5) return fail('방향족 고리의 결합은 지울 수 없어요', 'eraseAromatic');
  m.bonds.splice(k, 1);
  fillH(m, b.a); fillH(m, b.b);
  return { ok: true };
}
// 조각: SMILES의 첫 원자가 붙는 자리. 그 원자의 수소 하나가 떨어져 나간다.
export function makeFrag(smi, opt) {
  const m = fromSmiles(smi, opt), A = adj(m);
  const h = A[0].find(n => isH(m, n.j));
  return { m, at: 0, h: h ? h.j : -1 };
}
export function attach(m, hIdx, frag) {
  const A = adj(m);
  if (!isH(m, hIdx) || A[hIdx].length !== 1) return fail('수소 원자를 눌러 붙일 자리를 고르세요', 'attachNeedH');
  if (frag.h < 0) return fail('이 조각은 붙일 수 없어요', 'badFrag');
  const p = A[hIdx][0].j, P = m.atoms[p].p, u = norm(sub(m.atoms[hIdx].p, P));
  const F = clone(frag.m), fa = F.atoms[frag.at].p, v = norm(sub(F.atoms[frag.h].p, fa));
  const rot = rotFromTo(v, mul(u, -1)), target = add(P, mul(u, bondLen(m.atoms[p], F.atoms[frag.at], 1)));
  const others = m.atoms.map((a, i) => i).filter(i => i !== hIdx);
  let best = null, bs = -1;
  for (let t = 0; t < 12; t++) {
    const pts = F.atoms.map(a => add(target, rotAxis(rot(sub(a.p, fa)), u, t * Math.PI / 6)));
    let mn = 1e9; pts.forEach((q, k) => { if (k === frag.h) return; for (const i of others) mn = Math.min(mn, dist(q, m.atoms[i].p)); });
    if (mn > bs) { bs = mn; best = pts; }
  }
  F.atoms.forEach((a, k) => { a.p = best[k]; });
  const base = m.atoms.length;
  F.atoms.forEach(a => m.atoms.push(a));
  F.bonds.forEach(b => m.bonds.push({ a: b.a + base, b: b.b + base, o: b.o }));
  addBond(m, p, frag.at + base, 1);
  const map = removeAtoms(m, new Set([hIdx, frag.h + base]));
  return { ok: true, focus: map[frag.at + base] };
}
export function merge(m, part) {
  const F = clone(part);
  if (m.atoms.length) {
    let mx = -1e9; m.atoms.forEach(a => { mx = Math.max(mx, a.p[0]); });
    let mn = 1e9, cy = 0, cz = 0; F.atoms.forEach(a => { mn = Math.min(mn, a.p[0]); cy += a.p[1]; cz += a.p[2]; });
    const sh = [mx - mn + 2.6, -cy / F.atoms.length, -cz / F.atoms.length];
    F.atoms.forEach(a => { a.p = add(a.p, sh); });
  }
  const base = m.atoms.length;
  F.atoms.forEach(a => m.atoms.push(a));
  F.bonds.forEach(b => m.bonds.push({ a: b.a + base, b: b.b + base, o: b.o }));
  return { ok: true, focus: base };
}
export function rotRefs(m, A, k) {
  const b = m.bonds[k];
  const pick = (i, not) => { const l = A[i].filter(n => n.j !== not); l.sort((x, y) => isH(m, x.j) - isH(m, y.j)); return l.length ? l[0].j : -1; };
  return { a: b.a, b: b.b, x: pick(b.a, b.b), y: pick(b.b, b.a) };
}
export function bondTorsion(m, k) {
  const A = adj(m), r = rotRefs(m, A, k);
  if (r.x < 0 || r.y < 0) return null;
  return { ...r, deg: dihedral(m.atoms[r.x].p, m.atoms[r.a].p, m.atoms[r.b].p, m.atoms[r.y].p) };
}
export function canRotate(m, k) {
  const A = adj(m), b = m.bonds[k]; if (!b) return fail('결합을 고르세요', 'pickBond');
  if (b.o === 1.5) return fail('방향족 고리 안의 결합은 돌릴 수 없어요', 'rotAromatic');
  if (b.o === 2) return fail('이중 결합은 π 결합 때문에 돌릴 수 없어요. 돌리려면 π 결합이 끊어져야 해요', 'rotDouble');
  if (b.o === 3) return fail('삼중 결합은 직선이라 돌려도 모양이 그대로예요(π 결합 2개)', 'rotTriple');
  if (sideOf(m, A, b.b, b.a).has(b.a)) return fail('고리 안의 결합은 고리가 막고 있어 자유롭게 돌 수 없어요', 'rotRing');
  const r = rotRefs(m, A, k); if (r.x < 0 || r.y < 0) return fail('끝 원자라 돌려도 달라지는 게 없어요', 'rotTerminal');
  return { ok: true };
}
export function rotateBond(m, k, delta) {
  const A = adj(m), b = m.bonds[k], side = sideOf(m, A, b.b, b.a);
  if (side.has(b.a)) return false;
  const O = m.atoms[b.b].p, ax = norm(sub(O, m.atoms[b.a].p)), r = delta / DEG;
  side.forEach(i => { if (i !== b.b) m.atoms[i].p = add(O, rotAxis(sub(m.atoms[i].p, O), ax, r)); });
  return true;
}
// rotateBond(+δ)는 이면각 x–a–b–y를 −δ만큼 바꾼다
export function setTorsion(m, k, deg) { const t = bondTorsion(m, k); if (!t) return false; return rotateBond(m, k, t.deg - deg); }
export function flipDouble(m, k) {
  const b = m.bonds[k]; if (!b || b.o !== 2) return fail('이중 결합을 고르세요', 'pickDouble');
  const A = adj(m);
  if (sideOf(m, A, b.b, b.a).has(b.a)) return fail('고리 안의 이중 결합은 뒤집을 수 없어요', 'flipRing');
  const side = sideOf(m, A, b.b, b.a), O = m.atoms[b.b].p, ax = norm(sub(O, m.atoms[b.a].p));
  side.forEach(i => { if (i !== b.b) m.atoms[i].p = add(O, rotAxis(sub(m.atoms[i].p, O), ax, Math.PI)); });
  return { ok: true };
}
// 사이클로헥세인 의자형 ↔ 보트형: 고리 원자 하나를 반대편으로 뒤집기
export function flipRingAtom(m, r, idx) {
  const A = adj(m); if (r.length !== 6) return false;
  const i = r[idx], p1 = m.atoms[r[(idx + 1) % 6]].p, p2 = m.atoms[r[(idx + 2) % 6]].p, p4 = m.atoms[r[(idx + 4) % 6]].p;
  const nn = norm(cross(sub(p2, p1), sub(p4, p1)));
  const ring = new Set(r), moving = new Set([i]), st = [i];
  while (st.length) { const u = st.pop(); for (const x of A[u]) if (!ring.has(x.j) && !moving.has(x.j)) { moving.add(x.j); st.push(x.j); } }
  moving.forEach(j => { const p = m.atoms[j].p; m.atoms[j].p = sub(p, mul(nn, 2 * dot(sub(p, p1), nn))); });
  return true;
}
// 의자형 ↔ 보트형 바꾸기: 고리 원자 하나를 뒤집어 원하는 모양이 되는 것을 고른다
export function toggleChair(m, r) {
  const sh = ringShape(m, r); if (!sh) return fail('6원 고리가 아니에요', 'notSix');
  const want = sh.key === 'chair' ? 'boat' : 'chair';
  for (let t = 0; t < 6; t++) { const c = clone(m); flipRingAtom(c, r, t); const s2 = ringShape(c, r); if (s2 && s2.key === want) { m.atoms = c.atoms; return { ok: true, shape: want }; } }
  return fail('이 고리는 뒤집어 바꿀 수 없어요', 'noChairFlip');
}
