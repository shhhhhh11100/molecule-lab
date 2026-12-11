/* io.js — 파일: XYZ, MOL(V2000), Gaussian 입력(.gjf) 읽기·쓰기, 결합 추정 */
import { dist } from './vec.js';
import { EL } from './elements.js';
import { PT } from './ptable.js';
import { engineError } from './errors.js';
import { newMol, clone, addAtom, addBond, bondIndex, adj, isH, freeValence } from './mol.js';
import { rings } from './rings.js';
import { fillH } from './geom.js';
import { clean } from './clean.js';

// 공유 반지름: EL(10원소, v1 값)이 먼저, 그 밖은 주기율표(Cordero 2008)
const rcov = el => (EL[el] ? EL[el].rc : PT[el] ? PT[el].rc : 0.8);
export function perceive(m) {
  const N = m.atoms.length;
  m.bonds = []; m.atoms.forEach(a => { a.q = 0; });
  for (let i = 0; i < N; i++) for (let j = i + 1; j < N; j++) {
    const a = m.atoms[i], b = m.atoms[j];
    if (a.el === 'H' && b.el === 'H') continue;
    const d = dist(a.p, b.p), r = rcov(a.el) + rcov(b.el);
    if (d > 0.4 && d < r * 1.18) addBond(m, i, j, 1);
  }
  let A = adj(m);
  // H가 두 개 이상 붙은 H 정리
  // 나이트로
  m.atoms.forEach((a, i) => {
    if (a.el !== 'N') return;
    const os = A[i].filter(n => m.atoms[n.j].el === 'O' && A[n.j].length === 1);
    if (os.length === 2 && A[i].length === 3) { a.q = 1; m.atoms[os[1].j].q = -1; m.bonds[os[0].k].o = 2; }
  });
  A = adj(m);
  // 방향족 6원 고리 (평면, 결합 1.33–1.45 Å, 원자마다 이웃 3개)
  rings(m, A).forEach(r => {
    if (r.length !== 6 || !r.every(i => m.atoms[i].el === 'C' && A[i].length === 3)) return;
    const ok = r.every((x, t) => { const d = dist(m.atoms[x].p, m.atoms[r[(t + 1) % 6]].p); return d > 1.33 && d < 1.45; });
    if (ok) r.forEach((x, t) => { m.bonds[bondIndex(m, x, r[(t + 1) % 6])].o = 1.5; });
  });
  A = adj(m);
  const free = i => freeValence(m, adj(m), i);
  const cand = m.bonds.map((b, k) => k).filter(k => m.bonds[k].o === 1 && !isH(m, m.bonds[k].a) && !isH(m, m.bonds[k].b))
    .sort((x, y) => dist(m.atoms[m.bonds[x].a].p, m.atoms[m.bonds[x].b].p) - dist(m.atoms[m.bonds[y].a].p, m.atoms[m.bonds[y].b].p));
  for (let pass = 0; pass < 2; pass++) for (const k of cand) {
    const b = m.bonds[k];
    while (b.o < 3 && free(b.a) > 0 && free(b.b) > 0) b.o++;
  }
  return m;
}
export function toXYZ(m, title) {
  return `${m.atoms.length}\n${(title || 'molecule').replace(/\n/g, ' ')}\n` + m.atoms.map(a => `${a.el.padEnd(2)} ${a.p.map(v => v.toFixed(5).padStart(11)).join(' ')}`).join('\n') + '\n';
}
export function fromXYZ(text) {
  const L = text.split(/\r?\n/);
  const n = parseInt(L[0], 10); if (!(n > 0)) throw engineError('XYZ 파일의 첫 줄에 원자 수가 없어요', 'xyzCount');
  const m = newMol();
  for (let i = 0; i < n; i++) {
    const t = (L[2 + i] || '').trim().split(/\s+/); if (t.length < 4) throw engineError(`${i + 3}번째 줄을 읽을 수 없어요`, 'badLine', { line: i + 3 });
    const el = normEl(t[0]); addAtom(m, el, [+t[1], +t[2], +t[3]]);
  }
  return perceive(m);
}
export function normEl(s) {
  s = String(s).replace(/[^A-Za-z]/g, ''); if (!s) throw engineError('원소 기호가 없어요', 'noSymbol');
  const e = s[0].toUpperCase() + (s[1] ? s[1].toLowerCase() : '');
  if (EL[e] || PT[e]) return e; if (EL[e[0]]) return e[0];
  throw engineError(`${e}은(는) 지원하지 않는 원소예요`, 'unsupportedEl', { el: e });
}
export function kekule(m) {
  const k = clone(m), A = adj(k);
  const ar = k.bonds.map((b, i) => i).filter(i => k.bonds[i].o === 1.5);
  if (!ar.length) return k;
  ar.forEach(i => { k.bonds[i].o = 1; });
  const need = new Set(); const A2 = adj(k);
  k.atoms.forEach((a, i) => { if (A[i].some(n => n.o === 1.5) && freeValence(k, A2, i) > 0) need.add(i); });
  const mate = new Map();
  const nbrs = i => A[i].filter(n => n.o === 1.5 && need.has(n.j)).map(n => n.j);
  const tryAug = (u, seen) => { for (const v of nbrs(u)) { if (seen.has(v)) continue; seen.add(v); if (!mate.has(v) || tryAug(mate.get(v), seen)) { mate.set(v, u); mate.set(u, v); return true; } } return false; };
  for (const u of need) if (!mate.has(u)) tryAug(u, new Set([u]));
  for (const [u, v] of mate) if (u < v) k.bonds[bondIndex(k, u, v)].o = 2;
  return k;
}
export function toMOL(m, title) {
  const k = kekule(m), f = (v, w) => String(v).padStart(w);
  const L = [(title || 'molecule').replace(/\n/g, ' '), '  MolLab 3D', '', f(k.atoms.length, 3) + f(k.bonds.length, 3) + '  0  0  0  0  0  0  0  0999 V2000'];
  k.atoms.forEach(a => L.push(a.p.map(v => f(v.toFixed(4), 10)).join('') + ' ' + a.el.padEnd(3) + ' 0  0  0  0  0  0  0  0  0  0  0  0'));
  k.bonds.forEach(b => L.push(f(b.a + 1, 3) + f(b.b + 1, 3) + f(b.o, 3) + '  0  0  0  0'));
  const ch = k.atoms.map((a, i) => [i, a.q]).filter(x => x[1]);
  for (let s = 0; s < ch.length; s += 8) { const part = ch.slice(s, s + 8); L.push('M  CHG' + f(part.length, 3) + part.map(([i, q]) => f(i + 1, 4) + f(q, 4)).join('')); }
  L.push('M  END');
  return L.join('\n') + '\n';
}
export function fromMOL(text) {
  const L = text.split(/\r?\n/);
  const c = L[3] || ''; const na = parseInt(c.slice(0, 3), 10), nb = parseInt(c.slice(3, 6), 10);
  if (!(na > 0) || /V3000/.test(c)) throw engineError('MOL(V2000) 형식이 아니에요', 'notMol');
  const m = newMol();
  for (let i = 0; i < na; i++) { const s = L[4 + i]; addAtom(m, normEl(s.slice(31, 34).trim()), [+s.slice(0, 10), +s.slice(10, 20), +s.slice(20, 30)]); }
  for (let i = 0; i < nb; i++) { const s = L[4 + na + i]; const t = +s.slice(6, 9); addBond(m, +s.slice(0, 3) - 1, +s.slice(3, 6) - 1, t === 4 ? 1.5 : t >= 1 && t <= 3 ? t : 1); }
  for (const s of L.slice(4 + na + nb)) {
    if (s.startsWith('M  CHG')) { const n = +s.slice(6, 9); for (let t = 0; t < n; t++) m.atoms[+s.slice(10 + 8 * t, 13 + 8 * t) - 1].q = +s.slice(14 + 8 * t, 17 + 8 * t); }
    if (s.startsWith('M  END')) break;
  }
  aromatize(m);
  const noH = !m.atoms.some(a => a.el === 'H');
  if (noH) { const n0 = m.atoms.length; for (let i = 0; i < n0; i++) fillH(m, i); clean(m); }
  if (m.atoms.every(a => Math.abs(a.p[2]) < 1e-4) && m.atoms.length > 3) { m.atoms.forEach((a, i) => { a.p[2] = 0.01 * Math.sin(i * 7.3); }); clean(m); }
  return m;
}
// 케쿨레 구조(1·2 번갈아)인 6원 탄소 고리 → 방향족(1.5)
export function aromatize(m) {
  const A = adj(m), rs = rings(m, A).filter(r => r.length === 6 && r.every(i => m.atoms[i].el === 'C')), inR = new Set(rs.flat());
  const mark = rs.filter(r => r.every(i => A[i].some(n => (n.o === 2 || n.o === 1.5) && inR.has(n.j))));
  mark.forEach(r => r.forEach((x, t) => { m.bonds[bondIndex(m, x, r[(t + 1) % 6])].o = 1.5; }));
  return m;
}
export function electrons(m) { return m.atoms.reduce((s, a) => s + (EL[a.el] ? EL[a.el].z : PT[a.el] ? PT[a.el].z : 0), 0) - m.atoms.reduce((s, a) => s + (a.q || 0), 0); }
export function toGJF(m, o) {
  o = o || {};
  const q = o.charge != null ? o.charge : m.atoms.reduce((s, a) => s + (a.q || 0), 0);
  const mult = o.mult || (electrons(m) % 2 ? 2 : 1);
  const head = [];
  if (o.chk) head.push(`%chk=${o.chk}`);
  if (o.mem) head.push(`%mem=${o.mem}`);
  if (o.nproc) head.push(`%nprocshared=${o.nproc}`);
  const route = (o.route || '# opt freq b3lyp/6-31g(d)').trim();
  return [...head, route.startsWith('#') ? route : '# ' + route, '', (o.title || 'molecule').replace(/\n/g, ' ') || 'molecule', '', `${q} ${mult}`,
    ...m.atoms.map(a => ` ${a.el.padEnd(2)} ${a.p.map(v => v.toFixed(6).padStart(13)).join(' ')}`), '', ''].join('\n');
}
export function fromGJF(text) {
  const L = text.split(/\r?\n/);
  let i = L.findIndex(s => /^\s*#/.test(s)); if (i < 0) throw engineError('# 로 시작하는 계산 줄(route)이 없어요', 'noRoute');
  while (i < L.length && L[i].trim()) i++;          // route 끝
  i++; while (i < L.length && L[i].trim()) i++;      // 제목
  i++;
  const cm = (L[i] || '').trim().split(/[\s,]+/).map(Number); i++;
  const m = newMol();
  while (i < L.length && L[i].trim()) {
    const t = L[i].trim().split(/[\s,]+/);
    const nums = t.slice(1).map(Number).filter(x => !isNaN(x));
    if (nums.length < 3) throw engineError('Z-행렬 형식은 아직 읽을 수 없어요. 직교 좌표로 저장해 주세요', 'zmatrix');
    addAtom(m, normEl(t[0].split(/[-(]/)[0]), nums.slice(-3)); i++;
  }
  if (!m.atoms.length) throw engineError('원자 좌표가 없어요', 'noCoords');
  perceive(m);
  const qTot = cm[0] || 0, qNow = m.atoms.reduce((s, a) => s + (a.q || 0), 0);
  void qTot; void qNow;
  return m;
}
