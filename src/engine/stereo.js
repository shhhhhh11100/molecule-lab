/* stereo.js — 입체화학: 방향족 결합의 케쿨레 배치, CIP 순위(R/S·E/Z), 입체이성질체 비교와 세기
   · CIP는 원자 번호와 중복 원자(이중 결합·고리 닫힘)를 구(sphere) 순서대로 비교한다(규칙 1a). 동위원소, r/s 같은 의사 비대칭은 다루지 않는다.
   · 입체이성질체 비교는 CIP와 따로, 원자 연결을 맞춰 보며(그래프 동형) 사면체 중심의 배열 부호와 이중 결합의 cis/trans를 견준다.
     그래서 고리의 cis/trans(1,4-이치환)나 메소 화합물도 정확하다. 형태(결합 회전)는 구별하지 않는다. */
import { dihedral } from './vec.js';
import { EL, valence } from './elements.js';
import { PT } from './ptable.js';
import { adj, isH, clone } from './mol.js';
import { rings } from './rings.js';
import { wl } from './canon.js';
import { parity, tetraAtoms, branch } from './chiral.js';

const Z = el => (EL[el] ? EL[el].z : PT[el] ? PT[el].z : 0);

// 방향족(1.5) 결합에 단일·이중을 번갈아 배치한 결합 차수 배열. 안 되면 1.5를 그대로 둔다
export function kekulize(m, A) {
  A = A || adj(m);
  const order = m.bonds.map(b => b.o);
  const need = new Set();
  m.atoms.forEach((a, i) => {
    if (!A[i].some(n => n.o === 1.5)) return;
    const used = A[i].reduce((s, n) => s + (n.o === 1.5 ? 1 : n.o), 0);
    if (valence(a) - used >= 1) need.add(i);
  });
  const chosen = new Set();
  const solve = () => {
    let pick = -1, opts = null;
    for (const i of need) {
      const o = A[i].filter(n => n.o === 1.5 && need.has(n.j));
      if (!opts || o.length < opts.length) { pick = i; opts = o; }
    }
    if (pick < 0) return true;
    for (const n of opts) {
      need.delete(pick); need.delete(n.j); chosen.add(n.k);
      if (solve()) return true;
      need.add(pick); need.add(n.j); chosen.delete(n.k);
    }
    return false;
  };
  if (!solve()) return order;
  return order.map((o, k) => (o === 1.5 ? (chosen.has(k) ? 2 : 1) : o));
}

/* ---------- CIP 순위 ---------- */
// 중심 root의 가지들을 비교하는 함수들. budget을 넘는 큰 분자는 판정하지 않는다
function cip(m, A, order) {
  let budget = 40000;
  const node = (atom, parent, path) => ({ z: Z(m.atoms[atom].el), atom, parent, path, kids: null });
  const dup = atom => ({ z: Z(m.atoms[atom].el), atom: -1, kids: [] });
  function children(x) {
    if (x.kids) return x.kids;
    const out = [];
    for (const n of A[x.atom]) {
      const extra = order[n.k] - 1;
      if (n.j !== x.parent) {
        if (--budget < 0) throw new Error('cip-budget');
        if (x.path.has(n.j)) out.push(dup(n.j));
        else out.push(node(n.j, x.atom, new Set(x.path).add(n.j)));
      }
      for (let t = 0; t < extra; t++) out.push(dup(n.j));
    }
    out.sort((a, b) => cmp(b, a));
    x.kids = out;
    return out;
  }
  const kidsOf = x => (x.atom < 0 ? x.kids : children(x));
  function cmp(a, b) {
    if (a.z !== b.z) return a.z - b.z;
    let la = [a], lb = [b];
    while (la.length) {
      const na = [], nb = [];
      for (let i = 0; i < la.length; i++) {
        const ka = kidsOf(la[i]), kb = kidsOf(lb[i]);
        for (let t = 0; t < Math.max(ka.length, kb.length); t++) {
          const d = (ka[t] ? ka[t].z : 0) - (kb[t] ? kb[t].z : 0);
          if (d) return d;
        }
        na.push(...ka); nb.push(...kb);
      }
      la = na; lb = nb;
    }
    return 0;
  }
  // center에서 뻗는 이웃 nbrs를 높은 순위부터. 같은 순위가 있으면 null
  function rank(center, nbrs) {
    try {
      const br = nbrs.map(j => ({ j, x: node(j, center, new Set([center, j])) }));
      br.sort((a, b) => cmp(b.x, a.x));
      for (let t = 1; t < br.length; t++) if (cmp(br[t - 1].x, br[t].x) === 0) return null;
      return br.map(b => b.j);
    } catch (e) { if (e.message === 'cip-budget') return null; throw e; }
  }
  return { rank };
}
const CENTER_EL = new Set(['C', 'Si', 'N', 'P']);
// 비대칭 중심 후보 (질소는 N⁺만: 중성 아민은 뒤집힌다)
export function centerAtoms(m, A) {
  A = A || adj(m);
  return tetraAtoms(m, A).filter(i => CENTER_EL.has(m.atoms[i].el));
}
// 입체 이성질체를 만들 수 있는 이중 결합 (작은 고리 안은 뺀다)
export function stereoBonds(m, A, rs) {
  A = A || adj(m); rs = rs || rings(m, A);
  const out = [];
  m.bonds.forEach((b, k) => {
    if (b.o !== 2) return;
    const e = [m.atoms[b.a].el, m.atoms[b.b].el];
    if (!e.every(x => x === 'C' || x === 'N')) return;
    if (rs.some(r => r.length < 8 && r.includes(b.a) && r.includes(b.b))) return;
    const sa = A[b.a].filter(n => n.j !== b.b).map(n => n.j), sb = A[b.b].filter(n => n.j !== b.a).map(n => n.j);
    if (!sa.some(j => !isH(m, j)) || !sb.some(j => !isH(m, j))) return;
    if (A[b.a].some(n => n.k !== k && n.o === 2) || A[b.b].some(n => n.k !== k && n.o === 2)) return;   // 누적 이중 결합
    out.push({ k, a: b.a, b: b.b, sa, sb });
  });
  return out;
}
const isCis = (m, x, a, b, y) => Math.abs(dihedral(m.atoms[x].p, m.atoms[a].p, m.atoms[b].p, m.atoms[y].p)) < 90;

// 지금 3D 모양의 R/S와 E/Z: { centers: [{ i, rs: 'R'|'S', order }], bonds: [{ k, a, b, ez: 'E'|'Z', high }] }
export function stereoLabels(m) {
  const A = adj(m), C = cip(m, A, kekulize(m, A)), centers = [], bonds = [];
  for (const i of centerAtoms(m, A)) {
    const order = C.rank(i, A[i].map(n => n.j));
    if (order) centers.push({ i, rs: parity(m, i, order.slice(0, 3)) < 0 ? 'R' : 'S', order });
  }
  for (const d of stereoBonds(m, A)) {
    const high = (atom, subs) => (subs.length === 1 ? subs[0] : (C.rank(atom, subs) || [null])[0]);
    const x = high(d.a, d.sa), y = high(d.b, d.sb);
    if (x != null && y != null) bonds.push({ k: d.k, a: d.a, b: d.b, ez: isCis(m, x, d.a, d.b, y) ? 'Z' : 'E', high: [x, y] });
  }
  return { centers, bonds };
}

/* ---------- 입체 배열 기술과 비교 ---------- */
// 원자 번호 순서를 기준으로 한 배열. 비트 하나를 뒤집으면 다른 입체 배열이 된다
export function describeStereo(m) {
  const A = adj(m), heavy = i => !isH(m, i);
  const centers = new Map(), bonds = [];
  const W = wl(m, A);
  for (const c of centerAtoms(m, A)) {
    // 고리 밖의 같은 치환기가 둘이면 중심이 아니다 (CH₃ 두 개 등)
    const free = A[c].filter(n => branch(A, c, n.j)).map(n => W.label[n.j]);
    if (new Set(free).size < free.length) continue;
    const nb = A[c].map(n => n.j).filter(heavy).sort((x, y) => x - y);
    const h = A[c].map(n => n.j).filter(j => isH(m, j));
    const list = [...nb, ...h];
    centers.set(c, parity(m, c, list.slice(0, 3)) < 0 ? -1 : 1);
  }
  for (const d of stereoBonds(m, A)) {
    const x = d.sa.filter(heavy).sort((p, q) => p - q)[0], y = d.sb.filter(heavy).sort((p, q) => p - q)[0];
    // 한쪽의 두 치환기가 같으면 입체 이성질체가 없다
    if ([d.sa, d.sb].some(s => s.length === 2 && W.label[s[0]] === W.label[s[1]] && s.every(j => !rings(m, A).some(r => r.includes(j))))) continue;
    bonds.push({ a: d.a, b: d.b, x, y, cis: isCis(m, x, d.a, d.b, y) });
  }
  return { centers, bonds };
}
export const mirrorDesc = d => ({ centers: new Map([...d.centers].map(([c, s]) => [c, -s])), bonds: d.bonds });
export function mirrorMol(m) { const c = clone(m); c.atoms.forEach(a => { a.p = [-a.p[0], a.p[1], a.p[2]]; }); return c; }

const permSign = a => { let s = 1; for (let i = 0; i < a.length; i++) for (let j = i + 1; j < a.length; j++) if (a[i] > a[j]) s = -s; return s; };
// 무거운 원자 그래프의 대응 f (m1 → m2)를 찾으며 accept(f)가 참인 것이 있는지. 찾기가 너무 크면 null
function findIso(m1, m2, accept) {
  const u = { atoms: [...m1.atoms, ...m2.atoms], bonds: [...m1.bonds, ...m2.bonds.map(b => ({ a: b.a + m1.atoms.length, b: b.b + m1.atoms.length, o: b.o }))] };
  const W = wl(u), N1 = m1.atoms.length;
  if (N1 !== m2.atoms.length || m1.bonds.length !== m2.bonds.length) return false;
  const l1 = W.label.slice(0, N1), l2 = W.label.slice(N1);
  if (l1.slice().sort().join() !== l2.slice().sort().join()) return false;
  const A1 = adj(m1), A2 = adj(m2), heavy1 = [...Array(N1).keys()].filter(i => !isH(m1, i));
  // 연결된 순서로
  const seq = [], seen = new Set();
  for (const s of heavy1) {
    if (seen.has(s)) continue;
    const q = [s]; seen.add(s);
    while (q.length) { const x = q.shift(); seq.push(x); for (const n of A1[x]) if (!isH(m1, n.j) && !seen.has(n.j)) { seen.add(n.j); q.push(n.j); } }
  }
  const f = new Array(N1).fill(-1), used = new Set();
  let steps = 200000, over = false;
  const rec = t => {
    if (--steps < 0) { over = true; return false; }
    if (t === seq.length) return accept(f, A2);
    const x = seq[t];
    for (let y = 0; y < N1; y++) {
      if (used.has(y) || l2[y] !== l1[x] || isH(m2, y)) continue;
      if (!A1[x].every(n => isH(m1, n.j) || f[n.j] < 0 || A2[y].some(k => k.j === f[n.j] && k.o === n.o))) continue;
      f[x] = y; used.add(y);
      if (rec(t + 1)) return true;
      f[x] = -1; used.delete(y);
    }
    return false;
  };
  return rec(0) || (over ? null : false);
}
// 대응 f(m1 → m2)가 배열 d1을 d2로 옮기는가. nbs: m1 중심마다 무거운 이웃(번호순)
const heavyOrder = (m1, d1) => { const A = adj(m1); return new Map([...d1.centers.keys()].map(c => [c, A[c].map(n => n.j).filter(j => !isH(m1, j)).sort((a, b) => a - b)])); };
function carries(nbs, d1, d2, f) {
  for (const [c, s] of d1.centers) {
    const s2 = d2.centers.get(f[c]);
    if (s2 === undefined) return false;
    const nb = nbs.get(c).map(j => f[j]);
    const order = nb.length === 3 ? [...nb, 1e9] : nb;   // H는 맨 뒤
    if (s * permSign(order) !== s2) return false;
  }
  for (const b of d1.bonds) {
    const t = d2.bonds.find(z => (z.a === f[b.a] && z.b === f[b.b]) || (z.a === f[b.b] && z.b === f[b.a]));
    if (!t) return false;
    const fwd = t.a === f[b.a], x = fwd ? f[b.x] : f[b.y], y = fwd ? f[b.y] : f[b.x];
    let cis = t.cis;
    if (x !== t.x) cis = !cis;
    if (y !== t.y) cis = !cis;
    if (cis !== b.cis) return false;
  }
  return true;
}
// 배열까지 같은 대응이 있는가
function sameConfig(m1, d1, m2, d2) {
  const nbs = heavyOrder(m1, d1);
  return findIso(m1, m2, f => carries(nbs, d1, d2, f));
}
// 두 분자의 관계: 'same' | 'enantiomer' | 'diastereomer' | 'constitutional' | 'different' | null(너무 커서 모름)
export function relation(m1, m2) {
  const hill = m => m.atoms.map(a => a.el).sort().join();
  if (hill(m1) !== hill(m2)) return 'different';
  const iso = findIso(m1, m2, () => true);
  if (iso === null) return null;
  if (!iso) return 'constitutional';
  const d1 = describeStereo(m1), d2 = describeStereo(m2);
  const same = sameConfig(m1, d1, m2, d2);
  if (same) return 'same';
  const mir = sameConfig(m1, mirrorDesc(d1), m2, d2);
  if (mir) return 'enantiomer';
  return same === null || mir === null ? null : 'diastereomer';
}
/* 이 분자의 입체 이성질체 모두 세기.
   { elements, total, chiral(지금 분자가 손대칭성), meso(지금 분자가 메소), pairs(거울상 쌍 수), mesoCount, achiralCount } 너무 크면 null */
export function stereoSummary(m) {
  if (m.atoms.length > 150) return null;
  const d = describeStereo(m), cs = [...d.centers.keys()], n = cs.length + d.bonds.length;
  if (n > 8) return null;
  // 연결이 같게 겹치는 대응(자기 동형)을 한 번만 찾아 배열마다 견준다
  const autos = [];
  if (findIso(m, m, f => { autos.push(f.slice()); return autos.length > 4000; }) !== false) return null;
  const nbs = heavyOrder(m, d);
  const make = bits => ({
    centers: new Map(cs.map((c, i) => [c, bits >> i & 1 ? -d.centers.get(c) : d.centers.get(c)])),
    bonds: d.bonds.map((b, i) => (bits >> (cs.length + i) & 1 ? { ...b, cis: !b.cis } : b)),
  });
  const same = (a, b) => autos.some(f => carries(nbs, a, b, f));
  const list = [];
  for (let bits = 0; bits < 1 << n; bits++) { const x = make(bits); if (!list.some(y => same(x, y))) list.push(x); }
  const achiral = list.filter(x => same(mirrorDesc(x), x));
  const chiral = !same(mirrorDesc(d), d);
  // 중심이 '있어야' 메소: 그 중심 하나를 뒤집으면 다른 화합물이 되는 것
  const real = cs.filter((c, i) => !same(make(1 << i), d));
  const mesoOf = x => real.length >= 2 && achiral.includes(x) && list.some(y => !achiral.includes(y));
  return {
    elements: n, total: list.length, chiral, meso: !chiral && mesoOf(list.find(y => same(y, d))),
    pairs: (list.length - achiral.length) / 2, mesoCount: achiral.filter(mesoOf).length, achiralCount: achiral.length,
  };
}
