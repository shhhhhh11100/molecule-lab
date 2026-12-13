/* layout2d.js — 2D 구조식: 3D 분자 → 2D 배치(depict), 2D 그림 → 3D 분자(from2D)
   2D 그림: { atoms: [{ el, x, y, q, h(숨긴 H 수), src(원래 원자 번호) }], bonds: [{ a, b, o(1·2·3), w(1 쐐기, −1 점선; a가 뾰족한 끝) }] }
   결합 길이 1, y는 위쪽이 +. H는 그리지 않고 h로 센다. */
import { dihedral, cross, dot } from './vec.js';
import { EL, valence } from './elements.js';
import { engineError } from './errors.js';
import { newMol, addAtom, addBond, adj, isH, freeValence } from './mol.js';
import { rings } from './rings.js';
import { ringSystems, embed } from './embed.js';
import { kekulize, describeStereo } from './stereo.js';
import { parity, branch } from './chiral.js';

const TAU = 2 * Math.PI;
const d2 = (p, q) => Math.hypot(p.x - q.x, p.y - q.y);
const polar = (p, a, r) => ({ x: p.x + Math.cos(a) * (r || 1), y: p.y + Math.sin(a) * (r || 1) });
const angleOf = (p, q) => Math.atan2(q.y - p.y, q.x - p.x);
// 점 p를 직선 ab에 대해 뒤집기
function mirrorAcross(p, a, b) {
  const dx = b.x - a.x, dy = b.y - a.y, t = ((p.x - a.x) * dx + (p.y - a.y) * dy) / (dx * dx + dy * dy || 1);
  return { x: 2 * (a.x + t * dx) - p.x, y: 2 * (a.y + t * dy) - p.y };
}

// 고리 모임 하나를 정다각형으로 (붙은 고리는 결합을 공유해 바깥쪽에)
function ringLayout(sys) {
  const pos = new Map(), list = sys.rings.slice(), first = list.shift(), n = first.length;
  const R = 1 / (2 * Math.sin(Math.PI / n));
  first.forEach((a, k) => pos.set(a, polar({ x: 0, y: 0 }, Math.PI / 2 + (TAU * k) / n, R)));
  let guard = 0;
  while (list.length && guard++ < 60) {
    const idx = list.findIndex(r => r.some((x, t) => pos.has(x) && pos.has(r[(t + 1) % r.length])));
    if (idx < 0) break;
    const r = list.splice(idx, 1)[0], k = r.length;
    const t0 = r.findIndex((x, t) => pos.has(x) && pos.has(r[(t + 1) % k]));
    const u = pos.get(r[t0]), v = pos.get(r[(t0 + 1) % k]), mid = { x: (u.x + v.x) / 2, y: (u.y + v.y) / 2 };
    const L = d2(u, v), rad = L / (2 * Math.sin(Math.PI / k)), ap = L / 2 / Math.tan(Math.PI / k);
    let nx = -(v.y - u.y) / L, ny = (v.x - u.x) / L;
    let cx = 0, cy = 0; for (const p of pos.values()) { cx += p.x; cy += p.y; } cx /= pos.size; cy /= pos.size;
    if ((mid.x - cx) * nx + (mid.y - cy) * ny < 0) { nx = -nx; ny = -ny; }
    const C = { x: mid.x + nx * ap, y: mid.y + ny * ap };
    let step = angleOf(C, v) - angleOf(C, u); while (step > Math.PI) step -= TAU; while (step < -Math.PI) step += TAU;
    for (let s = 1; s < k - 1; s++) { const x = r[(t0 + 1 + s) % k]; if (!pos.has(x)) pos.set(x, polar(C, angleOf(C, v) + s * step, rad)); }
  }
  sys.atoms.forEach((a, i) => { if (!pos.has(a)) pos.set(a, polar({ x: 0, y: 0 }, i, 1.5)); });
  return pos;
}

// 무거운 원자 그래프를 평면에. nb(i) = 이웃 [{ j, o }]
function place(N, nb, sysList) {
  const P = new Array(N).fill(null), sysOf = new Array(N).fill(-1), turn = new Array(N).fill(1);
  sysList.forEach((s, k) => s.atoms.forEach(a => { sysOf[a] = k; }));
  const subtree = (j, from) => { const seen = new Set([from, j]), st = [j]; let c = 0; while (st.length) { const u = st.pop(); c++; for (const n of nb(u)) if (!seen.has(n.j)) { seen.add(n.j); st.push(n.j); } } return c; };
  const clash = p => { let mn = 9; for (const q of P) if (q) mn = Math.min(mn, d2(p, q)); return mn; };
  const putSystem = (k, entry, at, dir) => {
    const pos = ringLayout(sysList[k]);
    if (entry == null) { for (const [a, p] of pos) P[a] = { x: p.x + at.x, y: p.y + at.y }; return sysList[k].atoms; }
    let cx = 0, cy = 0; for (const p of pos.values()) { cx += p.x; cy += p.y; } cx /= pos.size; cy /= pos.size;
    const e = pos.get(entry), rot = dir - Math.atan2(cy - e.y, cx - e.x), c = Math.cos(rot), s = Math.sin(rot);
    for (const [a, p] of pos) { const x = p.x - e.x, y = p.y - e.y; P[a] = { x: at.x + c * x - s * y, y: at.y + s * x + c * y }; }
    return sysList[k].atoms;
  };
  let right = 0;
  for (let s0 = 0; s0 < N; s0++) {
    if (P[s0]) continue;
    // 가장 긴 사슬의 끝에서 시작하면 지그재그가 곧게 나온다
    const comp = [s0], seen = new Set([s0]);
    for (let t = 0; t < comp.length; t++) for (const n of nb(comp[t])) if (!seen.has(n.j)) { seen.add(n.j); comp.push(n.j); }
    const far = from => { const d = new Map([[from, 0]]), q = [from]; for (let t = 0; t < q.length; t++) for (const n of nb(q[t])) if (!d.has(n.j)) { d.set(n.j, d.get(q[t]) + 1); q.push(n.j); } return { end: q[q.length - 1], d }; };
    let start = comp.find(i => sysOf[i] >= 0);
    if (start === undefined) start = far(s0).end;
    const queue = [];
    if (sysOf[start] >= 0) queue.push(...putSystem(sysOf[start], null, { x: right, y: 0 }));
    else { P[start] = { x: right, y: 0 }; queue.push(start); }
    while (queue.length) {
      const i = queue.shift();
      const todo = nb(i).filter(n => !P[n.j]).sort((a, b) => subtree(b.j, i) - subtree(a.j, i));
      if (!todo.length) continue;
      const done = nb(i).filter(n => P[n.j]).map(n => angleOf(P[i], P[n.j]));
      const linear = nb(i).some(n => n.o === 3) || nb(i).filter(n => n.o === 2).length >= 2;
      let slots;
      if (!done.length) slots = todo.map((_, t) => -Math.PI / 6 + (TAU * t) / Math.max(3, todo.length));
      else if (done.length === 1) {
        const a = done[0];
        if (linear) slots = [a + Math.PI];
        else if (todo.length === 1) slots = [a + turn[i] * (TAU / 3)];
        else slots = todo.map((_, t) => a + (TAU * (t + 1)) / (todo.length + 1));
      } else {
        // 남은 가장 넓은 틈을 나눠 쓴다
        const s = done.map(a => ((a % TAU) + TAU) % TAU).sort((x, y) => x - y);
        let gap = 0, from = 0; s.forEach((a, t) => { const g = ((s[(t + 1) % s.length] - a) + TAU) % TAU; if (g > gap) { gap = g; from = a; } });
        slots = todo.map((_, t) => from + (gap * (t + 1)) / (todo.length + 1));
      }
      todo.forEach((n, t) => {
        if (P[n.j]) return;
        let a = slots[t], p = polar(P[i], a);
        if (clash(p) < 0.7) {
          for (const off of [TAU / 6, -TAU / 6, TAU / 3, -TAU / 3, TAU / 12, -TAU / 12, TAU / 2]) { const q = polar(P[i], a + off); if (clash(q) > clash(p)) p = q; if (clash(p) >= 0.7) break; }
          a = angleOf(P[i], p);
        }
        // 다음 원자는 반대쪽으로 꺾어 지그재그
        turn[n.j] = done.length === 1 ? -turn[i] : (Math.sin(a) >= 0 ? -1 : 1);
        if (sysOf[n.j] >= 0) queue.push(...putSystem(sysOf[n.j], n.j, p, a));
        else { P[n.j] = p; queue.push(n.j); }
      });
    }
    right = Math.max(...P.filter(Boolean).map(p => p.x)) + 2;
  }
  return P;
}

// 그림에서의 사면체 배열 부호. nbs: 이웃 번호(그림), 'H'는 숨긴 수소. z: 이웃 → +1(앞)·−1(뒤)
function parity2d(d, c, nbs, z) {
  const C = d.atoms[c];
  const v = nbs.map(j => { if (j === 'H') return null; const p = d.atoms[j], x = p.x - C.x, y = p.y - C.y, zz = z.get(j) || 0, l = Math.hypot(x, y, zz) || 1; return [x / l, y / l, zz / l]; });
  const h = v.indexOf(null);
  if (h >= 0) v[h] = [0, 1, 2].map(k => -v.reduce((s, u) => s + (u ? u[k] : 0), 0));
  return Math.sign(Math.round(dot(v[0], cross(v[1], v[2])) * 1e6));
}

// 3D 분자 → 2D 그림
export function depict(m) {
  const A = adj(m), order = kekulize(m, A);
  // 그리지 않는 H: 무거운 원자에 붙은 H (H₂처럼 H뿐이면 그린다)
  const hide = m.atoms.map((a, i) => a.el === 'H' && A[i].length === 1 && !isH(m, A[i][0].j));
  const src = m.atoms.map((_, i) => i).filter(i => !hide[i]), at = new Map(src.map((i, k) => [i, k]));
  const nb = k => A[src[k]].filter(n => at.has(n.j)).map(n => ({ j: at.get(n.j), o: order[n.k] }));
  const sys = ringSystems(rings(m, A)).map(s => ({ rings: s.rings.map(r => r.map(i => at.get(i))), atoms: s.atoms.map(i => at.get(i)) }));
  const P = place(src.length, nb, sys);
  const d = {
    atoms: src.map((i, k) => ({ el: m.atoms[i].el, x: P[k].x, y: P[k].y, q: m.atoms[i].q || 0, h: A[i].filter(n => hide[n.j]).length, src: i })),
    bonds: [],
  };
  m.bonds.forEach((b, k) => { if (at.has(b.a) && at.has(b.b)) d.bonds.push({ a: at.get(b.a), b: at.get(b.b), o: order[k], w: 0, src: k, ...(b.o === 1.5 ? { ar: order[k] } : {}) }); });
  const st = describeStereo(m);
  // 이중 결합의 cis/trans를 3D와 맞춘다
  for (const s of st.bonds) {
    const a = at.get(s.a), b = at.get(s.b), x = d.atoms[at.get(s.x)], y = d.atoms[at.get(s.y)];
    const is2d = Math.abs(dihedral([x.x, x.y, 0], [d.atoms[a].x, d.atoms[a].y, 0], [d.atoms[b].x, d.atoms[b].y, 0], [y.x, y.y, 0])) < 90;
    if (is2d === s.cis) continue;
    const side = branch(A, s.a, s.b); if (!side) continue;
    const pa = { ...d.atoms[a] }, pb = { ...d.atoms[b] };
    for (const i of side) if (i !== s.b && at.has(i)) Object.assign(d.atoms[at.get(i)], mirrorAcross(d.atoms[at.get(i)], pa, pb));
  }
  // 비대칭 중심에 쐐기·점선
  const wedged = new Set();
  for (const c of st.centers.keys()) {
    const heavy = A[c].map(n => n.j).filter(j => !isH(m, j)).sort((x, y) => x - y);
    const list = [...heavy, ...A[c].map(n => n.j).filter(j => isH(m, j))];
    const want = Math.sign(parity(m, c, list.slice(0, 3)));
    const k = at.get(c), nbs = list.map(j => (at.has(j) ? at.get(j) : 'H'));
    const free = heavy.filter(j => !wedged.has([c, j].sort().join()));
    const pick = free.find(j => branch(A, c, j) && !st.centers.has(j)) ?? free.find(j => !st.centers.has(j)) ?? free[0];
    if (pick == null || !want) continue;
    const j = at.get(pick), bd = d.bonds.find(b => (b.a === k && b.b === j) || (b.a === j && b.b === k));
    if (bd.a !== k) { bd.b = bd.a; bd.a = k; }
    bd.w = parity2d(d, k, nbs, new Map([[j, 1]])) === want ? 1 : -1;
    wedged.add([c, pick].sort().join());
  }
  return d;
}

// 2D 그림 → 3D 분자. 원자가를 넘으면 오류
export function from2D(d) {
  if (!d.atoms.length) throw engineError('그린 원자가 없어요', 'drawEmpty');
  const m = newMol();
  d.atoms.forEach(a => addAtom(m, a.el, null, a.q || 0));
  d.bonds.forEach(b => addBond(m, b.a, b.b, b.o));
  let A = adj(m);
  d.atoms.forEach((a, i) => {
    if (!EL[a.el]) throw engineError(`${a.el}은(는) 지원하지 않는 원소예요`, 'unsupportedEl', { el: a.el });
    const used = A[i].reduce((s, n) => s + n.o, 0);
    if (used > valence(a)) throw engineError(`${a.el}의 결합이 ${valence(a)}개를 넘어요 (원자가 초과)`, 'overValence', { el: a.el, v: valence(a) });
  });
  const need = d.atoms.map((a, i) => (a.el === 'H' ? 0 : Math.max(0, freeValence(m, A, i))));
  need.forEach((n, i) => { for (let t = 0; t < n; t++) addBond(m, i, addAtom(m, 'H'), 1); });
  A = adj(m);
  // 벤젠 고리(번갈아 그린 것)는 방향족 결합으로
  const rs = rings(m, A), six = rs.filter(r => r.length === 6 && r.every(i => m.atoms[i].el === 'C' || m.atoms[i].el === 'N'));
  const inSix = (a, b) => six.some(r => r.includes(a) && r.includes(b));
  const arom = six.filter(r => r.every(i => A[i].some(n => n.o === 2 && inSix(i, n.j))));
  const flat = new Set();
  const ringBonds = r => r.map((x, t) => m.bonds.findIndex(b => (b.a === x && b.b === r[(t + 1) % r.length]) || (b.b === x && b.a === r[(t + 1) % r.length])));
  for (const r of arom) ringBonds(r).forEach(k => flat.add(k));
  // 3D에서 온 방향족 고리(5원 고리 포함): 차수를 고치지 않았으면 다시 방향족으로
  for (const r of rs) { const ks = ringBonds(r); if (ks.every(k => d.bonds[k] && d.bonds[k].ar === d.bonds[k].o)) ks.forEach(k => flat.add(k)); }
  // 시스·트랜스와 손대칭은 1.5로 바꾸기 전에 그림에서 읽는다
  const stereo = [];
  d.bonds.forEach((b, k) => {
    if (b.o !== 2 || flat.has(k) || rs.some(r => r.length < 8 && r.includes(b.a) && r.includes(b.b))) return;
    const ref = (i, not) => A[i].map(n => n.j).find(j => j !== not && j < d.atoms.length);
    const x = ref(b.a, b.b), y = ref(b.b, b.a); if (x == null || y == null) return;
    const p = i => [d.atoms[i].x, d.atoms[i].y, 0];
    stereo.push({ a: b.a, b: b.b, x, y, trans: Math.abs(dihedral(p(x), p(b.a), p(b.b), p(y))) > 90 });
  });
  const chiral = [];
  d.atoms.forEach((a, c) => {
    const z = new Map();
    d.bonds.forEach(b => { if (b.w && b.a === c) z.set(b.b, b.w); });
    if (!z.size || A[c].length !== 4) return;
    const heavy = A[c].map(n => n.j).filter(j => j < d.atoms.length), hs = A[c].map(n => n.j).filter(j => j >= d.atoms.length);
    if (hs.length > 1) return;
    const s = parity2d(d, c, [...heavy, ...hs.map(() => 'H')], z);
    if (s) chiral.push({ c, nb: [...heavy, ...hs].slice(0, 3), s });
  });
  flat.forEach(k => { m.bonds[k].o = 1.5; });
  return embed(m, { stereo, chiral });
}
