/* embed.js — 3D 좌표 만들기 (고리 틀 + 혼성에 맞춘 방향), 시스·트랜스 맞추기 */
import { add, sub, mul, dot, cross, len, norm, dist, DEG, perp, rotAxis, rotFromTo, dihedral } from './vec.js';
import { bondLen } from './elements.js';
import { bondIndex, adj, isH, hyb, components } from './mol.js';
import { rings } from './rings.js';
import { TET, slotDirs, anyDir, sideOf } from './geom.js';
import { restoreParity, recordParity } from './chiral.js';
import { clean } from './clean.js';
import { parseSmiles } from './smiles.js';

export function ringSystems(rs) {
  const par = rs.map((r, i) => i), f = i => (par[i] === i ? i : (par[i] = f(par[i])));
  for (let i = 0; i < rs.length; i++) for (let j = i + 1; j < rs.length; j++) if (rs[i].some(x => rs[j].includes(x))) par[f(i)] = f(j);
  const g = new Map();
  rs.forEach((r, i) => { const k = f(i); if (!g.has(k)) g.set(k, []); g.get(k).push(r); });
  return [...g.values()].map(list => ({ rings: list, atoms: [...new Set(list.flat())] }));
}
export function ringTemplate(m, A, sys, opt) {
  const pos = new Map();
  const ordered = sys.rings.slice();
  const first = ordered.shift();
  const n = first.length;
  const bl = r => { let s = 0; for (let t = 0; t < r.length; t++) s += bondLen(m.atoms[r[t]], m.atoms[r[(t + 1) % r.length]], m.bonds[bondIndex(m, r[t], r[(t + 1) % r.length])].o); return s / r.length; };
  const L = bl(first);
  const allSp3 = first.every(i => hyb(m, A, i) === 'sp3');
  if (n === 6 && allSp3 && sys.rings.length === 1) {
    const R = 2 * L * Math.sin(55.5 / DEG) / Math.sqrt(3), h = Math.sqrt(Math.max(0, L * L - R * R)) / 2;
    first.forEach((a, k) => pos.set(a, [R * Math.cos(k * Math.PI / 3), R * Math.sin(k * Math.PI / 3), k % 2 ? -h : h]));
    if (opt && opt.boat) {
      const p0 = pos.get(first[0]), p1 = pos.get(first[1]), p2 = pos.get(first[2]), p4 = pos.get(first[4]);
      const nn = norm(cross(sub(p2, p1), sub(p4, p1)));
      pos.set(first[0], sub(p0, mul(nn, 2 * dot(sub(p0, p1), nn))));
    }
  } else {
    const R = L / (2 * Math.sin(Math.PI / n));
    first.forEach((a, k) => pos.set(a, [R * Math.cos(2 * Math.PI * k / n), R * Math.sin(2 * Math.PI * k / n), 0]));
    if (n === 5 && allSp3 && sys.rings.length === 1) { const p = pos.get(first[0]); pos.set(first[0], [p[0] * 0.93, p[1], 0.45]); }
  }
  let guard = 0;
  while (ordered.length && guard++ < 50) {
    const idx = ordered.findIndex(r => r.some((x, t) => pos.has(x) && pos.has(r[(t + 1) % r.length])));
    if (idx < 0) break;
    const r = ordered.splice(idx, 1)[0], k = r.length;
    const t0 = r.findIndex((x, t) => pos.has(x) && pos.has(r[(t + 1) % k]));
    const u = r[t0], v = r[(t0 + 1) % k], Pu = pos.get(u), Pv = pos.get(v);
    let cen = [0, 0, 0], cnt = 0; for (const p of pos.values()) { cen = add(cen, p); cnt++; } cen = mul(cen, 1 / cnt);
    const mid = mul(add(Pu, Pv), 0.5), e = norm(sub(Pv, Pu));
    let w = sub(mid, cen); w = sub(w, mul(e, dot(w, e))); w = len(w) > 1e-4 ? norm(w) : norm(cross(e, [0, 0, 1]));
    const Lr = dist(Pu, Pv), C = add(mid, mul(w, (Lr / 2) / Math.tan(Math.PI / k))), R = Lr / (2 * Math.sin(Math.PI / k));
    const zf = norm(cross(e, w)), ang = p => { const d = sub(p, C); return Math.atan2(dot(d, zf), dot(d, e)); };
    const au = ang(Pu), av = ang(Pv); let st = av - au; while (st > Math.PI) st -= 2 * Math.PI; while (st < -Math.PI) st += 2 * Math.PI;
    for (let s = 1; s < k - 1; s++) {
      const x = r[(t0 + 1 + s) % k]; if (pos.has(x)) continue;
      const th = av + s * st; pos.set(x, add(C, add(mul(e, R * Math.cos(th)), mul(zf, R * Math.sin(th)))));
    }
  }
  sys.atoms.forEach((a, k) => { if (!pos.has(a)) pos.set(a, mul(anyDir(k), 1.5)); });
  return pos;
}
export function embed(m, opt) {
  opt = opt || {};
  const A = adj(m), N = m.atoms.length, placed = new Array(N).fill(false);
  const rs = rings(m, A), systems = ringSystems(rs), sysOf = new Array(N).fill(-1);
  systems.forEach((s, k) => s.atoms.forEach(a => { sysOf[a] = k; }));
  const sysDone = new Array(systems.length).fill(false);
  const heavySize = (i, from) => { let c = 0; const seen = new Set([from, i]), st = [i]; while (st.length) { const u = st.pop(); c++; for (const n of A[u]) if (!seen.has(n.j) && !isH(m, n.j)) { seen.add(n.j); st.push(n.j); } } return c; };
  const placeSystem = (k, entry, target, dIn) => {
    const pos = ringTemplate(m, A, systems[k], opt);
    if (entry !== null) {
      const tmp = new Map(pos), Pe = tmp.get(entry);
      const rn = A[entry].filter(n => tmp.has(n.j)).map(n => norm(sub(tmp.get(n.j), Pe)));
      const sm = rn.reduce(add, [0, 0, 0]);
      let slot = len(sm) > 1e-3 ? mul(norm(sm), -1) : perp(rn[0] || [1, 0, 0]);
      if (rn.length === 2 && hyb(m, A, entry) === 'sp3') {
        const nn = norm(cross(rn[0], rn[1])), ha = TET / 2;
        const c1 = norm(add(mul(slot, Math.cos(ha)), mul(nn, Math.sin(ha)))), c2 = norm(add(mul(slot, Math.cos(ha)), mul(nn, -Math.sin(ha))));
        slot = Math.abs(c1[2]) < Math.abs(c2[2]) ? c1 : c2;
      }
      const rot = rotFromTo(slot, mul(dIn, -1));
      let best = null, bestScore = -1;
      for (let t = 0; t < 12; t++) {
        const tryPos = new Map();
        for (const [a, p] of pos) tryPos.set(a, add(target, rotAxis(rot(sub(p, Pe)), dIn, t * Math.PI / 6)));
        let mn = 1e9; for (const [, p] of tryPos) for (let q = 0; q < N; q++) if (placed[q]) mn = Math.min(mn, dist(p, m.atoms[q].p));
        if (mn > bestScore) { bestScore = mn; best = tryPos; }
      }
      for (const [a, p] of best) m.atoms[a].p = p;
    } else for (const [a, p] of pos) m.atoms[a].p = add(p, target);
    systems[k].atoms.forEach(a => { placed[a] = true; }); sysDone[k] = true;
    return systems[k].atoms;
  };
  const comp = components(m, A);
  let xoff = 0;
  for (let c = 0; c < comp.n; c++) {
    const atomsC = [...Array(N).keys()].filter(i => comp.id[i] === c);
    let start = atomsC.find(i => sysOf[i] >= 0);
    if (start === undefined) start = atomsC.find(i => !isH(m, i)); if (start === undefined) start = atomsC[0];
    const queue = [];
    if (sysOf[start] >= 0) queue.push(...placeSystem(sysOf[start], null, [0, 0, 0]));
    else { m.atoms[start].p = [0, 0, 0]; placed[start] = true; queue.push(start); }
    while (queue.length) {
      const i = queue.shift();
      const un = A[i].filter(n => !placed[n.j]);
      if (!un.length) continue;
      un.sort((x, y) => (isH(m, x.j) - isH(m, y.j)) || (heavySize(y.j, i) - heavySize(x.j, i)));
      const dirs = slotDirs(m, A, i, placed);
      un.forEach((n, t) => {
        if (placed[n.j]) return;
        const d = dirs[t] || anyDir(t + i), P = add(m.atoms[i].p, mul(d, bondLen(m.atoms[i], m.atoms[n.j], n.o)));
        if (sysOf[n.j] >= 0 && !sysDone[sysOf[n.j]]) queue.push(...placeSystem(sysOf[n.j], n.j, P, d));
        else { m.atoms[n.j].p = P; placed[n.j] = true; queue.push(n.j); }
      });
    }
    // 성분끼리 겹치지 않게 옆으로 놓기
    let mn = 1e9, mx = -1e9; atomsC.forEach(i => { mn = Math.min(mn, m.atoms[i].p[0]); mx = Math.max(mx, m.atoms[i].p[0]); });
    if (c > 0) { const sh = xoff + 2.5 - mn; atomsC.forEach(i => { m.atoms[i].p = add(m.atoms[i].p, [sh, 0, 0]); }); mx += sh; }
    xoff = mx;
  }
  for (const s of opt.stereo || []) setCisTrans(m, s.a, s.b, s.x, s.y, s.trans, A);
  // 접합 중심을 옮기면 이웃 중심이 뒤집힐 수 있어 바뀌지 않을 때까지
  if (opt.chiral && opt.chiral.length) for (let t = 0; t < 4 && restoreParity(m, opt.chiral); t++);
  if (!opt.noClean) clean(m, { chiral: opt.chiral && opt.chiral.length ? [...opt.chiral, ...recordParity(m).filter(r => !opt.chiral.some(c => c.c === r.c))] : undefined });
  return m;
}
export function setCisTrans(m, a, b, x, y, trans, A) {
  A = A || adj(m);
  const d = dihedral(m.atoms[x].p, m.atoms[a].p, m.atoms[b].p, m.atoms[y].p);
  if ((Math.abs(d) > 90) === trans) return true;
  const side = sideOf(m, A, b, a);
  if (side.has(a)) return false;
  const ax = norm(sub(m.atoms[b].p, m.atoms[a].p)), O = m.atoms[b].p;
  side.forEach(i => { m.atoms[i].p = add(O, rotAxis(sub(m.atoms[i].p, O), ax, Math.PI)); });
  return true;
}
export function fromSmiles(s, opt) {
  const { m, stereo, chiral } = parseSmiles(s);
  return embed(m, Object.assign({ stereo, chiral }, opt || {}));
}
