/* clean.js — 구조 정리: 결합 길이·결합각(1-3 거리)·이중 결합 평면·겹침을 맞추는 간단한 역장 */
import { DEG, dihedral, dot, cross } from './vec.js';
import { EL, bondLen } from './elements.js';
import { PT } from './ptable.js';
const vdw = el => (EL[el] ? EL[el].rv : PT[el] ? PT[el].rv : 1.6);
import { adj, hyb } from './mol.js';
import { TET } from './geom.js';
import { recordParity, restoreParity } from './chiral.js';

// 구조 정리. 거리 항만으로는 사면체 배열(R/S)이 뒤집힐 수 있어, 지킬 중심(opt.chiral, 없으면 지금 모양)에 부호 구속 항을 더한다
export function clean(m, opt) {
  const keep = (opt && opt.chiral) || recordParity(m);
  let E = relax(m, opt, keep);
  for (let t = 0; t < 3 && restoreParity(m, keep); t++) E = relax(m, opt, keep);
  return E;
}
function relax(m, opt, keep) {
  opt = opt || {};
  const N = m.atoms.length; if (N < 2) return 0;
  const A = adj(m), key = (i, j) => (i < j ? i * N + j : j * N + i);
  const T = [], near = new Set();
  m.bonds.forEach(b => { T.push([b.a, b.b, bondLen(m.atoms[b.a], m.atoms[b.b], b.o), 4]); near.add(key(b.a, b.b)); });
  for (let c = 0; c < N; c++) {
    const h = hyb(m, A, c); if (!h || A[c].length < 2) continue;
    const th = (h === 'sp' ? 180 : h === 'sp2' ? 120 : TET * DEG) / DEG;
    for (let x = 0; x < A[c].length; x++) for (let y = x + 1; y < A[c].length; y++) {
      const i = A[c][x].j, j = A[c][y].j;
      const ri = bondLen(m.atoms[c], m.atoms[i], A[c][x].o), rj = bondLen(m.atoms[c], m.atoms[j], A[c][y].o);
      T.push([i, j, Math.sqrt(ri * ri + rj * rj - 2 * ri * rj * Math.cos(th)), 1]); near.add(key(i, j));
    }
  }
  m.bonds.forEach(b => {
    if (b.o !== 2 && b.o !== 1.5) return;
    const L = bondLen(m.atoms[b.a], m.atoms[b.b], b.o);
    for (const nx of A[b.a]) { if (nx.j === b.b) continue;
      for (const ny of A[b.b]) { if (ny.j === b.a || ny.j === nx.j) continue;
        const rx = bondLen(m.atoms[b.a], m.atoms[nx.j], nx.o), ry = bondLen(m.atoms[b.b], m.atoms[ny.j], ny.o);
        const xp = [-rx * 0.5, rx * 0.866], yc = [L + ry * 0.5, ry * 0.866];
        const dc = Math.hypot(xp[0] - yc[0], xp[1] - yc[1]), dt = Math.hypot(xp[0] - yc[0], xp[1] + yc[1]);
        const d = dihedral(m.atoms[nx.j].p, m.atoms[b.a].p, m.atoms[b.b].p, m.atoms[ny.j].p);
        T.push([nx.j, ny.j, Math.abs(d) < 90 ? dc : dt, 0.6]); near.add(key(nx.j, ny.j));
      } }
  });
  const R = [];
  for (let i = 0; i < N; i++) for (let j = i + 1; j < N; j++) {
    if (near.has(key(i, j))) continue;
    const ri = vdw(m.atoms[i].el), rj = vdw(m.atoms[j].el);
    R.push([i, j, 0.75 * (ri + rj)]);
  }
  let P = m.atoms.map(a => a.p.slice());
  const energy = (P, G) => {
    let E = 0;
    const term = (i, j, d0, k, rep) => {
      const dx = P[i][0] - P[j][0], dy = P[i][1] - P[j][1], dz = P[i][2] - P[j][2];
      const d = Math.sqrt(dx * dx + dy * dy + dz * dz) || 1e-6;
      if (rep && d >= d0) return;
      const df = d - d0; E += k * df * df;
      if (G) { const g = 2 * k * df / d; G[i][0] += g * dx; G[i][1] += g * dy; G[i][2] += g * dz; G[j][0] -= g * dx; G[j][1] -= g * dy; G[j][2] -= g * dz; }
    };
    for (const t of T) term(t[0], t[1], t[2], t[3]);
    for (const r of R) term(r[0], r[1], r[2], 0.5, true);
    // 배열 구속: 부호가 맞고 충분히 입체적이면 0
    for (const k of keep) {
      const o = P[k.c], u = k.nb.map(j => [P[j][0] - o[0], P[j][1] - o[1], P[j][2] - o[2]]);
      const g = [cross(u[1], u[2]), cross(u[2], u[0]), cross(u[0], u[1])], short = 1.2 - k.s * dot(u[0], g[0]);
      if (short <= 0) continue;
      E += short * short;
      if (G) k.nb.forEach((j, t) => { for (let x = 0; x < 3; x++) { const d = -2 * short * k.s * g[t][x]; G[j][x] += d; G[k.c][x] -= d; } });
    }
    return E;
  };
  let G = P.map(() => [0, 0, 0]), E = energy(P, G), step = 0.05;
  const maxIt = opt.iters || 800;
  for (let it = 0; it < maxIt; it++) {
    let gmax = 0; for (const g of G) gmax = Math.max(gmax, Math.abs(g[0]), Math.abs(g[1]), Math.abs(g[2]));
    if (gmax < 1e-3) break;
    const Q = P.map((p, i) => { let dx = -step * G[i][0], dy = -step * G[i][1], dz = -step * G[i][2]; const l = Math.hypot(dx, dy, dz); if (l > 0.2) { dx *= 0.2 / l; dy *= 0.2 / l; dz *= 0.2 / l; } return [p[0] + dx, p[1] + dy, p[2] + dz]; });
    const G2 = P.map(() => [0, 0, 0]), E2 = energy(Q, G2);
    if (E2 < E) { P = Q; G = G2; E = E2; step = Math.min(step * 1.2, 0.5); }
    else { step *= 0.5; if (step < 1e-7) break; }
  }
  P.forEach((p, i) => { m.atoms[i].p = p; });
  return E;
}
