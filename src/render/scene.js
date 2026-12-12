/* render/scene.js — 그릴 것 목록 만들기 (three.js·DOM 없이 분자 좌표 그대로 → node에서 검사할 수 있다)
   · spheres: 원자 공과 둥근 끝(막대·선 모형의 다중 결합 끝) { p, r, el, atom? }
   · cyls: 결합 원기둥. 결합 하나를 가운데에서 반씩 나눠 각 원자의 색으로 칠한다 { a, b, r, el, bond, atom(그 반의 원자) }
   · lobes: p 오비탈 로브 { p, dir, sign }
   · viewDep: 보는 방향에 따라 다시 계산해야 하는 결합(삼중 결합, 기준 원자가 없는 이중 결합)이 있는가
   v1(Canvas 2D)과 같은 규칙: 이중 결합은 치환기 평면 안에 나란히, 방향족은 고리 안쪽에 점선, 삼중 결합은 화면을 보게 */
import { add, sub, mul, dot, cross, norm, len, dist, adj, rings, EL, PT } from '../engine/index.js';
import { BALL } from './colors.js';

export const STYLES = ['ball', 'stick', 'space', 'wire'];
// 결합 반지름(Å): [단일, 다중·방향족]
export const BOND_R = { ball: [0.12, 0.075], stick: [0.16, 0.08], wire: [0.03, 0.03] };
// 다중 결합 사이 간격(Å)
export const MULTI_D = { ball: 0.15, stick: 0.2, wire: 0.1 };

export function atomRadius(style, el) {
  if (style === 'space') return EL[el] ? EL[el].rv * 0.92 : PT[el] ? PT[el].rv * 0.92 : 1.6;
  if (style === 'stick') return 0.16;
  if (style === 'wire') return 0.07;
  return BALL[el] || (PT[el] ? Math.min(0.6, 0.18 + 0.2 * PT[el].rc) : 0.4);
}

function ringCenter(m, rs, a, b) {
  const r = rs.find(x => x.includes(a) && x.includes(b)); if (!r) return null;
  let c = [0, 0, 0]; r.forEach(i => { c = add(c, m.atoms[i].p); }); return mul(c, 1 / r.length);
}

// o: { style, showH, labels, viewZ(보는 쪽, 분자 좌표), porbList(Map|null), rings(선택) }
export function buildScene(m, o) {
  const style = STYLES.includes(o.style) ? o.style : 'ball';
  const vis = i => o.showH || m.atoms[i].el !== 'H';
  const viewZ = o.viewZ || [0, 0, 1];
  const spheres = [], cyls = [], lobes = [];
  let viewDep = false;
  if (!m || !m.atoms.length) return { spheres, cyls, lobes, viewDep };
  // 원자 (선 모형에서 라벨을 켜면 점 대신 라벨이 원자 자리를 표시한다)
  const atomsDrawn = !(style === 'wire' && o.labels && o.labels !== 'none');
  if (atomsDrawn) m.atoms.forEach((a, i) => { if (vis(i)) spheres.push({ p: a.p, r: atomRadius(style, a.el), el: a.el, atom: i }); });
  // 결합
  if (style !== 'space') {
    const A = adj(m), rs = o.rings || rings(m, A), round = style !== 'ball';
    const dashes = (u, v, r, el, k, ai) => {
      const L = dist(u, v); if (L < 1e-6) return;
      const dir = mul(sub(v, u), 1 / L), on = 3.2 * r, off = 2.8 * r;   // v1: 선 굵기의 1.6배 선, 1.4배 빈칸
      for (let s = 0; s < L - 1e-6; s += on + off) {
        const e = Math.min(s + on, L), p = add(u, mul(dir, s)), q = add(u, mul(dir, e));
        cyls.push({ a: p, b: q, r, el, bond: k, atom: ai });
        if (round) spheres.push({ p, r, el, of: ai }, { p: q, r, el, of: ai });
      }
    };
    m.bonds.forEach((b, k) => {
      if (!vis(b.a) || !vis(b.b)) return;
      const pa = m.atoms[b.a].p, pb = m.atoms[b.b].p, ax = norm(sub(pb, pa));
      let offs = [[0, 0, 0]], thin = false, dash = -1;
      if (b.o >= 2 || b.o === 1.5) {
        // 다중 결합: 이웃 원자가 있는 평면 안쪽으로 나란히 (방향족은 고리 중심 쪽)
        const ra = A[b.a].find(n => n.j !== b.b), rb = ra ? null : A[b.b].find(n => n.j !== b.a);
        let pd = null;
        if (ra || rb) { const v = sub(m.atoms[(ra || rb).j].p, m.atoms[ra ? b.a : b.b].p); pd = sub(v, mul(ax, dot(v, ax))); }
        if (b.o === 1.5) { const rc = ringCenter(m, rs, b.a, b.b); if (rc) { const v = sub(rc, pa); pd = sub(v, mul(ax, dot(v, ax))); } }
        if (!pd || len(pd) < 1e-3) { pd = cross(ax, viewZ); viewDep = true; }
        if (b.o === 3) { pd = cross(ax, viewZ); viewDep = true; if (len(pd) < 1e-3) pd = cross(ax, [1, 0, 0]); }
        if (len(pd) < 1e-6) pd = cross(ax, Math.abs(ax[0]) < 0.9 ? [1, 0, 0] : [0, 1, 0]);
        pd = norm(pd);
        const d = MULTI_D[style];
        if (b.o === 2) offs = [mul(pd, d), mul(pd, -d)];
        else if (b.o === 3) offs = [[0, 0, 0], mul(pd, d * 1.5), mul(pd, -d * 1.5)];
        else { offs = [[0, 0, 0], mul(pd, d * 1.6)]; dash = 1; }
        thin = true;
      }
      const r = BOND_R[style][thin ? 1 : 0];
      offs.forEach((off, t) => {
        const a1 = add(pa, off), b1 = add(pb, off), mid = mul(add(a1, b1), 0.5);
        const shrink = b.o === 1.5 && t === 1 ? 0.22 : 0;
        const a2 = add(a1, mul(ax, shrink)), b2 = sub(b1, mul(ax, shrink));
        const ea = m.atoms[b.a].el, eb = m.atoms[b.b].el;
        if (t === dash) { dashes(a2, mid, r, ea, k, b.a); dashes(mid, b2, r, eb, k, b.b); return; }
        cyls.push({ a: a2, b: mid, r, el: ea, bond: k, atom: b.a }, { a: mid, b: b2, r, el: eb, bond: k, atom: b.b });
        // 막대·선 모형은 끝이 둥글다(v1의 round cap). 원자 공에 가려지지 않는 끝에만 붙인다
        if (round && (len(off) > 1e-6 || shrink || !atomsDrawn)) spheres.push({ p: a2, r, el: ea, of: b.a }, { p: b2, r, el: eb, of: b.b });
      });
    });
  }
  // p 오비탈 (공간 채움 모형에서는 원자에 가려 그리지 않는다)
  if (o.porbList && style !== 'space') {
    for (const [i, list] of o.porbList) for (const n of list) for (const sign of [1, -1]) lobes.push({ p: m.atoms[i].p, dir: mul(n, sign), sign, atom: i });
  }
  return { spheres, cyls, lobes, viewDep };
}
