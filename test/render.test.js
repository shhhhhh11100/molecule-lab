// 3D 그릴 목록(scene.js)과 p 오비탈 방향(porb.js) 검사 — three.js·DOM 없이
import * as M from '../src/engine/index.js';
import { buildScene, atomRadius, BOND_R, MULTI_D } from '../src/render/scene.js';
import { pOrbitals } from '../src/render/porb.js';

const { add, sub, mul, dot, cross, norm, len } = M;
const mid = c => mul(add(c.a, c.b), 0.5);
const near = (a, b, t) => Math.abs(a - b) < (t || 1e-6);
const scene = (s, o) => { const m = typeof s === 'string' ? M.fromSmiles(s) : s; return { m, sc: buildScene(m, Object.assign({ style: 'ball', showH: true, labels: 'none', viewZ: [0, 0, 1] }, o)) }; };
const bondOf = (m, ea, eb, o) => m.bonds.findIndex(b => b.o === o && ((m.atoms[b.a].el === ea && m.atoms[b.b].el === eb) || (m.atoms[b.a].el === eb && m.atoms[b.b].el === ea)));
// 원기둥이 결합축에서 얼마나 떨어졌나 (수직 거리)
const offAxis = (m, k, p) => { const b = m.bonds[k], A = m.atoms[b.a].p, ax = norm(sub(m.atoms[b.b].p, A)), v = sub(p, A); return sub(v, mul(ax, dot(v, ax))); };

export default async function ({ ok }) {
  // ---- 빈 분자 ----
  { const sc = buildScene(M.newMol(), { style: 'ball' }); ok(!sc.spheres.length && !sc.cyls.length && !sc.lobes.length && !sc.viewDep, 'empty molecule → nothing'); }

  // ---- 단일 결합: 가운데에서 반씩, 각 원자 색 ----
  {
    const { m, sc } = scene('CO'), k = bondOf(m, 'C', 'O', 1), cs = sc.cyls.filter(c => c.bond === k);
    ok(cs.length === 2, 'C-O single bond → 2 half cylinders ' + cs.length);
    const pc = m.atoms[m.bonds[k].a].p, po = m.atoms[m.bonds[k].b].p, md = mul(add(pc, po), 0.5);
    ok(cs.every(c => len(sub(c.b, md)) < 1e-9 || len(sub(c.a, md)) < 1e-9), 'halves meet at bond midpoint');
    ok(new Set(cs.map(c => c.el)).size === 2 && cs.some(c => c.el === 'O'), 'halves take each atom colour');
    ok(cs.every(c => c.r === BOND_R.ball[0]), 'single bond radius ball ' + cs[0].r);
    ok(sc.spheres.filter(s => s.atom != null).length === m.atoms.length, 'one sphere per atom (ball)');
    ok(!sc.viewDep, 'methanol is not view dependent');
  }

  // ---- 이중 결합: 치환기 평면 안에 나란히 두 줄 ----
  {
    const { m, sc } = scene('C=C'), k = bondOf(m, 'C', 'C', 2), cs = sc.cyls.filter(c => c.bond === k);
    ok(cs.length === 4, 'C=C → 2 lines × 2 halves ' + cs.length);
    ok(cs.every(c => c.r === BOND_R.ball[1]), 'double bond thinner lines');
    const offs = cs.map(c => offAxis(m, k, mid(c)));
    ok(offs.every(v => near(len(v), MULTI_D.ball, 1e-6)), 'double bond offsets ±d ' + offs.map(v => len(v).toFixed(3)));
    // 오프셋은 H–C–H 평면 안 (= p 오비탈 법선에 수직)
    const n = pOrbitals(m).get(m.bonds[k].a)[0];
    ok(offs.every(v => Math.abs(dot(norm(v), n)) < 1e-6), 'double bond lines lie in the σ plane');
    ok(!sc.viewDep, 'ethene: substituent plane → not view dependent');
  }

  // ---- 삼중 결합: 가운데 + 양옆, 화면을 보게 ----
  {
    const m = M.fromSmiles('C#C'), k = bondOf(m, 'C', 'C', 3);
    for (const viewZ of [[0, 0, 1], norm([0.3, 0.8, 0.5])]) {
      const sc = buildScene(m, { style: 'ball', showH: true, labels: 'none', viewZ }), cs = sc.cyls.filter(c => c.bond === k);
      ok(cs.length === 6, 'C#C → 3 lines × 2 halves ' + cs.length);
      ok(sc.viewDep, 'triple bond is view dependent');
      const offs = cs.map(c => offAxis(m, k, mid(c))).filter(v => len(v) > 1e-6);
      ok(offs.length === 4 && offs.every(v => near(len(v), MULTI_D.ball * 1.5, 1e-6)), 'triple side lines at 1.5d');
      ok(offs.every(v => Math.abs(dot(norm(v), viewZ)) < 1e-6), 'triple side lines spread across the screen');
    }
  }

  // ---- 방향족: 가운데 실선 + 고리 안쪽 점선 ----
  {
    const { m, sc } = scene('c1ccccc1'), ring = M.rings(m)[0];
    let c = [0, 0, 0]; ring.forEach(i => { c = add(c, m.atoms[i].p); }); c = mul(c, 1 / ring.length);
    const arom = m.bonds.map((b, k) => [b, k]).filter(([b]) => b.o === 1.5);
    ok(arom.length === 6, 'benzene has 6 aromatic bonds');
    let allIn = true, dashed = true;
    for (const [b, k] of arom) {
      const cs = sc.cyls.filter(x => x.bond === k), inner = cs.filter(x => len(offAxis(m, k, mid(x))) > 1e-6), solid = cs.length - inner.length;
      if (solid !== 2 || inner.length < 4) dashed = false;
      const bm = mul(add(m.atoms[b.a].p, m.atoms[b.b].p), 0.5);
      if (!inner.every(x => len(sub(mid(x), c)) < len(sub(bm, c)))) allIn = false;
    }
    ok(dashed, 'aromatic: solid centre line + several dash pieces');
    ok(allIn, 'aromatic dashes are on the ring-centre side');
  }

  // ---- 수소 숨기기 ----
  {
    const { m, sc } = scene('CCO', { showH: false });
    ok(sc.spheres.every(s => s.el !== 'H'), 'showH=false hides H spheres');
    ok(sc.cyls.every(c => m.atoms[m.bonds[c.bond].a].el !== 'H' && m.atoms[m.bonds[c.bond].b].el !== 'H'), 'showH=false hides C–H bonds');
  }

  // ---- 모형별 크기 ----
  {
    const { sc } = scene('CCO', { style: 'space' });
    ok(!sc.cyls.length, 'space-filling draws no bonds');
    ok(sc.spheres.every(s => near(s.r, M.EL[s.el].rv * 0.92)), 'space-filling radius = vdW × 0.92');
    ok(atomRadius('stick', 'O') === 0.16 && atomRadius('wire', 'C') === 0.07 && atomRadius('ball', 'H') === 0.24, 'atom radii per style');
    const st = scene('C=O', { style: 'stick' }).sc;
    ok(st.spheres.filter(s => s.atom == null).length === 4, 'stick: round caps on the two offset lines ' + st.spheres.filter(s => s.atom == null).length);
    const wl = scene('CC', { style: 'wire', labels: 'el' }).sc;
    ok(!wl.spheres.some(s => s.atom != null), 'wire + labels: labels replace atom dots');
    ok(wl.spheres.length === wl.cyls.length, 'wire + labels: both ends of every line are rounded (2 caps per 2 halves)');
  }

  // ---- p 오비탈 방향 ----
  {
    const m = M.fromSmiles('c1ccccc1'), P = pOrbitals(m), ring = M.rings(m)[0];
    ok(P.size === 6 && [...P.values()].every(v => v.length === 1), 'benzene: one p direction per carbon');
    const a = m.atoms[ring[0]].p, n0 = norm(cross(sub(m.atoms[ring[1]].p, a), sub(m.atoms[ring[2]].p, a)));
    ok(ring.every(i => Math.abs(Math.abs(dot(P.get(i)[0], n0)) - 1) < 1e-3), 'benzene p ⟂ ring plane');
    ok(m.bonds.filter(b => b.o === 1.5).every(b => dot(P.get(b.a)[0], P.get(b.b)[0]) > 0.99), 'neighbouring p orbitals point the same way');
  }
  {
    const m = M.fromSmiles('C#C'), P = pOrbitals(m), cs = m.atoms.map((x, i) => i).filter(i => m.atoms[i].el === 'C');
    ok(cs.every(i => P.get(i) && P.get(i).length === 2), 'ethyne: two p directions per sp carbon');
    const ax = norm(sub(m.atoms[cs[1]].p, m.atoms[cs[0]].p)), [p1, p2] = P.get(cs[0]);
    ok(Math.abs(dot(p1, ax)) < 1e-6 && Math.abs(dot(p2, ax)) < 1e-6 && Math.abs(dot(p1, p2)) < 1e-6, 'sp p orbitals ⟂ axis and each other');
  }
  {
    const m = M.fromSmiles('C=O'), P = pOrbitals(m), o = m.atoms.findIndex(x => x.el === 'O'), c = m.atoms.findIndex(x => x.el === 'C');
    ok(P.has(o) && Math.abs(dot(P.get(o)[0], P.get(c)[0]) - 1) < 1e-6, 'carbonyl O borrows the C p direction');
    ok(!pOrbitals(M.fromSmiles('CC')).size, 'ethane has no p orbitals drawn');
    const sc = buildScene(m, { style: 'ball', showH: true, labels: 'none', viewZ: [0, 0, 1], porbList: P });
    ok(sc.lobes.length === 4 && sc.lobes.filter(l => l.sign > 0).length === 2, 'two lobes (±) per p direction');
    ok(sc.lobes.every(l => Math.abs(len(l.dir) - 1) < 1e-9), 'lobe directions are unit vectors');
    ok(!buildScene(m, { style: 'space', porbList: P }).lobes.length, 'no lobes in space-filling');
  }

  // ---- 큰 분자도 빨리 ----
  {
    const m = M.fromSmiles('C'.repeat(60)), t0 = Date.now();
    for (let i = 0; i < 20; i++) buildScene(m, { style: 'ball', showH: true, labels: 'none', viewZ: [0, 0, 1] });
    const dt = (Date.now() - t0) / 20;
    ok(dt < 15, 'buildScene 182 atoms ms ' + dt.toFixed(2));
  }
}
