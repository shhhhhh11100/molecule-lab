/* ff/conf.js — 역장으로 하는 일: 최적화, 이면각 스캔, 형태 이성질체 찾기 (작업자에서 돈다)
   좌표는 Float64Array(3N) Å, 에너지는 kcal/mol. 분자(m)는 { atoms: [{ el, p, q }], bonds: [{ a, b, o }] } */
import { build, energy, dihedralGrad } from './mmff.js';
import { minimize, withDihedral } from './opt.js';
import { hessian, normalModes } from './vib.js';
import { adj, clone } from '../engine/mol.js';
import { sideOf } from '../engine/geom.js';
import { rings as findRings } from '../engine/rings.js';
import { describeStereo } from '../engine/stereo.js';
import { kabsch } from '../qc/align.js';
import { engineError } from '../engine/errors.js';

export const LIMITS = { opt: 400, freq: 120, conf: 80, scan: 200 };
export const KT298 = 0.0019872043 * 298.15;   // kcal/mol
const DEG = Math.PI / 180;
export const xyzOf = m => Float64Array.from(m.atoms.flatMap(a => a.p));
const withX = (m, x) => { const c = clone(m); c.atoms.forEach((a, i) => { a.p = [x[3 * i], x[3 * i + 1], x[3 * i + 2]]; }); return c; };

export function setup(m, kind) {
  const lim = LIMITS[kind];
  if (!m.atoms.length) throw engineError('분자가 비어 있어요', 'ffEmpty');
  if (lim && m.atoms.length > lim) throw engineError(`원자가 ${lim}개보다 많아서 계산하지 않아요`, 'ffTooBig', { n: lim });
  const sys = build(m);
  const f = (x, g) => energy(sys, x, g).total;
  return { sys, f };
}

// 입체(R/S, E/Z)가 그대로인지: 처음 분자의 설명과 견준다
export function stereoKey(m, x) {
  const d = describeStereo(x ? withX(m, x) : m);
  return [...d.centers].sort((a, b) => a[0] - b[0]).map(([c, s]) => c + ':' + s).join(',') + '|' + d.bonds.map(b => `${b.a}-${b.b}:${b.cis ? 'c' : 't'}`).sort().join(',');
}

// 대칭인 출발 구조는 안장점에 머물 수 있어(예: 메틸기가 가려진 아세톤) 아주 작게(±0.01 Å) 흔들고 시작한다. 늘 같은 값
function jitter(x) { const y = Float64Array.from(x); let r = 987654321; for (let i = 0; i < y.length; i++) { r = (r * 1664525 + 1013904223) >>> 0; y[i] += (r / 4294967296 - 0.5) * 0.02; } return y; }

/* 최적화. keep: 남길 단계 수(재생용) */
export async function optimize(m, { keep = 60, gtol = 1e-4, tick } = {}) {
  const { sys, f } = setup(m, 'opt');
  const x0 = jitter(xyzOf(m)), key0 = stereoKey(m);
  const r = await minimize(f, x0, { gtol, keep, tick, maxIter: 3000 });
  const parts = energy(sys, r.x).parts;
  return { sys, r, parts, stereoChanged: stereoKey(m, r.x) !== key0 };
}

/* 돌릴 수 있는 결합: 고리 밖 단일 결합, 양쪽에 다른 이웃이 있어야(CH₃ 같은 끝 회전은 빼고, OH·NH₂는 넣는다) */
export function rotors(m, A = adj(m)) {
  const out = [];
  const heavyOther = (i, not) => A[i].filter(n => n.j !== not && m.atoms[n.j].el !== 'H');
  m.bonds.forEach((b, k) => {
    if (b.o !== 1) return;
    const side = sideOf(m, A, b.b, b.a);
    if (side.has(b.a)) return;
    // 수소 쪽 끝: N·O·S–H는 돌린다(수소 결합 방향이 달라진다), CH₃ 같은 것은 뺀다
    const ref = (i, not) => { const h = heavyOther(i, not); if (h.length) return h; return ['N', 'O', 'S'].includes(m.atoms[i].el) ? A[i].filter(n => n.j !== not) : []; };
    const xa = ref(b.a, b.b), yb = ref(b.b, b.a);
    if (!xa.length || !yb.length || (!heavyOther(b.a, b.b).length && !heavyOther(b.b, b.a).length)) return;
    // 삼중 결합 옆(직선)은 돌려도 모양이 같다
    if (A[b.a].some(n => n.o === 3) || A[b.b].some(n => n.o === 3)) return;
    out.push({ k, a: b.a, b: b.b, x: xa[0].j, y: yb[0].j, side: [...side].filter(i => i !== b.b) });
  });
  return out;
}
function dihedralOf(x, i, j, k, l) { const D = dihedralGrad(x, i, j, k, l, false); return D ? D.phi : 0; }
// 결합 a–b 축으로 side 원자들을 돌려 이면각 x–a–b–y를 phi(라디안)로
function setDihedral(x, R, phi) {
  const d = phi - dihedralOf(x, R.x, R.a, R.b, R.y);
  const O = [x[3 * R.b], x[3 * R.b + 1], x[3 * R.b + 2]];
  let ax = [O[0] - x[3 * R.a], O[1] - x[3 * R.a + 1], O[2] - x[3 * R.a + 2]];
  const L = Math.hypot(...ax); ax = ax.map(v => v / L);
  const c = Math.cos(d), s = Math.sin(d);
  for (const i of R.side) {
    const v = [x[3 * i] - O[0], x[3 * i + 1] - O[1], x[3 * i + 2] - O[2]];
    const kv = ax[0] * v[0] + ax[1] * v[1] + ax[2] * v[2];
    const cr = [ax[1] * v[2] - ax[2] * v[1], ax[2] * v[0] - ax[0] * v[2], ax[0] * v[1] - ax[1] * v[0]];
    for (let t = 0; t < 3; t++) x[3 * i + t] = O[t] + v[t] * c + cr[t] * s + ax[t] * kv * (1 - c);
  }
}

/* 이면각 스캔(구속 최적화). quad = [i, j, k, l] (j–k가 도는 결합)
   고리 밖 결합: −180°…180°를 step 간격으로, 매번 옆 원자들을 돌린 뒤 이면각만 묶고 나머지를 최적화
   고리 안 단일 결합: 지금 값 φ₀에서 −φ₀까지 조금씩 끌고 가며(통째로 돌릴 수 없으므로) 최적화 → 의자형 뒤집기 같은 경로 */
export async function scan(m, quad, { step = 10, tick } = {}) {
  const { sys, f } = setup(m, 'scan');
  const [i, j, k, l] = quad, A = adj(m);
  const bk = m.bonds.findIndex(b => (b.a === j && b.b === k) || (b.a === k && b.b === j));
  if (bk < 0) throw engineError('가운데 두 원자가 결합해 있어야 해요', 'ffScanBond');
  const bond = m.bonds[bk], side = sideOf(m, A, k, j), ring = side.has(j);
  if (ring && bond.o !== 1) throw engineError('고리 안의 이중·방향족 결합은 스캔하지 않아요', 'ffScanRing');
  let x = xyzOf(m);
  // 시작 구조를 먼저 최적화
  x = (await minimize(f, x, { gtol: 1e-3, maxIter: 2000 })).x;
  const phi0 = dihedralOf(x, i, j, k, l);
  let targets;
  if (!ring) {
    const n = Math.round(360 / step);
    targets = [...Array(n + 1).keys()].map(t => (-180 + t * step) * DEG);
  } else {
    if (Math.abs(phi0) < 20 * DEG) throw engineError('고리가 거의 평평해서 스캔할 방향이 없어요', 'ffScanFlat');
    const end = -phi0, n = Math.max(2, Math.round(Math.abs(end - phi0) / (step * DEG / 2)));
    targets = [...Array(n + 1).keys()].map(t => phi0 + (end - phi0) * t / n);
  }
  const R = { a: j, b: k, x: i, y: l, side: [...side].filter(a => a !== k) };
  // 고리 밖 결합: 지금 값에서 가까운 순서로 양쪽으로 나가면 구조가 덜 튄다
  const order = ring ? targets.map((_, t) => t) : (() => {
    const near = targets.reduce((b, v, t) => (Math.abs(Math.atan2(Math.sin(v - phi0), Math.cos(v - phi0))) < Math.abs(Math.atan2(Math.sin(targets[b] - phi0), Math.cos(targets[b] - phi0))) ? t : b), 0);
    const L = [near];
    for (let s = 1; s < targets.length; s++) { if (near + s < targets.length) L.push(near + s); if (near - s >= 0) L.push(near - s); }
    return L;
  })();
  const pts = new Array(targets.length);
  const seed = new Map();
  for (let c = 0; c < order.length; c++) {
    const t = order[c];
    // 이웃 점(이미 구한 것) 구조에서 시작
    const from = ring ? (t > 0 ? pts[t - 1].x : x) : (pts[t - 1] ? pts[t - 1].x : pts[t + 1] ? pts[t + 1].x : x);
    const xs = Float64Array.from(from);
    if (!ring) setDihedral(xs, R, targets[t]);
    const g = withDihedral(f, dihedralGrad, [{ i, j, k, l, phi0: targets[t], kf: 2000 }]);
    const r = await minimize(g, xs, { gtol: 2e-3, maxIter: 1500 });
    const parts = energy(sys, r.x);
    pts[t] = { phi: dihedralOf(r.x, i, j, k, l) / DEG, target: targets[t] / DEG, E: parts.total, x: r.x };
    seed.set(t, true);
    if (tick) await tick((c + 1) / order.length);
  }
  const Emin = Math.min(...pts.map(p => p.E));
  return { ring, points: pts.map(p => ({ phi: p.phi, target: p.target, E: p.E, dE: p.E - Emin, x: p.x })), Emin };
}

/* 형태 이성질체 찾기: 돌릴 수 있는 결합을 여러 각도로 놓고(적으면 60·180·300° 전부, 많으면 무작위),
   고리가 있으면 좌표를 조금씩 흔들어 다른 고리 모양도 찾는다 → 최적화 → 같은 것 합치기(에너지 + 겹친 RMSD)
   입체(R/S, E/Z)가 바뀐 구조는 버린다. 결과는 에너지 순, window(kcal/mol) 안의 것만, 298 K 볼츠만 분포 */
/* 형태 이성질체 찾기
   출발 구조: 돌릴 수 있는 결합을 60·180·300°로 놓고, 휘는 고리(방향족이 아닌 4원 이상)는 고리 이면각의 부호를 모두 뒤집는 쪽으로
   묶어 끌어간다(의자형 ↔ 뒤집힌 의자형: 축 방향·적도 방향이 바뀐다. 원자를 거울에 비추는 것이 아니라 R/S가 그대로).
   경우의 수가 적으면 전부(3^회전 × 2^고리), 많으면 무작위로 고른다 → 최적화 → 같은 것 합치기(에너지 + 겹친 RMSD).
   입체(R/S, E/Z)가 바뀐 구조는 버린다. 결과는 에너지 순, window(kcal/mol) 안의 것만, 298 K 볼츠만 분포 */
export async function conformers(m, { window = 10, max = 30, maxStarts = 300, seed = 12345, tick } = {}) {
  const { sys, f } = setup(m, 'conf');
  const A = adj(m), rot = rotors(m, A), key0 = stereoKey(m);
  const flex = (findRings(m, A) || []).filter(r => r.length >= 4 && r.every((a, t) => { const b = r[(t + 1) % r.length]; const n = A[a].find(q => q.j === b); return n && n.o !== 1.5; }));
  let rnd = seed >>> 0;
  const rand = () => { rnd = (rnd * 1664525 + 1013904223) >>> 0; return rnd / 4294967296; };
  const gauss = () => Math.sqrt(-2 * Math.log(rand() + 1e-12)) * Math.cos(2 * Math.PI * rand());
  const ANG = [60, 180, 300].map(v => v * DEG);
  const total = 3 ** rot.length * 2 ** flex.length;
  const systematic = total <= maxStarts;
  const nStart = 1 + (systematic ? total : maxStarts);
  const x0 = (await minimize(f, xyzOf(m), { gtol: 1e-3, maxIter: 2000 })).x;
  const ringDih = flex.map(r => r.map((a, t) => { const q = [r[t], r[(t + 1) % r.length], r[(t + 2) % r.length], r[(t + 3) % r.length]]; return { q, phi: dihedralOf(x0, ...q) }; }));
  // 비교할 원자: 수소가 아닌 원자 + N·O·S에 붙은 수소
  const cmp = m.atoms.map((a, i) => i).filter(i => m.atoms[i].el !== 'H' || A[i].some(n => ['N', 'O', 'S'].includes(m.atoms[n.j].el)));
  const pick = x => cmp.map(i => [x[3 * i], x[3 * i + 1], x[3 * i + 2]]);
  const found = [];
  let rejected = 0;
  for (let s = 0; s < nStart; s++) {
    let x = Float64Array.from(x0);
    if (s > 0) {
      let c = s - 1, flips = [];
      if (systematic) {
        for (const R of rot) { setDihedral(x, R, ANG[c % 3]); c = Math.floor(c / 3); }
        flips = flex.map(() => { const b = c % 2; c = Math.floor(c / 2); return b; });
      } else {
        for (const R of rot) setDihedral(x, R, ANG[Math.floor(rand() * 3)] + gauss() * 10 * DEG);
        flips = flex.map(() => (rand() < 0.5 ? 1 : 0));
      }
      // 고리 뒤집기: 고리 이면각을 −φ로 묶고 최적화한 뒤 풀어 준다
      const list = [];
      flips.forEach((b, r) => { if (b) for (const d of ringDih[r]) list.push({ i: d.q[0], j: d.q[1], k: d.q[2], l: d.q[3], phi0: -d.phi, kf: 100 }); });
      if (list.length) x = (await minimize(withDihedral(f, dihedralGrad, list), x, { gtol: 0.05, maxIter: 600 })).x;
    }
    const r = await minimize(f, x, { gtol: 1e-3, maxIter: 2000 });
    if (tick) await tick((s + 1) / nStart);
    if (!Number.isFinite(r.E)) continue;
    if (stereoKey(m, r.x) !== key0) { rejected++; continue; }
    const P = pick(r.x);
    const same = found.find(c => Math.abs(c.E - r.E) < 0.05 && kabsch(P, c.P).rmsd < 0.25);
    if (same) { same.hits++; continue; }
    found.push({ E: r.E, x: r.x, P, hits: 1 });
  }
  if (!found.length) throw engineError('형태를 하나도 찾지 못했어요', 'ffConfNone');
  // 다듬기(진동수까지 쓸 수 있게) 후 다시 합치기
  for (const c of found) { const r = await minimize(f, c.x, { gtol: 1e-4, maxIter: 2000 }); c.E = r.E; c.x = r.x; c.P = pick(r.x); }
  found.sort((p, q) => p.E - q.E);
  const uniq = [];
  for (const c of found) { const d = uniq.find(u => Math.abs(u.E - c.E) < 0.02 && kabsch(c.P, u.P).rmsd < 0.25); if (d) d.hits += c.hits; else uniq.push(c); }
  const Emin = uniq[0].E;
  const list = uniq.filter(c => c.E - Emin <= window).slice(0, max);
  const w = list.map(c => Math.exp(-(c.E - Emin) / KT298)), Z = w.reduce((p, q) => p + q, 0);
  return {
    conformers: list.map((c, k) => ({ E: c.E, dE: c.E - Emin, pop: w[k] / Z, hits: c.hits, x: c.x })),
    nStart, nFound: uniq.length, rejected, systematic, nRot: rot.length, nRing: flex.length,
  };
}

/* 진동수: 꼼꼼히 최적화 → 수치 헤세 → 정규 진동. 허수 진동수(−20 cm⁻¹보다 작은)가 남으면 그 방향으로 밀고
   다시 최적화한다(최대 3번). 그래도 남으면 그대로 돌려준다(안장점) */
export async function frequencies(m, { tick } = {}) {
  const { sys, f } = setup(m, 'freq');
  const key0 = stereoKey(m), T = tick || (async () => {});
  let r = await minimize(f, jitter(xyzOf(m)), { gtol: 1e-5, maxIter: 6000, keep: 60, tick: p => T(0.3 * p) });
  const frames = r.frames;
  let v, push = 0;
  for (;;) {
    v = normalModes(await hessian(f, r.x, { tick: p => T(0.3 + 0.6 * p) }), r.x, sys.mass, sys.charges);
    if (!(v.freq[0] < -20) || push >= 3) break;
    push++;
    const md = v.modes[0], x = Float64Array.from(r.x);
    let mx = 0; for (let i = 0; i < md.length; i += 3) mx = Math.max(mx, Math.hypot(md[i], md[i + 1], md[i + 2]));
    for (let i = 0; i < x.length; i++) x[i] += 0.15 * md[i] / mx;
    const r2 = await minimize(f, x, { gtol: 1e-5, maxIter: 6000, keep: 30 });
    frames.push(...r2.frames.slice(1).map(fr => ({ ...fr, it: fr.it + r.iter })));
    r = { ...r2, iter: r.iter + r2.iter };
  }
  if (frames.length > 60) { const k = frames.length; const pick = [...new Set([...Array(60).keys()].map(i => Math.round(i * (k - 1) / 59)))]; r.frames = pick.map(i => frames[i]); } else r.frames = frames;
  if (tick) await tick(1);
  return { sys, r, v, push, stereoChanged: stereoKey(m, r.x) !== key0 };
}
