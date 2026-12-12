/* worker/qc.js — 계산 결과 파일의 무거운 계산 (작업자에서 돈다. 파서·화면 글자는 들이지 않는다: 작업자 번들을 가볍게)
     'qc.props'   { basis, sets, density, nuclei } → { ok, err, cartNorm, ne, mulliken, dipole }   (qc/props.js)
     'qc.surface' 격자 → 등치면 → (선택) 꼭짓점마다 ESP
        { key, src, spec, iso, both, esp, toWorld } → { meshes: [{ sign, pos, nrm, idx, esp? }], max, espRange }
        src  { kind: 'mo', basis, cartNorm, coef } | { kind: 'density', basis, cartNorm, sets } | { kind: 'grid', values, spec }
        spec  mo·density 격자 (bohr, 기저 함수 좌표계)          key  같은 격자를 다시 쓸 때(등치값만 바꿀 때) 찾는 이름
        esp  null | { kind: 'basis', basis, cartNorm, sets, density, nuclei } (src가 density일 때) | { kind: 'grid', values, spec } (src가 grid일 때)
        toWorld  기저 함수 좌표계 → 결과 좌표계 변환(Å) 또는 null.  돌려주는 pos는 Å, 결과 좌표계 */
import { computeProps } from '../qc/props.js';
import { prepBasis, orbitalGrid, densityGrid } from '../qc/basis.js';
import { densityMatrix, fromLower, espSetup, espAt } from '../qc/ints.js';
import { surfaceNets, sampler, dropCavities } from '../qc/surface.js';
import { apply, rotate } from '../qc/align.js';

const BOHR = 0.529177210903;
const CACHE = new Map();   // 최근 격자 몇 개 (MO 하나 64³ ≈ 1 MB)
const remember = (key, g) => { CACHE.delete(key); CACHE.set(key, g); while (CACHE.size > 4) CACHE.delete(CACHE.keys().next().value); };

async function getGrid(a, ctx, p0, p1) {
  if (a.src.kind === 'grid') return { values: a.src.values, spec: a.src.spec };
  if (a.key && CACHE.has(a.key)) { const g = CACHE.get(a.key); remember(a.key, g); return g; }
  const pb = prepBasis(a.src.basis, a.src.cartNorm), tick = async f => { ctx.progress(p0 + (p1 - p0) * f, 'grid'); await ctx.tick(); };
  const values = a.src.kind === 'mo' ? await orbitalGrid(pb, a.src.coef, a.spec, tick) : await densityGrid(pb, a.src.sets, a.spec, tick);
  const g = { values, spec: a.spec };
  if (a.key) remember(a.key, g);
  return g;
}

export const QC_TASKS = {
  'qc.props': args => computeProps(args),

  async 'qc.surface'(a, ctx) {
    const cached = a.src.kind !== 'grid' && a.key && CACHE.has(a.key);
    const pGrid = cached || a.src.kind === 'grid' ? 0 : a.esp && a.esp.kind === 'basis' ? 0.45 : 0.85;
    const g = await getGrid(a, ctx, 0, pGrid);
    let max = 0;
    for (let i = 0; i < g.values.length; i++) { const v = Math.abs(g.values[i]); if (v > max) max = v; }
    const signs = a.both ? [1, -1] : [1], meshes = [];
    const pNets = pGrid + (1 - pGrid) * (a.esp && a.esp.kind === 'basis' ? 0.1 : 1);
    for (let s = 0; s < signs.length; s++) {
      const lo = pGrid + (pNets - pGrid) * s / signs.length, hi = pGrid + (pNets - pGrid) * (s + 1) / signs.length;
      let m = await surfaceNets(g.values, g.spec, a.iso, signs[s], async f => { ctx.progress(lo + (hi - lo) * f, 'surface'); await ctx.tick(); });
      // 밀도 면: ECP 원자핵 둘레의 작은 빈 구멍을 뺀다(qc/surface.js dropCavities)
      if (!a.both) m = dropCavities(m);
      m.sign = signs[s];
      meshes.push(m);
    }
    // ESP: 꼭짓점 좌표(격자 좌표계, bohr)에서
    let espRange = null;
    if (a.esp) {
      let fn;
      if (a.esp.kind === 'basis') {
        const e = a.esp, pb = prepBasis(e.basis, e.cartNorm), n = pb.nbf;
        const P = e.density && e.density.length === n * (n + 1) / 2 ? fromLower(e.density, n) : densityMatrix(e.sets, n);
        const setup = espSetup(pb, P);
        fn = (x, y, z) => espAt(setup, e.nuclei, x, y, z);
      } else fn = sampler({ ...a.esp.spec, values: a.esp.values });
      let lo = Infinity, hi = -Infinity, done = 0;
      const total = meshes.reduce((s, m) => s + m.pos.length / 3, 0);
      for (const m of meshes) {
        const v = new Float32Array(m.pos.length / 3);
        for (let i = 0; i < v.length; i++) {
          v[i] = fn(m.pos[3 * i], m.pos[3 * i + 1], m.pos[3 * i + 2]);
          if (v[i] < lo) lo = v[i]; if (v[i] > hi) hi = v[i];
          if (++done % 64 === 0) { ctx.progress(pNets + (1 - pNets) * done / total, 'esp'); await ctx.tick(); }
        }
        m.esp = v;
      }
      espRange = [lo, hi];
    }
    // Å, 결과 좌표계로
    const T = a.toWorld;
    for (const m of meshes) {
      const P = m.pos, N = m.nrm;
      for (let i = 0; i < P.length; i += 3) {
        let p = [P[i] * BOHR, P[i + 1] * BOHR, P[i + 2] * BOHR], q = [N[i], N[i + 1], N[i + 2]];
        if (T) { p = apply(T, p); q = rotate(T.R, q); }
        P[i] = p[0]; P[i + 1] = p[1]; P[i + 2] = p[2]; N[i] = q[0]; N[i + 1] = q[1]; N[i + 2] = q[2];
      }
    }
    ctx.progress(1, 'done');
    return { meshes, max, espRange };
  },
};
