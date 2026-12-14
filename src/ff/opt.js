/* ff/opt.js — 구조 최적화(L-BFGS)와 이면각 구속
   f(x, g) → E : x는 Float64Array(3n), g에 기울기를 채운다(kcal/mol/Å).
   minimize(f, x0, opt) → { x, E, gmax, grms, iter, converged, frames }
     opt.gtol   수렴: 기울기 성분 최댓값 (기본 1e-4 kcal/mol/Å; 진동수 계산 전에는 이 정도가 필요하다)
     opt.maxIter (기본 2000), opt.maxStep 한 걸음에 원자가 움직이는 최대 거리(Å, 기본 0.3)
     opt.keep    단계 좌표를 남길 최대 개수(최적화 과정 재생용, 기본 0 = 남기지 않음). 처음·끝 단계는 꼭 남긴다
     opt.tick    async (frac) => void : 진행률·취소(작업자의 ctx.tick). 몇 걸음마다 부른다 */

const dot = (a, b) => { let s = 0; for (let i = 0; i < a.length; i++) s += a[i] * b[i]; return s; };
function gstat(g) { let mx = 0, s = 0; for (let i = 0; i < g.length; i++) { const v = Math.abs(g[i]); if (v > mx) mx = v; s += v * v; } return { gmax: mx, grms: Math.sqrt(s / Math.max(1, g.length)) }; }
function maxDisp(d) { let mx = 0; for (let i = 0; i < d.length; i += 3) mx = Math.max(mx, Math.hypot(d[i], d[i + 1], d[i + 2])); return mx; }

export async function minimize(f, x0, opt = {}) {
  const { gtol = 1e-4, maxIter = 2000, maxStep = 0.3, keep = 0, tick = null, mem = 10 } = opt;
  const n = x0.length;
  let x = Float64Array.from(x0), g = new Float64Array(n), E = f(x, g);
  const S = [], Y = [], RHO = [], all = [];
  const snap = (it, st) => all.push({ it, x: Float64Array.from(x), E, gmax: st.gmax });
  let st = gstat(g), it = 0, converged = st.gmax < gtol, fails = 0;
  snap(0, st);
  const d = new Float64Array(n), xn = new Float64Array(n), gn = new Float64Array(n), q = new Float64Array(n), alpha = new Array(mem);
  while (!converged && it < maxIter) {
    it++;
    // 두 고리 재귀로 방향 d = −H·g
    q.set(g);
    for (let k = S.length - 1; k >= 0; k--) { alpha[k] = RHO[k] * dot(S[k], q); for (let i = 0; i < n; i++) q[i] -= alpha[k] * Y[k][i]; }
    const gamma = S.length ? dot(S[S.length - 1], Y[Y.length - 1]) / dot(Y[Y.length - 1], Y[Y.length - 1]) : 0.01 / Math.max(st.gmax, 1e-8);
    for (let i = 0; i < n; i++) q[i] *= gamma;
    for (let k = 0; k < S.length; k++) { const b = RHO[k] * dot(Y[k], q); for (let i = 0; i < n; i++) q[i] += S[k][i] * (alpha[k] - b); }
    for (let i = 0; i < n; i++) d[i] = -q[i];
    let gd = dot(g, d);
    if (!(gd < 0)) { S.length = Y.length = RHO.length = 0; for (let i = 0; i < n; i++) d[i] = -g[i] * 0.01 / Math.max(st.gmax, 1e-8); gd = dot(g, d); }
    // 한 걸음이 너무 크지 않게
    let a = 1;
    const md = maxDisp(d);
    if (md > maxStep) a = maxStep / md;
    // 되돌아가기 선 탐색 (Armijo)
    let En = Infinity, ok = false;
    for (let ls = 0; ls < 30; ls++) {
      for (let i = 0; i < n; i++) xn[i] = x[i] + a * d[i];
      gn.fill(0);
      En = f(xn, gn);
      if (Number.isFinite(En) && En <= E + 1e-4 * a * gd) { ok = true; break; }
      a *= ls < 2 ? 0.5 : 0.2;
    }
    if (!ok) {
      // 기억을 비우고 가파른 내리막으로 한 번 더. 그래도 안 되면 멈춘다(더 내려갈 수 없음)
      if (S.length) { S.length = Y.length = RHO.length = 0; fails++; if (fails < 5) continue; }
      break;
    }
    const s = new Float64Array(n), y = new Float64Array(n);
    for (let i = 0; i < n; i++) { s[i] = xn[i] - x[i]; y[i] = gn[i] - g[i]; }
    const ys = dot(y, s);
    if (ys > 1e-12) { S.push(s); Y.push(y); RHO.push(1 / ys); if (S.length > mem) { S.shift(); Y.shift(); RHO.shift(); } }
    x.set(xn); g.set(gn);
    const dE = E - En;
    E = En; st = gstat(g);
    if (keep) snap(it, st);
    converged = st.gmax < gtol || (st.gmax < gtol * 10 && dE < 1e-12);
    if (tick && it % 20 === 0) await tick(Math.min(0.99, it / maxIter));
  }
  if (!keep || all[all.length - 1].it !== it) snap(it, st);
  // 남길 단계 고르기: 처음과 끝 + 고르게
  let frames = all;
  if (keep && all.length > keep) {
    const pick = new Set([0, all.length - 1]);
    for (let k = 1; k < keep - 1; k++) pick.add(Math.round(k * (all.length - 1) / (keep - 1)));
    frames = [...pick].sort((p, r) => p - r).map(k => all[k]);
  } else if (!keep) frames = [all[0], all[all.length - 1]];
  return { x, E, gmax: st.gmax, grms: st.grms, iter: it, converged, frames };
}

// 이면각 구속을 더한 함수: E + k·(φ − φ0)² (k: kcal/mol/rad², φ0: 라디안). dihedralGrad는 ff/mmff.js
export function withDihedral(f, dihedralGrad, list) {
  return (x, g) => {
    let E = f(x, g);
    for (const { i, j, k, l, phi0, kf } of list) {
      const D = dihedralGrad(x, i, j, k, l, !!g);
      if (!D) continue;
      let dp = D.phi - phi0;
      dp = Math.atan2(Math.sin(dp), Math.cos(dp));
      E += kf * dp * dp;
      if (g && D.g) {
        const c = 2 * kf * dp, at = [i, j, k, l];
        for (let a = 0; a < 4; a++) for (let t = 0; t < 3; t++) g[3 * at[a] + t] += c * D.g[a][t];
      }
    }
    return E;
  };
}
