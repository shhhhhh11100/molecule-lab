/* ab/grad.js — HF(와 DFT의 HF 닮은 부분) 에너지의 해석적 기울기 dE/dR (Eh/bohr)
     dE/dR = Σ P dH/dR − Σ W dS/dR + Σ Γ d(ab|cd)/dR + dE_nuc/dR (+ DFT면 ab/dft.js의 교환·상관 항)
   W: 에너지 가중 밀도 Σ_σ Σ_occ ε_i n_i C_i C_iᵀ.  Γ_abcd = ½ P_ab P_cd − ¼·c_x Σ_σ (P^σ_ac P^σ_bd + P^σ_ad P^σ_bc) (RHF는 P^σ = P/2)
   가우스 함수의 미분: ∂/∂A_x [x_A^i e^{−α x_A²}] = 2α x_A^{i+1} − i x_A^{i−1}. Hermite 계수 E에 그대로 옮겨
     E'^{ij}_t = 2α E^{i+1,j}_t − i E^{i−1,j}_t  (B 쪽도 같다)
   2전자 항은 껍질 묶음마다 두 번(브라를 미분해 A·B, 켓을 미분해 C·D) 계산하고, 같은 R 표에서 Γ와 바로 곱해 더한다. */
import { herm1, rTable, TUV, TUV_IDX, PRIM_TOL } from './ints.js';
import { hmapPublic as hmap } from './ints.js';

// 껍질 쌍의 미분 자료: 남긴 원시 쌍마다 ∂A_{x,y,z}, ∂B_{x,y,z} 여섯 가지 E' (L+1 Hermite, 구조는 ptr·col)
export function derivPair(P) {
  const A = P.A, B = P.B, L = P.L + 1, nh = TUV[L], list = TUV_IDX[L], ncA = A.nc, ncB = B.nc, nab = P.nab, J = B.l + 2, T = L + 2;
  const ptr = new Int32Array(nab + 1), cols = [];
  for (let k = 0; k < ncA; k++) for (let m = 0; m < ncB; m++) {
    const ca = A.comps[k], cb = B.comps[m], sx = ca.x + cb.x, sy = ca.y + cb.y, sz = ca.z + cb.z;
    for (let q = 0; q < nh; q++) { const [t, u, v] = list[q]; if (t <= sx + 1 && u <= sy + 1 && v <= sz + 1 && t + u + v <= sx + sy + sz + 1) cols.push(q); }
    ptr[k * ncB + m + 1] = cols.length;
  }
  const col = Int32Array.from(cols), nnz = col.length, np = P.np;
  const dE = Array.from({ length: 6 }, () => new Float64Array(np * nnz)), emax = new Float64Array(np);
  const r2 = (A.c[0] - B.c[0]) ** 2 + (A.c[1] - B.c[1]) ** 2 + (A.c[2] - B.c[2]) ** 2;
  for (let k0 = 0; k0 < np; k0++) {
    const i = P.ia[k0], j = P.ja[k0], ea = A.a[i], eb = B.a[j], p = ea + eb, K = Math.exp(-ea * eb / p * r2);
    const Pc = [P.P[5 * k0 + 1], P.P[5 * k0 + 2], P.P[5 * k0 + 3]];
    const E = [0, 1, 2].map(d => herm1(A.l + 1, B.l + 1, p, Pc[d] - A.c[d], Pc[d] - B.c[d], 1));
    const e = (d, ia, jb, t) => (ia < 0 || jb < 0 || t > ia + jb ? 0 : E[d][(ia * J + jb) * T + t]);
    let em = 0;
    for (let k = 0; k < ncA; k++) for (let m = 0; m < ncB; m++) {
      const ca = A.comps[k], cb = B.comps[m], u = K * ca.w[i] * cb.w[j], r = k * ncB + m;
      if (u === 0) continue;
      const a3 = [ca.x, ca.y, ca.z], b3 = [cb.x, cb.y, cb.z];
      for (let z = ptr[r]; z < ptr[r + 1]; z++) {
        const tq = list[col[z]], base = [e(0, a3[0], b3[0], tq[0]), e(1, a3[1], b3[1], tq[1]), e(2, a3[2], b3[2], tq[2])];
        for (let d = 0; d < 3; d++) {
          const da = 2 * ea * e(d, a3[d] + 1, b3[d], tq[d]) - a3[d] * e(d, a3[d] - 1, b3[d], tq[d]);
          const db = 2 * eb * e(d, a3[d], b3[d] + 1, tq[d]) - b3[d] * e(d, a3[d], b3[d] - 1, tq[d]);
          let ra = u * da, rb = u * db;
          for (let d2 = 0; d2 < 3; d2++) if (d2 !== d) { ra *= base[d2]; rb *= base[d2]; }
          dE[d][k0 * nnz + z] = ra; dE[3 + d][k0 * nnz + z] = rb;
          em = Math.max(em, Math.abs(ra), Math.abs(rb));
        }
      }
    }
    emax[k0] = em;
  }
  return { L, nh, ptr, col, nnz, dE, emax };
}

const RB = new Float64Array(14 ** 4), ZB = new Float64Array(220 * 400), MB = new Float64Array(220 * 220);
const PI52 = 2 * Math.PI ** 2.5;
/* Σ_abcd G_abcd ∂(ab|cd) 에서 브라 껍질(A, B) 미분 여섯 개를 out[0..5]에 더한다. G: nab×ncd (P1 성분 × P2 성분) */
export function gradKernel(P1, D1, P2, G, out) {
  const L1 = D1.L, nh1 = D1.nh, nh2 = P2.nh, L = L1 + P2.L, ncd = P2.nab, nab = P1.nab;
  const { idx, sgn } = hmap(L1, P2.L), NH = nh1 * nh2;
  const A = P1.P, B = P2.P, E2 = P2.E, s2 = P2.stride, p2 = P2.ptr, c2 = P2.col, dp = D1.ptr, dc = D1.col, sd = D1.nnz, dE = D1.dE;
  for (let a = 0; a < P1.np; a++) {
    const p = A[5 * a], ax = A[5 * a + 1], ay = A[5 * a + 2], az = A[5 * a + 3], ema = D1.emax[a];
    ZB.fill(0, 0, nh1 * ncd);
    let any = false;
    for (let b = 0; b < P2.np; b++) {
      const q = B[5 * b], pq = p + q, f = PI52 / (p * q * Math.sqrt(pq));
      if (f * ema * B[5 * b + 4] < PRIM_TOL) continue;
      any = true;
      rTable(L, p * q / pq, ax - B[5 * b + 1], ay - B[5 * b + 2], az - B[5 * b + 3], RB);
      for (let m = 0; m < NH; m++) MB[m] = f * sgn[m] * RB[idx[m]];
      const bo = b * s2;
      for (let i = 0; i < nh1; i++) {
        const zo = i * ncd, mo = i * nh2;
        for (let cd = 0; cd < ncd; cd++) {
          let v = 0;
          for (let z = p2[cd], ze = p2[cd + 1]; z < ze; z++) v += MB[mo + c2[z]] * E2[bo + z];
          ZB[zo + cd] += v;
        }
      }
    }
    if (!any) continue;
    const ao = a * sd;
    for (let ab = 0; ab < nab; ab++) {
      const go = ab * ncd;
      for (let z = dp[ab], ze = dp[ab + 1]; z < ze; z++) {
        const zo = dc[z] * ncd;
        let s = 0;
        for (let cd = 0; cd < ncd; cd++) s += G[go + cd] * ZB[zo + cd];
        if (s === 0) continue;
        const w = ao + z;
        out[0] += dE[0][w] * s; out[1] += dE[1][w] * s; out[2] += dE[2][w] * s;
        out[3] += dE[3][w] * s; out[4] += dE[4][w] * s; out[5] += dE[5][w] * s;
      }
    }
  }
}

/* 2전자 항의 기울기 → g(3·원자 수)에 더한다. dens: { Pt, PA, PB } (RHF는 PA = PB = Pt/2), cx: 정확 교환 비율 */
export function eriGrad(eng, dens, cx, g, opt = {}) {
  const n = eng.pb.nbf, pairs = eng.pairs, np = pairs.length, tol = opt.tol != null ? opt.tol : 1e-11;
  const { Pt, PA, PB } = dens, D = pairs.map(derivPair);
  let pmax = 0; for (let i = 0; i < n * n; i++) pmax = Math.max(pmax, Math.abs(Pt[i]));
  const G = new Float64Array(eng.maxBlock * eng.maxBlock), GT = new Float64Array(eng.maxBlock * eng.maxBlock), out = new Float64Array(6);
  const add = (atom, o, w) => { g[3 * atom] += w[o]; g[3 * atom + 1] += w[o + 1]; g[3 * atom + 2] += w[o + 2]; };
  for (let k1 = 0; k1 < np; k1++) {
    const P1 = pairs[k1];
    if (!P1.np) continue;
    const fA = P1.A.f, fB = P1.B.f, s12 = P1.a === P1.b ? 1 : 2;
    for (let k2 = 0; k2 <= k1; k2++) {
      if (eng.Q[k1] * eng.Q[k2] * pmax * pmax < tol) continue;
      const P2 = pairs[k2];
      if (!P2.np) continue;
      const fC = P2.A.f, fD = P2.B.f, ncd = P2.nab, nab = P1.nab, deg = s12 * (P2.a === P2.b ? 1 : 2) * (k1 === k2 ? 1 : 2);
      let gm = 0;
      for (let x = 0; x < fA.length; x++) for (let y = 0; y < fB.length; y++) {
        const a = fA[x], b = fB[y], row = (x * fB.length + y) * ncd, pab = Pt[a * n + b];
        for (let z = 0; z < fC.length; z++) for (let u = 0; u < fD.length; u++) {
          const c = fC[z], d = fD[u];
          let v = 0.5 * pab * Pt[c * n + d];
          if (cx) v -= 0.25 * cx * (PA[a * n + c] * PA[b * n + d] + PA[a * n + d] * PA[b * n + c] + PB[a * n + c] * PB[b * n + d] + PB[a * n + d] * PB[b * n + c]);
          v *= deg;
          G[row + z * fD.length + u] = v;
          GT[(z * fD.length + u) * nab + x * fB.length + y] = v;
          if (Math.abs(v) > gm) gm = Math.abs(v);
        }
      }
      if (gm * eng.Q[k1] * eng.Q[k2] < tol) continue;
      out.fill(0);
      gradKernel(P1, D[k1], P2, G, out);
      if (k1 === k2) { for (let i = 0; i < 6; i++) out[i] *= 2; add(P1.A.atom, 0, out); add(P1.B.atom, 3, out); continue; }
      add(P1.A.atom, 0, out); add(P1.B.atom, 3, out);
      out.fill(0);
      gradKernel(P2, D[k2], P1, GT, out);
      add(P2.A.atom, 0, out); add(P2.B.atom, 3, out);
    }
  }
}

/* 1전자 항: Σ P dH/dR − Σ W dS/dR → g에 더한다. 핵 인력은 핵마다 A·B 미분을 구하고 그 핵에는 −(A + B)를 준다(평행 이동 불변) */
const RB1 = new Float64Array(14 ** 4);
export function oneGrad(eng, nuclei, P, W, g) {
  const n = eng.pb.nbf, sh = eng.shells;
  for (let a = 0; a < sh.length; a++) for (let b = 0; b <= a; b++) {
    const A = sh[a], B = sh[b], fac = a === b ? 1 : 2;
    const r2 = (A.c[0] - B.c[0]) ** 2 + (A.c[1] - B.c[1]) ** 2 + (A.c[2] - B.c[2]) ** 2;
    const la = A.l, lb = B.l, J = lb + 3, T = la + lb + 4, L = la + lb + 1, list = TUV_IDX[L], N = L + 1;
    for (let i = 0; i < A.a.length; i++) for (let j = 0; j < B.a.length; j++) {
      const ea = A.a[i], eb = B.a[j], p = ea + eb, mu = ea * eb / p;
      if (mu * r2 > 40) continue;
      const K = Math.exp(-mu * r2), Pc = [0, 1, 2].map(d => (ea * A.c[d] + eb * B.c[d]) / p);
      const E = [0, 1, 2].map(d => herm1(la + 1, lb + 2, p, Pc[d] - A.c[d], Pc[d] - B.c[d], 1));
      const e = (d, ia, jb, t) => (ia < 0 || jb < 0 || t > ia + jb ? 0 : E[d][(ia * J + jb) * T + t]);
      const s = (d, ia, jb) => e(d, ia, jb, 0);
      const tk = (d, ia, jb) => -0.5 * (jb * (jb - 1) * s(d, ia, jb - 2) - 2 * eb * (2 * jb + 1) * s(d, ia, jb) + 4 * eb * eb * s(d, ia, jb + 2));
      const sq = K * (Math.PI / p) ** 1.5;
      // 핵 인력용: 밀도로 묶은 Hermite 계수 DA[d][tuv], DB[d][tuv]
      const DA = [new Float64Array(list.length), new Float64Array(list.length), new Float64Array(list.length)];
      const DB = [new Float64Array(list.length), new Float64Array(list.length), new Float64Array(list.length)];
      const gA = [0, 0, 0];
      for (let k = 0; k < A.nc; k++) for (let m = 0; m < B.nc; m++) {
        const ca = A.comps[k], cb = B.comps[m], u = ca.w[i] * cb.w[j];
        if (u === 0) continue;
        const pab = fac * u * P[ca.f * n + cb.f], wab = fac * u * W[ca.f * n + cb.f];
        const a3 = [ca.x, ca.y, ca.z], b3 = [cb.x, cb.y, cb.z];
        const S1 = [0, 1, 2].map(d => s(d, a3[d], b3[d])), T1 = [0, 1, 2].map(d => tk(d, a3[d], b3[d]));
        for (let d = 0; d < 3; d++) {
          const dS = 2 * ea * s(d, a3[d] + 1, b3[d]) - a3[d] * s(d, a3[d] - 1, b3[d]);
          const dT = 2 * ea * tk(d, a3[d] + 1, b3[d]) - a3[d] * tk(d, a3[d] - 1, b3[d]);
          const o1 = (d + 1) % 3, o2 = (d + 2) % 3;
          const dSv = sq * dS * S1[o1] * S1[o2];
          const dTv = sq * (dT * S1[o1] * S1[o2] + dS * (T1[o1] * S1[o2] + S1[o1] * T1[o2]));
          gA[d] += pab * dTv - wab * dSv;
        }
        if (pab === 0) continue;
        for (let q = 0; q < list.length; q++) {
          const tq = list[q];
          const base = [e(0, a3[0], b3[0], tq[0]), e(1, a3[1], b3[1], tq[1]), e(2, a3[2], b3[2], tq[2])];
          for (let d = 0; d < 3; d++) {
            const o1 = (d + 1) % 3, o2 = (d + 2) % 3, oth = base[o1] * base[o2];
            if (oth === 0) continue;
            DA[d][q] += pab * oth * (2 * ea * e(d, a3[d] + 1, b3[d], tq[d]) - a3[d] * e(d, a3[d] - 1, b3[d], tq[d]));
            DB[d][q] += pab * oth * (2 * eb * e(d, a3[d], b3[d] + 1, tq[d]) - b3[d] * e(d, a3[d], b3[d] - 1, tq[d]));
          }
        }
      }
      for (let d = 0; d < 3; d++) { g[3 * A.atom + d] += gA[d]; g[3 * B.atom + d] -= gA[d]; }
      const f = -K * 2 * Math.PI / p;
      nuclei.forEach((C, ic) => {
        rTable(L, p, Pc[0] - C.c[0], Pc[1] - C.c[1], Pc[2] - C.c[2], RB1);
        for (let d = 0; d < 3; d++) {
          let va = 0, vb = 0;
          for (let q = 0; q < list.length; q++) { const [t, u, v] = list[q], r = RB1[(t * N + u) * N + v]; va += DA[d][q] * r; vb += DB[d][q] * r; }
          va *= f * C.z; vb *= f * C.z;
          g[3 * A.atom + d] += va; g[3 * B.atom + d] += vb; g[3 * ic + d] -= va + vb;
        }
      });
    }
  }
}

export function nucGrad(nuclei, g) {
  for (let i = 0; i < nuclei.length; i++) for (let j = 0; j < i; j++) {
    const a = nuclei[i], b = nuclei[j], d = [a.c[0] - b.c[0], a.c[1] - b.c[1], a.c[2] - b.c[2]], r = Math.hypot(d[0], d[1], d[2]), f = a.z * b.z / (r * r * r);
    for (let k = 0; k < 3; k++) { g[3 * i + k] -= f * d[k]; g[3 * j + k] += f * d[k]; }
  }
}

// 에너지 가중 밀도 W = Σ_σ Σ_k n_k ε_k C_k C_kᵀ (C: n×m, 열이 MO)
export function energyWeighted(mo, n, m) {
  const W = new Float64Array(n * n);
  for (const s of [mo.alpha, mo.beta]) {
    if (!s) continue;
    for (let k = 0; k < m; k++) {
      const o = s.occ[k]; if (!o) continue;
      const f = o * s.e[k];
      for (let i = 0; i < n; i++) { const v = f * s.C[i * m + k]; if (!v) continue; for (let j = 0; j < n; j++) W[i * n + j] += v * s.C[j * m + k]; }
    }
  }
  return W;
}

/* scf() 결과 → 기울기(Float64Array 3·원자 수, Eh/bohr). res.xcGrad가 있으면(DFT) 더한다 */
export function gradient(res, opt = {}) {
  const { sys, n, m, eng } = res, N = sys.atoms.length, g = new Float64Array(3 * N);
  const PA = res.PA, PB = res.PB, Pt = PA.map((x, i) => x + PB[i]);
  const W = energyWeighted(res.mo, n, m);
  nucGrad(sys.nuclei, g);
  oneGrad(eng, sys.nuclei, Pt, W, g);
  const cx = res.xc ? res.xc.hyb : 1;
  eriGrad(eng, { Pt, PA, PB }, cx, g, opt);
  if (res.xc && res.xc.grad) res.xc.grad(res, g);
  return g;
}
