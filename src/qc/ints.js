/* qc/ints.js — 가우스 함수 적분(McMurchie–Davidson 방법)과 그것으로 구하는 성질
     overlap(pb) → S, dipoleInts(pb, O) → [X, Y, Z] (원점 O 기준 ⟨μ|r−O|ν⟩), 모두 nbf×nbf 행렬(Float64Array, 행 우선)
     densityMatrix(sets, nbf) → P = Σ 점유·C Cᵀ,  orthoError(pb, S, sets) → max|Cᵀ S C − I| (점유 + 가상 몇 개)
     mulliken(pb, P, S, zeff) → 원자 전하,  dipole(pb, P, nuclei) → e·bohr
     espSetup(pb, P) + espAt(setup, nuclei, x, y, z) → 정전기 퍼텐셜(Eh/e) = Σ Z/|R−r| − Σ P ⟨μ|1/|r'−r||ν⟩
   기준: T. Helgaker, P. Jørgensen, J. Olsen, Molecular Electronic-Structure Theory (Wiley, 2000) 9.5장(Hermite 전개 E),
   9.9장(쿨롱 적분 R_tuv, Boys 함수). 값은 test/qc-basis.test.js가 PySCF 기준값과 비교한다. */

/* ---------- Hermite 전개 계수: 한 방향의 E[i][j][t] (i ≤ la, j ≤ lb, t ≤ i+j, 그리고 0인 t = i+j+1 자리까지) ---------- */
function hermiteE(la, lb, p, XPA, XPB, E00, out) {
  const T = la + lb + 2, J = lb + 1, at = (i, j, t) => (i * J + j) * T + t;
  out.fill(0, 0, (la + 1) * J * T);
  out[at(0, 0, 0)] = E00;
  const h = 1 / (2 * p);
  for (let i = 0; i <= la; i++) {
    if (i > 0) for (let t = 0; t <= i; t++) {   // E^{i,0} ← E^{i−1,0}
      let v = XPA * out[at(i - 1, 0, t)];
      if (t > 0) v += h * out[at(i - 1, 0, t - 1)];
      if (t + 1 <= i - 1) v += (t + 1) * out[at(i - 1, 0, t + 1)];
      out[at(i, 0, t)] = v;
    }
    for (let j = 1; j <= lb; j++) for (let t = 0; t <= i + j; t++) {   // E^{i,j} ← E^{i,j−1}
      let v = t <= i + j - 1 ? XPB * out[at(i, j - 1, t)] : 0;
      if (t > 0) v += h * out[at(i, j - 1, t - 1)];
      if (t + 1 <= i + j - 1) v += (t + 1) * out[at(i, j - 1, t + 1)];
      out[at(i, j, t)] = v;
    }
  }
  return at;
}
const EX = new Float64Array(9 * 9 * 9), EY = new Float64Array(9 * 9 * 9), EZ = new Float64Array(9 * 9 * 9);

// 껍질 쌍의 원시 함수 쌍마다 fn(p, P, Ex, Ey, Ez, at, w) 부르기 (w = 두 무게의 곱)
function eachPrimPair(A, B, fn) {
  const AB = [A.c[0] - B.c[0], A.c[1] - B.c[1], A.c[2] - B.c[2]], r2 = AB[0] * AB[0] + AB[1] * AB[1] + AB[2] * AB[2];
  for (let i = 0; i < A.a.length; i++) for (let j = 0; j < B.a.length; j++) {
    const a = A.a[i], b = B.a[j], p = a + b, mu = a * b / p;
    if (mu * r2 > 46) continue;
    const P = [(a * A.c[0] + b * B.c[0]) / p, (a * A.c[1] + b * B.c[1]) / p, (a * A.c[2] + b * B.c[2]) / p];
    const k = Math.exp(-mu * r2);
    // 세 방향 E00의 곱이 exp(−μ R²)가 되게 x에만 넣는다
    const at = hermiteE(A.l, B.l, p, P[0] - A.c[0], P[0] - B.c[0], k, EX);
    hermiteE(A.l, B.l, p, P[1] - A.c[1], P[1] - B.c[1], 1, EY);
    hermiteE(A.l, B.l, p, P[2] - A.c[2], P[2] - B.c[2], 1, EZ);
    fn(p, P, at, A.w[i] * B.w[j]);
  }
}

// 단항식 블록(nc_A × nc_B) → 함수 블록(nf_A × nf_B): U_A · M · U_Bᵀ
function toFunctions(A, B, M) {
  const out = new Float64Array(A.nf * B.nf);
  for (let f = 0; f < A.nf; f++) for (let g = 0; g < B.nf; g++) {
    let s = 0;
    for (let k = 0; k < A.nc; k++) { const u = A.U[f * A.nc + k]; if (!u) continue; for (let q = 0; q < B.nc; q++) { const v = B.U[g * B.nc + q]; if (v) s += u * v * M[k * B.nc + q]; } }
    out[f * B.nf + g] = s;
  }
  return out;
}

// 1전자 행렬 여러 개를 한꺼번에: kinds = ['S'] 또는 ['X','Y','Z'] (원점 O)
function oneElectron(pb, kinds, O) {
  const n = pb.nbf, mats = kinds.map(() => new Float64Array(n * n)), sh = pb.shells;
  for (let a = 0; a < sh.length; a++) for (let b = 0; b <= a; b++) {
    const A = sh[a], B = sh[b], blocks = kinds.map(() => new Float64Array(A.nc * B.nc));
    eachPrimPair(A, B, (p, P, at, w) => {
      const f = w * (Math.PI / p) ** 1.5;
      for (let k = 0; k < A.nc; k++) for (let q = 0; q < B.nc; q++) {
        const ix = at(A.cx[k], B.cx[q], 0), iy = at(A.cy[k], B.cy[q], 0), iz = at(A.cz[k], B.cz[q], 0);
        const sx = EX[ix], sy = EY[iy], sz = EZ[iz];
        kinds.forEach((kd, m) => {
          let v;
          if (kd === 'S') v = sx * sy * sz;
          else if (kd === 'X') v = (EX[ix + 1] + (P[0] - O[0]) * sx) * sy * sz;
          else if (kd === 'Y') v = sx * (EY[iy + 1] + (P[1] - O[1]) * sy) * sz;
          else v = sx * sy * (EZ[iz + 1] + (P[2] - O[2]) * sz);
          blocks[m][k * B.nc + q] += f * v;
        });
      }
    });
    blocks.forEach((M, m) => {
      const F = toFunctions(A, B, M), X = mats[m];
      for (let f = 0; f < A.nf; f++) for (let g = 0; g < B.nf; g++) { const v = F[f * B.nf + g]; X[(A.off + f) * n + B.off + g] = v; X[(B.off + g) * n + A.off + f] = v; }
    });
  }
  return mats;
}
// 쌍극자는 E^{ij}_1을 쓴다(i + j = 0이면 0: hermiteE가 t = i + j + 1 자리를 0으로 둔다)
export const overlap = pb => oneElectron(pb, ['S'])[0];
export const dipoleInts = (pb, O) => oneElectron(pb, ['X', 'Y', 'Z'], O || [0, 0, 0]);

/* ---------- 밀도 행렬, 직교 검사, Mulliken, 쌍극자 ---------- */
// sets: [{ C: Float64Array(nmo·nbf), occ: [...] }] (α·β를 따로 넣거나, 닫힌 껍질이면 점유 2인 한 벌)
export function densityMatrix(sets, nbf) {
  const P = new Float64Array(nbf * nbf);
  for (const s of sets) if (s) s.occ.forEach((o, i) => {
    if (!(o > 1e-10)) return;
    const c = s.C.subarray(i * nbf, (i + 1) * nbf);
    for (let m = 0; m < nbf; m++) { const v = o * c[m]; if (!v) continue; for (let k = 0; k < nbf; k++) P[m * nbf + k] += v * c[k]; }
  });
  return P;
}
// fchk 밀도(아래 삼각, 행 우선)를 꽉 찬 행렬로
export function fromLower(L, nbf) {
  const P = new Float64Array(nbf * nbf);
  let k = 0;
  for (let i = 0; i < nbf; i++) for (let j = 0; j <= i; j++) { P[i * nbf + j] = L[k]; P[j * nbf + i] = L[k]; k++; }
  return P;
}
// max |Cᵀ S C − I|: 점유 오비탈과 그 위 가상 몇 개(lim)만 본다(큰 기저에서 시간 절약)
export function orthoError(S, sets, nbf, lim = 12) {
  let err = 0;
  const SC = new Float64Array(nbf);
  for (const s of sets) {
    if (!s) continue;
    const nmo = s.occ.length, top = Math.min(nmo, s.occ.reduce((h, o, i) => (o > 0.5 ? i : h), -1) + 1 + lim);
    for (let j = 0; j < top; j++) {
      const cj = s.C.subarray(j * nbf, (j + 1) * nbf);
      for (let m = 0; m < nbf; m++) { let v = 0; for (let k = 0; k < nbf; k++) v += S[m * nbf + k] * cj[k]; SC[m] = v; }
      for (let i = 0; i <= j; i++) {
        const ci = s.C.subarray(i * nbf, (i + 1) * nbf);
        let v = 0; for (let m = 0; m < nbf; m++) v += ci[m] * SC[m];
        err = Math.max(err, Math.abs(v - (i === j ? 1 : 0)));
      }
    }
  }
  return err;
}
export const traceProduct = (P, S, nbf) => { let s = 0; for (let i = 0; i < nbf * nbf; i++) s += P[i] * S[i]; return s; };
export function mulliken(pb, P, S, zeff) {
  const n = pb.nbf, q = Float64Array.from(zeff);
  for (const sh of pb.shells) for (let f = sh.off; f < sh.off + sh.nf; f++) {
    let ps = 0; for (let k = 0; k < n; k++) ps += P[f * n + k] * S[k * n + f];
    q[sh.atom] -= ps;
  }
  return q;
}
// nuclei: [{ z(유효 핵전하), c:[x,y,z] bohr }]. 돌려주는 값 e·bohr (원점 O 기준; 중성 분자는 원점과 무관)
export function dipole(pb, P, nuclei, O) {
  O = O || [0, 0, 0];
  const n = pb.nbf, [X, Y, Z] = dipoleInts(pb, O), mu = [0, 0, 0];
  for (const a of nuclei) for (let d = 0; d < 3; d++) mu[d] += a.z * (a.c[d] - O[d]);
  [X, Y, Z].forEach((M, d) => { let s = 0; for (let i = 0; i < n * n; i++) s += P[i] * M[i]; mu[d] -= s; });
  return mu;
}

/* ---------- Boys 함수 F_n(T) ---------- */
const BN = 22, BT = 40, BH = 0.05, BK = Math.round(BT / BH);
const BOYS = new Float64Array((BK + 1) * (BN + 1));
(function table() {
  for (let k = 0; k <= BK; k++) {
    const T = k * BH;
    for (let n = 0; n <= BN; n++) {
      // F_n(T) = e^{−T} Σ_i (2T)^i / ((2n+1)(2n+3)…(2n+2i+1))
      let term = 1 / (2 * n + 1), s = term;
      for (let i = 1; i < 400; i++) { term *= 2 * T / (2 * n + 2 * i + 1); s += term; if (term < s * 1e-17) break; }
      BOYS[k * (BN + 1) + n] = Math.exp(-T) * s;
    }
  }
})();
const FACT = [1, 1, 2, 6, 24, 120, 720];
// out[0..nmax] = F_0..F_nmax (nmax ≤ 16)
export function boys(nmax, T, out) {
  if (T >= BT) {
    const e = Math.exp(-T);
    out[0] = 0.5 * Math.sqrt(Math.PI / T);
    for (let n = 0; n < nmax; n++) out[n + 1] = ((2 * n + 1) * out[n] - e) / (2 * T);
    return out;
  }
  const k = Math.round(T / BH), d = T - k * BH, row = k * (BN + 1);
  let v = 0, pw = 1;
  for (let j = 0; j <= 5; j++) { v += BOYS[row + nmax + j] * pw / FACT[j]; pw *= -d; }
  out[nmax] = v;
  if (nmax > 0) { const e = Math.exp(-T); for (let n = nmax; n > 0; n--) out[n - 1] = (2 * T * out[n] + e) / (2 * n - 1); }
  return out;
}

/* ---------- ESP: 원시 함수 쌍마다 Hermite 밀도 D_tuv를 미리 모아 두고, 점마다 Σ (2π/p) D_tuv R_tuv ---------- */
const tuvList = L => { const r = []; for (let t = 0; t <= L; t++) for (let u = 0; u <= L - t; u++) for (let v = 0; v <= L - t - u; v++) r.push([t, u, v]); return r; };
const TUV = Array.from({ length: 9 }, (_, L) => tuvList(L));
export function espSetup(pb, P) {
  const n = pb.nbf, sh = pb.shells, pairs = [];
  for (let a = 0; a < sh.length; a++) for (let b = 0; b <= a; b++) {
    const A = sh[a], B = sh[b], L = A.l + B.l, list = TUV[L];
    // W_kq = Σ_fg P_fg U_A[f,k] U_B[g,q] (겹치지 않는 껍질 쌍은 두 번 센다)
    const W = new Float64Array(A.nc * B.nc), dup = a === b ? 1 : 2;
    let wmax = 0;
    for (let f = 0; f < A.nf; f++) for (let g = 0; g < B.nf; g++) {
      const pfg = dup * P[(A.off + f) * n + B.off + g];
      if (!pfg) continue;
      for (let k = 0; k < A.nc; k++) { const u = A.U[f * A.nc + k]; if (!u) continue; for (let q = 0; q < B.nc; q++) { const v = B.U[g * B.nc + q]; if (v) W[k * B.nc + q] += pfg * u * v; } }
    }
    for (let i = 0; i < W.length; i++) wmax = Math.max(wmax, Math.abs(W[i]));
    if (wmax < 1e-14) continue;
    eachPrimPair(A, B, (p, Pc, at, w) => {
      const D = new Float64Array(list.length);
      let dmax = 0;
      list.forEach(([t, u, v], m) => {
        let s = 0;
        for (let k = 0; k < A.nc; k++) for (let q = 0; q < B.nc; q++) {
          const wk = W[k * B.nc + q]; if (!wk) continue;
          const ax = A.cx[k], bx = B.cx[q], ay = A.cy[k], by = B.cy[q], az = A.cz[k], bz = B.cz[q];
          if (t > ax + bx || u > ay + by || v > az + bz) continue;
          s += wk * EX[at(ax, bx, t)] * EY[at(ay, by, u)] * EZ[at(az, bz, v)];
        }
        D[m] = s * w * 2 * Math.PI / p;
        dmax = Math.max(dmax, Math.abs(D[m]));
      });
      if (dmax > 1e-13) pairs.push({ p, x: Pc[0], y: Pc[1], z: Pc[2], L, D });
    });
  }
  // 같은 L끼리 모아 두면 점마다 R 계산 틀을 덜 바꾼다
  pairs.sort((u, v) => u.L - v.L);
  return { pairs, nbf: n };
}
const FB = new Float64Array(24), RB = Array.from({ length: 9 }, (_, L) => new Float64Array((L + 1) ** 4));
// R^0_tuv (t+u+v ≤ L) 계산 → R0[m] (TUV[L] 순서)
function hermiteR(L, p, X, Y, Z, R0) {
  const T = p * (X * X + Y * Y + Z * Z);
  boys(L, T, FB);
  if (L === 0) { R0[0] = FB[0]; return; }
  const N = L + 1, buf = RB[L], ix = (nn, t, u, v) => ((nn * N + t) * N + u) * N + v;
  let f = 1;
  for (let nn = 0; nn <= L; nn++) { buf[ix(nn, 0, 0, 0)] = f * FB[nn]; f *= -2 * p; }
  // 차수를 높여 가며: R^{n}_{t+1,u,v} = t R^{n+1}_{t−1,u,v} + X R^{n+1}_{t,u,v} (u, v도 같게)
  for (let s = 1; s <= L; s++) for (let nn = 0; nn <= L - s; nn++) for (let t = 0; t <= s; t++) for (let u = 0; u <= s - t; u++) {
    const v = s - t - u;
    let val;
    if (t > 0) val = (t > 1 ? (t - 1) * buf[ix(nn + 1, t - 2, u, v)] : 0) + X * buf[ix(nn + 1, t - 1, u, v)];
    else if (u > 0) val = (u > 1 ? (u - 1) * buf[ix(nn + 1, t, u - 2, v)] : 0) + Y * buf[ix(nn + 1, t, u - 1, v)];
    else val = (v > 1 ? (v - 1) * buf[ix(nn + 1, t, u, v - 2)] : 0) + Z * buf[ix(nn + 1, t, u, v - 1)];
    buf[ix(nn, t, u, v)] = val;
  }
  const list = TUV[L];
  for (let m = 0; m < list.length; m++) { const [t, u, v] = list[m]; R0[m] = buf[ix(0, t, u, v)]; }
}
const R0B = new Float64Array(165);
// 전자가 만드는 퍼텐셜 Σ P ⟨μ|1/|r'−r||ν⟩ (양수)
export function espElectronic(setup, x, y, z) {
  let s = 0;
  const ps = setup.pairs;
  for (let i = 0; i < ps.length; i++) {
    const q = ps[i], X = q.x - x, Y = q.y - y, Z = q.z - z;
    if (q.L === 0) { boys(0, q.p * (X * X + Y * Y + Z * Z), FB); s += q.D[0] * FB[0]; continue; }
    hermiteR(q.L, q.p, X, Y, Z, R0B);
    const D = q.D;
    for (let m = 0; m < D.length; m++) s += D[m] * R0B[m];
  }
  return s;
}
// nuclei: [{ z, c }] bohr. 핵 바로 위는 무한대라 아주 가까우면 건너뛴다
export function espAt(setup, nuclei, x, y, z) {
  let v = 0;
  for (const a of nuclei) { const d = Math.hypot(a.c[0] - x, a.c[1] - y, a.c[2] - z); if (d > 1e-8) v += a.z / d; }
  return v - espElectronic(setup, x, y, z);
}
