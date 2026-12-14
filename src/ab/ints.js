/* ab/ints.js — 비경험 계산의 적분 (McMurchie–Davidson): 겹침 S, 운동 에너지 T, 핵 인력 V, 2전자 반발 (ab|cd)
   기저는 ab/basis.js(Cartesian, 성분마다 정규화) → qc/basis.js prepBasis로 준비한 것. 행렬은 nbf×nbf 행 우선 Float64Array.
   2전자 적분은 껍질 쌍 자료(원시 함수 쌍마다 Hermite 전개 E^{ab}_{tuv})를 한 번 만들어 두고 껍질 네 개 묶음마다 계산한다.
     (ab|cd) = Σ_pq 2π^{5/2}/(pq√(p+q)) Σ_tuv E^{ab}_{tuv} Σ_τνφ (−1)^{τ+ν+φ} E^{cd}_{τνφ} R_{t+τ,u+ν,v+φ}(pq/(p+q), P−Q)
   Schwarz 부등식 |(ab|cd)| ≤ √(ab|ab)·√(cd|cd) 로 작은 묶음을 건너뛴다.
   기준: Helgaker, Jørgensen, Olsen, Molecular Electronic-Structure Theory 9.5·9.9장. 값은 test/ab-*.test.js가 PySCF와 비교한다. */
import { boys } from '../qc/ints.js';

export const TUV = [];
export const TUV_IDX = [];   // TUV_IDX[L][m] = [t,u,v]
for (let L = 0; L <= 12; L++) { const r = []; for (let t = 0; t <= L; t++) for (let u = 0; u <= L - t; u++) for (let v = 0; v <= L - t - u; v++) r.push([t, u, v]); TUV_IDX.push(r); TUV.push(r.length); }

/* 한 방향의 Hermite 계수 E^{ij}_t (i ≤ la, j ≤ lb, t ≤ i+j). 돌려주는 배열의 자리: (i·(lb+1) + j)·(la+lb+1) + t */
export function herm1(la, lb, p, XPA, XPB, E00) {
  const T = la + lb + 1, J = lb + 1, E = new Float64Array((la + 1) * J * T), h = 1 / (2 * p);
  const at = (i, j, t) => (i * J + j) * T + t;
  E[0] = E00;
  for (let i = 0; i <= la; i++) {
    if (i > 0) for (let t = 0; t <= i; t++) {
      let v = t <= i - 1 ? XPA * E[at(i - 1, 0, t)] : 0;
      if (t > 0) v += h * E[at(i - 1, 0, t - 1)];
      if (t + 1 <= i - 1) v += (t + 1) * E[at(i - 1, 0, t + 1)];
      E[at(i, 0, t)] = v;
    }
    for (let j = 1; j <= lb; j++) for (let t = 0; t <= i + j; t++) {
      let v = t <= i + j - 1 ? XPB * E[at(i, j - 1, t)] : 0;
      if (t > 0) v += h * E[at(i, j - 1, t - 1)];
      if (t + 1 <= i + j - 1) v += (t + 1) * E[at(i, j - 1, t + 1)];
      E[at(i, j, t)] = v;
    }
  }
  return E;
}

/* R^0_{tuv}(a, X, Y, Z) for t+u+v ≤ L → buf의 앞 (L+1)³ 자리 ((t·N+u)·N+v, N = L+1). buf 크기는 (L+1)⁴ 이상 */
const FB = new Float64Array(32);
export function rTable(L, a, X, Y, Z, buf) {
  const N = L + 1, N3 = N * N * N;
  boys(L, a * (X * X + Y * Y + Z * Z), FB);
  let f = 1;
  for (let n = 0; n <= L; n++) { buf[n * N3] = f * FB[n]; f *= -2 * a; }
  for (let s = 1; s <= L; s++) for (let n = 0; n <= L - s; n++) {
    const o = n * N3, o1 = o + N3;
    for (let t = 0; t <= s; t++) for (let u = 0; u <= s - t; u++) {
      const v = s - t - u;
      let val;
      if (t > 0) val = (t > 1 ? (t - 1) * buf[o1 + ((t - 2) * N + u) * N + v] : 0) + X * buf[o1 + ((t - 1) * N + u) * N + v];
      else if (u > 0) val = (u > 1 ? (u - 1) * buf[o1 + (t * N + u - 2) * N + v] : 0) + Y * buf[o1 + (t * N + u - 1) * N + v];
      else val = (v > 1 ? (v - 1) * buf[o1 + (t * N + u) * N + v - 2] : 0) + Z * buf[o1 + (t * N + u) * N + v - 1];
      buf[o + (t * N + u) * N + v] = val;
    }
  }
}

/* ---------- 1전자 적분 ---------- */
const SQPI3 = Math.PI ** 1.5;
// 껍질 쌍마다 원시 쌍을 돌며 블록 fn(A, B, block)을 채운다
function oneBody(pb, fill) {
  const n = pb.nbf, out = new Float64Array(n * n), sh = pb.shells;
  for (let a = 0; a < sh.length; a++) for (let b = 0; b <= a; b++) {
    const A = sh[a], B = sh[b], blk = new Float64Array(A.nc * B.nc);
    const ABx = A.c[0] - B.c[0], ABy = A.c[1] - B.c[1], ABz = A.c[2] - B.c[2], r2 = ABx * ABx + ABy * ABy + ABz * ABz;
    for (let i = 0; i < A.a.length; i++) for (let j = 0; j < B.a.length; j++) {
      const ea = A.a[i], eb = B.a[j], p = ea + eb, mu = ea * eb / p;
      if (mu * r2 > 46) continue;
      const P = [(ea * A.c[0] + eb * B.c[0]) / p, (ea * A.c[1] + eb * B.c[1]) / p, (ea * A.c[2] + eb * B.c[2]) / p];
      fill(A, B, blk, { ea, eb, p, P, K: A.w[i] * B.w[j] * Math.exp(-mu * r2) });
    }
    for (let f = 0; f < A.nf; f++) for (let g = 0; g < B.nf; g++) {
      const v = blk[f * B.nc + g] * A.U[f * A.nc + f] * B.U[g * B.nc + g];
      out[(A.off + f) * n + B.off + g] = v; out[(B.off + g) * n + A.off + f] = v;
    }
  }
  return out;
}

export function overlapMat(pb) {
  return oneBody(pb, (A, B, blk, { p, P, K }) => {
    const la = A.l, lb = B.l, J = lb + 1, T = la + lb + 1;
    const E = [0, 1, 2].map(d => herm1(la, lb, p, P[d] - A.c[d], P[d] - B.c[d], 1));
    const f = K * (Math.PI / p) ** 1.5;
    for (let k = 0; k < A.nc; k++) for (let m = 0; m < B.nc; m++)
      blk[k * B.nc + m] += f * E[0][(A.cx[k] * J + B.cx[m]) * T] * E[1][(A.cy[k] * J + B.cy[m]) * T] * E[2][(A.cz[k] * J + B.cz[m]) * T];
  });
}

export function kineticMat(pb) {
  return oneBody(pb, (A, B, blk, { eb, p, P, K }) => {
    const la = A.l, lb = B.l + 2, J = lb + 1, T = la + lb + 1;
    const E = [0, 1, 2].map(d => herm1(la, lb, p, P[d] - A.c[d], P[d] - B.c[d], 1));
    const s1 = (d, i, j) => (j < 0 ? 0 : E[d][(i * J + j) * T]);
    const t1 = (d, i, j) => -0.5 * (j * (j - 1) * s1(d, i, j - 2) - 2 * eb * (2 * j + 1) * s1(d, i, j) + 4 * eb * eb * s1(d, i, j + 2));
    const f = K * (Math.PI / p) ** 1.5;
    for (let k = 0; k < A.nc; k++) for (let m = 0; m < B.nc; m++) {
      const ax = A.cx[k], ay = A.cy[k], az = A.cz[k], bx = B.cx[m], by = B.cy[m], bz = B.cz[m];
      const sx = s1(0, ax, bx), sy = s1(1, ay, by), sz = s1(2, az, bz);
      blk[k * B.nc + m] += f * (t1(0, ax, bx) * sy * sz + sx * t1(1, ay, by) * sz + sx * sy * t1(2, az, bz));
    }
  });
}

// 핵 인력 V = −Σ_C Z_C ⟨a|1/|r−C||b⟩. nuclei: [{ z, c:[x,y,z] bohr }]
const RB1 = new Float64Array(13 ** 4);
export function nuclearMat(pb, nuclei) {
  return oneBody(pb, (A, B, blk, { p, P, K }) => {
    const la = A.l, lb = B.l, L = la + lb, J = lb + 1, T = L + 1, N = L + 1;
    const E = [0, 1, 2].map(d => herm1(la, lb, p, P[d] - A.c[d], P[d] - B.c[d], 1));
    const f = -K * 2 * Math.PI / p, list = TUV_IDX[L];
    const Rs = new Float64Array(list.length);
    for (const C of nuclei) {
      rTable(L, p, P[0] - C.c[0], P[1] - C.c[1], P[2] - C.c[2], RB1);
      for (let m = 0; m < list.length; m++) { const [t, u, v] = list[m]; Rs[m] += C.z * RB1[(t * N + u) * N + v]; }
    }
    for (let k = 0; k < A.nc; k++) for (let m = 0; m < B.nc; m++) {
      const ox = (A.cx[k] * J + B.cx[m]) * T, oy = (A.cy[k] * J + B.cy[m]) * T, oz = (A.cz[k] * J + B.cz[m]) * T;
      let s = 0;
      for (let q = 0; q < list.length; q++) {
        const [t, u, v] = list[q];
        if (t > A.cx[k] + B.cx[m] || u > A.cy[k] + B.cy[m] || v > A.cz[k] + B.cz[m]) continue;
        s += E[0][ox + t] * E[1][oy + u] * E[2][oz + v] * Rs[q];
      }
      blk[k * B.nc + m] += f * s;
    }
  });
}

export function nuclearRepulsion(nuclei) {
  let e = 0;
  for (let i = 0; i < nuclei.length; i++) for (let j = 0; j < i; j++) {
    const a = nuclei[i].c, b = nuclei[j].c;
    e += nuclei[i].z * nuclei[j].z / Math.hypot(a[0] - b[0], a[1] - b[1], a[2] - b[2]);
  }
  return e;
}

/* ---------- 2전자 적분 ---------- */
/* ERI용 껍질: 같은 원자에서 지수가 같은 s 껍질과 p 껍질을 하나(SP 껍질)로 묶어 R 표를 한 번만 만든다(Pople 기저의 sp 껍질).
   성분마다 { x, y, z(지수), w(원시 함수별 무게: 정규화·묶음 계수 포함), f(전체 함수 번호) } */
const sameExps = (a, b) => a.length === b.length && a.every((v, i) => v === b[i]);
export function eriShells(pb) {
  const sh = pb.shells, used = new Uint8Array(sh.length), out = [];
  const comp = (G, k) => ({ x: G.cx[k], y: G.cy[k], z: G.cz[k], w: Float64Array.from(G.w, v => v * G.U[k * G.nc + k]), f: G.off + k });
  for (let s = 0; s < sh.length; s++) {
    if (used[s]) continue;
    const A = sh[s], group = [A];
    used[s] = 1;
    if (A.l === 0) for (let t = s + 1; t < sh.length; t++) {
      const B = sh[t];
      if (!used[t] && B.l === 1 && B.atom === A.atom && sameExps(A.a, B.a)) { group.push(B); used[t] = 1; break; }
    }
    const comps = [];
    for (const G of group) for (let k = 0; k < G.nc; k++) comps.push(comp(G, k));
    out.push({ c: A.c, a: A.a, l: group[group.length - 1].l, atom: A.atom, comps, nc: comps.length, f: Int32Array.from(comps, q => q.f), sp: group.length > 1 });
  }
  return out;
}

// 껍질 쌍 자료: 원시 쌍 k마다 P[5k..] = p, Px, Py, Pz, emax 와 E (성분 쌍마다 0이 아닐 수 있는 Hermite 자리만 압축: ptr·col)
export function shellPair(A, B) {
  const L = A.l + B.l, nh = TUV[L], list = TUV_IDX[L], ncA = A.nc, ncB = B.nc, nab = ncA * ncB, J = B.l + 1, T = L + 1;
  // 구조상 0이 아닌 자리: 성분 쌍 (a, b)의 t ≤ ax+bx, u ≤ ay+by, v ≤ az+bz
  const ptr = new Int32Array(nab + 1), cols = [];
  for (let k = 0; k < ncA; k++) for (let m = 0; m < ncB; m++) {
    const ca = A.comps[k], cb = B.comps[m];
    for (let q = 0; q < nh; q++) { const tq = list[q]; if (tq[0] <= ca.x + cb.x && tq[1] <= ca.y + cb.y && tq[2] <= ca.z + cb.z) cols.push(q); }
    ptr[k * ncB + m + 1] = cols.length;
  }
  const col = Int32Array.from(cols), nnz = col.length;
  const ABx = A.c[0] - B.c[0], ABy = A.c[1] - B.c[1], ABz = A.c[2] - B.c[2], r2 = ABx * ABx + ABy * ABy + ABz * ABz;
  const P = [], Es = [], ia = [], ja = [];
  for (let i = 0; i < A.a.length; i++) for (let j = 0; j < B.a.length; j++) {
    const ea = A.a[i], eb = B.a[j], p = ea + eb, mu = ea * eb / p;
    if (mu * r2 > 40) continue;
    const K = Math.exp(-mu * r2);
    const Px = (ea * A.c[0] + eb * B.c[0]) / p, Py = (ea * A.c[1] + eb * B.c[1]) / p, Pz = (ea * A.c[2] + eb * B.c[2]) / p;
    const Ex = herm1(A.l, B.l, p, Px - A.c[0], Px - B.c[0], 1), Ey = herm1(A.l, B.l, p, Py - A.c[1], Py - B.c[1], 1), Ez = herm1(A.l, B.l, p, Pz - A.c[2], Pz - B.c[2], 1);
    const E = new Float64Array(nnz);
    let emax = 0;
    for (let k = 0; k < ncA; k++) for (let m = 0; m < ncB; m++) {
      const ca = A.comps[k], cb = B.comps[m], u = K * ca.w[i] * cb.w[j], r = k * ncB + m;
      if (u === 0) continue;
      const ox = (ca.x * J + cb.x) * T, oy = (ca.y * J + cb.y) * T, oz = (ca.z * J + cb.z) * T;
      for (let z = ptr[r]; z < ptr[r + 1]; z++) {
        const tq = list[col[z]], v = u * Ex[ox + tq[0]] * Ey[oy + tq[1]] * Ez[oz + tq[2]];
        E[z] = v;
        if (Math.abs(v) > emax) emax = Math.abs(v);
      }
    }
    if (emax < 1e-18) continue;
    P.push(p, Px, Py, Pz, emax); Es.push(E); ia.push(i); ja.push(j);
  }
  const np = Es.length, E = new Float64Array(np * nnz);
  Es.forEach((e, k) => E.set(e, k * nnz));
  return { A, B, L, nh, nab, np, P: Float64Array.from(P), E, stride: nnz, ptr, col, ia, ja };
}

// 바깥 쌍 (L1, L2)의 Hermite 지표 짝 → R 표 자리(부호 포함: 음수면 −)
const MAPS = new Map();
function hmap(L1, L2) {
  const key = L1 * 16 + L2;
  if (MAPS.has(key)) return MAPS.get(key);
  const L = L1 + L2, N = L + 1, a = TUV_IDX[L1], b = TUV_IDX[L2];
  const idx = new Int32Array(a.length * b.length), sgn = new Float64Array(a.length * b.length);
  a.forEach(([t, u, v], i) => b.forEach(([t2, u2, v2], j) => { idx[i * b.length + j] = ((t + t2) * N + u + u2) * N + v + v2; sgn[i * b.length + j] = (t2 + u2 + v2) % 2 ? -1 : 1; }));
  const m = { idx, sgn };
  MAPS.set(key, m);
  return m;
}

const RB = new Float64Array(14 ** 4), ZB = new Float64Array(220 * 400), MB = new Float64Array(220 * 220);
const PI52 = 2 * Math.PI ** 2.5;
export const PRIM_TOL = 1e-15;
/* 껍질 쌍 두 개 → out[(ab)·ncd + (cd)] (성분 순서) */
export function eriBlock(P1, P2, out) {
  const nab = P1.nab, ncd = P2.nab, nh1 = P1.nh, nh2 = P2.nh, L = P1.L + P2.L, s1 = P1.stride, s2 = P2.stride;
  const A = P1.P, B = P2.P, E1 = P1.E, E2 = P2.E;
  out.fill(0, 0, nab * ncd);
  if (L === 0) {
    let s = 0;
    for (let a = 0; a < P1.np; a++) {
      const p = A[5 * a], ax = A[5 * a + 1], ay = A[5 * a + 2], az = A[5 * a + 3], ea = E1[a];
      for (let b = 0; b < P2.np; b++) {
        const q = B[5 * b], X = ax - B[5 * b + 1], Y = ay - B[5 * b + 2], Z = az - B[5 * b + 3], pq = p + q;
        boys(0, p * q / pq * (X * X + Y * Y + Z * Z), FB);
        s += PI52 / (p * q * Math.sqrt(pq)) * ea * E2[b] * FB[0];
      }
    }
    out[0] = s;
    return out;
  }
  const { idx, sgn } = hmap(P1.L, P2.L), NH = nh1 * nh2, p1 = P1.ptr, c1 = P1.col, p2 = P2.ptr, c2 = P2.col;
  for (let a = 0; a < P1.np; a++) {
    const p = A[5 * a], ax = A[5 * a + 1], ay = A[5 * a + 2], az = A[5 * a + 3], ema = A[5 * a + 4], ao = a * s1;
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
    for (let ab = 0; ab < nab; ab++) {
      const oo = ab * ncd;
      for (let z = p1[ab], ze = p1[ab + 1]; z < ze; z++) {
        const e = E1[ao + z];
        if (e === 0) continue;
        const zo = c1[z] * ncd;
        for (let cd = 0; cd < ncd; cd++) out[oo + cd] += e * ZB[zo + cd];
      }
    }
  }
  return out;
}

/* 엔진: ERI 껍질, 껍질 쌍 자료(a ≥ b), Schwarz 값 */
export function eriEngine(pb) {
  const sh = eriShells(pb), pairs = [], Q = [];
  let maxBlock = 0;
  for (let a = 0; a < sh.length; a++) for (let b = 0; b <= a; b++) {
    const P = shellPair(sh[a], sh[b]);
    P.a = a; P.b = b;
    pairs.push(P);
    maxBlock = Math.max(maxBlock, P.nab);
  }
  const buf = new Float64Array(maxBlock * maxBlock);
  for (const P of pairs) {
    if (!P.np) { Q.push(0); continue; }
    eriBlock(P, P, buf);
    let m = 0;
    for (let i = 0; i < P.nab; i++) m = Math.max(m, Math.abs(buf[i * P.nab + i]));
    Q.push(Math.sqrt(m));
  }
  return { pb, shells: sh, pairs, Q: Float64Array.from(Q), buf, maxBlock };
}

/* J·K 만들기. dens: 밀도 행렬 목록(대칭). 돌려주는 값 { J: Σ_D J(D), K: [K(D)…] (wantK면) }
   고유한 껍질 묶음 (ab|cd) (a≥b, c≥d, ab≥cd)만 계산하고 겹친 횟수(deg)를 곱한 뒤 마지막에 대칭화한다.
     J_ab += D_cd·v, J_cd += D_ab·v → J = ¼(J + Jᵀ);  K_ac += D_bd·v, K_bd += D_ac·v, K_ad += D_bc·v, K_bc += D_ad·v → K = ⅛(K + Kᵀ)
   opt.tol: Schwarz 한계(기본 1e-12). opt.store: 계산한 블록을 담아 둘 저장소({ blocks: Map }) — 다시 부르면 그것을 쓴다 */
export function buildJK(eng, dens, wantK = true, opt = {}) {
  const n = eng.pb.nbf, np = eng.pairs.length, tol = opt.tol != null ? opt.tol : 1e-12;
  const Dt = new Float64Array(n * n);
  for (const D of dens) for (let i = 0; i < n * n; i++) Dt[i] += D[i];
  const J = new Float64Array(n * n), Ks = wantK ? dens.map(() => new Float64Array(n * n)) : [], nk = Ks.length;
  const buf = eng.buf, store = opt.store;
  for (let k1 = 0; k1 < np; k1++) {
    const P1 = eng.pairs[k1], q1 = eng.Q[k1];
    if (!P1.np) continue;
    const fA = P1.A.f, fB = P1.B.f, nb = fB.length, s12 = P1.a === P1.b ? 1 : 2;
    for (let k2 = 0; k2 <= k1; k2++) {
      if (q1 * eng.Q[k2] < tol) continue;
      const P2 = eng.pairs[k2];
      const fC = P2.A.f, fD = P2.B.f, nd = fD.length, ncd = P2.nab, deg = s12 * (P2.a === P2.b ? 1 : 2) * (k1 === k2 ? 1 : 2);
      let blk;
      if (store) {
        const key = k1 * np + k2;
        blk = store.blocks.get(key);
        if (!blk) { eriBlock(P1, P2, buf); blk = buf.slice(0, P1.nab * ncd); store.blocks.set(key, blk); }
      } else blk = eriBlock(P1, P2, buf);
      for (let x = 0; x < fA.length; x++) for (let y = 0; y < nb; y++) {
        const ia = fA[x] * n, ib = fB[y] * n, iaa = fA[x], ibb = fB[y], row = (x * nb + y) * ncd;
        const dab = Dt[ia + ibb];
        let jab = 0;
        for (let z = 0; z < fC.length; z++) {
          const ic = fC[z], icn = ic * n;
          for (let u = 0; u < nd; u++) {
            const v = blk[row + z * nd + u];
            if (v === 0) continue;
            const id = fD[u], w = v * deg;
            jab += Dt[icn + id] * w;
            J[icn + id] += dab * w;
            for (let m = 0; m < nk; m++) {
              const K = Ks[m], Dm = dens[m];
              K[ia + ic] += Dm[ib + id] * w;
              K[ib + id] += Dm[ia + ic] * w;
              K[ia + id] += Dm[ib + ic] * w;
              K[ib + ic] += Dm[ia + id] * w;
            }
          }
        }
        J[ia + ibb] += jab;
      }
    }
  }
  const sym = (M, f) => { for (let i = 0; i < n; i++) for (let j = 0; j <= i; j++) { const v = f * (M[i * n + j] + M[j * n + i]); M[i * n + j] = M[j * n + i] = v; } };
  sym(J, 0.25);
  for (const K of Ks) sym(K, 0.125);
  return { J, K: Ks };
}
export const hmapPublic = hmap;
