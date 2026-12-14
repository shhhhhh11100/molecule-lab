/* ab/dft.js — DFT 수치 적분: 분자 격자, 격자 위 기저 함수 값, 교환·상관 에너지와 퍼텐셜 행렬, 기울기
   격자는 PySCF 기본값(grids.level = 3)과 같게 만든다 — 그래야 에너지가 PySCF와 1e-6 Eh 안에서 같다.
     지름: Treutler–Ahlrichs M4 (J. Chem. Phys. 102, 346 (1995)), 원소별 ξ. 점 수: 1주기 50, 2주기 75, 3주기 80, 4·5주기 90·95
     각도: Lebedev 302(1·2주기)·434(3주기 이상), NWChem 가지치기(지름에 따라 50·86·…)
     나누기: Becke (J. Chem. Phys. 88, 2547 (1988)) 3번 다듬기 + Treutler 원자 크기 보정(Bragg 반지름의 제곱근, 계수 ±0.5로 자름)
   교환·상관 퍼텐셜: V^σ_μν = Σ_p w_p [ ∂e/∂ρσ φμφν + (2 ∂e/∂σσσ ∇ρσ + ∂e/∂σαβ ∇ρσ')·∇(φμφν) ]
   기울기(격자 무게의 미분은 넣지 않음, PySCF 기본값과 같음):
     dE_xc/dA = −2 Σ_σ Σ_{μ∈A} Σ_ν P^σ_μν Σ_p w_p [ vρ ∂φμ φν + Γσ·(∇∂φμ φν + ∂φμ ∇φν) ],  Γσ = 2 vσσ ∇ρσ + vσσ' ∇ρσ' */
import { LEBEDEV } from './lebedev.js';
import { FUNCTIONALS } from './xc.js';

// PySCF pyscf.data.radii.BRAGG (bohr)와 pyscf.dft.radi._treutler_ahlrichs_xi
const BRAGG = { 1: 0.6614041435977716, 2: 2.645616574391086, 3: 2.7401028806193395, 4: 1.984212430793315, 5: 1.6062672058803025, 6: 1.322808287195543, 7: 1.2283219809672903, 8: 1.133835674739037, 9: 0.9448630622825309, 10: 2.8345891868475928, 11: 3.4015070242171115, 12: 2.8345891868475928, 13: 2.3621576557063273, 14: 2.0786987370215684, 15: 1.8897261245650618, 16: 1.8897261245650618, 17: 1.8897261245650618, 18: 3.4015070242171115, 35: 2.1731850432498208, 53: 2.645616574391086 };
const XI = { 1: 0.8, 2: 0.9, 3: 1.8, 4: 1.4, 5: 1.3, 6: 1.1, 7: 0.9, 8: 0.9, 9: 0.9, 10: 0.9, 11: 1.4, 12: 1.3, 13: 1.3, 14: 1.2, 15: 1.1, 16: 1.0, 17: 1.0, 18: 1.0, 35: 0.9, 53: 1.15 };
const LEB_NGRID = [38, 50, 74, 86, 110, 146, 170, 194, 230, 266, 302, 350, 434, 590, 770, 974, 1202, 1454, 1730, 2030, 2354, 2702, 3074, 3470, 3890, 4334, 4802, 5294, 5810];
const period = z => (z <= 2 ? 0 : z <= 10 ? 1 : z <= 18 ? 2 : z <= 36 ? 3 : 4);
const NRAD = [50, 75, 80, 90, 95], NANG = [302, 302, 434, 434, 434];

// Lebedev 대표 점 → 모든 점 [x, y, z, w(합 1)]
const ANG = new Map();
function angular(n) {
  if (ANG.has(n)) return ANG.get(n);
  const pts = [];
  for (const [a, b, c, w] of LEBEDEV[n]) {
    const seen = new Set();
    for (const [x, y, z] of [[a, b, c], [a, c, b], [b, a, c], [b, c, a], [c, a, b], [c, b, a]]) for (const sx of [1, -1]) for (const sy of [1, -1]) for (const sz of [1, -1]) {
      const p = [x * sx, y * sy, z * sz], key = p.map(v => Math.round(v * 1e12)).join(',');
      if (seen.has(key)) continue;
      seen.add(key);
      pts.push([p[0], p[1], p[2], w]);
    }
  }
  if (pts.length !== n) throw new Error('lebedev ' + n);
  ANG.set(n, pts);
  return pts;
}

function treutler(n, z) {
  const xi = XI[z] || 1, r = new Float64Array(n), dr = new Float64Array(n), step = Math.PI / (n + 1), ln2 = xi / Math.log(2);
  for (let i = 0; i < n; i++) {
    const x = Math.cos((i + 1) * step);
    r[n - 1 - i] = -ln2 * (1 + x) ** 0.6 * Math.log((1 - x) / 2);
    dr[n - 1 - i] = step * Math.sin((i + 1) * step) * ln2 * (1 + x) ** 0.6 * (-0.6 / (1 + x) * Math.log((1 - x) / 2) + 1 / (1 - x));
  }
  return { r, dr };
}
function nwchemPrune(z, r, nang) {
  const alphas = [[0.25, 0.5, 1.0, 4.5], [0.1667, 0.5, 0.9, 3.5], [0.1, 0.4, 0.8, 2.5]];
  const ng = LEB_NGRID;   // [38, 50, 74, 86, …]  (PySCF LEBEDEV_NGRID[4:])
  const idx = ng.indexOf(nang), lebl = [1, 3, idx - 1, idx, idx - 1];
  const ra = BRAGG[z] + 1e-200, al = z <= 2 ? alphas[0] : z <= 10 ? alphas[1] : alphas[2];
  return Array.from(r, rr => { let place = 0; for (const a of al) if (rr / ra > a) place++; return ng[lebl[place]]; });
}

/* 분자 격자: nuclei [{ z, c }] (bohr) → { x, y, z, w (Float64Array), blocks: [{ s, e, c:[..], r }] } */
export function molGrid(nuclei) {
  const N = nuclei.length, R = nuclei.map(a => a.c);
  const rad = nuclei.map(a => Math.sqrt(BRAGG[a.z] || 2)), aij = new Float64Array(N * N), dinv = new Float64Array(N * N);
  for (let i = 0; i < N; i++) for (let j = 0; j < N; j++) {
    let a = 0.25 * (rad[j] / rad[i] - rad[i] / rad[j]);
    a = Math.max(-0.5, Math.min(0.5, a));
    aij[i * N + j] = a;
    if (i !== j) dinv[i * N + j] = 1 / Math.hypot(R[i][0] - R[j][0], R[i][1] - R[j][1], R[i][2] - R[j][2]);
  }
  const X = [], Y = [], Z = [], W = [], blocks = [];
  const pb = new Float64Array(N), dist = new Float64Array(N);
  nuclei.forEach((at, ia) => {
    const per = period(at.z), nr = NRAD[per], { r, dr } = treutler(nr, at.z), angs = nwchemPrune(at.z, r, NANG[per]);
    for (let k = 0; k < nr; k++) {
      const pts = angular(angs[k]), vol = 4 * Math.PI * r[k] * r[k] * dr[k];
      // 팔분면마다 블록
      const oct = Array.from({ length: 8 }, () => []);
      for (const p of pts) oct[(p[0] < 0 ? 1 : 0) + (p[1] < 0 ? 2 : 0) + (p[2] < 0 ? 4 : 0)].push(p);
      for (const list of oct) {
        if (!list.length) continue;
        const s = W.length;
        let cx = 0, cy = 0, cz = 0;
        for (const p of list) {
          const x = at.c[0] + r[k] * p[0], y = at.c[1] + r[k] * p[1], z = at.c[2] + r[k] * p[2];
          // Becke 나누기
          for (let i = 0; i < N; i++) { dist[i] = Math.hypot(x - R[i][0], y - R[i][1], z - R[i][2]); pb[i] = 1; }
          for (let i = 0; i < N; i++) for (let j = 0; j < i; j++) {
            let g = (dist[i] - dist[j]) * dinv[i * N + j];
            g += aij[i * N + j] * (1 - g * g);
            g = (3 - g * g) * g * 0.5; g = (3 - g * g) * g * 0.5; g = (3 - g * g) * g * 0.5;
            pb[i] *= 0.5 - 0.5 * g; pb[j] *= 0.5 + 0.5 * g;
          }
          let sum = 0; for (let i = 0; i < N; i++) sum += pb[i];
          const w = vol * p[3] * pb[ia] / sum;
          X.push(x); Y.push(y); Z.push(z); W.push(w);
          cx += x; cy += y; cz += z;
        }
        const e = W.length, c = [cx / (e - s), cy / (e - s), cz / (e - s)];
        let rr = 0; for (let q = s; q < e; q++) rr = Math.max(rr, Math.hypot(X[q] - c[0], Y[q] - c[1], Z[q] - c[2]));
        blocks.push({ s, e, c, r: rr });
      }
    }
  });
  return { x: Float64Array.from(X), y: Float64Array.from(Y), z: Float64Array.from(Z), w: Float64Array.from(W), blocks, n: W.length };
}

/* 기저 함수 값과 미분 (deriv 0: 값, 1: +∇, 2: +2차 미분 xx xy xz yy yz zz) — 블록의 점과 살아 있는 껍질만 */
const AO_THR = 1e-12, AO_DROP = 1e-13;   // 껍질 범위, 블록에서 뺄 함수 값
export function shellExtent(sh) {
  let r = 0;
  for (let i = 0; i < sh.a.length; i++) {
    const w = Math.abs(sh.w[i]) * Math.max(1, ...Array.from(sh.U).map(Math.abs)) + 1e-300;
    // |w| r^l e^{−a r²} < thr 를 넉넉히: r² ≥ (ln(|w|/thr) + l·ln(r)) / a 를 몇 번 반복
    let x = 2;
    for (let it = 0; it < 6; it++) x = Math.sqrt(Math.max(0, Math.log(w / AO_THR) + sh.l * Math.log(Math.max(x, 1))) / sh.a[i]);
    r = Math.max(r, x);
  }
  return r;
}

/* 블록에서 살아 있는 함수 목록과 값 배열을 채운다. out: { idx:Int32Array(nact), nact, ao: [φ, ∂x, ∂y, ∂z, xx, xy, xz, yy, yz, zz](각 np×nact) } */
export function evalBlock(pb, ext, grid, blk, deriv, out) {
  const s0 = blk.s, np = blk.e - blk.s, act = [];
  for (let s = 0; s < pb.shells.length; s++) {
    const sh = pb.shells[s], d = Math.hypot(sh.c[0] - blk.c[0], sh.c[1] - blk.c[1], sh.c[2] - blk.c[2]);
    if (d - blk.r < ext[s]) act.push(s);
  }
  let nact = 0; for (const s of act) nact += pb.shells[s].nf;
  const ncomp = deriv === 0 ? 1 : deriv === 1 ? 4 : 10, idx = new Int32Array(nact);
  const ao = [];
  for (let c = 0; c < ncomp; c++) ao.push(new Float64Array(np * nact));
  let col = 0;
  const px = new Float64Array(8), py = new Float64Array(8), pz = new Float64Array(8);
  for (const s of act) {
    const sh = pb.shells[s];
    for (let f = 0; f < sh.nf; f++) idx[col + f] = sh.off + f;
    for (let q = 0; q < np; q++) {
      const g = s0 + q, dx = grid.x[g] - sh.c[0], dy = grid.y[g] - sh.c[1], dz = grid.z[g] - sh.c[2], r2 = dx * dx + dy * dy + dz * dz;
      let R0 = 0, R1 = 0, R2 = 0;
      for (let i = 0; i < sh.a.length; i++) { const e = sh.w[i] * Math.exp(-sh.a[i] * r2); R0 += e; if (deriv) { const t = -2 * sh.a[i] * e; R1 += t; R2 += -2 * sh.a[i] * t; } }
      if (R0 === 0 && R1 === 0) continue;
      px[0] = py[0] = pz[0] = 1;
      for (let k = 1; k <= sh.l + 2; k++) { px[k] = px[k - 1] * dx; py[k] = py[k - 1] * dy; pz[k] = pz[k - 1] * dz; }
      const P = (a, p) => (a < 0 ? 0 : p[a]);
      for (let f = 0; f < sh.nf; f++) {
        const i = sh.cx[f], j = sh.cy[f], k = sh.cz[f], u = sh.U[f * sh.nc + f], o = q * nact + col + f;
        const mx = px[i], my = py[j], mz = pz[k], M = mx * my * mz;
        ao[0][o] = u * M * R0;
        if (!deriv) continue;
        // ∂x M = i x^{i−1} y^j z^k
        const dxm = i ? i * P(i - 1, px) : 0, dym = j ? j * P(j - 1, py) : 0, dzm = k ? k * P(k - 1, pz) : 0;
        const Mx = dxm * my * mz, My = mx * dym * mz, Mz = mx * my * dzm;
        ao[1][o] = u * (Mx * R0 + M * dx * R1);
        ao[2][o] = u * (My * R0 + M * dy * R1);
        ao[3][o] = u * (Mz * R0 + M * dz * R1);
        if (deriv < 2) continue;
        const d2x = i > 1 ? i * (i - 1) * P(i - 2, px) : 0, d2y = j > 1 ? j * (j - 1) * P(j - 2, py) : 0, d2z = k > 1 ? k * (k - 1) * P(k - 2, pz) : 0;
        const Mxx = d2x * my * mz, Myy = mx * d2y * mz, Mzz = mx * my * d2z, Mxy = dxm * dym * mz, Mxz = dxm * my * dzm, Myz = mx * dym * dzm;
        ao[4][o] = u * (Mxx * R0 + 2 * Mx * dx * R1 + M * (R1 + dx * dx * R2));
        ao[5][o] = u * (Mxy * R0 + Mx * dy * R1 + My * dx * R1 + M * dx * dy * R2);
        ao[6][o] = u * (Mxz * R0 + Mx * dz * R1 + Mz * dx * R1 + M * dx * dz * R2);
        ao[7][o] = u * (Myy * R0 + 2 * My * dy * R1 + M * (R1 + dy * dy * R2));
        ao[8][o] = u * (Myz * R0 + My * dz * R1 + Mz * dy * R1 + M * dy * dz * R2);
        ao[9][o] = u * (Mzz * R0 + 2 * Mz * dz * R1 + M * (R1 + dz * dz * R2));
      }
    }
    col += sh.nf;
  }
  // 블록 전체에서 값이 아주 작은 함수는 뺀다(ρ·퍼텐셜에 주는 영향이 1e−13 아래)
  const keep = [];
  for (let c = 0; c < nact; c++) {
    let mx = 0;
    for (let k = 0; k < ncomp && mx < AO_DROP; k++) { const A = ao[k]; for (let q = 0, o = c; q < np; q++, o += nact) { const v = Math.abs(A[o]); if (v > mx) mx = v; } }
    if (mx >= AO_DROP) keep.push(c);
  }
  if (keep.length < nact) {
    const m = keep.length, idx2 = new Int32Array(m), ao2 = [];
    for (let c = 0; c < m; c++) idx2[c] = idx[keep[c]];
    for (let k = 0; k < ncomp; k++) {
      const A = ao[k], A2 = new Float64Array(np * m);
      for (let q = 0; q < np; q++) { const o = q * nact, o2 = q * m; for (let c = 0; c < m; c++) A2[o2 + c] = A[o + keep[c]]; }
      ao2.push(A2);
    }
    out.idx = idx2; out.nact = m; out.ao = ao2; out.np = np;
    return out;
  }
  out.idx = idx; out.nact = nact; out.ao = ao; out.np = np;
  return out;
}

// 블록에 해당하는 부분 밀도 행렬 Ps (nact×nact)
function gatherPs(B, Pfull, n) {
  const { idx, nact } = B, Ps = new Float64Array(nact * nact);
  for (let a = 0; a < nact; a++) { const ia = idx[a] * n; for (let b = 0; b < nact; b++) Ps[a * nact + b] = Pfull[ia + idx[b]]; }
  return Ps;
}
// T_qb = Σ_a A_qa Ps_ab (Ps 대칭 → 행 b와의 내적). 두 점씩 묶어 Ps를 한 번만 읽는다
function mulPs(A, Ps, np, nact) {
  const T = new Float64Array(np * nact);
  let q = 0;
  for (; q + 1 < np; q += 2) {
    const o0 = q * nact, o1 = o0 + nact;
    for (let b = 0; b < nact; b++) {
      const po = b * nact; let s0 = 0, s1 = 0;
      for (let a = 0; a < nact; a++) { const p = Ps[po + a]; s0 += p * A[o0 + a]; s1 += p * A[o1 + a]; }
      T[o0 + b] = s0; T[o1 + b] = s1;
    }
  }
  if (q < np) { const o0 = q * nact; for (let b = 0; b < nact; b++) { const po = b * nact; let s0 = 0; for (let a = 0; a < nact; a++) s0 += Ps[po + a] * A[o0 + a]; T[o0 + b] = s0; } }
  return T;
}
// 점마다 ρ, ∇ρ — T = φ Ps 와 Ps 도 돌려준다(퍼텐셜·기울기에서 다시 쓴다)
function blockDensity(B, Pfull, n, gga) {
  const { nact, ao, np } = B, Ps = gatherPs(B, Pfull, n), phi = ao[0], T = mulPs(phi, Ps, np, nact);
  const rho = new Float64Array(np), gx = gga ? new Float64Array(np) : null, gy = gga ? new Float64Array(np) : null, gz = gga ? new Float64Array(np) : null;
  for (let q = 0; q < np; q++) {
    let r = 0, x = 0, y = 0, z = 0;
    for (let a = 0, o = q * nact; a < nact; a++, o++) { const t = T[o]; r += t * phi[o]; if (gga) { x += t * ao[1][o]; y += t * ao[2][o]; z += t * ao[3][o]; } }
    rho[q] = r; if (gga) { gx[q] = 2 * x; gy[q] = 2 * y; gz[q] = 2 * z; }
  }
  return { rho, gx, gy, gz, T, Ps };
}

/* 교환·상관 계산기: makeXC(sys, xcName, grid(없으면 새로 만든다)) → { hyb, name, grid, eval(PA, PB, uhf) → { exc, VA, VB, nel }, grad(res, g) } */
export function makeXC(sys, xcName = 'B3LYP', gridIn = null) {
  const F = FUNCTIONALS[xcName];
  if (!F) throw Object.assign(new Error('unknown functional ' + xcName), { code: 'abXC', params: { xc: xcName } });
  const pb = sys.pb, n = sys.n, gga = F.gga, grid = gridIn || molGrid(sys.nuclei), ext = pb.shells.map(shellExtent);
  const out6 = new Float64Array(6);
  function pointwise(dA, dB, np, w) {
    // 점마다 범함수 → { e(가중), vra, vrb, (gga) Gax.. Gbz: Γσ = 2 vσσ ∇ρσ + vσσ' ∇ρσ' }
    const vra = new Float64Array(np), vrb = new Float64Array(np);
    const G = gga ? Array.from({ length: 6 }, () => new Float64Array(np)) : null;
    let exc = 0, nel = 0;
    for (let q = 0; q < np; q++) {
      const ra = dA.rho[q], rb = dB.rho[q];
      nel += w[q] * (ra + rb);
      if (ra + rb < 1e-14) continue;
      let saa = 0, sab = 0, sbb = 0;
      if (gga) { saa = dA.gx[q] ** 2 + dA.gy[q] ** 2 + dA.gz[q] ** 2; sbb = dB.gx[q] ** 2 + dB.gy[q] ** 2 + dB.gz[q] ** 2; sab = dA.gx[q] * dB.gx[q] + dA.gy[q] * dB.gy[q] + dA.gz[q] * dB.gz[q]; }
      F.eval(Math.max(ra, 0), Math.max(rb, 0), saa, sab, sbb, out6);
      exc += w[q] * out6[0];
      vra[q] = out6[1]; vrb[q] = out6[2];
      if (gga) {
        const [, , , vaa, vab, vbb] = out6;
        G[0][q] = 2 * vaa * dA.gx[q] + vab * dB.gx[q]; G[1][q] = 2 * vaa * dA.gy[q] + vab * dB.gy[q]; G[2][q] = 2 * vaa * dA.gz[q] + vab * dB.gz[q];
        G[3][q] = 2 * vbb * dB.gx[q] + vab * dA.gx[q]; G[4][q] = 2 * vbb * dB.gy[q] + vab * dA.gy[q]; G[5][q] = 2 * vbb * dB.gz[q] + vab * dA.gz[q];
      }
    }
    return { exc, nel, vra, vrb, G };
  }
  // 기저 함수 값은 SCF 반복마다 같으므로 메모리가 허락하면 블록마다 저장해 둔다
  let cache = null, cacheBytes = 0;
  const AO_CACHE_MAX = 192e6;
  function blockAO(bi, blk, deriv) {
    if (cache && cache[bi]) return cache[bi];
    const B = evalBlock(pb, ext, grid, blk, deriv, {});
    if (cache) {
      const bytes = B.np * B.nact * B.ao.length * 8;
      if (cacheBytes + bytes <= AO_CACHE_MAX) { cache[bi] = B; cacheBytes += bytes; }
    }
    return B;
  }
  return {
    name: xcName, hyb: F.hyb, gga, grid,
    eval(PA, PB, uhf) {
      if (!cache) cache = new Array(grid.blocks.length);
      const VA = new Float64Array(n * n), VB = uhf ? new Float64Array(n * n) : VA;
      let exc = 0, nel = 0;
      const blocks = grid.blocks;
      for (let bi = 0; bi < blocks.length; bi++) {
        const blk = blocks[bi], B = blockAO(bi, blk, gga ? 1 : 0);
        if (!B.nact) continue;
        const np = B.np, nact = B.nact, w = grid.w.subarray(blk.s, blk.e), dA = blockDensity(B, PA, n, gga), dB = uhf ? blockDensity(B, PB, n, gga) : dA;
        const r = pointwise(dA, dB, np, w);
        exc += r.exc; nel += r.nel;
        // Z^σ_qμ = w (½ vρσ φμ + Γσ·∇φμ);  V^σ += φᵀZ + Zᵀφ  (M = φᵀZ 를 만들고 M + Mᵀ)
        // φᵀ(nact×np)와 Zᵀ를 만들어 V_ab = Σ_q (φ_qa Z_qb + Z_qa φ_qb)를 a ≤ b 만 내적으로 계산
        const phi = B.ao[0], idx = B.idx, PT = new Float64Array(nact * np), ZT = new Float64Array(nact * np);
        for (let q = 0; q < np; q++) { const o = q * nact; for (let a = 0; a < nact; a++) PT[a * np + q] = phi[o + a]; }
        for (let sp = 0; sp < (uhf ? 2 : 1); sp++) {
          const vr = sp ? r.vrb : r.vra, Vt = sp ? VB : VA;
          if (gga) {
            const Gx = r.G[3 * sp], Gy = r.G[3 * sp + 1], Gz = r.G[3 * sp + 2], A1 = B.ao[1], A2 = B.ao[2], A3 = B.ao[3];
            for (let q = 0; q < np; q++) {
              const wq = w[q], a0 = 0.5 * wq * vr[q], gx = wq * Gx[q], gy = wq * Gy[q], gz = wq * Gz[q], o = q * nact;
              for (let a = 0; a < nact; a++) ZT[a * np + q] = a0 * phi[o + a] + gx * A1[o + a] + gy * A2[o + a] + gz * A3[o + a];
            }
          } else for (let q = 0; q < np; q++) { const a0 = 0.5 * w[q] * vr[q], o = q * nact; for (let a = 0; a < nact; a++) ZT[a * np + q] = a0 * phi[o + a]; }
          for (let a = 0; a < nact; a++) {
            const pa = a * np, ia = idx[a] * n;
            for (let c = a; c < nact; c++) {
              const pc = c * np; let s = 0;
              for (let q = 0; q < np; q++) s += PT[pa + q] * ZT[pc + q] + ZT[pa + q] * PT[pc + q];
              Vt[ia + idx[c]] += s; if (c !== a) Vt[idx[c] * n + idx[a]] += s;
            }
          }
        }
      }
      this.lastNel = nel;
      return { exc, VA, VB, nel };
    },
    // 교환·상관 기울기(격자 고정) → g에 더한다
    grad(res, g) {
      const uhf = res.uhf, PA = res.PA, PB = res.PB, atomOf = new Int32Array(n);
      for (const sh of pb.shells) for (let f = 0; f < sh.nf; f++) atomOf[sh.off + f] = sh.atom;
      const B = {};
      for (const blk of grid.blocks) {
        evalBlock(pb, ext, grid, blk, gga ? 2 : 1, B);
        if (!B.nact) continue;
        const np = B.np, nact = B.nact, w = grid.w.subarray(blk.s, blk.e), dA = blockDensity(B, PA, n, gga), dB = uhf ? blockDensity(B, PB, n, gga) : dA;
        const r = pointwise(dA, dB, np, w), ao = B.ao;
        // 제한(RKS)이면 두 스핀이 같으므로 한 번만 계산하고 2배
        for (let sp = 0; sp < (uhf ? 2 : 1); sp++) {
          const d = sp ? dB : dA, vr = sp ? r.vrb : r.vra, fac = uhf ? 2 : 4;
          // dE/dA_x = −2 Σ_{μ∈A} Σ_q w [vρ ∂xφμ T_qμ + Γ·(∇∂xφμ T_qμ + ∂xφμ (∇φ Ps)_qμ)]   (T = φ Ps)
          const U = gga ? [1, 2, 3].map(k => mulPs(ao[k], d.Ps, np, nact)) : null;   // U_k = ∇_k φ Ps
          const H = [[4, 5, 6], [5, 7, 8], [6, 8, 9]];   // ∂x∂(x,y,z) 등의 자리
          for (let q = 0; q < np; q++) {
            const wq = w[q], o = q * nact, v0 = wq * vr[q];
            const Gx = gga ? wq * r.G[3 * sp][q] : 0, Gy = gga ? wq * r.G[3 * sp + 1][q] : 0, Gz = gga ? wq * r.G[3 * sp + 2][q] : 0;
            for (let a = 0; a < nact; a++) {
              const t = d.T[o + a], at = atomOf[B.idx[a]];
              for (let x = 0; x < 3; x++) {
                let v = v0 * ao[1 + x][o + a] * t;
                if (gga) {
                  const h = H[x];
                  v += (Gx * ao[h[0]][o + a] + Gy * ao[h[1]][o + a] + Gz * ao[h[2]][o + a]) * t;
                  v += ao[1 + x][o + a] * (Gx * U[0][o + a] + Gy * U[1][o + a] + Gz * U[2][o + a]);
                }
                g[3 * at + x] -= fac * v;
              }
            }
          }
        }
      }
    },
  };
}
