/* qc/surface.js — 계산 격자와 등치면 (계산 작업자에서 돈다. three.js·DOM 없음)
     gridFor(points(bohr), quality, margin) → spec { origin, axes, n }: 분자 둘레에 여백을 둔 정육면체 칸 격자
     surfaceNets(F, spec, iso, sign) → { pos, nrm, idx }: 값 sign·F가 iso보다 큰 영역의 경계면 (좌표 bohr)
     sampler(grid) → (x, y, z) => 값: 삼선형 보간 (cube의 ESP 값을 밀도 표면 꼭짓점에 입힐 때)
   등치면은 'naive surface nets'(S. Gibson, Constrained Elastic Surface Nets, 1998; M. Lysenko의 설명)로 만든다:
   경계가 지나가는 칸마다 꼭짓점 하나(칸 모서리와 만나는 점들의 평균), 부호가 바뀌는 격자 모서리마다 그 둘레 네 칸을 잇는 사각형.
   표(256가지 경우)가 필요 없고 꼭짓점이 marching cubes의 3분의 1쯤이라 ESP처럼 꼭짓점마다 비싼 계산을 할 때 좋다.
   법선은 그 칸의 삼선형 보간 값의 기울기, 축이 기울어진 격자는 축 행렬의 역전치로 바꾼다. 삼각형은 바깥에서 보아 반시계. */

// 점 수 상한(대략). 보통이 기본: 작은 분자는 0.15–0.3 bohr 간격
export const QUALITY = { low: 6e4, mid: 2.5e5, high: 1e6 };

export function gridFor(points, quality = 'mid', margin = 6) {
  const lo = [Infinity, Infinity, Infinity], hi = [-Infinity, -Infinity, -Infinity];
  for (const p of points) for (let d = 0; d < 3; d++) { lo[d] = Math.min(lo[d], p[d] - margin); hi[d] = Math.max(hi[d], p[d] + margin); }
  const size = hi.map((v, d) => v - lo[d]), vol = size[0] * size[1] * size[2];
  const h = Math.max(0.08, Math.cbrt(vol / (QUALITY[quality] || QUALITY.mid)));
  const n = size.map(s => Math.max(2, Math.ceil(s / h) + 1));
  // 가운데 맞추기
  const origin = lo.map((v, d) => v - ((n[d] - 1) * h - size[d]) / 2);
  return { origin, axes: [[h, 0, 0], [0, h, 0], [0, 0, h]], n };
}

const det3 = A => A[0][0] * (A[1][1] * A[2][2] - A[1][2] * A[2][1]) - A[0][1] * (A[1][0] * A[2][2] - A[1][2] * A[2][0]) + A[0][2] * (A[1][0] * A[2][1] - A[1][1] * A[2][0]);
// 축 행렬 A(행 = 축 벡터)의 역: world = origin + Aᵀ·idx 이므로 idx = A⁻ᵀ·(world − origin)
function inv3(A) {
  const d = det3(A), m = (a, b, c, e) => a * e - b * c;
  return [
    [m(A[1][1], A[1][2], A[2][1], A[2][2]) / d, -m(A[0][1], A[0][2], A[2][1], A[2][2]) / d, m(A[0][1], A[0][2], A[1][1], A[1][2]) / d],
    [-m(A[1][0], A[1][2], A[2][0], A[2][2]) / d, m(A[0][0], A[0][2], A[2][0], A[2][2]) / d, -m(A[0][0], A[0][2], A[1][0], A[1][2]) / d],
    [m(A[1][0], A[1][1], A[2][0], A[2][1]) / d, -m(A[0][0], A[0][1], A[2][0], A[2][1]) / d, m(A[0][0], A[0][1], A[1][0], A[1][1]) / d],
  ];
}

// 칸의 여덟 꼭짓점: 번호 b = di·4 + dj·2 + dk
const CORNER = [[0, 0, 0], [0, 0, 1], [0, 1, 0], [0, 1, 1], [1, 0, 0], [1, 0, 1], [1, 1, 0], [1, 1, 1]];
const EDGES = [];
for (let a = 0; a < 8; a++) for (const bit of [1, 2, 4]) if (!(a & bit)) EDGES.push([a, a | bit]);

export async function surfaceNets(F, spec, iso, sign = 1, tick) {
  const [nx, ny, nz] = spec.n, A = spec.axes, o = spec.origin;
  const at = (i, j, k) => sign * F[(i * ny + j) * nz + k] - iso;   // > 0 이면 안쪽
  const cx = nx - 1, cy = ny - 1, cz = nz - 1;
  const vid = new Int32Array(cx * cy * cz).fill(-1);
  const P = [], N = [], g = new Float64Array(8);
  const Ainv = inv3(A);   // 기울기: ∇_world = A⁻¹ ∇_idx  (world = Aᵀ idx 이므로)
  for (let i = 0; i < cx; i++) {
    for (let j = 0; j < cy; j++) for (let k = 0; k < cz; k++) {
      let mask = 0;
      for (let b = 0; b < 8; b++) { const c = CORNER[b], v = at(i + c[0], j + c[1], k + c[2]); g[b] = v; if (v > 0) mask |= 1 << b; }
      if (mask === 0 || mask === 255) continue;
      let sx = 0, sy = 0, sz = 0, cnt = 0;
      for (const [a, b] of EDGES) {
        if ((g[a] > 0) === (g[b] > 0)) continue;
        const t = g[a] / (g[a] - g[b]), ca = CORNER[a], cb = CORNER[b];
        sx += ca[0] + t * (cb[0] - ca[0]); sy += ca[1] + t * (cb[1] - ca[1]); sz += ca[2] + t * (cb[2] - ca[2]); cnt++;
      }
      const u = sx / cnt, v = sy / cnt, w = sz / cnt;
      // 삼선형 보간의 기울기 (칸 안 좌표 u, v, w)
      const L = (p, q, r, s, tt) => p + (q - p) * tt;
      const gx = L(L(g[4] - g[0], g[5] - g[1], 0, 0, w), L(g[6] - g[2], g[7] - g[3], 0, 0, w), 0, 0, v);
      const gy = L(L(g[2] - g[0], g[3] - g[1], 0, 0, w), L(g[6] - g[4], g[7] - g[5], 0, 0, w), 0, 0, u);
      const gz = L(L(g[1] - g[0], g[3] - g[2], 0, 0, v), L(g[5] - g[4], g[7] - g[6], 0, 0, v), 0, 0, u);
      const x = i + u, y = j + v, z = k + w;
      P.push(o[0] + x * A[0][0] + y * A[1][0] + z * A[2][0], o[1] + x * A[0][1] + y * A[1][1] + z * A[2][1], o[2] + x * A[0][2] + y * A[1][2] + z * A[2][2]);
      // 바깥 법선 = −∇(값)
      let ex = -(Ainv[0][0] * gx + Ainv[0][1] * gy + Ainv[0][2] * gz), ey = -(Ainv[1][0] * gx + Ainv[1][1] * gy + Ainv[1][2] * gz), ez = -(Ainv[2][0] * gx + Ainv[2][1] * gy + Ainv[2][2] * gz);
      const l = Math.hypot(ex, ey, ez) || 1;
      N.push(ex / l, ey / l, ez / l);
      vid[(i * cy + j) * cz + k] = P.length / 3 - 1;
    }
    if (tick) await tick((i + 1) / cx);
  }
  // 사각형: 부호가 바뀌는 격자 모서리마다 둘레 네 칸. 아래 끝이 안쪽이면 +축 쪽이 바깥
  const I = [], flip = det3(A) < 0;
  const cell = (i, j, k) => vid[(i * cy + j) * cz + k];
  const quad = (a, b, c, d, out) => {
    if (a < 0 || b < 0 || c < 0 || d < 0) return;
    if (out !== flip) I.push(a, b, c, a, c, d); else I.push(a, c, b, a, d, c);
  };
  for (let i = 0; i < nx; i++) for (let j = 0; j < ny; j++) for (let k = 0; k < nz; k++) {
    const s0 = at(i, j, k) > 0;
    if (i < cx && j > 0 && k > 0 && j < cy && k < cz && s0 !== (at(i + 1, j, k) > 0)) quad(cell(i, j - 1, k - 1), cell(i, j, k - 1), cell(i, j, k), cell(i, j - 1, k), s0);
    if (j < cy && i > 0 && k > 0 && i < cx && k < cz && s0 !== (at(i, j + 1, k) > 0)) quad(cell(i - 1, j, k - 1), cell(i - 1, j, k), cell(i, j, k), cell(i, j, k - 1), s0);
    if (k < cz && i > 0 && j > 0 && i < cx && j < cy && s0 !== (at(i, j, k + 1) > 0)) quad(cell(i - 1, j - 1, k), cell(i, j - 1, k), cell(i, j, k), cell(i - 1, j, k), s0);
  }
  return { pos: Float32Array.from(P), nrm: Float32Array.from(N), idx: Uint32Array.from(I) };
}

// 삼선형 보간: 격자 밖은 가장 가까운 칸 값
export function sampler(grid) {
  const [nx, ny, nz] = grid.n, Ai = inv3(grid.axes), o = grid.origin, F = grid.values;
  const clamp = (v, n) => Math.max(0, Math.min(n - 1.000001, v));
  return (x, y, z) => {
    const dx = x - o[0], dy = y - o[1], dz = z - o[2];
    // idx = A⁻ᵀ (p − o): Ai는 A⁻¹이므로 그 전치를 곱한다
    const fi = clamp(Ai[0][0] * dx + Ai[1][0] * dy + Ai[2][0] * dz, nx), fj = clamp(Ai[0][1] * dx + Ai[1][1] * dy + Ai[2][1] * dz, ny), fk = clamp(Ai[0][2] * dx + Ai[1][2] * dy + Ai[2][2] * dz, nz);
    const i = Math.floor(fi), j = Math.floor(fj), k = Math.floor(fk), u = fi - i, v = fj - j, w = fk - k;
    const f = (a, b, c) => F[((i + a) * ny + (j + b)) * nz + (k + c)];
    const c00 = f(0, 0, 0) * (1 - w) + f(0, 0, 1) * w, c01 = f(0, 1, 0) * (1 - w) + f(0, 1, 1) * w;
    const c10 = f(1, 0, 0) * (1 - w) + f(1, 0, 1) * w, c11 = f(1, 1, 0) * (1 - w) + f(1, 1, 1) * w;
    return (c00 * (1 - v) + c01 * v) * (1 - u) + (c10 * (1 - v) + c11 * v) * u;
  };
}

// 넓이(bohr²)와 부피 검사용: 닫힌 면이면 발산 정리로 부피를 구할 수 있다
// 안쪽을 향한 작은 닫힌 조각(둘레보다 값이 낮은 빈 구멍)을 뺀다. 이어진 조각마다 부호 있는 부피를 재서
// 음수(법선이 안쪽 = 빈 공간을 둘러싼 면)이고 꼭짓점이 전체의 20% 미만이며 닫힌(모든 모서리를 삼각형 둘이 나눠 쓰는)
// 조각만 뺀다. 격자 가장자리에 잘린 열린 조각은 부호 있는 부피가 원점에 따라 달라 뜻이 없으므로 그대로 둔다.
// 밀도 표면에서 ECP 원자(원자가 전자 밀도가 핵에서 0에 가까움)의 핵 둘레에 생기는 작은 공이 그런 조각이다:
// 핵에 아주 가까워 ESP가 수만 kcal/mol로 튄다.  → { pos, nrm, idx, dropped }
export function dropCavities(m) {
  const nv = m.pos.length / 3, I = m.idx, up = new Int32Array(nv);
  for (let i = 0; i < nv; i++) up[i] = i;
  const find = x => { while (up[x] !== x) { up[x] = up[up[x]]; x = up[x]; } return x; };
  const join = (a, b) => { a = find(a); b = find(b); if (a !== b) up[a] = b; };
  for (let t = 0; t < I.length; t += 3) { join(I[t], I[t + 1]); join(I[t + 1], I[t + 2]); }
  const vol = new Map(), cnt = new Map(), p = m.pos;
  for (let i = 0; i < nv; i++) { const r = find(i); cnt.set(r, (cnt.get(r) || 0) + 1); }
  for (let t = 0; t < I.length; t += 3) {
    const a = 3 * I[t], b = 3 * I[t + 1], c = 3 * I[t + 2], r = find(I[t]);
    const ux = p[b] - p[a], uy = p[b + 1] - p[a + 1], uz = p[b + 2] - p[a + 2], vx = p[c] - p[a], vy = p[c + 1] - p[a + 1], vz = p[c + 2] - p[a + 2];
    vol.set(r, (vol.get(r) || 0) + (p[a] * (uy * vz - uz * vy) + p[a + 1] * (uz * vx - ux * vz) + p[a + 2] * (ux * vy - uy * vx)) / 6);
  }
  const drop = new Set([...vol].filter(([r, v]) => v < 0 && cnt.get(r) < 0.2 * nv).map(([r]) => r));
  if (drop.size) {   // 후보가 있을 때만 모서리를 센다(대부분의 면은 후보가 없다)
    const edges = new Map();
    for (let t = 0; t < I.length; t += 3) for (let k = 0; k < 3; k++) {
      const a = I[t + k], b = I[t + (k + 1) % 3], key = a < b ? a * nv + b : b * nv + a;
      edges.set(key, (edges.get(key) || 0) + 1);
    }
    for (const [key, n] of edges) if (n !== 2) drop.delete(find(Math.floor(key / nv)));
  }
  if (!drop.size) return { pos: m.pos, nrm: m.nrm, idx: m.idx, dropped: 0 };
  const map = new Int32Array(nv).fill(-1);
  let k = 0;
  for (let i = 0; i < nv; i++) if (!drop.has(find(i))) map[i] = k++;
  const pos = new Float32Array(3 * k), nrm = new Float32Array(3 * k);
  for (let i = 0; i < nv; i++) if (map[i] >= 0) for (let d = 0; d < 3; d++) { pos[3 * map[i] + d] = m.pos[3 * i + d]; nrm[3 * map[i] + d] = m.nrm[3 * i + d]; }
  const keep = [];
  for (let t = 0; t < I.length; t += 3) if (map[I[t]] >= 0) keep.push(map[I[t]], map[I[t + 1]], map[I[t + 2]]);
  const idx = Uint32Array.from(keep);
  return { pos, nrm, idx, dropped: drop.size };
}

export function meshStats(m) {
  let area = 0, vol = 0;
  const p = m.pos, I = m.idx;
  for (let t = 0; t < I.length; t += 3) {
    const a = 3 * I[t], b = 3 * I[t + 1], c = 3 * I[t + 2];
    const ux = p[b] - p[a], uy = p[b + 1] - p[a + 1], uz = p[b + 2] - p[a + 2], vx = p[c] - p[a], vy = p[c + 1] - p[a + 1], vz = p[c + 2] - p[a + 2];
    const nx = uy * vz - uz * vy, ny = uz * vx - ux * vz, nz = ux * vy - uy * vx;
    area += Math.hypot(nx, ny, nz) / 2;
    vol += (p[a] * nx + p[a + 1] * ny + p[a + 2] * nz) / 6;
  }
  return { area, vol };
}
