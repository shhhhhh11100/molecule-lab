/* qc/align.js — 같은 원자들의 두 구조를 겹치는 회전·이동(Kabsch 문제, Horn 1987의 사원수 방법)
   kabsch(P, Q) → { R(3×3, 행 우선 배열), cp, cq, rmsd }: x' = R·(x − cp) + cq 가 P를 Q에 가장 잘 겹친다.
   쓰는 곳: 최적화 단계마다 표준 방향이 뒤집혀도 애니메이션이 튀지 않게, 다른 방향으로 적힌 파일(cube·진동)을 합칠 때. */

// 4×4 대칭 행렬의 가장 큰 고윳값의 고유 벡터 (Jacobi 회전)
function topEigen(A) {
  const a = A.map(r => r.slice()), V = [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]];
  for (let sweep = 0; sweep < 60; sweep++) {
    let off = 0;
    for (let p = 0; p < 4; p++) for (let q = p + 1; q < 4; q++) off += a[p][q] * a[p][q];
    if (off < 1e-30) break;
    for (let p = 0; p < 4; p++) for (let q = p + 1; q < 4; q++) {
      if (Math.abs(a[p][q]) < 1e-300) continue;
      const th = (a[q][q] - a[p][p]) / (2 * a[p][q]), t = Math.sign(th || 1) / (Math.abs(th) + Math.sqrt(th * th + 1)), c = 1 / Math.sqrt(t * t + 1), s = t * c;
      for (let k = 0; k < 4; k++) { const x = a[k][p], y = a[k][q]; a[k][p] = c * x - s * y; a[k][q] = s * x + c * y; }
      for (let k = 0; k < 4; k++) { const x = a[p][k], y = a[q][k]; a[p][k] = c * x - s * y; a[q][k] = s * x + c * y; }
      for (let k = 0; k < 4; k++) { const x = V[k][p], y = V[k][q]; V[k][p] = c * x - s * y; V[k][q] = s * x + c * y; }
    }
  }
  let best = 0; for (let k = 1; k < 4; k++) if (a[k][k] > a[best][best]) best = k;
  return [V[0][best], V[1][best], V[2][best], V[3][best]];
}

const centroid = P => { const c = [0, 0, 0]; P.forEach(p => { c[0] += p[0]; c[1] += p[1]; c[2] += p[2]; }); return c.map(v => v / P.length); };

export function kabsch(P, Q) {
  const cp = centroid(P), cq = centroid(Q), S = [[0, 0, 0], [0, 0, 0], [0, 0, 0]];
  P.forEach((p, i) => { const x = [p[0] - cp[0], p[1] - cp[1], p[2] - cp[2]], y = [Q[i][0] - cq[0], Q[i][1] - cq[1], Q[i][2] - cq[2]]; for (let a = 0; a < 3; a++) for (let b = 0; b < 3; b++) S[a][b] += x[a] * y[b]; });
  const [[xx, xy, xz], [yx, yy, yz], [zx, zy, zz]] = S;
  const N = [
    [xx + yy + zz, yz - zy, zx - xz, xy - yx],
    [yz - zy, xx - yy - zz, xy + yx, zx + xz],
    [zx - xz, xy + yx, -xx + yy - zz, yz + zy],
    [xy - yx, zx + xz, yz + zy, -xx - yy + zz],
  ];
  const [w, x, y, z] = topEigen(N);
  const R = [
    [w * w + x * x - y * y - z * z, 2 * (x * y - w * z), 2 * (x * z + w * y)],
    [2 * (x * y + w * z), w * w - x * x + y * y - z * z, 2 * (y * z - w * x)],
    [2 * (x * z - w * y), 2 * (y * z + w * x), w * w - x * x - y * y + z * z],
  ];
  const T = { R, cp, cq };
  let s = 0; P.forEach((p, i) => { const v = apply(T, p); s += (v[0] - Q[i][0]) ** 2 + (v[1] - Q[i][1]) ** 2 + (v[2] - Q[i][2]) ** 2; });
  T.rmsd = Math.sqrt(s / P.length);
  return T;
}
export const rotate = (R, v) => [R[0][0] * v[0] + R[0][1] * v[1] + R[0][2] * v[2], R[1][0] * v[0] + R[1][1] * v[1] + R[1][2] * v[2], R[2][0] * v[0] + R[2][1] * v[1] + R[2][2] * v[2]];
export function apply(T, p) { const v = rotate(T.R, [p[0] - T.cp[0], p[1] - T.cp[1], p[2] - T.cp[2]]); return [v[0] + T.cq[0], v[1] + T.cq[1], v[2] + T.cq[2]]; }
export const rmsdOf = (P, Q) => Math.sqrt(P.reduce((s, p, i) => s + (p[0] - Q[i][0]) ** 2 + (p[1] - Q[i][1]) ** 2 + (p[2] - Q[i][2]) ** 2, 0) / P.length);

// 두 변환 잇기: compose(T2, T1)(x) = T2(T1(x)). 둘 중 하나가 null이면 다른 것
export function compose(T2, T1) {
  if (!T1) return T2; if (!T2) return T1;
  const R = [0, 1, 2].map(i => [0, 1, 2].map(j => T2.R[i][0] * T1.R[0][j] + T2.R[i][1] * T1.R[1][j] + T2.R[i][2] * T1.R[2][j]));
  const c = rotate(T2.R, [T1.cq[0] - T2.cp[0], T1.cq[1] - T2.cp[1], T1.cq[2] - T2.cp[2]]);
  return { R, cp: T1.cp.slice(), cq: [c[0] + T2.cq[0], c[1] + T2.cq[1], c[2] + T2.cq[2]] };
}
// 거꾸로: x = Rᵀ(x' − cq) + cp
export const unapply = (T, q) => { const d = [q[0] - T.cq[0], q[1] - T.cq[1], q[2] - T.cq[2]], R = T.R; return [R[0][0] * d[0] + R[1][0] * d[1] + R[2][0] * d[2] + T.cp[0], R[0][1] * d[0] + R[1][1] * d[1] + R[2][1] * d[2] + T.cp[1], R[0][2] * d[0] + R[1][2] * d[1] + R[2][2] * d[2] + T.cp[2]]; };
const unrotate = (R, v) => [R[0][0] * v[0] + R[1][0] * v[1] + R[2][0] * v[2], R[0][1] * v[0] + R[1][1] * v[1] + R[2][1] * v[2], R[0][2] * v[0] + R[1][2] * v[1] + R[2][2] * v[2]];
// 격자(원점·축, bohr)를 변환 T(Å 좌표에서 정의)로 옮기기. inverse: 거꾸로 (결과 좌표계의 격자 → 기저 함수 좌표계)
export function moveSpec(spec, T, B, inverse) {
  if (!T) return spec;
  const o = spec.origin.map(x => x * B), p = inverse ? unapply(T, o) : apply(T, o);
  return { ...spec, origin: p.map(x => x / B), axes: spec.axes.map(a => (inverse ? unrotate(T.R, a) : rotate(T.R, a))) };
}
