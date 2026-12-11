/* vec.js — 벡터 계산 */

export const add = (a, b) => [a[0] + b[0], a[1] + b[1], a[2] + b[2]];
export const sub = (a, b) => [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
export const mul = (a, s) => [a[0] * s, a[1] * s, a[2] * s];
export const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
export const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
export const len = a => Math.hypot(a[0], a[1], a[2]);
export const norm = a => { const l = len(a) || 1; return [a[0] / l, a[1] / l, a[2] / l]; };
export const dist = (a, b) => len(sub(a, b));
export const DEG = 180 / Math.PI;
export function perp(u) { const r = Math.abs(u[0]) < 0.9 ? [1, 0, 0] : [0, 1, 0]; return norm(cross(u, r)); }
export function rotAxis(v, ax, ang) { const c = Math.cos(ang), s = Math.sin(ang); return add(add(mul(v, c), mul(cross(ax, v), s)), mul(ax, dot(ax, v) * (1 - c))); }
// a 방향을 b 방향으로 돌리는 회전(함수로 돌려줌)
export function rotFromTo(a, b) {
  a = norm(a); b = norm(b);
  const c = dot(a, b), ax = cross(a, b), s = len(ax);
  if (s < 1e-8) { if (c > 0) return v => v.slice(); const p = perp(a); return v => rotAxis(v, p, Math.PI); }
  const axn = mul(ax, 1 / s), ang = Math.atan2(s, c);
  return v => rotAxis(v, axn, ang);
}
export function angle(a, b, c) { const u = norm(sub(a, b)), v = norm(sub(c, b)); return Math.acos(Math.max(-1, Math.min(1, dot(u, v)))) * DEG; }
export function dihedral(p1, p2, p3, p4) {
  const b1 = sub(p2, p1), b2 = sub(p3, p2), b3 = sub(p4, p3);
  const n1 = cross(b1, b2), n2 = cross(b2, b3), m1 = cross(n1, norm(b2));
  return Math.atan2(dot(m1, n2), dot(n1, n2)) * DEG;
}
