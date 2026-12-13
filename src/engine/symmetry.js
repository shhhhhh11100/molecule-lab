/* symmetry.js — 점군 판정: 지금 좌표에서 대칭 조작(Cₙ, σ, i, Sₙ)을 찾고 흐름도로 점군을 정한다 */
import { add, sub, mul, dot, cross, len, norm, rotAxis, dist } from './vec.js';
import { newMol, addAtom, addBond } from './mol.js';

const reflect = (p, n) => sub(p, mul(n, 2 * dot(p, n)));
// 조작 f가 모든 원자를 같은 원소의 원자 자리로 옮기는가
function maps(P, el, f, tol) {
  const used = new Uint8Array(P.length);
  for (let i = 0; i < P.length; i++) {
    const q = f(P[i]); let hit = -1, best = tol;
    for (let j = 0; j < P.length; j++) if (!used[j] && el[j] === el[i]) { const d = dist(q, P[j]); if (d < best) { best = d; hit = j; } }
    if (hit < 0) return false;
    used[hit] = 1;
  }
  return true;
}
// 후보 방향: 원자, 같은 원소 쌍의 중점·차이, 같은 거리에 있는 원자 쌍의 법선, 관성 주축
function directions(P, el) {
  const out = [];
  const push = v => { const l = len(v); if (l < 0.2) return; const u = mul(v, 1 / l); if (!out.some(w => Math.abs(dot(u, w)) > 0.9995)) out.push(u); };
  P.forEach(push);
  for (let i = 0; i < P.length; i++) for (let j = i + 1; j < P.length; j++) {
    if (el[i] !== el[j] || Math.abs(len(P[i]) - len(P[j])) > 0.4) continue;
    push(add(P[i], P[j])); push(sub(P[i], P[j])); push(cross(P[i], P[j]));
  }
  // 같은 원자 셋의 가운데 (SF₆의 C₃처럼 원자도 쌍의 중점도 지나지 않는 축)
  if (P.length <= 30) for (let i = 0; i < P.length; i++) for (let j = i + 1; j < P.length; j++) for (let k = j + 1; k < P.length; k++) {
    if (el[i] === el[j] && el[j] === el[k] && Math.abs(len(P[i]) - len(P[j])) < 0.4 && Math.abs(len(P[i]) - len(P[k])) < 0.4) push(add(add(P[i], P[j]), P[k]));
  }
  // 관성 주축 (야코비 회전)
  const T = [[0, 0, 0], [0, 0, 0], [0, 0, 0]], V = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
  for (const p of P) for (let a = 0; a < 3; a++) for (let b = 0; b < 3; b++) T[a][b] += p[a] * p[b];
  for (let it = 0; it < 40; it++) {
    for (const [p, q] of [[0, 1], [0, 2], [1, 2]]) {
      if (Math.abs(T[p][q]) < 1e-10) continue;
      const th = 0.5 * Math.atan2(2 * T[p][q], T[q][q] - T[p][p]), c = Math.cos(th), s = Math.sin(th);
      for (const M of [T, V]) for (let k = 0; k < 3; k++) { const x = M[k][p], y = M[k][q]; M[k][p] = c * x - s * y; M[k][q] = s * x + c * y; }
      for (let k = 0; k < 3; k++) { const x = T[p][k], y = T[q][k]; T[p][k] = c * x - s * y; T[q][k] = s * x + c * y; }
    }
  }
  for (let k = 0; k < 3; k++) push([V[0][k], V[1][k], V[2][k]]);
  return out;
}
/* 반환: { group, linear, center, axes: [{ dir, n }], sAxes: [{ dir, n }], planes: [{ normal, kind: 'h'|'v'|'' }], inversion } 원자가 너무 많으면 null */
export function pointGroup(m, tol) {
  tol = tol || 0.25;
  const N = m.atoms.length;
  if (!N || N > 90) return null;
  let c = [0, 0, 0]; for (const a of m.atoms) c = add(c, a.p); c = mul(c, 1 / N);
  const P = m.atoms.map(a => sub(a.p, c)), el = m.atoms.map(a => a.el);
  const res = (group, extra) => ({ group, center: c, axes: [], sAxes: [], planes: [], inversion: false, linear: false, ...extra });
  if (N === 1) return res('Kh');
  const inversion = maps(P, el, p => mul(p, -1), tol);
  // 직선 분자
  const far = P.reduce((b, p) => (len(p) > len(b) ? p : b), P[0]), u = norm(far);
  if (P.every(p => len(sub(p, mul(u, dot(p, u)))) < tol)) return res(inversion ? 'D∞h' : 'C∞v', { linear: true, inversion, axes: [{ dir: u, n: Infinity }] });
  const axes = [], sAxes = [], planes = [];
  for (const d of directions(P, el)) {
    // 거듭제곱까지 모두 맞아야 축이다 (허용 오차 안에서 C₆을 C₇로 읽지 않게)
    const turn = (p, n, k) => rotAxis(p, d, (2 * Math.PI * k) / n);
    const every = (order, f) => { for (let k = 1; k < order; k++) if (!maps(P, el, p => f(p, k), tol)) return false; return true; };
    for (let n = 8; n >= 2; n--) if (every(n, (p, k) => turn(p, n, k))) { axes.push({ dir: d, n }); break; }
    if (maps(P, el, p => reflect(p, d), tol)) planes.push({ normal: d });
    for (let n = 16; n >= 3; n--) if (every(n % 2 ? 2 * n : n, (p, k) => (k % 2 ? reflect(turn(p, n, k), d) : turn(p, n, k)))) { sAxes.push({ dir: d, n }); break; }
  }
  // 허용 오차 때문에 거의 같은 방향이 여러 번 잡히면 하나로
  const uniq = (list, key) => list.filter((x, i) => !list.slice(0, i).some(y => Math.abs(dot(x[key], y[key])) > 0.97 && x.n === y.n));
  const ax = uniq(axes, 'dir'), sx = uniq(sAxes, 'dir'), pl = uniq(planes, 'normal');
  const base = { axes: ax, sAxes: sx, planes: pl, inversion };
  const count = n => ax.filter(a => a.n % n === 0).length;
  const par = (a, b) => Math.abs(dot(a, b)) > 0.97, perpTo = (a, b) => Math.abs(dot(a, b)) < 0.2;
  // 입방군·이십면체군
  if (ax.filter(a => a.n === 3 || a.n === 6).length >= 4) {
    if (ax.filter(a => a.n === 5).length >= 2) return res(inversion ? 'Ih' : 'I', base);
    if (ax.filter(a => a.n === 4).length >= 3) return res(inversion ? 'Oh' : 'O', base);
    return res(inversion ? 'Th' : pl.length ? 'Td' : 'T', base);
  }
  if (!ax.length) return res(pl.length ? 'Cs' : inversion ? 'Ci' : 'C1', base);
  const n = Math.max(...ax.map(a => a.n));
  // 주축: 가장 높은 차수 중에서 S₂ₙ이기도 한 것 (D2d처럼 C2가 여럿일 때)
  const top = ax.filter(a => a.n === n);
  const main = top.find(a => sx.some(s => s.n === 2 * n && par(s.dir, a.dir))) || top[0];
  const perpC2 = ax.filter(a => a !== main && a.n % 2 === 0 && perpTo(a.dir, main.dir)).length;
  pl.forEach(p => { p.kind = par(p.normal, main.dir) ? 'h' : perpTo(p.normal, main.dir) ? 'v' : ''; });
  const h = pl.some(p => p.kind === 'h'), v = pl.filter(p => p.kind === 'v').length;
  const out = { ...base, main };
  if (perpC2 >= n) return res(h ? `D${n}h` : v >= n ? `D${n}d` : `D${n}`, out);
  if (h) return res(`C${n}h`, out);
  if (v >= n) return res(`C${n}v`, out);
  if (sx.some(s => s.n === 2 * n && par(s.dir, main.dir))) return res(`S${2 * n}`, out);
  return res(`C${n}`, out);
}

/* ---------- 점군 예제 (이상적인 좌표, VSEPR 모양) ---------- */
const R3 = Math.sqrt(3) / 2, T = 1 / Math.sqrt(3);
const X = [1, 0, 0], Y = [0, 1, 0], Zz = [0, 0, 1], nx = [-1, 0, 0], ny = [0, -1, 0], nz = [0, 0, -1];
const tri = [X, [-0.5, R3, 0], [-0.5, -R3, 0]];
const ang = d => d * Math.PI / 180;
export const SHAPES = {
  H2O: ['O', 0.96, [['H', [Math.sin(ang(52.25)), -Math.cos(ang(52.25)), 0]], ['H', [-Math.sin(ang(52.25)), -Math.cos(ang(52.25)), 0]]]],
  NH3: ['N', 1.01, [0, 120, 240].map(a => ['H', [0.938 * Math.cos(ang(a)), 0.938 * Math.sin(ang(a)), -0.346]])],
  BF3: ['B', 1.31, tri.map(v => ['F', v])],
  CH4: ['C', 1.09, [[T, T, T], [T, -T, -T], [-T, T, -T], [-T, -T, T]].map(v => ['H', v])],
  CHFClBr: ['C', 1.5, [['H', [T, T, T]], ['F', [T, -T, -T]], ['Cl', [-T, T, -T]], ['Br', [-T, -T, T]]]],
  PCl5: ['P', 2.05, [...tri, Zz, nz].map(v => ['Cl', v])],
  SF4: ['S', 1.6, [['F', Zz], ['F', nz], ['F', [0.5, R3, 0]], ['F', [0.5, -R3, 0]]]],
  ClF3: ['Cl', 1.65, [['F', X], ['F', Y], ['F', ny]]],
  XeF2: ['Xe', 2.0, [['F', Zz], ['F', nz]]],
  SF6: ['S', 1.56, [X, nx, Y, ny, Zz, nz].map(v => ['F', v])],
  BrF5: ['Br', 1.75, [X, nx, Y, ny, Zz].map(v => ['F', v])],
  XeF4: ['Xe', 1.95, [X, nx, Y, ny].map(v => ['F', v])],
};
export function shapeMol(name) {
  const [center, r, lig] = SHAPES[name], m = newMol();
  addAtom(m, center, [0, 0, 0]);
  for (const [el, v] of lig) addBond(m, 0, addAtom(m, el, mul(v, r)), 1);
  return m;
}
