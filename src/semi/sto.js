/* semi/sto.js — Slater형 오비탈(STO) 겹침 적분 (s·p, 주양자수 n = 1–5). 확장 휘켈과 NDDO(AM1·PM3)가 쓴다
   χ(n, l, ζ) = (2ζ)^(n+½)/√((2n)!) · r^(n−1) e^(−ζr) · Y_l (실수 구면 조화 함수, p는 x/r·√(3/4π) 꼴). 길이 단위 bohr.
   두 원자 축(z: A → B) 좌표계에서 σ(m = 0)·π(m = ±1) 겹침을 타원 좌표(ξ, η)로 정확히 적분한다:
     r_A = R/2 (ξ + η), r_B = R/2 (ξ − η), z_A = R/2 (1 + ξη), z_B = R/2 (ξη − 1), ρ² = (R/2)² (ξ² − 1)(1 − η²)
     dV = (R/2)³ (ξ² − η²) dξ dη dφ,  ∫∫ ξ^i η^j e^(−pξ − qη) = A_i(p) B_j(q),  p = R(ζ_A + ζ_B)/2, q = R(ζ_A − ζ_B)/2
   그다음 방향 코사인으로 분자 좌표계(s, px, py, pz)로 돌린다. 두 pσ는 모두 A → B 쪽을 향한다. */

const fact = (() => { const f = [1]; for (let i = 1; i <= 30; i++) f.push(f[i - 1] * i); return f; })();

// A_k(p) = ∫₁^∞ ξ^k e^(−pξ) dξ   (p > 0)
function Afun(kmax, p, out) {
  const e = Math.exp(-p);
  for (let k = 0; k <= kmax; k++) {
    let s = 0, t = 1 / p;           // k!/(k−i)! / p^(i+1)
    for (let i = 0; i <= k; i++) { s += t; t *= (k - i) / p; }
    out[k] = e * s;
  }
  return out;
}
// B_k(q) = ∫₋₁¹ η^k e^(−qη) dη. 급수 Σ_m (−q)^m/m! · 2/(k+m+1) (k+m 짝수만) — 더하는 항의 부호가 모두 같아 정밀도를 잃지 않는다
function Bfun(kmax, q, out) {
  const aq = Math.abs(q);
  for (let k = 0; k <= kmax; k++) {
    let s = 0, t = 1;   // t = (−q)^m / m!
    for (let m = 0; m < 400; m++) {
      if ((k + m) % 2 === 0) { const term = t * 2 / (k + m + 1); s += term; if (m > aq && Math.abs(term) < 1e-17 * Math.abs(s)) break; }
      t *= -q / (m + 1);
      if (t === 0) break;
    }
    out[k] = s;
  }
  return out;
}

// (ξ, η) 다항식: 2D 배열 c[i][j] (ξ^i η^j)
const D = 14;
const pz = () => Array.from({ length: D }, () => new Float64Array(D));
function pmul(a, b) {
  const c = pz();
  for (let i = 0; i < D; i++) for (let j = 0; j < D; j++) { const v = a[i][j]; if (!v) continue; for (let k = 0; i + k < D; k++) for (let l = 0; j + l < D; l++) if (b[k][l]) c[i + k][j + l] += v * b[k][l]; }
  return c;
}
const mono = terms => { const c = pz(); for (const [i, j, v] of terms) c[i][j] += v; return c; };
const ONE = mono([[0, 0, 1]]);
const RA = mono([[1, 0, 1], [0, 1, 1]]), RB = mono([[1, 0, 1], [0, 1, -1]]);
const ZA = mono([[0, 0, 1], [1, 1, 1]]), ZB = mono([[1, 1, 1], [0, 0, -1]]);
const RHO2 = mono([[2, 0, 1], [0, 0, -1], [2, 2, -1], [0, 2, 1]]);   // (ξ² − 1)(1 − η²)
const VOL = mono([[2, 0, 1], [0, 2, -1]]);
const ppow = (p, n) => { let r = ONE; for (let i = 0; i < n; i++) r = pmul(r, p); return r; };

// 겹침 종류마다 R과 상관없는 다항식을 한 번만 만든다. kind: 'ss' 'sp'(A s, B pσ) 'ps' 'pp'(σσ) 'pi'(ππ)
const POLY = new Map();
function polyOf(nA, lA, nB, lB, pi) {
  const key = `${nA}${lA}${nB}${lB}${pi ? 'p' : 's'}`;
  let c = POLY.get(key);
  if (c) return c;
  if (pi) c = pmul(pmul(pmul(ppow(RA, nA - 2), ppow(RB, nB - 2)), RHO2), VOL);
  else {
    let fa = ppow(RA, nA - 1 - lA); if (lA) fa = pmul(fa, ZA);
    let fb = ppow(RB, nB - 1 - lB); if (lB) fb = pmul(fb, ZB);
    c = pmul(pmul(fa, fb), VOL);
  }
  // 0이 아닌 항만 목록으로
  const list = [];
  for (let i = 0; i < D; i++) for (let j = 0; j < D; j++) if (c[i][j]) list.push(i, j, c[i][j]);
  POLY.set(key, list);
  return list;
}
const norm = (n, z) => Math.pow(2 * z, n + 0.5) / Math.sqrt(fact[2 * n]);
const ANG = [1 / Math.sqrt(4 * Math.PI), Math.sqrt(3 / (4 * Math.PI))];
const Abuf = new Float64Array(D + 2), Bbuf = new Float64Array(D + 2);

// 두 원자 축 좌표계의 겹침 하나 (R bohr > 0)
export function diatomicOverlap(nA, lA, zA, nB, lB, zB, R, pi = false) {
  if (pi && !(lA === 1 && lB === 1)) return 0;
  const list = polyOf(nA, lA, nB, lB, pi);
  const p = R * (zA + zB) / 2, q = R * (zA - zB) / 2;
  Afun(D - 1, p, Abuf); Bfun(D - 1, q, Bbuf);
  let s = 0;
  for (let t = 0; t < list.length; t += 3) s += list[t + 2] * Abuf[list[t]] * Bbuf[list[t + 1]];
  const phi = pi ? Math.PI : 2 * Math.PI;
  return s * phi * Math.pow(R / 2, nA + nB + 1) * norm(nA, zA) * norm(nB, zB) * ANG[lA] * ANG[lB];
}

/* 두 원자의 겹침 블록. a·b: { n, zs, zp, np? (p의 주양자수, 기본 n), nf: 1(s만) 또는 4(s px py pz) }, c: [x, y, z] bohr
   돌려주는 값: Float64Array(nfA·nfB) 행 우선 */
export function overlapBlock(a, ca, b, cb) {
  const dx = cb[0] - ca[0], dy = cb[1] - ca[1], dz = cb[2] - ca[2], R = Math.hypot(dx, dy, dz);
  const e = [dx / R, dy / R, dz / R], na = a.nf, nb = b.nf, S = new Float64Array(na * nb);
  const npA = a.np || a.n, npB = b.np || b.n;
  S[0] = diatomicOverlap(a.n, 0, a.zs, b.n, 0, b.zs, R);
  if (nb === 4) { const v = diatomicOverlap(a.n, 0, a.zs, npB, 1, b.zp, R); for (let k = 0; k < 3; k++) S[1 + k] = e[k] * v; }
  if (na === 4) {
    // A의 pσ(B 쪽을 향함)와 B의 s
    const v = diatomicOverlap(npA, 1, a.zp, b.n, 0, b.zs, R);
    for (let k = 0; k < 3; k++) S[(1 + k) * nb] = e[k] * v;
    if (nb === 4) {
      const sg = diatomicOverlap(npA, 1, a.zp, npB, 1, b.zp, R), pi = diatomicOverlap(npA, 1, a.zp, npB, 1, b.zp, R, true);
      for (let k = 0; k < 3; k++) for (let l = 0; l < 3; l++) S[(1 + k) * nb + 1 + l] = e[k] * e[l] * sg + ((k === l ? 1 : 0) - e[k] * e[l]) * pi;
    }
  }
  return S;
}

// 원자 목록 전체의 겹침 행렬 (원자 안은 정규 직교). atoms: [{ c: bohr, sh: { n, zs, zp, np, nf } }] → { S, off(원자별 첫 함수), nbf }
export function overlapMatrix(atoms) {
  const off = []; let nbf = 0;
  for (const a of atoms) { off.push(nbf); nbf += a.sh.nf; }
  const S = new Float64Array(nbf * nbf);
  for (let i = 0; i < nbf; i++) S[i * nbf + i] = 1;
  for (let A = 0; A < atoms.length; A++) for (let B = A + 1; B < atoms.length; B++) {
    const a = atoms[A], b = atoms[B], blk = overlapBlock(a.sh, a.c, b.sh, b.c);
    for (let i = 0; i < a.sh.nf; i++) for (let j = 0; j < b.sh.nf; j++) {
      const v = blk[i * b.sh.nf + j];
      S[(off[A] + i) * nbf + off[B] + j] = v; S[(off[B] + j) * nbf + off[A] + i] = v;
    }
  }
  return { S, off, nbf };
}
