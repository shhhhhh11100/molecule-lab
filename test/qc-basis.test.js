// 기저 함수와 적분(M1): 점에서의 함수 값·겹침 행렬을 PySCF와, MO 정규 직교(CᵀSC = I)·전자 수·Mulliken 전하·쌍극자를
// 파일에 적힌 값(Gaussian fchk)·PySCF 기준값과, MO·밀도·ESP 격자를 PySCF cube와 비교한다
// 예제 파일의 출처와 라이선스: test/data/README.md
import { readFileSync } from 'node:fs';
import { fileURLToPath } from 'node:url';
import { dirname, join } from 'node:path';
import * as Q from '../src/qc/index.js';
import * as B from '../src/qc/basis.js';
import * as I from '../src/qc/ints.js';
import { basisCheck } from '../src/qc/props.js';
import { moveSpec, rotate } from '../src/qc/align.js';

const root = join(dirname(fileURLToPath(import.meta.url)), 'data');
const read = p => readFileSync(join(root, p), 'utf8');
const parse = p => Q.parseResult(p.split('/').pop(), read(p));
const setsOf = r => (r.mo.beta ? [r.mo.alpha, r.mo.beta] : [r.mo.alpha]);
const nucOf = r => r.atoms.map((a, i) => ({ z: r.zeff ? r.zeff[i] : a.z, c: a.p.map(x => x / Q.BOHR) }));

export default async function ({ ok }) {
  // ---- 점에서의 함수 값과 겹침 행렬: Cartesian(6D 10F 15G)과 구면(5D 7F 9G), s–g ----
  const ref = JSON.parse(read('pyscf/basis_ref.json'));
  for (const kind of ['cart', 'sph']) {
    const r = parse('pyscf/' + ref[kind].file), pb = B.prepBasis(r.basis), n = pb.nbf, out = new Float64Array(n);
    let ea = 0;
    ref.points_bohr.forEach((p, ip) => { B.evalAO(pb, p[0], p[1], p[2], out); for (let f = 0; f < n; f++) ea = Math.max(ea, Math.abs(out[f] - ref[kind].ao[ip][f]) / Math.max(1, Math.abs(ref[kind].ao[ip][f]))); });
    ok(n === ref[kind].nao && ea < 1e-8, `${kind} basis function values = PySCF (${n} functions, max error ${ea.toExponential(1)})`);
    const S = I.overlap(pb);
    let es = 0, k = 0;
    for (let i = 0; i < n; i++) for (let j = i; j < n; j++) es = Math.max(es, Math.abs(S[i * n + j] - ref[kind].S_upper[k++]));
    ok(es < 1e-8, `${kind} overlap matrix = PySCF (max error ${es.toExponential(1)})`);
    ok(I.orthoError(S, [r.mo.alpha], n, 99) < 1e-9, kind + ' test orbitals are orthonormal');
  }

  // ---- 파일마다: CᵀSC = I, 전자 수, 파일에 적힌 Mulliken 전하·쌍극자 ----
  const cases = [
    { f: 'cclib/FChk16/dvb_sp.fchk', ne: 70 }, { f: 'cclib/FChk16/C_bigbasis.fchk', ne: 6 },
    { f: 'cclib/FChk16/Mo4OCl4-sp.fchk', ne: 52 }, { f: 'pyscf/h2co_cart.molden', ne: 16 }, { f: 'pyscf/oh_uhf.molden', ne: 9 },
  ];
  for (const c of cases) {
    const r = parse(c.f), chk = basisCheck(r.basis, setsOf(r));
    ok(chk.ok && chk.err < 1e-6, `${c.f}: orbitals orthonormal (max |CᵀSC − I| = ${chk.err.toExponential(1)}, ${chk.cartNorm})`);
    const n = chk.pb.nbf, P = r.density ? I.fromLower(r.density, n) : I.densityMatrix(setsOf(r), n);
    ok(Math.abs(I.traceProduct(P, chk.S, n) - c.ne) < 1e-6, `${c.f}: tr(PS) = ${c.ne} electrons`);
  }
  {
    const r = parse('cclib/FChk16/Mo4OCl4-sp.fchk'), chk = basisCheck(r.basis, setsOf(r)), n = chk.pb.nbf, P = I.fromLower(r.density, n);
    ok(r.basis.shells.some(s => s.l === 2 && s.pure), 'Mo4OCl4 has pure d shells');
    const q = I.mulliken(chk.pb, P, chk.S, r.zeff), mu = I.dipole(chk.pb, P, nucOf(r));
    ok(q.every((v, i) => Math.abs(v - r.charges.mulliken[i]) < 2e-6), 'Mulliken charges with ECP = fchk values · ' + Array.from(q).map(v => v.toFixed(5)).join(' '));
    ok(mu.every((v, d) => Math.abs(v * Q.DEBYE - r.dipole.v[d]) < 1e-5), 'dipole with ECP (anion, origin at 0) = fchk value');
  }
  {
    const r = parse('cclib/FChk16/dvb_sp.fchk'), chk = basisCheck(r.basis, setsOf(r)), n = chk.pb.nbf, P = I.fromLower(r.density, n);
    const q = I.mulliken(chk.pb, P, chk.S, r.atoms.map(a => a.z));
    ok(q.every((v, i) => Math.abs(v - r.charges.mulliken[i]) < 2e-6), 'divinylbenzene Mulliken charges = fchk values');
  }
  {
    const r = parse('pyscf/h2co_cart.molden'), h = JSON.parse(read('pyscf/h2co_ref.json')), chk = basisCheck(r.basis, setsOf(r)), n = chk.pb.nbf;
    const P = I.densityMatrix(setsOf(r), n), q = I.mulliken(chk.pb, P, chk.S, r.atoms.map(a => a.z)), mu = I.dipole(chk.pb, P, nucOf(r));
    ok(q.every((v, i) => Math.abs(v - h.mulliken[i]) < 1e-7), 'formaldehyde Mulliken charges = PySCF');
    ok(mu.every((v, d) => Math.abs(v - h.dipole_au[d]) < 1e-7) && Math.abs(Math.hypot(...mu) * Q.DEBYE - Math.hypot(...h.dipole_debye)) < 1e-6, 'formaldehyde dipole = PySCF (a.u. and Debye)');
    // 정규화 약속을 일부러 틀리면 검사가 알아챈다(Cartesian d: 성분마다 정규화 ↔ x^l 정규화)
    const wrong = I.orthoError(I.overlap(B.prepBasis(r.basis, 'xl')), setsOf(r), n);
    ok(wrong > 1e-2, 'orthonormality check notices a wrong Cartesian normalization · ' + wrong.toFixed(3));
  }
  {
    // 정규화 약속이 다른 파일(모든 Cartesian 성분이 x^l의 정규화를 함께 쓰는 프로그램)도 알아서 맞춘다
    const r = parse('pyscf/h2co_cart.molden'), pbE = B.prepBasis(r.basis, 'each'), pbX = B.prepBasis(r.basis, 'xl'), n = pbE.nbf;
    // 'each' 함수 = k·'xl' 함수 → 'xl'로 읽을 계수 = k × 원래 계수
    const k = new Float64Array(n);
    pbE.shells.forEach((s, i) => { for (let f = 0; f < s.nf; f++) k[s.off + f] = s.U[f * s.nc + f] / pbX.shells[i].U[f * s.nc + f]; });
    const C = Float64Array.from(r.mo.alpha.C, (v, i) => v * k[i % n]);
    const chk = basisCheck(r.basis, [{ ...r.mo.alpha, C }]);
    ok(chk.ok && chk.cartNorm === 'xl', 'basis check switches to the other Cartesian normalization when needed');
    const bad = basisCheck(r.basis, [{ ...r.mo.alpha, C: Float64Array.from(r.mo.alpha.C, (v, i) => (i % n === 5 ? -v : v)) }]);
    ok(!bad.ok && bad.err > 1e-3, 'basis check refuses orbitals that are not orthonormal (wrong sign convention)');
  }

  // ---- 격자: MO, 밀도, ESP = PySCF cube (cube 파일은 유효 숫자 5–6자리) ----
  {
    const r = parse('pyscf/h2co_cart.molden'), pb = B.prepBasis(r.basis), n = pb.nbf, h = JSON.parse(read('pyscf/h2co_ref.json'));
    const cmp = (vals, g) => { let e = 0, m = 0; for (let k = 0; k < vals.length; k++) { e = Math.max(e, Math.abs(vals[k] - g.values[k])); m = Math.max(m, Math.abs(g.values[k])); } return e / m; };
    const homo = parse('pyscf/h2co_homo.cube').grids[0], dens = parse('pyscf/h2co_density.cube').grids[0], esp = parse('pyscf/h2co_esp.cube').grids[0];
    let ticks = 0;
    const mo = await B.orbitalGrid(pb, r.mo.alpha.C.subarray((h.homo - 1) * n, h.homo * n), homo, async () => { ticks++; });
    ok(cmp(mo, homo) < 2e-5 && ticks === homo.n[0], 'HOMO on a grid = PySCF cube (with progress per slab) · ' + cmp(mo, homo).toExponential(1));
    const d = await B.densityGrid(pb, setsOf(r), dens);
    ok(cmp(d, dens) < 3e-5, 'electron density on a grid = PySCF cube · ' + cmp(d, dens).toExponential(1));
    const setup = I.espSetup(pb, I.densityMatrix(setsOf(r), n)), nuc = nucOf(r), v = new Float32Array(esp.values.length);
    let k = 0;
    for (let i = 0; i < esp.n[0]; i++) for (let j = 0; j < esp.n[1]; j++) for (let l = 0; l < esp.n[2]; l++) { const p = B.gridPoint(esp, i, j, l); v[k++] = I.espAt(setup, nuc, p[0], p[1], p[2]); }
    ok(cmp(v, esp) < 3e-5, 'electrostatic potential = PySCF cube · ' + cmp(v, esp).toExponential(1));
  }
  // ---- MO 계수는 돌리지 않는다: 주 파일과 방향이 다르면 격자를 기저 함수 좌표계로 거꾸로 옮겨 계산한다 ----
  {
    const T0 = { R: [[0.36, 0.48, -0.8], [-0.8, 0.6, 0], [0.48, 0.64, 0.6]], cp: [0.1, 0.2, 0.3], cq: [1.5, -0.7, 2.2] };
    const base = Q.moveResult(parse('pyscf/h2co_homo.cube'), T0);
    base.format = 'gaussian';   // 주 파일 역할(순위 0)
    const { res } = Q.mergeResults([base, parse('pyscf/h2co_cart.molden')]);
    const T = res.moFrame && res.moFrame.T;
    ok(T && T.R.every((r, i) => r.every((x, j) => Math.abs(x - T0.R[i][j]) < 1e-6)), 'MO file in another orientation: basis frame → result frame recorded');
    const g = res.grids[0], spec = moveSpec(g, T, Q.BOHR, true), pb = B.prepBasis(res.basis), n = pb.nbf, h = JSON.parse(read('pyscf/h2co_ref.json'));
    const v = await B.orbitalGrid(pb, res.mo.alpha.C.subarray((h.homo - 1) * n, h.homo * n), spec);
    let e = 0; for (let k = 0; k < v.length; k++) e = Math.max(e, Math.abs(v[k] - g.values[k]));
    ok(e < 1e-5, 'orbital on the result-frame grid = cube values · ' + e.toExponential(1));
    // 쌍극자도 결과 좌표계로 돌린다
    const chk = basisCheck(res.basis, setsOf(res)), P = I.densityMatrix(setsOf(res), n), mu = I.dipole(chk.pb, P, res.moFrame.atoms.map((p, i) => ({ z: res.atoms[i].z, c: p.map(x => x / Q.BOHR) })));
    const muR = rotate(T.R, mu), ref = rotate(T0.R, h.dipole_au);
    ok(muR.every((x, d) => Math.abs(x - ref[d]) < 1e-6), 'dipole rotated into the result frame');
  }
  // ---- Boys 함수: 작은 T·큰 T·표 경계 ----
  {
    const F = new Float64Array(20), exact0 = T => (T < 1e-12 ? 1 : 0.5 * Math.sqrt(Math.PI / T) * erf(Math.sqrt(T)));
    let e = 0;
    for (const T of [0, 1e-9, 0.024, 0.5, 3.3, 12.71, 29.99, 39.97, 40, 41, 120]) { I.boys(8, T, F); e = Math.max(e, Math.abs(F[0] - exact0(T))); }
    ok(e < 1e-12, 'Boys F0 = √π erf(√T)/(2√T) · ' + e.toExponential(1));
    I.boys(6, 0, F);
    ok([0, 1, 2, 3, 4, 5, 6].every(n => Math.abs(F[n] - 1 / (2 * n + 1)) < 1e-13), 'Boys Fn(0) = 1/(2n+1)');
  }
}
// erf (Abramowitz–Stegun 7.1.26은 정밀도가 모자라 급수·연분수로)
function erf(x) {
  if (x < 3) { let s = 0, term = x; for (let n = 0; n < 200; n++) { s += term / (2 * n + 1); term *= -x * x / (n + 1); if (Math.abs(term) < 1e-18) break; } return 2 / Math.sqrt(Math.PI) * s; }
  // erfc 연분수
  let f = 0; for (let k = 60; k >= 1; k--) f = k / 2 / (x + f);
  return 1 - Math.exp(-x * x) / Math.sqrt(Math.PI) / (x + f);
}
