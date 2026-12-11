/* qc/fchk.js — Gaussian 서식 체크포인트(.fchk, formchk 결과) 읽기
   항목 줄: 이름(1–40열), 종류 I·R·C·L(44열), 값 하나 또는 'N= 개수' 뒤 여러 줄 배열(I 6개, R 5개씩).
   좌표·껍질 중심은 bohr. 껍질 종류: 0 s, 1 p, −1 sp, 2 Cartesian d(6D), −2 순수 d(5D), ±3 f, ±4 g.
   쓰는 것: 원자, 전하·다중도, 에너지, 오비탈 에너지·계수, 기저, 전체 SCF 밀도, Mulliken 전하, 쌍극자(a.u.),
   진동(Vib-E2: 진동수·환산 질량·힘 상수·IR 세기 … 모드마다 14개 값을 종류별로 이어 둠, Vib-Modes), 최적화 단계(Opt point). */
import { lines, num, newResult, atomsOf, fail, BOHR, DEBYE } from './util.js';
import { makeShell } from './basis.js';

const NUM = /[-+]?(?:\d+\.?\d*|\.\d+)(?:[EeDd][-+]?\d+)?/g;

export function readFchkFields(text) {
  const L = lines(text), F = new Map();
  for (let i = 2; i < L.length; i++) {
    const s = L[i];
    if (!/^[A-Za-z]/.test(s) || s.length < 44) continue;
    const name = s.slice(0, 40).trim(), type = s[43], rest = s.slice(44).trim();
    if (!'IRCL'.includes(type)) continue;
    const m = rest.match(/^N=\s*(\d+)/);
    if (!m) { F.set(name, type === 'C' ? rest : type === 'L' ? rest === 'T' : num(rest)); continue; }
    const n = +m[1];
    if (type === 'C') { const nl = Math.ceil(n / 5); F.set(name, L.slice(i + 1, i + 1 + nl).join('').trim()); i += nl; continue; }
    const a = type === 'I' ? new Int32Array(n) : type === 'L' ? new Uint8Array(n) : new Float64Array(n);
    let got = 0, k = i + 1;
    for (; k < L.length && got < n; k++) {
      if (type === 'L') { for (const c of L[k].trim()) if (got < n) a[got++] = c === 'T' ? 1 : 0; continue; }
      const ms = L[k].match(NUM);
      if (ms) for (const v of ms) { if (got < n) a[got++] = type === 'I' ? parseInt(v, 10) : num(v); }
    }
    if (got < n) throw fail(`fchk 파일의 '${name}' 항목이 중간에 끊겼어요`, 'qcBadFchk', { field: name });
    F.set(name, a); i = k - 1;
  }
  return { F, head: L[1] || '', title: (L[0] || '').trim() };
}

export function parseFchk(text, file) {
  const { F, head, title } = readFchkFields(text), r = newResult('fchk', file);
  const need = k => { if (!F.has(k)) throw fail(`fchk 파일에 '${k}' 항목이 없어요`, 'qcBadFchk', { field: k }); return F.get(k); };
  r.program = 'Gaussian (fchk)';
  r.title = title || null;
  const h = head.trim().split(/\s{2,}/);
  r.jobType = h[0] || null; r.method = h[1] ? h[1].replace(/^(R|U|RO)(?=[A-Z])/, '') : null; r.basisSet = h[2] || null;
  if (F.has('Route')) r.route = String(F.get('Route')).replace(/\s+/g, ' ').trim();
  const Z = Array.from(need('Atomic numbers'));
  const X = need('Current cartesian coordinates');
  if (X.length !== 3 * Z.length) throw fail("fchk 파일의 'Current cartesian coordinates' 개수가 원자 수와 맞지 않아요", 'qcBadFchk', { field: 'Current cartesian coordinates' });
  const P = Z.map((z, i) => [X[3 * i] * BOHR, X[3 * i + 1] * BOHR, X[3 * i + 2] * BOHR]);
  r.charge = F.has('Charge') ? F.get('Charge') : null;
  r.mult = F.has('Multiplicity') ? F.get('Multiplicity') : null;
  if (F.has('Total Energy')) r.energy.total = F.get('Total Energy');
  if (F.has('SCF Energy')) r.energy.scf = F.get('SCF Energy');
  if (F.has('Nuclear charges')) r.zeff = Array.from(F.get('Nuclear charges'));
  r.nelec = F.has('Number of electrons') ? F.get('Number of electrons') : null;
  const na = F.get('Number of alpha electrons'), nb = F.get('Number of beta electrons');
  // 최적화 단계 (Opt point 1 …)
  const og = [...F.keys()].find(k => /^Opt point\s+\d+ Geometries/.test(k)), oe = [...F.keys()].find(k => /^Opt point\s+\d+ Results for each geome/.test(k));
  if (og && F.get(og).length % (3 * Z.length) === 0 && F.get(og).length > 3 * Z.length) {
    const G = F.get(og), ng = G.length / (3 * Z.length), per = F.has('Optimization Num results per geometry') ? F.get('Optimization Num results per geometry') : 2;
    const E = oe ? F.get(oe) : null;
    for (let g = 0; g < ng; g++) {
      const p = Z.map((z, i) => [0, 1, 2].map(d => G[3 * Z.length * g + 3 * i + d] * BOHR));
      r.frames.push({ p, e: E && E.length >= per * ng ? E[per * g] : null, conv: null });
    }
    if (/opt/i.test(r.jobType || '')) r.opt = { done: true, converged: true };
    const last = r.frames[r.frames.length - 1];
    if (Math.max(...last.p.flatMap((q, i) => q.map((v, d) => Math.abs(v - P[i][d])))) > 1e-4) r.frames.push({ p: P.map(q => q.slice()), e: r.energy.total != null ? r.energy.total : null, conv: null });
  }
  r.atoms = atomsOf(Z, P.map(q => q.slice()));
  if (!r.frames.length) r.frames.push({ p: P.map(q => q.slice()), e: r.energy.total != null ? r.energy.total : null, conv: null });
  // 기저
  if (F.has('Shell types')) {
    const ty = need('Shell types'), np = need('Number of primitives per shell'), at = need('Shell to atom map');
    const ex = need('Primitive exponents'), cc = need('Contraction coefficients'), sp = F.get('P(S=P) Contraction coefficients'), xyz = need('Coordinates of each shell');
    const shells = [];
    let p0 = 0;
    for (let s = 0; s < ty.length; s++) {
      const t = ty[s], n = np[s], c = [xyz[3 * s], xyz[3 * s + 1], xyz[3 * s + 2]], atom = at[s] - 1;
      const e = Array.from(ex.subarray(p0, p0 + n));
      if (t === -1) {
        shells.push(makeShell(atom, c, 0, false, e, Array.from(cc.subarray(p0, p0 + n)), 'fchk'));
        shells.push(makeShell(atom, c, 1, false, e, Array.from(sp.subarray(p0, p0 + n)), 'fchk'));
      } else shells.push(makeShell(atom, c, Math.abs(t), t < 0, e, Array.from(cc.subarray(p0, p0 + n)), 'fchk'));
      p0 += n;
    }
    r.basis = { shells, nbf: shells.reduce((a, s) => a + s.nf, 0), source: 'fchk' };
    const nbf = F.get('Number of basis functions');
    if (nbf != null && nbf !== r.basis.nbf) throw fail(`fchk 파일의 기저 함수 수(${nbf})가 껍질에서 센 수(${r.basis.nbf})와 달라요`, 'qcBasisCount', { a: nbf, b: r.basis.nbf });
  }
  // 오비탈
  const mos = spin => {
    const E = F.get(spin + ' Orbital Energies'), C = F.get(spin + ' MO coefficients');
    if (!E) return null;
    const nel = spin === 'Alpha' ? na : nb, closed = !F.has('Beta Orbital Energies');
    const occ = Array.from(E, (e, i) => (i < nel ? (closed ? 2 : 1) : 0));
    return { e: Array.from(E), occ, C: C && r.basis && C.length === E.length * r.basis.nbf ? C : null };
  };
  const A = mos('Alpha'), B = mos('Beta');
  if (A) {
    r.orbitals = { alpha: A.e.map((e, i) => ({ n: i + 1, e, occ: A.occ[i] })), beta: B ? B.e.map((e, i) => ({ n: i + 1, e, occ: B.occ[i] })) : null };
    if (A.C) r.mo = { alpha: A, beta: B && B.C ? B : null };
  }
  if (F.has('Total SCF Density') && r.basis && F.get('Total SCF Density').length === r.basis.nbf * (r.basis.nbf + 1) / 2) r.density = F.get('Total SCF Density');
  if (F.has('Mulliken Charges')) r.charges.mulliken = Array.from(F.get('Mulliken Charges'));
  if (F.has('ESP Charges')) r.charges.esp = Array.from(F.get('ESP Charges'));
  if (F.has('NPA Charges')) r.charges.npa = Array.from(F.get('NPA Charges'));
  if (F.has('Dipole Moment')) { const d = F.get('Dipole Moment'), v = [d[0] * DEBYE, d[1] * DEBYE, d[2] * DEBYE]; r.dipole = { v, tot: Math.hypot(...v) }; }
  // 진동
  if (F.has('Vib-E2') && F.has('Number of Normal Modes')) {
    const nm = F.get('Number of Normal Modes'), e2 = F.get('Vib-E2'), vm = F.get('Vib-Modes');
    if (nm > 0 && e2.length >= 4 * nm) {
      const sl = k => Array.from(e2.subarray(k * nm, (k + 1) * nm));
      const N3 = 3 * Z.length;
      r.vib = { freq: sl(0), redMass: sl(1), ir: sl(3), sym: new Array(nm).fill(''), modes: vm && vm.length === nm * N3 ? Array.from({ length: nm }, (_, k) => vm.slice(k * N3, (k + 1) * N3)) : null };
    }
  }
  r.normal = null;   // fchk에는 종료 상태가 없다(formchk는 끝난 계산의 chk로 만든다)
  return r;
}
