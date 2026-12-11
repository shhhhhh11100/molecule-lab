/* qc/xtb.js — xtb 화면 출력(xtb … > out), xtb 진동 스펙트럼(vibspectrum, Turbomole 모양) 읽기
   · xtb 화면 출력에는 보통 원자 좌표가 없다(최적화하면 마지막에 'final structure:'만 찍힌다).
     좌표는 함께 연 입력 .xyz, 최적화 단계 xtbopt.log, 진동 모드 g98.out에서 가져온다(qc/index.js mergeResults).
   · 최적화 단계: 'CYCLE n' 뒤의 '* total energy', 'gradient norm'. 좌표는 xtbopt.log에서.
   · 오비탈 표는 HOMO 근처만 찍히고 사이를 '...'로 건너뛴다 → 찍힌 것만 둔다(sparse).
   · 전하는 GFN 부분 전하(q 열). Mulliken이 아니다.
   · 쌍극자 'full:' 줄의 x y z 단위는 판에 따라 a.u.로 찍힌다 → tot(Debye)과 맞는 쪽으로 판단한다. */
import { lines, nums, num, newResult, warn, fail, sym, zOf, DEBYE } from './util.js';

export function parseXtb(text, file) {
  const L = lines(text), r = newResult('xtb', file);
  r.program = 'xtb';
  const cycles = [];
  let orb = null, fin = null, freq = null, ir = null, red = null, cyc = null;
  for (let i = 0; i < L.length; i++) {
    const s = L[i];
    let m;
    if ((m = s.match(/\*\s*xtb version\s+(\S+)/))) { r.version = m[1]; continue; }
    if ((m = s.match(/program call\s*:\s*(.*)$/))) { r.route = m[1].trim(); continue; }
    if ((m = s.match(/:\s*Hamiltonian\s+(\S+)\s*:/))) { r.method = m[1]; continue; }
    if ((m = s.match(/^\s*\.+\s*CYCLE\s+(\d+)\s*\.+/))) { cyc = { e: null, gnorm: null }; cycles.push(cyc); r.opt = r.opt || { done: false, converged: false }; continue; }
    if ((m = s.match(/^\s*\*\s*total energy\s*:\s*(\S+)\s*Eh/)) && cyc) { cyc.e = num(m[1]); continue; }
    if ((m = s.match(/^\s*gradient norm\s*:\s*(\S+)\s*Eh/)) && cyc) { cyc.gnorm = num(m[1]); continue; }
    if (/GEOMETRY OPTIMIZATION CONVERGED/.test(s)) { r.opt = r.opt || {}; r.opt.done = true; r.opt.converged = true; continue; }
    if (/FAILED TO CONVERGE GEOMETRY OPTIMIZATION/.test(s)) { r.opt = r.opt || {}; r.opt.done = true; r.opt.converged = false; continue; }
    if (/^\s*final structure:/.test(s)) {
      let k = i + 1; while (k < L.length && !/^\s*\d+\s*$/.test(L[k])) k++;
      const n = parseInt(L[k], 10), atoms = [];
      for (let a = 0; a < n; a++) {
        const t = (L[k + 2 + a] || '').trim().split(/\s+/);
        if (t.length < 4) break;
        atoms.push({ s: t[0], p: [num(t[1]), num(t[2]), num(t[3])] });
      }
      if (atoms.length === n) fin = atoms;
      i = k + 1 + n; continue;
    }
    // 오비탈 표: '#    Occupation            Energy/Eh            Energy/eV' 아래. 마지막 표를 쓴다
    if (/^\s*#\s+Occupation\s+Energy\/Eh\s+Energy\/eV/.test(s)) {
      const list = [];
      let k = i + 1;
      for (; k < L.length; k++) {
        const t = L[k].trim();
        if (/^-+$/.test(t) || /^\.\.\./.test(t)) continue;
        if (!t || /Fermi-level/.test(t)) break;
        const v = t.replace(/\((HOMO|LUMO)\)/, '').trim().split(/\s+/).map(Number);
        if (!Number.isInteger(v[0]) || v.some(x => isNaN(x))) break;
        if (v.length >= 4) list.push({ n: v[0], occ: v[1], e: v[2] });
        else if (v.length === 3) list.push({ n: v[0], occ: 0, e: v[1] });
      }
      if (list.length) orb = { alpha: list, beta: null, sparse: true };
      i = k - 1; continue;
    }
    if ((m = s.match(/::\s*total charge\s+(\S+)\s*e\s*::/))) { r.charge = Math.round(num(m[1])); continue; }
    if ((m = s.match(/\|\s*TOTAL ENERGY\s+(\S+)\s*Eh\s*\|/))) { r.energy.total = num(m[1]); continue; }
    if ((m = s.match(/\|\s*TOTAL FREE ENERGY\s+(\S+)\s*Eh\s*\|/))) { r.energy.g = num(m[1]); continue; }
    if ((m = s.match(/::\s*zero point energy\s+(\S+)\s*Eh/))) { r.energy.zpeCorr = num(m[1]); continue; }
    if ((m = s.match(/\|\s*HOMO-LUMO GAP\s+(\S+)\s*eV\s*\|/))) { r.gapEV = num(m[1]); continue; }
    // 부분 전하 표: '#   Z          covCN         q      C6AA      α(0)'
    if (/^\s*#\s+Z\s+covCN\s+q\s+C6AA/.test(s)) {
      const q = [];
      for (let k = i + 1; k < L.length; k++) {
        const t = L[k].trim().split(/\s+/);
        if (!/^\d+$/.test(t[0]) || t.length < 5) break;
        q.push(num(t[4]));
      }
      if (q.length) r.charges.gfn = q;
      continue;
    }
    if (/^molecular dipole:/.test(s)) {
      for (let k = i + 1; k < i + 5 && k < L.length; k++) {
        const c = L[k].match(/^\s*full:\s*(.*)$/);
        if (!c) continue;
        const v = nums(c[1]);
        if (v.length >= 4) {
          const tot = v[3], mag = Math.hypot(v[0], v[1], v[2]);
          // 성분이 a.u.이면 |v|·2.5417 ≈ tot
          const au = tot > 1e-3 && Math.abs(mag * DEBYE - tot) < Math.abs(mag - tot);
          const d = au ? v.slice(0, 3).map(x => x * DEBYE) : v.slice(0, 3);
          r.dipole = { v: d, tot };
        }
        break;
      }
      continue;
    }
    if (/projected vibrational frequencies/.test(s)) {
      freq = [];
      for (let k = i + 1; k < L.length && /^eigval\s*:/.test(L[k]); k++) nums(L[k].split(':')[1]).forEach(x => freq.push(x));
      continue;
    }
    if (/^\s*reduced masses \(amu\)/.test(s) || /^\s*IR intensities \(km/.test(s)) {
      const out = new Map();
      for (let k = i + 1; k < L.length; k++) {
        const ps = [...L[k].matchAll(/(\d+):\s*(-?\d+\.\d+)/g)];
        if (!ps.length) break;
        ps.forEach(p => out.set(+p[1], num(p[2])));
      }
      if (/reduced/.test(s)) red = out; else ir = out;
      continue;
    }
    if (/normal termination of xtb/.test(s)) { r.normal = true; continue; }
    if (/abnormal termination of xtb/.test(s)) { r.normal = false; continue; }
  }
  if (orb) r.orbitals = orb;
  if (r.charge == null) r.charge = 0;
  if (cycles.length) r.frames = cycles.map(c => ({ p: null, e: c.e, conv: null, gnorm: c.gnorm }));
  if (fin) {
    r.atoms = fin.map(a => { const e = sym(a.s); return { el: e, z: zOf(e), p: a.p }; });
    r.finalOnly = true;
  }
  if (freq) {
    // 병진·회전(0 cm⁻¹) 6개(직선 분자 5개)를 뺀다
    const idx = freq.map((f, i) => i).filter(i => Math.abs(freq[i]) > 1e-3);
    r.vib = {
      freq: idx.map(i => freq[i]), sym: idx.map(() => ''), modes: null,
      ir: ir && ir.size ? idx.map(i => (ir.has(i + 1) ? ir.get(i + 1) : 0)) : null,
      redMass: red && red.size ? idx.map(i => (red.has(i + 1) ? red.get(i + 1) : 0)) : null,
    };
  }
  if (r.method && /^GFN/i.test(r.method)) r.chargeKind = r.method;
  if (!r.version && !r.method) throw fail('xtb 출력으로 읽을 수 없어요', 'qcBadFile', { what: 'xtb' });
  // 'normal termination of xtb'는 보통 표준 오류로 나가 화면 출력 파일에 없다 → 없으면 모름(null)
  if (!r.atoms) warn(r, 'needGeometry');
  return r;
}

// Turbomole 모양 진동 스펙트럼 ($vibrational spectrum … $end): 진동수와 IR 세기만 있다(모드 없음)
export function parseVibSpectrum(text, file) {
  const L = lines(text), r = newResult('vibspectrum', file);
  const f = [], ir = [], sy = [];
  let on = false;
  for (const s of L) {
    if (/^\$vibrational spectrum/.test(s)) { on = true; continue; }
    if (/^\$end/.test(s)) break;
    if (!on || /^\s*#/.test(s) || !s.trim()) continue;
    const t = s.trim().split(/\s+/);
    if (!/^\d+$/.test(t[0])) continue;
    const hasSym = isNaN(Number(t[1]));
    const fr = num(t[hasSym ? 2 : 1]), it = num(t[hasSym ? 3 : 2]);
    if (!isFinite(fr) || Math.abs(fr) < 1e-3) continue;
    f.push(fr); ir.push(isFinite(it) ? it : 0); sy.push(hasSym ? t[1] : '');
  }
  if (!f.length) throw fail('진동 스펙트럼 파일에서 진동수를 찾지 못했어요', 'qcNoFreq');
  r.vib = { freq: f, ir, sym: sy, redMass: null, modes: null };
  r.normal = null;
  warn(r, 'needGeometry');
  return r;
}
