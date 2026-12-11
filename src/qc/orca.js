/* qc/orca.js — ORCA 출력(.out) 읽기 (ORCA 5–6에서 확인)
   · 'CARTESIAN COORDINATES (ANGSTROEM)' 표가 나올 때마다 새 단계. 'FINAL SINGLE POINT ENERGY'와 'Geometry convergence' 표는 그 단계 것.
     최적화가 끝난 뒤 같은 구조로 한 번 더 계산하면(FINAL ENERGY EVALUATION) 마지막 단계에 합친다.
   · 오비탈 에너지, Mulliken·Löwdin 전하, 쌍극자는 마지막으로 찍힌 것(최적화 중에는 단계마다 찍힌다).
   · 쌍극자는 a.u.로 찍히므로 Debye로 바꾼다.
   · 진동: 'VIBRATIONAL FREQUENCIES'의 0인 모드(병진·회전 6개 또는 5개)는 뺀다. 'NORMAL MODES'는 3N×3N 표(10열씩),
     'IR SPECTRUM'은 모드 번호로 짝을 맞춘다. */
import { lines, num, newResult, warn, fail, sameGeom, zOf, atomsOf, DEBYE } from './util.js';

const JOBWORDS = new Set(['opt', 'freq', 'numfreq', 'sp', 'tightopt', 'looseopt', 'verytightopt', 'tightscf', 'verytightscf', 'loosescf', 'normalscf',
  'usesym', 'nousesym', 'rks', 'uks', 'roks', 'rhf', 'uhf', 'rohf', 'largeprint', 'miniprint', 'normalprint', 'printbasis', 'printmos', 'xyzfile',
  'rijcosx', 'rijk', 'ri', 'noautostart', 'autoaux', 'defgrid1', 'defgrid2', 'defgrid3', 'grid4', 'grid5', 'grid6', 'finalgrid5', 'finalgrid6',
  'd3', 'd3bj', 'd3zero', 'd4', 'copt', 'zopt', 'gdiis-opt', 'kdiis', 'soscf', 'nososcf', 'slowconv', 'veryslowconv', 'moread', 'keepdens', 'nmr', 'printhess', 'anfreq', 'ts', 'optts', 'irc', 'scanTS'.toLowerCase()]);
const BASISLIKE = /^(sto-|\d-\d|def2|ma-def2|cc-p|aug-cc|pc-|apc-|sv\b|svp|tzvp|qzvp|6-|3-21|ano-|sarc|dkh|zora)/i;

export function parseOrca(text, file) {
  const L = lines(text), r = newResult('orca', file);
  const steps = [];
  let cur = null, orb = null, orbAt = -1, freqs = null, modes = null, irTab = null, inFinal = false;
  for (let i = 0; i < L.length; i++) {
    const s = L[i];
    let m;
    if (/^CARTESIAN COORDINATES \(ANGSTROEM\)/.test(s)) {
      const Z = [], P = [];
      let k = i + 2;
      for (; k < L.length; k++) {
        const t = L[k].trim().split(/\s+/);
        if (t.length < 4 || !/^[A-Za-z]/.test(t[0])) break;
        const z = zOf(t[0].replace(/[:*].*$/, ''));
        if (!z) continue;
        Z.push(z); P.push([num(t[1]), num(t[2]), num(t[3])]);
      }
      const prev = steps[steps.length - 1];
      if (inFinal && prev && sameGeom(prev.P, P, 2e-6)) cur = prev;
      else { cur = { Z, P, e: null, conv: null }; steps.push(cur); }
      i = k - 1; continue;
    }
    if (/FINAL ENERGY EVALUATION AT THE STATIONARY POINT/.test(s)) { inFinal = true; continue; }
    if ((m = s.match(/^\s*Program Version\s+(\S+)/))) { r.program = 'ORCA'; r.version = m[1]; continue; }
    if ((m = s.match(/^\|\s*\d+>\s*!\s*(.*)$/))) { r.route = (r.route ? r.route + ' ' : '! ') + m[1].trim(); continue; }
    if ((m = s.match(/^Your calculation utilizes the basis:\s*(.+)$/))) { r.basisSet = m[1].trim(); continue; }
    if ((m = s.match(/^\s*Total Charge\s+Charge\s+\.+\s+(-?\d+)/))) { r.charge = +m[1]; continue; }
    if ((m = s.match(/^\s*Multiplicity\s+Mult\s+\.+\s+(\d+)/))) { r.mult = +m[1]; continue; }
    if ((m = s.match(/^FINAL SINGLE POINT ENERGY\s+(\S+)/))) { if (cur) cur.e = num(m[1]); r.energy.total = num(m[1]); continue; }
    if (/\|Geometry convergence\|/.test(s)) {
      const conv = [];
      for (let k = i + 3; k < L.length && k < i + 12; k++) {
        const c = L[k].match(/^\s*(Energy change|RMS gradient|MAX gradient|RMS step|MAX step)\s+(\S+)\s+(\S+)\s+(YES|NO)/);
        if (!c) { if (/^\s*\.{5,}|^\s*-{5,}/.test(L[k])) break; continue; }
        const key = { 'Energy change': 'dE', 'RMS gradient': 'rmsF', 'MAX gradient': 'maxF', 'RMS step': 'rmsD', 'MAX step': 'maxD' }[c[1]];
        conv.push({ key, value: num(c[2]), thr: num(c[3]), ok: c[4] === 'YES' });
      }
      if (cur) cur.conv = conv;
      continue;
    }
    if (/THE OPTIMIZATION HAS CONVERGED/.test(s)) { r.opt = r.opt || {}; r.opt.converged = true; continue; }
    if (/OPTIMIZATION RUN DONE/.test(s)) { r.opt = r.opt || {}; r.opt.done = true; continue; }
    if (/GEOMETRY OPTIMIZATION CYCLE/.test(s)) { r.opt = r.opt || {}; continue; }
    // 오비탈 에너지 (닫힌 껍질: 한 표 / 열린 껍질: SPIN UP, SPIN DOWN)
    if (/^ORBITAL ENERGIES\s*$/.test(s)) {
      orb = { alpha: [], beta: null }; orbAt = steps.length - 1;
      let list = orb.alpha, k = i + 2;
      // 빈 줄 다음에 SPIN DOWN 표가 오는지
      const downNext = k0 => { for (let j = k0 + 1; j < Math.min(L.length, k0 + 4); j++) { if (/SPIN DOWN ORBITALS/.test(L[j])) return true; if (L[j].trim()) return false; } return false; };
      for (; k < L.length; k++) {
        const t = L[k].trim();
        if (/^SPIN UP ORBITALS/.test(t)) { list = orb.alpha; continue; }
        if (/^SPIN DOWN ORBITALS/.test(t)) { orb.beta = []; list = orb.beta; continue; }
        if (/^NO\s+OCC/.test(t) || /^-+$/.test(t)) continue;
        if (!t) { if (list.length && !(list === orb.alpha && downNext(k))) break; continue; }
        const v = t.split(/\s+/);
        if (!/^\d+$/.test(v[0]) || v.length < 4) break;
        list.push({ n: +v[0] + 1, occ: num(v[1]), e: num(v[2]) });
      }
      i = k - 1; continue;
    }
    if (/^MULLIKEN ATOMIC CHARGES/.test(s) || /^LOEWDIN ATOMIC CHARGES/.test(s)) {
      const q = [];
      for (let k = i + 2; k < L.length; k++) {
        const c = L[k].match(/^\s*\d+\s+\S+\s*:\s*(-?\d+\.\d+)/);
        if (!c) break;
        q.push(num(c[1]));
      }
      if (/^MULLIKEN/.test(s)) { r.charges.mulliken = q; r.propAt = steps.length - 1; } else r.charges.loewdin = q;
      continue;
    }
    if ((m = s.match(/^Total Dipole Moment\s*:\s*(\S+)\s+(\S+)\s+(\S+)/))) {
      const v = [num(m[1]) * DEBYE, num(m[2]) * DEBYE, num(m[3]) * DEBYE];
      r.dipole = { v, tot: Math.hypot(...v) };
      continue;
    }
    if (/^VIBRATIONAL FREQUENCIES\s*$/.test(s)) {
      freqs = [];
      for (let k = i + 2; k < L.length; k++) {
        const c = L[k].match(/^\s*(\d+):\s+(-?\d+\.\d+)\s+cm\*\*-1\s*(\S*)/);
        if (!c) { if (freqs.length && !L[k].trim()) break; continue; }
        freqs.push({ k: +c[1], f: num(c[2]), sym: c[3] && !/\*/.test(c[3]) ? c[3].replace(/^\d+-/, '') : '' });
      }
      continue;
    }
    if (/^NORMAL MODES\s*$/.test(s)) {
      const rowsOf = new Map();
      let cols = null, k = i + 1;
      for (; k < L.length; k++) {
        const t = L[k].trim();
        if (/^-{5,}$/.test(t) && rowsOf.size) break;
        if (!t) continue;
        if (/^[A-Z]{4,}/.test(t) && rowsOf.size) break;
        const v = t.split(/\s+/);
        if (v.every(x => /^\d+$/.test(x))) { cols = v.map(Number); continue; }
        if (!cols || !/^\d+$/.test(v[0]) || v.length !== cols.length + 1) continue;
        const row = +v[0];
        if (!rowsOf.has(row)) rowsOf.set(row, new Map());
        cols.forEach((c, j) => rowsOf.get(row).set(c, num(v[j + 1])));
      }
      const n = rowsOf.size;
      modes = [];
      for (let c = 0; c < n; c++) { const a = new Float64Array(n); for (let rr = 0; rr < n; rr++) a[rr] = (rowsOf.get(rr) && rowsOf.get(rr).get(c)) || 0; modes.push(a); }
      i = k - 1; continue;
    }
    if (/^IR SPECTRUM\s*$/.test(s)) {
      irTab = new Map();
      for (let k = i + 1; k < L.length; k++) {
        const c = L[k].match(/^\s*(\d+):\s+(-?\d+\.\d+)\s+(\S+)\s+(\S+)/);
        if (c) { irTab.set(+c[1], num(c[4])); continue; }
        if (irTab.size && !L[k].trim()) break;
      }
      continue;
    }
    if ((m = s.match(/^Zero point energy\s+\.+\s+(\S+)/))) { r.energy.zpeCorr = num(m[1]); continue; }
    if ((m = s.match(/^Final Gibbs free energy\s+\.+\s+(\S+)/))) { r.energy.g = num(m[1]); continue; }
    if ((m = s.match(/^Total Enthalpy\s+\.+\s+(\S+)/))) { r.energy.h = num(m[1]); continue; }
    if (/\*\*\*\*ORCA TERMINATED NORMALLY\*\*\*\*/.test(s)) { r.normal = true; continue; }
  }
  if (!steps.length) throw fail('ORCA 출력에서 원자 좌표(CARTESIAN COORDINATES)를 찾지 못했어요', 'qcNoAtoms', { what: 'ORCA' });
  const Z = steps[0].Z;
  r.frames = steps.filter(st => st.Z.length === Z.length).map(st => ({ p: st.P, e: st.e, conv: st.conv }));
  const fin = r.frames[r.frames.length - 1];
  r.atoms = atomsOf(Z, fin.p.map(p => p.slice()));
  if (r.opt) { r.opt.done = !!r.opt.done; r.opt.converged = !!r.opt.converged; }
  else if (r.frames.length > 1) r.opt = { done: false, converged: false };
  // 방법: '!' 줄에서 작업 낱말·기저가 아닌 첫 낱말
  if (r.route) {
    const w = r.route.replace(/^!\s*/, '').split(/\s+/).filter(x => x && x !== '!' && !JOBWORDS.has(x.toLowerCase()) && !BASISLIKE.test(x) && !/\/(j|jk|c)$/i.test(x) && !/^(cpcm|smd|pal)/i.test(x));
    if (w.length) r.method = w[0].toUpperCase();
  }
  if (orb && orb.alpha.length) {
    r.orbitals = orb;
    if (!orb.beta && r.mult > 1) warn(r, 'orbSpin');
  }
  const pAt = r.propAt != null ? r.propAt : orbAt;
  delete r.propAt;
  if (pAt >= 0 && pAt < steps.length - 1) {
    const idx = r.frames.findIndex(f => f.p === steps[pAt].P);
    if (idx >= 0 && idx < r.frames.length - 1) r.propFrame = idx;
  }
  if (freqs && freqs.length) {
    const keep = freqs.filter(x => Math.abs(x.f) > 1e-3);
    r.vib = {
      freq: keep.map(x => x.f), sym: keep.map(x => x.sym),
      ir: irTab && irTab.size ? keep.map(x => (irTab.has(x.k) ? irTab.get(x.k) : 0)) : null, redMass: null,
      modes: modes && modes.length === freqs.length ? keep.map(x => modes[x.k]) : null,
    };
  }
  if (r.normal == null) { r.normal = false; warn(r, 'notFinished'); }
  return r;
}
