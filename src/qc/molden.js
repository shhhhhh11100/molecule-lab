/* qc/molden.js — Molden 형식(.molden, .molf, .mold) 읽기 (PySCF, ORCA orca_2mkl, Psi4, Molpro, xtb --molden 등)
   [Atoms] (AU|Angs): 원소 번호 원자번호 x y z
   [GTO]: 원자마다 '번호 0' 줄, 껍질마다 '종류 원시수 1.00' 줄과 '지수 계수'(sp는 계수 둘), 빈 줄로 원자 끝
   [5D] = 5D·7F, [5D10F], [5D7F], [7F], [9G] — 없으면 Cartesian. (대소문자 무시)
   [MO]: Sym=, Ene=, Spin=, Occup= 줄 뒤 '번호 계수' 줄들(0인 계수를 빼고 적는 프로그램도 있다)
   [FREQ], [FR-COORD](bohr), [FR-NORM-COORD], [INT]: 진동. [GEOCONV], [GEOMETRIES] (XYZ): 최적화 단계 */
import { lines, nums, num, newResult, atomsOf, fail, warn, zOf, BOHR } from './util.js';
import { makeShell } from './basis.js';

const LCH = { s: 0, p: 1, d: 2, f: 3, g: 4, h: 5, i: 6 };

export function parseMolden(text, file) {
  const L = lines(text), r = newResult('molden', file);
  // 부분 나누기: '[이름] 꼬리'
  const sec = [];
  L.forEach((s, i) => { const m = s.match(/^\s*\[([^\]]+)\]\s*(.*)$/); if (m) sec.push({ name: m[1].trim().toLowerCase(), tail: m[2].trim(), at: i }); });
  if (!sec.length || sec[0].name !== 'molden format') throw fail('Molden 파일이 아니에요 ([Molden Format] 줄이 없어요)', 'qcNotMolden');
  const body = name => { const k = sec.findIndex(s => s.name === name); if (k < 0) return null; const end = k + 1 < sec.length ? sec[k + 1].at : L.length; return { tail: sec[k].tail, rows: L.slice(sec[k].at + 1, end) }; };
  const has = name => sec.some(s => s.name === name);
  const head = L.slice(1, sec.length > 1 ? sec[1].at : 2).join(' ');
  const t = body('title');
  r.title = t ? t.rows.join(' ').trim() || null : null;
  const pm = (head + ' ' + (r.title || '')).match(/pyscf v?\[?([\d.]+)|orca|psi4|molpro|xtb|turbomole|cfour|molcas|terachem|nwchem|bagel/i);
  if (pm) { const w = pm[0].toLowerCase(); r.program = /pyscf/.test(w) ? 'PySCF' : /orca/.test(w) ? 'ORCA' : w.replace(/^./, c => c.toUpperCase()); if (pm[1]) r.version = pm[1]; }
  // 원자
  const A = body('atoms');
  let Z = [], P = [];
  if (A) {
    const au = /au/i.test(A.tail) || !/ang/i.test(A.tail);
    for (const s of A.rows) {
      const v = s.trim().split(/\s+/);
      if (v.length < 6) continue;
      const z = parseInt(v[2], 10) || zOf(v[0]);
      if (!(z > 0)) continue;
      Z.push(z); P.push([num(v[3]), num(v[4]), num(v[5])].map(x => (au ? x * BOHR : x)));
    }
  }
  // 진동 좌표만 있는 파일([FR-COORD])
  const FC = body('fr-coord');
  if (!Z.length && FC) for (const s of FC.rows) { const v = s.trim().split(/\s+/); if (v.length >= 4 && zOf(v[0])) { Z.push(zOf(v[0])); P.push([num(v[1]) * BOHR, num(v[2]) * BOHR, num(v[3]) * BOHR]); } }
  if (!Z.length) throw fail('Molden 파일에서 원자 좌표를 찾지 못했어요', 'qcNoAtoms', { what: 'Molden' });
  r.atoms = atomsOf(Z, P);
  // 최적화 단계
  const G = body('geometries'), GC = body('geoconv');
  if (G && /xyz/i.test(G.tail)) {
    const rows = G.rows;
    for (let i = 0; i < rows.length;) {
      const n = parseInt(rows[i], 10);
      if (!(n > 0)) { i++; continue; }
      const p = [];
      for (let a = 0; a < n; a++) { const v = (rows[i + 2 + a] || '').trim().split(/\s+/); p.push([num(v[1]), num(v[2]), num(v[3])]); }
      if (n === Z.length && p.every(q => q.every(isFinite))) r.frames.push({ p, e: null, conv: null });
      i += n + 2;
    }
    if (GC) {
      let key = null; const vals = {};
      for (const s of GC.rows) { const w = s.trim(); if (!w) continue; if (/^[a-z-]+$/i.test(w)) { key = w.toLowerCase(); vals[key] = []; } else if (key) vals[key].push(num(w)); }
      (vals.energy || []).forEach((e, k) => { if (r.frames[k]) r.frames[k].e = e; });
      const conv = { 'max-force': 'maxF', 'rms-force': 'rmsF', 'max-step': 'maxD', 'rms-step': 'rmsD' };
      r.frames.forEach((f, k) => { const c = Object.keys(conv).filter(x => vals[x] && vals[x][k] != null).map(x => ({ key: conv[x], value: vals[x][k], thr: null, ok: null })); if (c.length) f.conv = c; });
    }
    if (r.frames.length > 1) r.opt = { done: true, converged: null };
  }
  if (!r.frames.length) r.frames.push({ p: P.map(q => q.slice()), e: null, conv: null });
  // 기저
  const flags = new Set(sec.map(s => s.name));
  const pureD = flags.has('5d') || flags.has('5d7f') || flags.has('5d10f');
  const pureF = flags.has('5d') || flags.has('5d7f') || flags.has('7f');
  const pureG = flags.has('9g');
  const GTO = body('gto');
  if (GTO) {
    const shells = [], rows = GTO.rows;
    let atom = -1;
    for (let i = 0; i < rows.length; i++) {
      const w = rows[i].trim().split(/\s+/);
      if (!w[0]) continue;
      if (/^\d+$/.test(w[0]) && (w.length === 1 || w[1] === '0')) { atom = parseInt(w[0], 10) - 1; continue; }
      const ty = w[0].toLowerCase();
      if (!/^(s|p|d|f|g|h|i|sp)$/.test(ty)) continue;
      const n = parseInt(w[1], 10), e = [], c1 = [], c2 = [];
      for (let k = 0; k < n; k++) { const v = nums(rows[i + 1 + k]); e.push(v[0]); c1.push(v[1]); c2.push(v[2]); }
      i += n;
      if (atom < 0 || atom >= Z.length) throw fail('Molden 파일의 [GTO] 부분을 읽을 수 없어요', 'qcBadMolden', { sec: 'GTO' });
      const c = P[atom].map(x => x / BOHR);
      if (ty === 'sp') { shells.push(makeShell(atom, c, 0, false, e, c1, 'molden'), makeShell(atom, c, 1, false, e, c2, 'molden')); continue; }
      const l = LCH[ty];
      shells.push(makeShell(atom, c, l, (l === 2 && pureD) || (l === 3 && pureF) || (l === 4 && pureG), e, c1, 'molden'));
    }
    if (shells.length) r.basis = { shells, nbf: shells.reduce((a, s) => a + s.nf, 0), source: 'molden' };
  }
  if (has('sto')) warn(r, 'moldenSTO');
  // MO
  const MO = body('mo');
  if (MO && r.basis) {
    const nbf = r.basis.nbf, list = { alpha: [], beta: [] };
    let cur = null;
    for (const s of MO.rows) {
      const m = s.match(/^\s*(Sym|Ene|Spin|Occup)\s*=\s*(.*)$/i);
      if (m) {
        if (!cur || cur.n) { cur = { e: 0, occ: 0, spin: 'alpha', C: new Float64Array(nbf), n: 0 }; }
        const k = m[1].toLowerCase(), v = m[2].trim();
        if (k === 'ene') cur.e = num(v); else if (k === 'occup') cur.occ = num(v); else if (k === 'spin') cur.spin = /beta/i.test(v) ? 'beta' : 'alpha';
        continue;
      }
      const v = s.trim().split(/\s+/);
      if (v.length >= 2 && cur && /^\d+$/.test(v[0])) {
        const idx = parseInt(v[0], 10) - 1;
        if (idx >= 0 && idx < nbf) cur.C[idx] = num(v[1]);
        if (!cur.n++) list[cur.spin].push(cur);
      }
    }
    const pack = arr => {
      if (!arr.length) return null;
      const C = new Float64Array(arr.length * nbf);
      arr.forEach((o, i) => C.set(o.C, i * nbf));
      return { e: arr.map(o => o.e), occ: arr.map(o => o.occ), C };
    };
    const a = pack(list.alpha), b = pack(list.beta);
    if (a) {
      r.mo = { alpha: a, beta: b };
      const ord = x => x.e.map((e, i) => ({ n: i + 1, e, occ: x.occ[i] }));
      r.orbitals = { alpha: ord(a), beta: b ? ord(b) : null };
      if (!b && a.occ.some(o => o > 0 && Math.abs(o - 2) > 1e-6 && Math.abs(o - 1) > 1e-6)) warn(r, 'fracOcc');
    }
  }
  // 진동
  const FQ = body('freq');
  if (FQ) {
    const freq = FQ.rows.map(s => s.trim()).filter(Boolean).map(num).filter(isFinite);
    const NM = body('fr-norm-coord'), I = body('int');
    let modes = null;
    if (NM) {
      modes = [];
      let cur = null;
      for (const s of NM.rows) {
        if (/^\s*vibration/i.test(s)) { cur = []; modes.push(cur); continue; }
        const v = nums(s);
        if (cur && v.length >= 3) cur.push(v[0], v[1], v[2]);
      }
      modes = modes.length === freq.length && modes.every(m => m.length === 3 * Z.length) ? modes.map(m => Float64Array.from(m)) : null;
    }
    const ir = I ? I.rows.map(s => nums(s)[0]).filter(x => x != null && isFinite(x)) : null;
    // 0에 가까운 진동(병진·회전)이 들어 있으면 뺀다
    const keep = freq.map((f, i) => i).filter(i => Math.abs(freq[i]) > 1e-3);
    r.vib = { freq: keep.map(i => freq[i]), ir: ir && ir.length === freq.length ? keep.map(i => ir[i]) : null, redMass: null, sym: keep.map(() => ''), modes: modes ? keep.map(i => modes[i]) : null };
    if (!FC && !A) warn(r, 'needGeometry');
  }
  r.normal = null;
  return r;
}
