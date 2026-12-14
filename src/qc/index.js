/* qc/index.js — 계산 결과 파일: 형식 알아보기(내용으로, 확장자는 참고만), 읽기, 여러 파일 합치기, 분자(v1 모양)로 바꾸기
     detect(name, text) → 'gaussian' | 'fchk' | 'cube' | 'orca' | 'xtb' | 'molden' | 'vibspectrum' | 'xyz' | 'mol' | 'gjf' | null
     parseResult(name, text) → result (qc/util.js newResult 모양) 또는 null(v1 구조 파일: xyz 한 구조, mol, gjf)
     mergeResults([result…]) → { res, extra } : 원자가 같은 파일끼리 합친다(xtb 화면 출력 + xtbopt.log + g98.out, fchk + cube …)
     resultMol(res, frame) → { atoms, bonds } (결합은 거리로 추정, 여러 단계에서도 같은 결합을 쓴다)
   좌표계: 결과의 좌표계는 주 파일의 것(마지막 구조는 절대 돌리지 않는다). 앞 단계 구조는 마지막 구조에 겹쳐 둔다
     (Gaussian의 Standard orientation은 단계마다 축이 뒤집힐 수 있어서). 다른 방향으로 적힌 덧붙임 파일(cube, 진동, 궤적)은
     겹치는 회전으로 옮기고, MO 계수는 돌릴 수 없으므로 moFrame.T(기저 함수 좌표계 → 결과 좌표계)를 적어 두고 격자를 거꾸로 옮겨 계산한다. */
import { lines, nums, num, newResult, atomsOf, fail, warn, sym, zOf, sameGeom, KCAL, EV, DEBYE, BOHR, homoIndex } from './util.js';
import { parseGaussian } from './gaussian.js';
import { parseFchk } from './fchk.js';
import { parseCube } from './cube.js';
import { parseOrca } from './orca.js';
import { parseXtb, parseVibSpectrum } from './xtb.js';
import { parseMolden } from './molden.js';
import { kabsch, apply, rotate, rmsdOf, compose } from './align.js';
import { perceive } from '../engine/io.js';
import { newMol, addAtom } from '../engine/mol.js';

export { BOHR, DEBYE, EV, KCAL, homoIndex, warn };
export { ffResult } from './ff.js';

const isInt = s => /^\s*\d+\s*$/.test(s);
export function detect(name, text) {
  const head = String(text).slice(0, 6000), ext = (String(name || '').split('.').pop() || '').toLowerCase();
  const L = lines(head);
  if (/^\s*\[Molden Format\]/i.test(head)) return 'molden';
  if (/^\$vibrational spectrum/m.test(head)) return 'vibspectrum';
  if (L.length > 3 && /^Number of atoms\s+I\s+\d+/.test(L[2] || '')) return 'fchk';
  if (/Entering Gaussian System|Gaussian, Inc\.|^\s*Gaussian \d+:\s/m.test(head)) return 'gaussian';
  if (/\*\s+O\s+R\s+C\s+A\s+\*/.test(head) || /Program Version \d+\.\d+/.test(head) && /ORCA/.test(String(text).slice(0, 40000))) return 'orca';
  if (/\|\s+x T B\s+\|/.test(head) || /\*\s*xtb version\s/.test(head)) return 'xtb';
  // cube: 3번째 줄 '원자 수 + 원점', 4–6번째 줄 '점 수 + 벡터'
  if (L.length > 6 && [2, 3, 4, 5].every(k => { const t = (L[k] || '').trim().split(/\s+/); return t.length >= 4 && /^-?\d+$/.test(t[0]) && t.slice(1, 4).every(x => isFinite(Number(x))); })
    && [3, 4, 5].every(k => parseInt(L[k], 10) !== 0)) return 'cube';
  if (isInt(L[0] || '')) return 'xyz';
  if (ext === 'mol' || ext === 'sdf' || /V2000/.test(L[3] || '')) return 'mol';
  if (L.some(s => /^\s*#/.test(s))) return 'gjf';
  return null;
}

// 여러 구조가 이어진 XYZ(최적화 궤적, xtbopt.log). 주석 줄의 energy: 값을 에너지로 읽는다
export function parseXYZFrames(text) {
  const L = lines(text), frames = [];
  let i = 0;
  while (i < L.length) {
    if (!L[i].trim()) { i++; continue; }
    const n = parseInt(L[i], 10);
    if (!(n > 0) || !isInt(L[i])) break;
    const cm = L[i + 1] || '', Z = [], P = [];
    for (let a = 0; a < n; a++) {
      const t = (L[i + 2 + a] || '').trim().split(/\s+/);
      if (t.length < 4) throw fail(`XYZ 파일의 ${frames.length + 1}번째 구조를 읽을 수 없어요`, 'qcTraj', { n: frames.length + 1 });
      const z = /^\d+$/.test(t[0]) ? +t[0] : zOf(t[0]);
      if (!z) throw fail(`XYZ 파일의 ${frames.length + 1}번째 구조를 읽을 수 없어요`, 'qcTraj', { n: frames.length + 1 });
      Z.push(z); P.push([num(t[1]), num(t[2]), num(t[3])]);
    }
    const em = cm.match(/(?:energy|E)\s*[:=]?\s*(-?\d+\.\d+(?:[eEdD][-+]?\d+)?)/i) || cm.match(/^\s*(-?\d+\.\d+)\s*$/);
    const gm = cm.match(/gnorm\s*[:=]?\s*(\d+\.\d+(?:[eE][-+]?\d+)?)/i);
    frames.push({ Z, p: P, e: em ? num(em[1]) : null, gnorm: gm ? num(gm[1]) : null, comment: cm.trim() });
    i += n + 2;
  }
  return frames;
}

export function trajectory(frames, file) {
  const r = newResult('xyz', file), Z = frames[0].Z;
  if (frames.some(f => f.Z.length !== Z.length || f.Z.some((z, k) => z !== Z[k]))) throw fail('XYZ 파일의 구조마다 원자가 달라요', 'qcTrajMix');
  r.frames = frames.map(f => ({ p: f.p, e: f.e, conv: null, gnorm: f.gnorm }));
  r.atoms = atomsOf(Z, frames[frames.length - 1].p.map(p => p.slice()));
  const xm = frames[0].comment.match(/xtb:\s*(\S+)/);
  if (xm) { r.program = 'xtb'; r.version = xm[1]; r.opt = { done: true, converged: null }; }
  if (frames.some(f => f.e != null)) r.energy.total = frames[frames.length - 1].e;
  return r;
}

// 결과 하나 읽기. v1 구조 파일이면 null (앱이 v1 방식으로 연다). opt.asResult: 구조 하나인 XYZ도 결과로(다른 결과와 합칠 때)
export function parseResult(name, text, opt = {}) {
  if (!String(text).trim()) throw fail('파일이 비어 있어요', 'qcEmpty');
  const f = detect(name, text);
  switch (f) {
    case 'gaussian': return finish(parseGaussian(text, name));
    case 'fchk': return finish(parseFchk(text, name));
    case 'cube': return finish(parseCube(text, name));
    case 'orca': return finish(parseOrca(text, name));
    case 'xtb': return finish(parseXtb(text, name));
    case 'molden': return finish(parseMolden(text, name));
    case 'vibspectrum': return finish(parseVibSpectrum(text, name));
    case 'xyz': { const fr = parseXYZFrames(text); return fr.length > 1 || (opt.asResult && fr.length) ? finish(trajectory(fr, name)) : null; }
    case 'mol': case 'gjf': return null;
    default: throw fail('어떤 형식의 파일인지 알 수 없어요', 'qcUnknown', { file: name });
  }
}

// 읽은 뒤 공통 정리: 프레임 좌표가 없으면(xtb 화면 출력) 마지막 단계에 대표 구조를 넣는다
function finish(r) {
  if (r.atoms && r.frames.length && r.frames.every(f => !f.p)) r.frames[r.frames.length - 1].p = r.atoms.map(a => a.p.slice());
  if (r.atoms && !r.frames.length) r.frames.push({ p: r.atoms.map(a => a.p.slice()), e: r.energy.total != null ? r.energy.total : null, conv: null });
  if (r.atoms) for (const k of Object.keys(r.charges)) if (r.charges[k].length !== r.atoms.length) delete r.charges[k];
  if (r.mo && r.atoms && !r.moFrame) r.moFrame = { atoms: r.atoms.map(a => a.p.slice()), T: null };
  alignFrames(r);
  return r;
}

// 앞 단계 구조를 마지막 구조에 겹친다(마지막은 그대로). 성질이 앞 단계에서 찍혔으면(propFrame) 쌍극자도 같이 돌린다
function alignFrames(r) {
  const fr = r.frames, last = fr.length && fr[fr.length - 1].p;
  if (!last || fr.length < 2) return;
  fr.forEach((f, k) => {
    if (k === fr.length - 1 || !f.p || f.p.length !== last.length || f.aligned) return;
    const T = kabsch(f.p, last);
    f.p = f.p.map(p => apply(T, p)); f.aligned = true;
    if (k === r.propFrame && r.dipole && !r.dipole.aligned) r.dipole = { ...r.dipole, v: rotate(T.R, r.dipole.v), aligned: true };
  });
}

// 같은 원자의 두 구조 비교: 그대로 같으면 'same', 돌리고 옮겨 같으면 변환 T(from → to), 구조가 다르면 null
export const SAME_TOL = 1e-3, ALIGN_TOL = 0.02;   // Å (파일마다 좌표 자릿수가 달라 조금 넉넉히)
export function frameMatch(from, to) {
  if (rmsdOf(from, to) < SAME_TOL) return 'same';
  const T = kabsch(from, to);
  return T.rmsd < ALIGN_TOL ? T : null;
}
// 덧붙임 결과의 공간 값(좌표, 진동 모드, 쌍극자, 격자)을 변환 T로 옮긴다. MO는 moFrame.T에 이어 둔다
export function moveResult(o, T) {
  const mv = p => apply(T, p), rot = v => rotate(T.R, v);
  if (o.atoms) o.atoms = o.atoms.map(a => ({ ...a, p: mv(a.p) }));
  o.frames = o.frames.map(f => (f.p ? { ...f, p: f.p.map(mv) } : f));
  if (o.vib && o.vib.modes) o.vib = { ...o.vib, modes: o.vib.modes.map(m => { const out = new Float64Array(m.length); for (let i = 0; i < m.length; i += 3) { const v = rot([m[i], m[i + 1], m[i + 2]]); out[i] = v[0]; out[i + 1] = v[1]; out[i + 2] = v[2]; } return out; }) };
  if (o.dipole) o.dipole = { ...o.dipole, v: rot(o.dipole.v) };
  o.grids = o.grids.map(g => ({ ...g, origin: mv(g.origin.map(x => x * BOHR)).map(x => x / BOHR), axes: g.axes.map(rot) }));
  if (o.moFrame) o.moFrame = { ...o.moFrame, T: compose(T, o.moFrame.T) };
  return o;
}

const sameAtoms = (a, b) => a && b && a.length === b.length && a.every((x, i) => x.z === b[i].z);
const RANK = { gaussian: 0, orca: 0, fchk: 1, xtb: 1, molden: 2, xyz: 3, g98: 4, cube: 4, vibspectrum: 5 };

/* 여러 결과를 하나로: 첫 결과(주 출력)에 없는 것을 다른 결과에서 채운다.
   원자가 다른 결과는 합치지 않고 extra로 돌려준다(앱이 알린다) */
const FILL = ['program', 'version', 'title', 'route', 'method', 'basisSet', 'charge', 'mult', 'normal'];
export function mergeResults(list) {
  const rs = list.filter(Boolean).slice().sort((a, b) => (RANK[a.format] ?? 9) - (RANK[b.format] ?? 9));
  if (!rs.length) return { res: null, extra: [] };
  const res = rs[0], extra = [];
  const withP = f => f.filter(x => x.p).length;
  for (const o of rs.slice(1)) {
    if (res.atoms && o.atoms && !sameAtoms(res.atoms, o.atoms)) { extra.push(o); continue; }
    const nBase = atomCount(res), nO = atomCount(o);
    if (!res.atoms && nBase != null && nO != null && nBase !== nO) { extra.push(o); continue; }
    // 좌표계: 덧붙임 파일의 구조를 주 파일의 (마지막) 구조에 맞춘다. 구조 자체가 다르면 합치지 않는다
    if (res.atoms && o.atoms) {
      const m = frameMatch(o.atoms.map(a => a.p), res.atoms.map(a => a.p));
      if (!m) { o.why = 'geomDiffers'; extra.push(o); continue; }
      if (m !== 'same') moveResult(o, m);
    }
    res.files.push(...o.files);
    if (!res.atoms && o.atoms) res.atoms = o.atoms.map(a => ({ ...a, p: a.p.slice() }));
    // 단계: 좌표 있는 단계가 더 많은 쪽을 쓴다(xtb: 화면 출력의 에너지·기울기 + xtbopt.log의 좌표)
    if (withP(o.frames) > withP(res.frames)) {
      const old = res.frames.length === o.frames.length ? res.frames : [];
      res.frames = o.frames.map((f, k) => ({ ...f, e: f.e != null ? f.e : old[k] ? old[k].e : null, gnorm: f.gnorm != null ? f.gnorm : old[k] ? old[k].gnorm : null }));
      if (o.opt && (!res.opt || res.opt.converged == null)) res.opt = { ...o.opt, ...(res.opt || {}) };
      const last = res.frames[res.frames.length - 1].p;
      res.atoms = res.atoms.map((a, k) => ({ ...a, p: last[k].slice() }));
    } else if (res.atoms && res.frames.length && res.frames.every(f => !f.p)) res.frames[res.frames.length - 1].p = res.atoms.map(a => a.p.slice());
    // 진동: 모드가 없으면 상대 것(진동 수가 같으면 IR·환산 질량만 채우기도)
    if (o.vib) {
      if (!res.vib) res.vib = o.vib;
      else if (res.vib.freq.length === o.vib.freq.length) {
        for (const k of ['modes', 'ir', 'redMass']) if (!res.vib[k] && o.vib[k]) res.vib[k] = o.vib[k];
        if (res.vib.sym.every(x => !x) && o.vib.sym && o.vib.sym.some(Boolean)) res.vib.sym = o.vib.sym;
      } else if (!res.vib.modes && o.vib.modes) res.vib = o.vib;
    }
    if (!res.orbitals && o.orbitals) res.orbitals = o.orbitals;
    if (!res.mo && o.mo) { res.mo = o.mo; res.basis = o.basis; res.density = o.density; res.moFrame = o.moFrame; if (!res.zeff && o.zeff) res.zeff = o.zeff; }
    if (!res.dipole && o.dipole) res.dipole = o.dipole;
    for (const k of Object.keys(o.charges || {})) if (!res.charges[k]) res.charges[k] = o.charges[k];
    for (const k of Object.keys(o.energy || {})) if (res.energy[k] == null) res.energy[k] = o.energy[k];
    if (!res.zeff && o.zeff && o.format !== 'cube') res.zeff = o.zeff;
    for (const k of FILL) if (res[k] == null && o[k] != null) res[k] = o[k];
    res.grids.push(...o.grids);
    for (const w of o.warnings) if (w.code !== 'needGeometry') warn(res, w.code, w.params);
  }
  if (res.atoms) res.warnings = res.warnings.filter(w => w.code !== 'needGeometry');
  delete res.finalOnly;
  finish(res);
  return { res, extra };
}

// 좌표가 없는 결과(xtb 화면 출력, vibspectrum)에 다른 곳의 좌표를 쓴다. 원자 수를 알 수 있으면 맞을 때만
export function atomCount(res) {
  if (res.atoms) return res.atoms.length;
  const q = Object.values(res.charges || {})[0];
  if (q) return q.length;
  if (res.vib && res.vib.modes && res.vib.modes[0]) return res.vib.modes[0].length / 3;
  return null;
}
export function withGeometry(res, atoms) {
  const n = atomCount(res);
  if (res.atoms || (n != null && n !== atoms.length)) return false;
  res.atoms = atoms.map(a => { const e = sym(a.el); return { el: e, z: zOf(e), p: a.p.slice() }; });
  res.frames = res.frames.filter(f => f.p || f.e != null);
  finish(res);
  res.warnings = res.warnings.filter(w => w.code !== 'needGeometry');
  warn(res, 'usedCurrent');
  return true;
}

// 결과 → v1 분자. 결합은 대표 구조(마지막)에서 한 번 정하고, 단계를 넘길 때는 좌표만 바꾼다
export function resultMol(res) {
  const m = newMol();
  res.atoms.forEach((a, i) => addAtom(m, a.el || sym(a.z) || 'C', a.p.slice(), res.formal ? res.formal[i] : 0));
  // 앱이 계산한 결과(역장)는 계산한 분자의 결합을 그대로 쓴다
  if (res.bonds) res.bonds.forEach(b => m.bonds.push({ a: b.a, b: b.b, o: b.o }));
  else perceive(m);
  return m;
}
export function framePos(res, k) { const f = res.frames[k]; return f && f.p ? f.p : null; }

// 화면에 쓰는 요약 값
export function summary(res) {
  const o = res.orbitals, s = {};
  if (o) {
    const al = o.alpha, h = homoIndex(al);
    if (h >= 0 && h + 1 < al.length) { s.homo = al[h]; s.lumo = al[h + 1]; s.gap = (al[h + 1].e - al[h].e) * EV; }
    if (o.beta) { const hb = homoIndex(o.beta); if (hb >= 0 && hb + 1 < o.beta.length) { const g2 = (o.beta[hb + 1].e - o.beta[hb].e) * EV; s.gapBeta = g2; } }
  }
  if (res.vib) s.nImag = res.vib.freq.filter(f => f < 0).length;
  return s;
}
