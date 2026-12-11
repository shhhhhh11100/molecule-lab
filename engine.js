/* engine.js — 분자 자료 구조와 화학 계산 (브라우저·node 공용)
   · 분자: { atoms: [{ el, p: [x, y, z], q }], bonds: [{ a, b, o }] }   o = 1, 2, 3, 1.5(방향족)
   · SMILES 읽기 → 3D 좌표 만들기 → 구조 정리(간단한 역장)
   · 조립: 수소 바꾸기, 원소 바꾸기, 결합 차수, 조각 붙이기, 지우기, 결합 회전
   · 분석: 분자식, 혼성, σ/π, 고리, 작용기, 시스·트랜스, 이성질체 비교 키, 22장 규칙의 이름 */
const MOL = (() => {
'use strict';

/* ---------- 벡터 ---------- */
const add = (a, b) => [a[0] + b[0], a[1] + b[1], a[2] + b[2]];
const sub = (a, b) => [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
const mul = (a, s) => [a[0] * s, a[1] * s, a[2] * s];
const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
const len = a => Math.hypot(a[0], a[1], a[2]);
const norm = a => { const l = len(a) || 1; return [a[0] / l, a[1] / l, a[2] / l]; };
const dist = (a, b) => len(sub(a, b));
const DEG = 180 / Math.PI;
function perp(u) { const r = Math.abs(u[0]) < 0.9 ? [1, 0, 0] : [0, 1, 0]; return norm(cross(u, r)); }
function rotAxis(v, ax, ang) { const c = Math.cos(ang), s = Math.sin(ang); return add(add(mul(v, c), mul(cross(ax, v), s)), mul(ax, dot(ax, v) * (1 - c))); }
// a 방향을 b 방향으로 돌리는 회전(함수로 돌려줌)
function rotFromTo(a, b) {
  a = norm(a); b = norm(b);
  const c = dot(a, b), ax = cross(a, b), s = len(ax);
  if (s < 1e-8) { if (c > 0) return v => v.slice(); const p = perp(a); return v => rotAxis(v, p, Math.PI); }
  const axn = mul(ax, 1 / s), ang = Math.atan2(s, c);
  return v => rotAxis(v, axn, ang);
}
function angle(a, b, c) { const u = norm(sub(a, b)), v = norm(sub(c, b)); return Math.acos(Math.max(-1, Math.min(1, dot(u, v)))) * DEG; }
function dihedral(p1, p2, p3, p4) {
  const b1 = sub(p2, p1), b2 = sub(p3, p2), b3 = sub(p4, p3);
  const n1 = cross(b1, b2), n2 = cross(b2, b3), m1 = cross(n1, norm(b2));
  return Math.atan2(dot(m1, n2), dot(n1, n2)) * DEG;
}

/* ---------- 원소 ---------- */
const EL = {
  H:  { z: 1,  m: 1.008,   v: 1, rc: 0.31, rv: 1.20, ko: '수소' },
  C:  { z: 6,  m: 12.011,  v: 4, rc: 0.76, rv: 1.70, ko: '탄소' },
  N:  { z: 7,  m: 14.007,  v: 3, rc: 0.71, rv: 1.55, ko: '질소' },
  O:  { z: 8,  m: 15.999,  v: 2, rc: 0.66, rv: 1.52, ko: '산소' },
  F:  { z: 9,  m: 18.998,  v: 1, rc: 0.57, rv: 1.47, ko: '플루오린' },
  P:  { z: 15, m: 30.974,  v: 3, rc: 1.07, rv: 1.80, ko: '인' },
  S:  { z: 16, m: 32.06,   v: 2, rc: 1.05, rv: 1.80, ko: '황' },
  Cl: { z: 17, m: 35.45,   v: 1, rc: 1.02, rv: 1.75, ko: '염소' },
  Br: { z: 35, m: 79.904,  v: 1, rc: 1.20, rv: 1.85, ko: '브로민' },
  I:  { z: 53, m: 126.904, v: 1, rc: 1.39, rv: 1.98, ko: '아이오딘' },
};
const HALO = new Set(['F', 'Cl', 'Br', 'I']);
function valence(a) {
  const e = EL[a.el]; if (!e) return 0;
  const q = a.q || 0;
  if (a.el === 'C') return 4 - Math.abs(q);
  if (a.el === 'N' || a.el === 'P' || a.el === 'O' || a.el === 'S') return e.v + q;
  return Math.max(0, e.v - Math.abs(q));
}

/* ---------- 분자 기본 ---------- */
const newMol = () => ({ atoms: [], bonds: [] });
const clone = m => ({ atoms: m.atoms.map(a => ({ el: a.el, p: a.p.slice(), q: a.q || 0 })), bonds: m.bonds.map(b => ({ a: b.a, b: b.b, o: b.o })) });
function addAtom(m, el, p, q) { m.atoms.push({ el, p: p ? p.slice() : [0, 0, 0], q: q || 0 }); return m.atoms.length - 1; }
function addBond(m, a, b, o) { m.bonds.push({ a, b, o: o || 1 }); return m.bonds.length - 1; }
function bondIndex(m, a, b) { return m.bonds.findIndex(x => (x.a === a && x.b === b) || (x.a === b && x.b === a)); }
function adj(m) {
  const A = m.atoms.map(() => []);
  m.bonds.forEach((b, k) => { A[b.a].push({ j: b.b, o: b.o, k }); A[b.b].push({ j: b.a, o: b.o, k }); });
  return A;
}
function usedValence(m, A, i) {
  let s = 0, nar = 0;
  for (const n of A[i]) { if (n.o === 1.5) nar++; else s += n.o; }
  return s + (nar ? nar + 1 : 0);
}
const isH = (m, i) => m.atoms[i].el === 'H';
const hCount = (m, A, i) => A[i].filter(n => isH(m, n.j)).length;
const heavyNbrs = (m, A, i) => A[i].filter(n => !isH(m, n.j));
function hyb(m, A, i) {
  const el = m.atoms[i].el;
  if (el === 'H' || HALO.has(el)) return null;
  let d = 0, t = 0, ar = 0;
  for (const n of A[i]) { if (n.o === 2) d++; else if (n.o === 3) t++; else if (n.o === 1.5) ar++; }
  if (t || d >= 2) return 'sp';
  if (d || ar) return 'sp2';
  return 'sp3';
}
const IDEAL = { sp: 180, sp2: 120, sp3: 109.5 };
const BLT = {
  'C-C': [1.54, 1.34, 1.20, 1.39], 'C-H': [1.09], 'C-N': [1.47, 1.28, 1.16, 1.34], 'C-O': [1.43, 1.21, 1.13, 1.36],
  'H-N': [1.01], 'H-O': [0.96], 'C-F': [1.35], 'C-Cl': [1.77], 'C-Br': [1.94], 'C-I': [2.14], 'C-S': [1.82, 1.60],
  'H-S': [1.34], 'N-O': [1.40, 1.21], 'N-N': [1.45, 1.25, 1.10], 'O-O': [1.48], 'C-P': [1.84], 'H-P': [1.42],
  'Cl-H': [1.27], 'Br-H': [1.41], 'F-H': [0.92], 'H-I': [1.61], 'H-H': [0.74],
};
function bondLen(a1, a2, o) {
  const k = [a1.el, a2.el].sort().join('-');
  if (k === 'N-O' && (a1.q || a2.q)) return 1.22;           // 나이트로기
  const t = BLT[k], idx = o === 1.5 ? 3 : o - 1;
  if (t && t[idx]) return t[idx];
  const r = (EL[a1.el] ? EL[a1.el].rc : 0.75) + (EL[a2.el] ? EL[a2.el].rc : 0.75);
  return r * (o === 2 ? 0.87 : o === 3 ? 0.78 : o === 1.5 ? 0.92 : 1);
}

/* ---------- 빈 자리 방향 (혼성에 맞춘 이상적인 방향, 선호 순서) ---------- */
const TET = Math.acos(-1 / 3);
function slotDirs(m, A, i, placed) {
  const h = hyb(m, A, i), sn = h === 'sp' ? 2 : h === 'sp2' ? 3 : 4;
  const P = m.atoms[i].p;
  const nb = A[i].filter(n => !placed || placed[n.j]);
  const E = nb.map(n => norm(sub(m.atoms[n.j].p, P)));
  let ref = null;
  if (E.length === 1) {
    const j = nb[0].j, e0 = E[0];
    const cand = A[j].filter(n => n.j !== i && (!placed || placed[n.j]));
    cand.sort((x, y) => isH(m, x.j) - isH(m, y.j));
    for (const c of cand) {
      const v = sub(m.atoms[c.j].p, m.atoms[j].p), w = sub(v, mul(e0, dot(v, e0)));
      if (len(w) > 1e-3) { ref = norm(w); break; }
    }
  }
  const out = [];
  if (sn === 2) {
    if (E.length === 0) out.push([1, 0, 0], [-1, 0, 0]);
    else if (E.length === 1) out.push(mul(E[0], -1));
  } else if (sn === 3) {
    if (E.length === 0) out.push([1, 0, 0], [-0.5, Math.sqrt(3) / 2, 0], [-0.5, -Math.sqrt(3) / 2, 0]);
    else if (E.length === 1) {
      const e0 = E[0], w = ref || perp(e0), s3 = Math.sqrt(3) / 2;
      out.push(norm(add(mul(e0, -0.5), mul(w, -s3))), norm(add(mul(e0, -0.5), mul(w, s3))));
    } else if (E.length === 2) {
      const s = add(E[0], E[1]);
      out.push(len(s) > 1e-3 ? mul(norm(s), -1) : perp(E[0]));
    }
  } else {
    if (E.length === 0) [[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]].forEach(v => out.push(norm(v)));
    else if (E.length === 1) {
      const e0 = E[0], w = ref || perp(e0), v = cross(e0, w), c = Math.cos(TET), s = Math.sin(TET);
      for (const ph of [180, 300, 60]) { const r = ph / DEG; out.push(norm(add(mul(e0, c), mul(add(mul(w, Math.cos(r)), mul(v, Math.sin(r))), s)))); }
    } else if (E.length === 2) {
      const sm = add(E[0], E[1]), b = len(sm) > 1e-3 ? mul(norm(sm), -1) : perp(E[0]);
      let n = cross(E[0], E[1]); n = len(n) > 1e-3 ? norm(n) : perp(b);
      const ha = TET / 2;
      out.push(norm(add(mul(b, Math.cos(ha)), mul(n, Math.sin(ha)))), norm(add(mul(b, Math.cos(ha)), mul(n, -Math.sin(ha)))));
    } else if (E.length === 3) {
      const sm = add(add(E[0], E[1]), E[2]);
      out.push(len(sm) > 1e-3 ? mul(norm(sm), -1) : norm(cross(sub(E[1], E[0]), sub(E[2], E[0]))));
    }
  }
  return out;
}
function anyDir(k) { const g = 2.399963 * (k + 1), z = 1 - 2 * ((k * 0.618034) % 1); const r = Math.sqrt(Math.max(0, 1 - z * z)); return [r * Math.cos(g), r * Math.sin(g), z]; }

/* 수소 채우기 / 떼기 */
function freeValence(m, A, i) { return Math.round(valence(m.atoms[i]) - usedValence(m, A, i)); }
function fillH(m, i) {
  const A = adj(m), need = freeValence(m, A, i);
  if (need <= 0) return 0;
  const dirs = slotDirs(m, A, i);
  for (let k = 0; k < need; k++) {
    const d = dirs[k] || anyDir(k + i);
    const h = addAtom(m, 'H', add(m.atoms[i].p, mul(d, bondLen(m.atoms[i], { el: 'H' }, 1))));
    addBond(m, i, h, 1);
  }
  return need;
}
function removeAtoms(m, set) {
  const map = []; let k = 0;
  m.atoms.forEach((a, i) => { map[i] = set.has(i) ? -1 : k++; });
  m.atoms = m.atoms.filter((a, i) => !set.has(i));
  m.bonds = m.bonds.filter(b => !set.has(b.a) && !set.has(b.b)).map(b => ({ a: map[b.a], b: map[b.b], o: b.o }));
  return map;
}
function hSet(m, A, list) { const s = new Set(); for (const i of list) for (const n of A[i]) if (isH(m, n.j)) s.add(n.j); return s; }

/* ---------- 고리 찾기 (가장 작은 고리 묶음) ---------- */
function components(m, A) {
  A = A || adj(m);
  const c = new Array(m.atoms.length).fill(-1); let n = 0;
  for (let s = 0; s < m.atoms.length; s++) {
    if (c[s] >= 0) continue;
    const st = [s]; c[s] = n;
    while (st.length) { const u = st.pop(); for (const x of A[u]) if (c[x.j] < 0) { c[x.j] = n; st.push(x.j); } }
    n++;
  }
  return { id: c, n };
}
function rings(m, A) {
  A = A || adj(m);
  const N = m.atoms.length, cyc = m.bonds.length - N + components(m, A).n;
  if (cyc <= 0) return [];
  const cand = new Map();
  m.bonds.forEach((bd, k) => {
    const { a, b } = bd;
    if (isH(m, a) || isH(m, b)) return;
    const prev = new Array(N).fill(-1); prev[a] = a;
    const q = [a];
    while (q.length) {
      const u = q.shift(); if (u === b) break;
      for (const n of A[u]) { if (n.k === k || prev[n.j] !== -1 || isH(m, n.j)) continue; prev[n.j] = u; q.push(n.j); }
    }
    if (prev[b] === -1) return;
    const path = [b]; let u = b; while (u !== a) { u = prev[u]; path.push(u); }
    const key = [...path].sort((x, y) => x - y).join(',');
    if (!cand.has(key)) cand.set(key, path);
  });
  const list = [...cand.values()].sort((x, y) => x.length - y.length);
  const basis = [], out = [];
  for (const r of list) {
    let v = 0n;
    for (let t = 0; t < r.length; t++) v ^= 1n << BigInt(bondIndex(m, r[t], r[(t + 1) % r.length]));
    for (const [piv, vec] of basis) if ((v >> piv) & 1n) v ^= vec;
    if (v !== 0n) {
      basis.push([BigInt(v.toString(2).length - 1), v]); basis.sort((x, y) => (y[0] > x[0] ? 1 : y[0] < x[0] ? -1 : 0));
      out.push(r); if (out.length === cyc) break;
    }
  }
  return out;
}

/* ---------- SMILES 읽기 ---------- */
const ORG = ['Cl', 'Br', 'B', 'C', 'N', 'O', 'P', 'S', 'F', 'I'];
const AROM = 'cnosp';
function parseBracket(t) {
  const mm = t.match(/^(\d*)([A-Z][a-z]?|c|n|o|s|p)(@{0,2})(H\d*)?(\+\d*|-\d*|\++|-+)?(?::\d+)?$/);
  if (!mm) throw new Error(`[${t}]를 읽을 수 없어요`);
  const ar = /^[a-z]/.test(mm[2]), el = ar ? mm[2].toUpperCase() : mm[2];
  if (!EL[el]) throw new Error(`${el}은(는) 지원하지 않는 원소예요`);
  let h = 0; if (mm[4]) h = mm[4].length > 1 ? +mm[4].slice(1) : 1;
  let q = 0; const c = mm[5];
  if (c) { const sg = c[0] === '+' ? 1 : -1; q = /\d/.test(c) ? sg * +c.slice(1) : sg * c.length; }
  return { el, ar, q, h };
}
function parseSmiles(str) {
  const s = String(str || '').trim();
  if (!s) throw new Error('SMILES가 비어 있어요');
  const at = [], bd = [], dirb = [], stack = [], ringsOpen = {};
  let prev = null, bond = null, i = 0;
  const mk = (a, b, sym) => {
    let o;
    if (sym === '=') o = 2; else if (sym === '#') o = 3; else if (sym === ':') o = 1.5;
    else if (sym === '-' || sym === '/' || sym === '\\') o = 1;
    else o = at[a].ar && at[b].ar ? 1.5 : 1;
    if (bd.some(x => (x.a === a && x.b === b) || (x.a === b && x.b === a))) throw new Error('같은 두 원자 사이에 결합이 두 번 있어요');
    bd.push({ a, b, o });
    if (sym === '/' || sym === '\\') dirb.push({ from: a, to: b, c: sym });
  };
  while (i < s.length) {
    const ch = s[i];
    if (ch === '(') { if (prev === null) throw new Error('괄호 앞에 원자가 없어요'); stack.push(prev); i++; continue; }
    if (ch === ')') { if (!stack.length) throw new Error('괄호가 맞지 않아요'); prev = stack.pop(); i++; continue; }
    if ('-=#:/\\'.includes(ch)) { bond = ch; i++; continue; }
    if (ch === '.') { prev = null; bond = null; i++; continue; }
    if (/[0-9%]/.test(ch)) {
      let num; if (ch === '%') { num = s.substr(i + 1, 2); i += 3; } else { num = ch; i++; }
      if (prev === null) throw new Error('고리 번호 앞에 원자가 없어요');
      if (ringsOpen[num]) { const r = ringsOpen[num]; mk(r.a, prev, bond || r.bond); delete ringsOpen[num]; }
      else ringsOpen[num] = { a: prev, bond };
      bond = null; continue;
    }
    let a;
    if (ch === '[') { const j = s.indexOf(']', i); if (j < 0) throw new Error('[ ]가 닫히지 않았어요'); a = parseBracket(s.slice(i + 1, j)); i = j + 1; }
    else {
      const sym = ORG.find(t => s.startsWith(t, i));
      if (sym) { a = { el: sym, ar: false, q: 0, h: null }; i += sym.length; }
      else if (AROM.includes(ch)) { a = { el: ch.toUpperCase(), ar: true, q: 0, h: null }; i++; }
      else throw new Error(`SMILES에서 읽을 수 없는 글자: ${ch}`);
    }
    if (!EL[a.el]) throw new Error(`${a.el}은(는) 지원하지 않는 원소예요`);
    at.push(a); const k = at.length - 1;
    if (prev !== null) mk(prev, k, bond);
    bond = null; prev = k;
  }
  if (Object.keys(ringsOpen).length) throw new Error('고리 번호가 닫히지 않았어요');
  if (stack.length) throw new Error('괄호가 닫히지 않았어요');
  const m = newMol();
  at.forEach(a => addAtom(m, a.el, null, a.q));
  bd.forEach(b => addBond(m, b.a, b.b, b.o));
  const A = adj(m);
  const nH = at.map((a, k) => a.h !== null ? a.h : Math.max(0, freeValence(m, A, k)));
  nH.forEach((n, k) => { for (let t = 0; t < n; t++) addBond(m, k, addAtom(m, 'H'), 1); });
  // 시스·트랜스 (/ \)
  const flip = c => (c === '/' ? '\\' : '/');
  const stereo = [];
  m.bonds.forEach(b => {
    if (b.o !== 2) return;
    const da = dirb.find(d => (d.to === b.a || d.from === b.a) && d.from !== b.b && d.to !== b.b);
    const db = dirb.find(d => (d.to === b.b || d.from === b.b) && d.from !== b.a && d.to !== b.a);
    if (!da || !db) return;
    const x = da.to === b.a ? da.from : da.to, cx = da.to === b.a ? da.c : flip(da.c);
    const y = db.from === b.b ? db.to : db.from, cy = db.from === b.b ? db.c : flip(db.c);
    stereo.push({ a: b.a, b: b.b, x, y, trans: cx === cy });
  });
  return { m, stereo };
}

/* ---------- 3D 좌표 만들기 ---------- */
function ringSystems(rs) {
  const par = rs.map((r, i) => i), f = i => (par[i] === i ? i : (par[i] = f(par[i])));
  for (let i = 0; i < rs.length; i++) for (let j = i + 1; j < rs.length; j++) if (rs[i].some(x => rs[j].includes(x))) par[f(i)] = f(j);
  const g = new Map();
  rs.forEach((r, i) => { const k = f(i); if (!g.has(k)) g.set(k, []); g.get(k).push(r); });
  return [...g.values()].map(list => ({ rings: list, atoms: [...new Set(list.flat())] }));
}
function ringTemplate(m, A, sys, opt) {
  const pos = new Map();
  const ordered = sys.rings.slice();
  const first = ordered.shift();
  const n = first.length;
  const bl = r => { let s = 0; for (let t = 0; t < r.length; t++) s += bondLen(m.atoms[r[t]], m.atoms[r[(t + 1) % r.length]], m.bonds[bondIndex(m, r[t], r[(t + 1) % r.length])].o); return s / r.length; };
  const L = bl(first);
  const allSp3 = first.every(i => hyb(m, A, i) === 'sp3');
  if (n === 6 && allSp3 && sys.rings.length === 1) {
    const R = 2 * L * Math.sin(55.5 / DEG) / Math.sqrt(3), h = Math.sqrt(Math.max(0, L * L - R * R)) / 2;
    first.forEach((a, k) => pos.set(a, [R * Math.cos(k * Math.PI / 3), R * Math.sin(k * Math.PI / 3), k % 2 ? -h : h]));
    if (opt && opt.boat) {
      const p0 = pos.get(first[0]), p1 = pos.get(first[1]), p2 = pos.get(first[2]), p4 = pos.get(first[4]);
      const nn = norm(cross(sub(p2, p1), sub(p4, p1)));
      pos.set(first[0], sub(p0, mul(nn, 2 * dot(sub(p0, p1), nn))));
    }
  } else {
    const R = L / (2 * Math.sin(Math.PI / n));
    first.forEach((a, k) => pos.set(a, [R * Math.cos(2 * Math.PI * k / n), R * Math.sin(2 * Math.PI * k / n), 0]));
    if (n === 5 && allSp3 && sys.rings.length === 1) { const p = pos.get(first[0]); pos.set(first[0], [p[0] * 0.93, p[1], 0.45]); }
  }
  let guard = 0;
  while (ordered.length && guard++ < 50) {
    const idx = ordered.findIndex(r => r.some((x, t) => pos.has(x) && pos.has(r[(t + 1) % r.length])));
    if (idx < 0) break;
    const r = ordered.splice(idx, 1)[0], k = r.length;
    const t0 = r.findIndex((x, t) => pos.has(x) && pos.has(r[(t + 1) % k]));
    const u = r[t0], v = r[(t0 + 1) % k], Pu = pos.get(u), Pv = pos.get(v);
    let cen = [0, 0, 0], cnt = 0; for (const p of pos.values()) { cen = add(cen, p); cnt++; } cen = mul(cen, 1 / cnt);
    const mid = mul(add(Pu, Pv), 0.5), e = norm(sub(Pv, Pu));
    let w = sub(mid, cen); w = sub(w, mul(e, dot(w, e))); w = len(w) > 1e-4 ? norm(w) : norm(cross(e, [0, 0, 1]));
    const Lr = dist(Pu, Pv), C = add(mid, mul(w, (Lr / 2) / Math.tan(Math.PI / k))), R = Lr / (2 * Math.sin(Math.PI / k));
    const zf = norm(cross(e, w)), ang = p => { const d = sub(p, C); return Math.atan2(dot(d, zf), dot(d, e)); };
    const au = ang(Pu), av = ang(Pv); let st = av - au; while (st > Math.PI) st -= 2 * Math.PI; while (st < -Math.PI) st += 2 * Math.PI;
    for (let s = 1; s < k - 1; s++) {
      const x = r[(t0 + 1 + s) % k]; if (pos.has(x)) continue;
      const th = av + s * st; pos.set(x, add(C, add(mul(e, R * Math.cos(th)), mul(zf, R * Math.sin(th)))));
    }
  }
  sys.atoms.forEach((a, k) => { if (!pos.has(a)) pos.set(a, mul(anyDir(k), 1.5)); });
  return pos;
}
// from 쪽 원자들 (from–block 결합을 건너지 않고). 고리면 block도 들어간다.
function sideOf(m, A, from, block) {
  const seen = new Set([from]), st = [from];
  while (st.length) { const u = st.pop(); for (const n of A[u]) { if (u === from && n.j === block) continue; if (!seen.has(n.j)) { seen.add(n.j); if (n.j !== block) st.push(n.j); } } }
  return seen;
}
function embed(m, opt) {
  opt = opt || {};
  const A = adj(m), N = m.atoms.length, placed = new Array(N).fill(false);
  const rs = rings(m, A), systems = ringSystems(rs), sysOf = new Array(N).fill(-1);
  systems.forEach((s, k) => s.atoms.forEach(a => { sysOf[a] = k; }));
  const sysDone = new Array(systems.length).fill(false);
  const heavySize = (i, from) => { let c = 0; const seen = new Set([from, i]), st = [i]; while (st.length) { const u = st.pop(); c++; for (const n of A[u]) if (!seen.has(n.j) && !isH(m, n.j)) { seen.add(n.j); st.push(n.j); } } return c; };
  const placeSystem = (k, entry, target, dIn) => {
    const pos = ringTemplate(m, A, systems[k], opt);
    if (entry !== null) {
      const tmp = new Map(pos), Pe = tmp.get(entry);
      const rn = A[entry].filter(n => tmp.has(n.j)).map(n => norm(sub(tmp.get(n.j), Pe)));
      const sm = rn.reduce(add, [0, 0, 0]);
      let slot = len(sm) > 1e-3 ? mul(norm(sm), -1) : perp(rn[0] || [1, 0, 0]);
      if (rn.length === 2 && hyb(m, A, entry) === 'sp3') {
        const nn = norm(cross(rn[0], rn[1])), ha = TET / 2;
        const c1 = norm(add(mul(slot, Math.cos(ha)), mul(nn, Math.sin(ha)))), c2 = norm(add(mul(slot, Math.cos(ha)), mul(nn, -Math.sin(ha))));
        slot = Math.abs(c1[2]) < Math.abs(c2[2]) ? c1 : c2;
      }
      const rot = rotFromTo(slot, mul(dIn, -1));
      let best = null, bestScore = -1;
      for (let t = 0; t < 12; t++) {
        const tryPos = new Map();
        for (const [a, p] of pos) tryPos.set(a, add(target, rotAxis(rot(sub(p, Pe)), dIn, t * Math.PI / 6)));
        let mn = 1e9; for (const [, p] of tryPos) for (let q = 0; q < N; q++) if (placed[q]) mn = Math.min(mn, dist(p, m.atoms[q].p));
        if (mn > bestScore) { bestScore = mn; best = tryPos; }
      }
      for (const [a, p] of best) m.atoms[a].p = p;
    } else for (const [a, p] of pos) m.atoms[a].p = add(p, target);
    systems[k].atoms.forEach(a => { placed[a] = true; }); sysDone[k] = true;
    return systems[k].atoms;
  };
  const comp = components(m, A);
  let xoff = 0;
  for (let c = 0; c < comp.n; c++) {
    const atomsC = [...Array(N).keys()].filter(i => comp.id[i] === c);
    let start = atomsC.find(i => sysOf[i] >= 0);
    if (start === undefined) start = atomsC.find(i => !isH(m, i)); if (start === undefined) start = atomsC[0];
    const queue = [];
    if (sysOf[start] >= 0) queue.push(...placeSystem(sysOf[start], null, [0, 0, 0]));
    else { m.atoms[start].p = [0, 0, 0]; placed[start] = true; queue.push(start); }
    while (queue.length) {
      const i = queue.shift();
      const un = A[i].filter(n => !placed[n.j]);
      if (!un.length) continue;
      un.sort((x, y) => (isH(m, x.j) - isH(m, y.j)) || (heavySize(y.j, i) - heavySize(x.j, i)));
      const dirs = slotDirs(m, A, i, placed);
      un.forEach((n, t) => {
        if (placed[n.j]) return;
        const d = dirs[t] || anyDir(t + i), P = add(m.atoms[i].p, mul(d, bondLen(m.atoms[i], m.atoms[n.j], n.o)));
        if (sysOf[n.j] >= 0 && !sysDone[sysOf[n.j]]) queue.push(...placeSystem(sysOf[n.j], n.j, P, d));
        else { m.atoms[n.j].p = P; placed[n.j] = true; queue.push(n.j); }
      });
    }
    // 성분끼리 겹치지 않게 옆으로 놓기
    let mn = 1e9, mx = -1e9; atomsC.forEach(i => { mn = Math.min(mn, m.atoms[i].p[0]); mx = Math.max(mx, m.atoms[i].p[0]); });
    if (c > 0) { const sh = xoff + 2.5 - mn; atomsC.forEach(i => { m.atoms[i].p = add(m.atoms[i].p, [sh, 0, 0]); }); mx += sh; }
    xoff = mx;
  }
  for (const s of opt.stereo || []) setCisTrans(m, s.a, s.b, s.x, s.y, s.trans, A);
  if (!opt.noClean) clean(m);
  return m;
}
function setCisTrans(m, a, b, x, y, trans, A) {
  A = A || adj(m);
  const d = dihedral(m.atoms[x].p, m.atoms[a].p, m.atoms[b].p, m.atoms[y].p);
  if ((Math.abs(d) > 90) === trans) return true;
  const side = sideOf(m, A, b, a);
  if (side.has(a)) return false;
  const ax = norm(sub(m.atoms[b].p, m.atoms[a].p)), O = m.atoms[b].p;
  side.forEach(i => { m.atoms[i].p = add(O, rotAxis(sub(m.atoms[i].p, O), ax, Math.PI)); });
  return true;
}
function fromSmiles(s, opt) {
  const { m, stereo } = parseSmiles(s);
  return embed(m, Object.assign({ stereo }, opt || {}));
}

/* ---------- 구조 정리: 결합 길이·결합각(1-3 거리)·이중 결합 평면·겹침 ---------- */
function clean(m, opt) {
  opt = opt || {};
  const N = m.atoms.length; if (N < 2) return 0;
  const A = adj(m), key = (i, j) => (i < j ? i * N + j : j * N + i);
  const T = [], near = new Set();
  m.bonds.forEach(b => { T.push([b.a, b.b, bondLen(m.atoms[b.a], m.atoms[b.b], b.o), 4]); near.add(key(b.a, b.b)); });
  for (let c = 0; c < N; c++) {
    const h = hyb(m, A, c); if (!h || A[c].length < 2) continue;
    const th = (h === 'sp' ? 180 : h === 'sp2' ? 120 : TET * DEG) / DEG;
    for (let x = 0; x < A[c].length; x++) for (let y = x + 1; y < A[c].length; y++) {
      const i = A[c][x].j, j = A[c][y].j;
      const ri = bondLen(m.atoms[c], m.atoms[i], A[c][x].o), rj = bondLen(m.atoms[c], m.atoms[j], A[c][y].o);
      T.push([i, j, Math.sqrt(ri * ri + rj * rj - 2 * ri * rj * Math.cos(th)), 1]); near.add(key(i, j));
    }
  }
  m.bonds.forEach(b => {
    if (b.o !== 2 && b.o !== 1.5) return;
    const L = bondLen(m.atoms[b.a], m.atoms[b.b], b.o);
    for (const nx of A[b.a]) { if (nx.j === b.b) continue;
      for (const ny of A[b.b]) { if (ny.j === b.a || ny.j === nx.j) continue;
        const rx = bondLen(m.atoms[b.a], m.atoms[nx.j], nx.o), ry = bondLen(m.atoms[b.b], m.atoms[ny.j], ny.o);
        const xp = [-rx * 0.5, rx * 0.866], yc = [L + ry * 0.5, ry * 0.866];
        const dc = Math.hypot(xp[0] - yc[0], xp[1] - yc[1]), dt = Math.hypot(xp[0] - yc[0], xp[1] + yc[1]);
        const d = dihedral(m.atoms[nx.j].p, m.atoms[b.a].p, m.atoms[b.b].p, m.atoms[ny.j].p);
        T.push([nx.j, ny.j, Math.abs(d) < 90 ? dc : dt, 0.6]); near.add(key(nx.j, ny.j));
      } }
  });
  const R = [];
  for (let i = 0; i < N; i++) for (let j = i + 1; j < N; j++) {
    if (near.has(key(i, j))) continue;
    const ri = EL[m.atoms[i].el] ? EL[m.atoms[i].el].rv : 1.6, rj = EL[m.atoms[j].el] ? EL[m.atoms[j].el].rv : 1.6;
    R.push([i, j, 0.75 * (ri + rj)]);
  }
  let P = m.atoms.map(a => a.p.slice());
  const energy = (P, G) => {
    let E = 0;
    const term = (i, j, d0, k, rep) => {
      const dx = P[i][0] - P[j][0], dy = P[i][1] - P[j][1], dz = P[i][2] - P[j][2];
      const d = Math.sqrt(dx * dx + dy * dy + dz * dz) || 1e-6;
      if (rep && d >= d0) return;
      const df = d - d0; E += k * df * df;
      if (G) { const g = 2 * k * df / d; G[i][0] += g * dx; G[i][1] += g * dy; G[i][2] += g * dz; G[j][0] -= g * dx; G[j][1] -= g * dy; G[j][2] -= g * dz; }
    };
    for (const t of T) term(t[0], t[1], t[2], t[3]);
    for (const r of R) term(r[0], r[1], r[2], 0.5, true);
    return E;
  };
  let G = P.map(() => [0, 0, 0]), E = energy(P, G), step = 0.05;
  const maxIt = opt.iters || 800;
  for (let it = 0; it < maxIt; it++) {
    let gmax = 0; for (const g of G) gmax = Math.max(gmax, Math.abs(g[0]), Math.abs(g[1]), Math.abs(g[2]));
    if (gmax < 1e-3) break;
    const Q = P.map((p, i) => { let dx = -step * G[i][0], dy = -step * G[i][1], dz = -step * G[i][2]; const l = Math.hypot(dx, dy, dz); if (l > 0.2) { dx *= 0.2 / l; dy *= 0.2 / l; dz *= 0.2 / l; } return [p[0] + dx, p[1] + dy, p[2] + dz]; });
    const G2 = P.map(() => [0, 0, 0]), E2 = energy(Q, G2);
    if (E2 < E) { P = Q; G = G2; E = E2; step = Math.min(step * 1.2, 0.5); }
    else { step *= 0.5; if (step < 1e-7) break; }
  }
  P.forEach((p, i) => { m.atoms[i].p = p; });
  return E;
}

/* ---------- 조립 ---------- */
const fail = msg => ({ ok: false, msg });
function replaceH(m, hIdx, el) {
  const A = adj(m);
  if (!isH(m, hIdx) || A[hIdx].length !== 1) return fail('수소 원자를 눌러 주세요');
  const p = A[hIdx][0].j, P = m.atoms[p].p, a = m.atoms[hIdx];
  const u = norm(sub(a.p, P));
  a.el = el; a.q = 0; a.p = add(P, mul(u, bondLen(m.atoms[p], a, 1)));
  fillH(m, hIdx);
  return { ok: true, focus: hIdx };
}
function changeElement(m, i, el) {
  const A = adj(m), a = m.atoms[i];
  if (a.el === el) return fail(`이미 ${el}이에요`);
  if (a.el === 'H') return replaceH(m, i, el);
  const usedHeavy = usedValence(m, A, i) - hCount(m, A, i);
  const nv = valence({ el, q: 0 });
  if (usedHeavy > nv) return fail(`${el}은(는) 결합을 ${nv}개까지만 만들 수 있어요. 지금 결합이 ${usedHeavy}개라 바꿀 수 없어요`);
  const map = removeAtoms(m, hSet(m, A, [i]));
  const ni = map[i]; m.atoms[ni].el = el; m.atoms[ni].q = 0;
  fillH(m, ni);
  return { ok: true, focus: ni };
}
function setBondOrder(m, k, o) {
  const A = adj(m), b = m.bonds[k]; if (!b) return fail('결합을 찾을 수 없어요');
  if (b.o === 1.5) return fail('방향족 고리의 결합은 π 전자가 고리 전체에 퍼져 있어 하나만 바꿀 수 없어요');
  if (isH(m, b.a) || isH(m, b.b)) return fail('수소는 결합을 하나만 만들어요');
  for (const i of [b.a, b.b]) {
    const usedHeavy = usedValence(m, A, i) - hCount(m, A, i) - b.o + o, v = valence(m.atoms[i]);
    if (usedHeavy > v) return fail(`${m.atoms[i].el}의 결합이 ${v}개를 넘어요 (원자가 초과)`);
  }
  const ring = rings(m, A).find(r => r.includes(b.a) && r.includes(b.b));
  if (ring && o === 3 && ring.length < 8) return fail('작은 고리 안에는 삼중 결합(180°)이 들어갈 수 없어요');
  const map = removeAtoms(m, hSet(m, A, [b.a, b.b]));
  const a2 = map[b.a], b2 = map[b.b];
  m.bonds[bondIndex(m, a2, b2)].o = o;
  fillH(m, a2); fillH(m, b2);
  return { ok: true, focus: a2 };
}
function deleteAtom(m, i) {
  const A = adj(m);
  if (isH(m, i)) return fail('수소는 지울 수 없어요. 원자가를 채우려고 다시 붙어요. 다른 원자로 바꿔 보세요');
  const nb = heavyNbrs(m, A, i).map(n => n.j);
  const del = hSet(m, A, [i]); del.add(i);
  const map = removeAtoms(m, del);
  nb.forEach(j => fillH(m, map[j]));
  return { ok: true };
}
function deleteBond(m, k) {
  const b = m.bonds[k]; if (!b) return fail('결합을 찾을 수 없어요');
  if (isH(m, b.a) || isH(m, b.b)) return fail('C–H 결합은 지울 수 없어요');
  if (b.o === 1.5) return fail('방향족 고리의 결합은 지울 수 없어요');
  m.bonds.splice(k, 1);
  fillH(m, b.a); fillH(m, b.b);
  return { ok: true };
}
// 조각: SMILES의 첫 원자가 붙는 자리. 그 원자의 수소 하나가 떨어져 나간다.
function makeFrag(smi, opt) {
  const m = fromSmiles(smi, opt), A = adj(m);
  const h = A[0].find(n => isH(m, n.j));
  return { m, at: 0, h: h ? h.j : -1 };
}
function attach(m, hIdx, frag) {
  const A = adj(m);
  if (!isH(m, hIdx) || A[hIdx].length !== 1) return fail('수소 원자를 눌러 붙일 자리를 고르세요');
  if (frag.h < 0) return fail('이 조각은 붙일 수 없어요');
  const p = A[hIdx][0].j, P = m.atoms[p].p, u = norm(sub(m.atoms[hIdx].p, P));
  const F = clone(frag.m), fa = F.atoms[frag.at].p, v = norm(sub(F.atoms[frag.h].p, fa));
  const rot = rotFromTo(v, mul(u, -1)), target = add(P, mul(u, bondLen(m.atoms[p], F.atoms[frag.at], 1)));
  const others = m.atoms.map((a, i) => i).filter(i => i !== hIdx);
  let best = null, bs = -1;
  for (let t = 0; t < 12; t++) {
    const pts = F.atoms.map(a => add(target, rotAxis(rot(sub(a.p, fa)), u, t * Math.PI / 6)));
    let mn = 1e9; pts.forEach((q, k) => { if (k === frag.h) return; for (const i of others) mn = Math.min(mn, dist(q, m.atoms[i].p)); });
    if (mn > bs) { bs = mn; best = pts; }
  }
  F.atoms.forEach((a, k) => { a.p = best[k]; });
  const base = m.atoms.length;
  F.atoms.forEach(a => m.atoms.push(a));
  F.bonds.forEach(b => m.bonds.push({ a: b.a + base, b: b.b + base, o: b.o }));
  addBond(m, p, frag.at + base, 1);
  const map = removeAtoms(m, new Set([hIdx, frag.h + base]));
  return { ok: true, focus: map[frag.at + base] };
}
function merge(m, part) {
  const F = clone(part);
  if (m.atoms.length) {
    let mx = -1e9; m.atoms.forEach(a => { mx = Math.max(mx, a.p[0]); });
    let mn = 1e9, cy = 0, cz = 0; F.atoms.forEach(a => { mn = Math.min(mn, a.p[0]); cy += a.p[1]; cz += a.p[2]; });
    const sh = [mx - mn + 2.6, -cy / F.atoms.length, -cz / F.atoms.length];
    F.atoms.forEach(a => { a.p = add(a.p, sh); });
  }
  const base = m.atoms.length;
  F.atoms.forEach(a => m.atoms.push(a));
  F.bonds.forEach(b => m.bonds.push({ a: b.a + base, b: b.b + base, o: b.o }));
  return { ok: true, focus: base };
}
function rotRefs(m, A, k) {
  const b = m.bonds[k];
  const pick = (i, not) => { const l = A[i].filter(n => n.j !== not); l.sort((x, y) => isH(m, x.j) - isH(m, y.j)); return l.length ? l[0].j : -1; };
  return { a: b.a, b: b.b, x: pick(b.a, b.b), y: pick(b.b, b.a) };
}
function bondTorsion(m, k) {
  const A = adj(m), r = rotRefs(m, A, k);
  if (r.x < 0 || r.y < 0) return null;
  return { ...r, deg: dihedral(m.atoms[r.x].p, m.atoms[r.a].p, m.atoms[r.b].p, m.atoms[r.y].p) };
}
function canRotate(m, k) {
  const A = adj(m), b = m.bonds[k]; if (!b) return fail('결합을 고르세요');
  if (b.o === 1.5) return fail('방향족 고리 안의 결합은 돌릴 수 없어요');
  if (b.o === 2) return fail('이중 결합은 π 결합 때문에 돌릴 수 없어요. 돌리려면 π 결합이 끊어져야 해요');
  if (b.o === 3) return fail('삼중 결합은 직선이라 돌려도 모양이 그대로예요(π 결합 2개)');
  if (sideOf(m, A, b.b, b.a).has(b.a)) return fail('고리 안의 결합은 고리가 막고 있어 자유롭게 돌 수 없어요');
  const r = rotRefs(m, A, k); if (r.x < 0 || r.y < 0) return fail('끝 원자라 돌려도 달라지는 게 없어요');
  return { ok: true };
}
function rotateBond(m, k, delta) {
  const A = adj(m), b = m.bonds[k], side = sideOf(m, A, b.b, b.a);
  if (side.has(b.a)) return false;
  const O = m.atoms[b.b].p, ax = norm(sub(O, m.atoms[b.a].p)), r = delta / DEG;
  side.forEach(i => { if (i !== b.b) m.atoms[i].p = add(O, rotAxis(sub(m.atoms[i].p, O), ax, r)); });
  return true;
}
// rotateBond(+δ)는 이면각 x–a–b–y를 −δ만큼 바꾼다
function setTorsion(m, k, deg) { const t = bondTorsion(m, k); if (!t) return false; return rotateBond(m, k, t.deg - deg); }
function flipDouble(m, k) {
  const b = m.bonds[k]; if (!b || b.o !== 2) return fail('이중 결합을 고르세요');
  const A = adj(m);
  if (sideOf(m, A, b.b, b.a).has(b.a)) return fail('고리 안의 이중 결합은 뒤집을 수 없어요');
  const side = sideOf(m, A, b.b, b.a), O = m.atoms[b.b].p, ax = norm(sub(O, m.atoms[b.a].p));
  side.forEach(i => { if (i !== b.b) m.atoms[i].p = add(O, rotAxis(sub(m.atoms[i].p, O), ax, Math.PI)); });
  return { ok: true };
}
// 사이클로헥세인 의자형 ↔ 보트형: 고리 원자 하나를 반대편으로 뒤집기
function flipRingAtom(m, r, idx) {
  const A = adj(m); if (r.length !== 6) return false;
  const i = r[idx], p1 = m.atoms[r[(idx + 1) % 6]].p, p2 = m.atoms[r[(idx + 2) % 6]].p, p4 = m.atoms[r[(idx + 4) % 6]].p;
  const nn = norm(cross(sub(p2, p1), sub(p4, p1)));
  const ring = new Set(r), moving = new Set([i]), st = [i];
  while (st.length) { const u = st.pop(); for (const x of A[u]) if (!ring.has(x.j) && !moving.has(x.j)) { moving.add(x.j); st.push(x.j); } }
  moving.forEach(j => { const p = m.atoms[j].p; m.atoms[j].p = sub(p, mul(nn, 2 * dot(sub(p, p1), nn))); });
  return true;
}
// 의자형 ↔ 보트형 바꾸기: 고리 원자 하나를 뒤집어 원하는 모양이 되는 것을 고른다
function toggleChair(m, r) {
  const sh = ringShape(m, r); if (!sh) return fail('6원 고리가 아니에요');
  const want = sh.key === 'chair' ? 'boat' : 'chair';
  for (let t = 0; t < 6; t++) { const c = clone(m); flipRingAtom(c, r, t); const s2 = ringShape(c, r); if (s2 && s2.key === want) { m.atoms = c.atoms; return { ok: true, shape: want }; } }
  return fail('이 고리는 뒤집어 바꿀 수 없어요');
}

/* ---------- 분석 ---------- */
const SUBS = '₀₁₂₃₄₅₆₇₈₉';
const subN = n => String(n).split('').map(d => SUBS[+d]).join('');
function formula(m) {
  const c = {}; let mass = 0, q = 0;
  m.atoms.forEach(a => { c[a.el] = (c[a.el] || 0) + 1; mass += EL[a.el] ? EL[a.el].m : 0; q += a.q || 0; });
  const keys = Object.keys(c).sort();
  const order = c.C ? ['C', ...(c.H ? ['H'] : []), ...keys.filter(k => k !== 'C' && k !== 'H')] : keys;
  const text = order.map(k => k + (c[k] > 1 ? subN(c[k]) : '')).join('');
  const html = order.map(k => k + (c[k] > 1 ? `<sub>${c[k]}</sub>` : '')).join('');
  const qs = q ? (Math.abs(q) > 1 ? Math.abs(q) : '') + (q > 0 ? '+' : '−') : '';
  return { counts: c, text: text + (qs ? qs.replace(/\d/g, d => '⁰¹²³⁴⁵⁶⁷⁸⁹'[+d]).replace('+', '⁺').replace('−', '⁻') : ''), html: html + (qs ? `<sup>${qs}</sup>` : ''), mass, charge: q, hill: order.map(k => k + (c[k] > 1 ? c[k] : '')).join('') };
}
function wl(m, A) {
  A = A || adj(m);
  let lab = m.atoms.map(a => a.el + (a.q ? (a.q > 0 ? '+' + a.q : a.q) : ''));
  let nClass = new Set(lab).size, strs = lab;
  for (let it = 0; it < m.atoms.length + 1; it++) {
    strs = lab.map((l, i) => l + '(' + A[i].map(n => (n.o === 1.5 ? ':' : n.o) + lab[n.j]).sort().join(',') + ')');
    const uniq = [...new Set(strs)].sort(), idx = new Map(uniq.map((s, k) => [s, k]));
    const next = strs.map(s => String(idx.get(s)));
    const nc = uniq.length;
    lab = next;
    if (nc === nClass) break;
    nClass = nc;
  }
  return { rank: lab.map(Number), label: strs };
}
function doubleStereo(m, A, W) {
  A = A || adj(m); W = W || wl(m, A);
  const rs = rings(m, A), out = [];
  m.bonds.forEach((b, k) => {
    if (b.o !== 2 || m.atoms[b.a].el !== 'C' || m.atoms[b.b].el !== 'C') return;
    const inRing = rs.some(r => r.includes(b.a) && r.includes(b.b));
    const sa = A[b.a].filter(n => n.j !== b.b).map(n => n.j), sb = A[b.b].filter(n => n.j !== b.a).map(n => n.j);
    const info = { k, a: b.a, b: b.b, ring: inRing, possible: false };
    if (sa.length === 2 && sb.length === 2 && W.label[sa[0]] !== W.label[sa[1]] && W.label[sb[0]] !== W.label[sb[1]] && !inRing) {
      info.possible = true;
      const pickRef = s => { const heavy = s.filter(j => !isH(m, j)); if (heavy.length === 1) return { j: heavy[0], clear: true }; return { j: W.label[s[0]] > W.label[s[1]] ? s[0] : s[1], clear: false }; };
      const ra = pickRef(sa), rb = pickRef(sb);
      const d = dihedral(m.atoms[ra.j].p, m.atoms[b.a].p, m.atoms[b.b].p, m.atoms[rb.j].p);
      info.cis = Math.abs(d) < 90; info.clear = ra.clear && rb.clear; info.x = ra.j; info.y = rb.j;
      info.desc = [W.label[b.a], W.label[b.b]].sort().join('=') + (info.cis ? 'Z' : 'E');
    }
    out.push(info);
  });
  return out;
}
function canonKey(m) {
  const A = adj(m), W = wl(m, A);
  const st = doubleStereo(m, A, W).filter(s => s.possible).map(s => s.desc).sort();
  return W.label.slice().sort().join('|') + '#' + st.join(';');
}
function ringShape(m, r) {
  if (r.length !== 6) return null;
  const d = r.map((x, t) => dihedral(m.atoms[r[t]].p, m.atoms[r[(t + 1) % 6]].p, m.atoms[r[(t + 2) % 6]].p, m.atoms[r[(t + 3) % 6]].p));
  const mx = Math.max(...d.map(Math.abs)), mn = Math.min(...d.map(Math.abs));
  if (mx < 12) return { key: 'flat', ko: '평면', d };
  const alt = d.every((x, t) => Math.sign(x) !== Math.sign(d[(t + 1) % 6]));
  if (alt && mn > 30) return { key: 'chair', ko: '의자형', d };
  if (mn < 15) return { key: 'boat', ko: '보트형', d };
  return { key: 'twist', ko: '꼬인 보트형', d };
}
function functionalGroups(m, A) {
  A = A || adj(m);
  const out = [], heavy = (i) => heavyNbrs(m, A, i).map(n => n.j), C = i => m.atoms[i].el === 'C';
  const isArom = i => A[i].some(n => n.o === 1.5);
  const carbonylO = c => A[c].find(n => n.o === 2 && m.atoms[n.j].el === 'O');
  const seenC = new Set();
  m.atoms.forEach((a, i) => {
    if (a.el === 'C' && !seenC.has(i)) {
      const dO = carbonylO(i); if (!dO) return;
      const sO = A[i].filter(n => n.o === 1 && m.atoms[n.j].el === 'O');
      const nN = A[i].filter(n => m.atoms[n.j].el === 'N');
      const cN = A[i].filter(n => C(n.j)).length;
      const acidO = sO.find(n => hCount(m, A, n.j) === 1);
      const estO = sO.find(n => heavy(n.j).length === 2);
      seenC.add(i);
      if (acidO) out.push({ key: 'acid', ko: '카복실산', atoms: [i, dO.j, acidO.j, ...A[acidO.j].filter(n => isH(m, n.j)).map(n => n.j)], suf: '-oic acid (~산)' });
      else if (estO) { const r = heavy(estO.j).find(j => j !== i); out.push({ key: 'ester', ko: '에스터', atoms: [i, dO.j, estO.j, r], suf: '-oate (~산 ~일)' }); }
      else if (nN.length) out.push({ key: 'amide', ko: '아마이드', atoms: [i, dO.j, nN[0].j], out: true });
      else if (cN <= 1) out.push({ key: 'ald', ko: '알데하이드', atoms: [i, dO.j, ...A[i].filter(n => isH(m, n.j)).map(n => n.j)], suf: '-al (~알)' });
      else out.push({ key: 'ketone', ko: '케톤', atoms: [i, dO.j], suf: '-one (~온)' });
    }
  });
  m.atoms.forEach((a, i) => {
    if (a.el === 'O') {
      const hv = heavy(i), nH = hCount(m, A, i);
      if (A[i].some(n => n.o === 2)) return;
      if (hv.length === 1 && nH === 1 && C(hv[0])) {
        const c = hv[0]; if (carbonylO(c)) return;
        const hs = A[i].filter(n => isH(m, n.j)).map(n => n.j);
        if (isArom(c)) { out.push({ key: 'phenol', ko: '페놀', atoms: [i, c, ...hs], out: true }); return; }
        if (hyb(m, A, c) !== 'sp3') { out.push({ key: 'enol', ko: '엔올', atoms: [i, c, ...hs], out: true }); return; }
        const r = A[c].filter(n => C(n.j)).length;
        out.push({ key: 'alcohol', ko: '알코올', atoms: [i, c, ...hs], deg: r, suf: '-ol (~올)' });
      } else if (hv.length === 2 && hv.every(C) && !hv.some(c => carbonylO(c))) {
        out.push({ key: 'ether', ko: '에테르', atoms: [i, ...hv] });
      }
    } else if (a.el === 'N') {
      const hv = heavy(i);
      const os = hv.filter(j => m.atoms[j].el === 'O');
      if (os.length === 2 && a.q === 1) { out.push({ key: 'nitro', ko: '나이트로기', atoms: [i, ...os] }); return; }
      if (A[i].some(n => n.o > 1 && n.o !== 1.5)) return;
      if (hv.some(c => C(c) && carbonylO(c))) return;
      const cs = hv.filter(C);
      if (cs.length && cs.length === hv.length) out.push({ key: 'amine', ko: '아민', atoms: [i, ...cs, ...A[i].filter(n => isH(m, n.j)).map(n => n.j)], deg: cs.length });
    } else if (HALO.has(a.el)) {
      const hv = heavy(i); if (hv.length === 1 && C(hv[0])) out.push({ key: 'halo', ko: '할로젠 (할로탄화수소)', atoms: [i, hv[0]], el: a.el });
    }
  });
  m.bonds.forEach(b => {
    if (!C(b.a) || !C(b.b)) return;
    if (b.o === 2) out.push({ key: 'alkene', ko: 'C=C (알켄)', atoms: [b.a, b.b] });
    if (b.o === 3) out.push({ key: 'alkyne', ko: 'C≡C (알카인)', atoms: [b.a, b.b] });
  });
  rings(m, A).forEach(r => { if (r.length === 6 && r.every(i => C(i) && isArom(i))) out.push({ key: 'benzene', ko: '벤젠 고리', atoms: r.slice() }); });
  return out;
}
function analyze(m) {
  const A = adj(m), N = m.atoms.length;
  const f = formula(m), comp = components(m, A), rs = rings(m, A);
  const hy = m.atoms.map((a, i) => hyb(m, A, i));
  const cnt = { sp3: 0, sp2: 0, sp: 0 };
  m.atoms.forEach((a, i) => { if (a.el === 'C' && hy[i]) cnt[hy[i]]++; });
  let pi = 0, arAtoms = new Set();
  const bt = { CC1: 0, CC2: 0, CC3: 0, CCar: 0 };
  m.bonds.forEach(b => {
    if (b.o === 1.5) { arAtoms.add(b.a); arAtoms.add(b.b); } else pi += b.o - 1;
    if (m.atoms[b.a].el === 'C' && m.atoms[b.b].el === 'C') bt[b.o === 1.5 ? 'CCar' : 'CC' + b.o]++;
  });
  pi += Math.floor(arAtoms.size / 2);
  const W = wl(m, A), stereo = doubleStereo(m, A, W);
  const groups = functionalGroups(m, A);
  const c = f.counts, nC = c.C || 0, nH = c.H || 0;
  const onlyCH = Object.keys(c).every(k => k === 'C' || k === 'H');
  let cls = null;
  if (N && nC && onlyCH) {
    const nring = rs.length, ar = bt.CCar > 0, d = bt.CC2, t = bt.CC3;
    if (ar) cls = { key: 'arom', ko: '방향족 탄화수소', note: '벤젠 고리: 평면 육각형, 120°, π 전자 비편재화 → 첨가 대신 치환 반응' };
    else if (t) cls = { key: 'alkyne', ko: '알카인', gen: 'CₙH₂ₙ₋₂', ok: !nring && t === 1 && !d && nH === 2 * nC - 2, note: 'C≡C: σ 1개 + π 2개, sp 탄소 180° 직선' };
    else if (d) cls = { key: 'alkene', ko: nring ? '고리형 알켄' : '알켄', gen: nring ? null : 'CₙH₂ₙ', ok: !nring && d === 1 && nH === 2 * nC, note: 'C=C: σ 1개 + π 1개, sp² 탄소 120° 평면, 첨가 반응' };
    else if (nring) cls = { key: 'cyclo', ko: '사이클로알케인', gen: 'CₙH₂ₙ', ok: nring === 1 && nH === 2 * nC, note: '고리형 알케인: 같은 C 수의 알케인보다 H가 2개 적어요' };
    else cls = { key: 'alkane', ko: '알케인', gen: 'CₙH₂ₙ₊₂', ok: nH === 2 * nC + 2, note: '포화 탄화수소: 단일 결합만, sp³ 탄소 109.5°' };
    if (cls.gen) cls.n = nC;
  } else if (N && nC) cls = { key: 'deriv', ko: '탄화수소 유도체', note: '탄화수소에 O, N, 할로젠 같은 원자가 들어간 작용기가 있어요' };
  const ringInfo = rs.map(r => {
    const arom = r.every(i => A[i].some(n => n.o === 1.5));
    const o = { atoms: r, size: r.length, arom, shape: (!arom && r.every(i => hy[i] === 'sp3')) ? ringShape(m, r) : null };
    o.angle = r.reduce((s, x, t) => s + angle(m.atoms[r[(t + r.length - 1) % r.length]].p, m.atoms[x].p, m.atoms[r[(t + 1) % r.length]].p), 0) / r.length;
    return o;
  });
  return {
    n: N, heavy: m.atoms.filter(a => a.el !== 'H').length, formula: f, comps: comp.n, hyb: hy, cCount: cnt,
    sigma: m.bonds.length, pi, bt, rings: ringInfo, cls, groups, stereo, name: N ? nameOf(m) : null, key: canonKey(m),
  };
}
function atomInfo(m, i) {
  const A = adj(m), a = m.atoms[i], h = hyb(m, A, i);
  const nb = A[i].map(n => ({ j: n.j, el: m.atoms[n.j].el, o: n.o, d: dist(a.p, m.atoms[n.j].p) }));
  const angs = [];
  for (let x = 0; x < nb.length; x++) for (let y = x + 1; y < nb.length; y++) angs.push({ x: nb[x].j, y: nb[y].j, deg: angle(m.atoms[nb[x].j].p, a.p, m.atoms[nb[y].j].p) });
  const lp = h ? ({ sp: 2, sp2: 3, sp3: 4 }[h] - A[i].length) : 0;
  return { i, el: a.el, q: a.q || 0, hyb: h, ideal: h ? IDEAL[h] : null, nb, angs, lp: Math.max(0, lp), hN: hCount(m, A, i) };
}

/* ---------- 이름 짓기 (줌달 22장 규칙: 가장 긴 사슬, 낮은 번호, 알파벳 순) ---------- */
const STEM = ['', 'meth', 'eth', 'prop', 'but', 'pent', 'hex', 'hept', 'oct', 'non', 'dec', 'undec', 'dodec'];
const K_ANE = ['', '메테인', '에테인', '프로페인', '뷰테인', '펜테인', '헥세인', '헵테인', '옥테인', '노네인', '데케인', '운데케인', '도데케인'];
const K_STEM = ['', '메탄', '에탄', '프로판', '뷰탄', '펜탄', '헥산', '헵탄', '옥탄', '노난', '데칸', '운데칸', '도데칸'];
const K_ENE = ['', '', '에텐', '프로펜', '뷰텐', '펜텐', '헥센', '헵텐', '옥텐', '노넨', '데센', '운데센', '도데센'];
const K_YNE = ['', '', '에타인', '프로파인', '뷰타인', '펜타인', '헥사인', '헵타인', '옥타인', '노나인', '데카인', '운데카인', '도데카인'];
const K_A = ['', '', '', '프로파', '뷰타', '펜타', '헥사', '헵타', '옥타', '노나', '데카', '운데카', '도데카'];
const K_ALKYL = ['', '메틸', '에틸', '프로필', '뷰틸', '펜틸', '헥실', '헵틸', '옥틸', '노닐', '데실', '운데실', '도데실'];
const MULT = ['', '', 'di', 'tri', 'tetra', 'penta', 'hexa'];
const K_MULT = ['', '', '다이', '트라이', '테트라', '펜타', '헥사'];
const PRE = {
  fluoro: '플루오로', chloro: '클로로', bromo: '브로모', iodo: '아이오도', nitro: '나이트로', amino: '아미노', hydroxy: '하이드록시', oxo: '옥소',
};
const HALO_PRE = { F: 'fluoro', Cl: 'chloro', Br: 'bromo', I: 'iodo' };
const COMMON = {
  '에텐': ['에틸렌', 'ethylene'], '프로펜': ['프로필렌', 'propylene'], '에타인': ['아세틸렌', 'acetylene'],
  '메탄알': ['폼알데하이드', 'formaldehyde'], '에탄알': ['아세트알데하이드', 'acetaldehyde'], '프로판온': ['아세톤', 'acetone'],
  '메탄산': ['폼산', 'formic acid'], '에탄산': ['아세트산', 'acetic acid'], '트라이클로로메테인': ['클로로폼', 'chloroform'],
  '테트라클로로메테인': ['사염화 탄소', 'carbon tetrachloride'], '2-메틸뷰테인': ['아이소펜테인', 'isopentane'],
  '2,2-다이메틸프로페인': ['네오펜테인', 'neopentane'], '2-메틸프로페인': ['아이소뷰테인', 'isobutane'],
  '2-프로판올': ['아이소프로필 알코올', 'isopropyl alcohol'], '1-프로판올': ['n-프로필 알코올', 'n-propyl alcohol'],
  '메탄올': ['메틸 알코올', 'methyl alcohol'], '에탄올': ['에틸 알코올', 'ethyl alcohol'], '메틸벤젠': ['톨루엔', 'toluene'],
  '에탄산 에틸': ['아세트산 에틸', 'ethyl acetate'], '뷰테인': ['n-뷰테인', 'n-butane'], '펜테인': ['n-펜테인', 'n-pentane'],
  '1,2-다이메틸벤젠': ['o-자일렌', 'o-xylene'], '1,3-다이메틸벤젠': ['m-자일렌', 'm-xylene'], '1,4-다이메틸벤젠': ['p-자일렌', 'p-xylene'],
  '하이드록시벤젠': ['페놀', 'phenol'], '1,2-에테인다이올': ['에틸렌 글라이콜', 'ethylene glycol'], '다이클로로다이플루오로메테인': ['프레온-12 (CFC)', 'Freon-12'],
};
const PAH = [
  ['c1ccc2ccccc2c1', '나프탈렌', 'naphthalene'],
  ['c1ccc2cc3ccccc3cc2c1', '안트라센', 'anthracene'],
  ['c1ccc2c(c1)ccc1ccccc12', '페난트렌', 'phenanthrene'],
  ['c1ccc2c(c1)cc1ccc3cccc4ccc2c1c34', '3,4-벤즈피렌 (벤조[a]피렌)', 'benzo[a]pyrene'],
];
let PAHKEY = null;
function pahName(m) {
  if (!PAHKEY) PAHKEY = PAH.map(([s, ko, en]) => [canonKey(parseSmiles(s).m), ko, en]);
  const k = canonKey(m), hit = PAHKEY.find(x => x[0] === k);
  return hit ? { ok: true, ko: hit[1], en: hit[2] } : null;
}
const NO = why => ({ ok: false, why });
function cmpArr(a, b) { for (let i = 0; i < Math.max(a.length, b.length); i++) { const x = a[i] === undefined ? -1 : a[i], y = b[i] === undefined ? -1 : b[i]; if (x !== y) return x - y; } return 0; }
const sortKeyOf = en => en.replace(/^(sec|tert)-/, '');

function namer(m) {
  const A = adj(m), W = wl(m, A);
  const heavy = m.atoms.map((a, i) => i).filter(i => !isH(m, i));
  const isC = i => m.atoms[i].el === 'C';
  const H = i => hCount(m, A, i);
  const HN = i => heavyNbrs(m, A, i);
  const ord = (i, j) => { const k = bondIndex(m, i, j); return k < 0 ? 0 : m.bonds[k].o; };
  // 알킬기 이름 (곁가지는 C·H 단일 결합만)
  function alkyl(root, from) {
    if (!isC(root) || ord(root, from) !== 1) return null;
    const ch = new Map(), seen = new Set([from, root]), st = [root], par = new Map([[root, from]]);
    while (st.length) {
      const u = st.pop(), kids = [];
      for (const n of HN(u)) {
        if (n.j === par.get(u)) continue;
        if (!isC(n.j) || n.o !== 1) return null;
        if (seen.has(n.j)) return null;
        seen.add(n.j); par.set(n.j, u); kids.push(n.j); st.push(n.j);
      }
      ch.set(u, kids);
    }
    const k = u => ch.get(u) || [];
    const size = seen.size - 1;
    let straight = true; for (const [, v] of ch) if (v.length > 1) straight = false;
    if (straight) return size < STEM.length ? { en: STEM[size] + 'yl', ko: K_ALKYL[size], n: size } : null;
    const r = k(root);
    if (r.length === 2 && r.every(x => !k(x).length)) return { en: 'isopropyl', ko: '아이소프로필', n: 3 };
    if (r.length === 3 && r.every(x => !k(x).length)) return { en: 'tert-butyl', ko: 'tert-뷰틸', n: 4 };
    if (r.length === 2) { const leaf = r.filter(x => !k(x).length), oth = r.filter(x => k(x).length); if (leaf.length === 1 && oth.length === 1 && k(oth[0]).length === 1 && !k(k(oth[0])[0]).length) return { en: 'sec-butyl', ko: 'sec-뷰틸', n: 4 }; }
    if (r.length === 1 && k(r[0]).length === 2 && k(r[0]).every(x => !k(x).length)) return { en: 'isobutyl', ko: '아이소뷰틸', n: 4 };
    return null;
  }
  // 탄소 하나에 붙은 헤테로 원자 → 작용기 종류와 접두사
  function hetero(c, S, ignore) {
    const pre = []; let dO = false, oh = 0, bad = null;
    for (const n of HN(c)) {
      if (S.has(n.j) || (ignore && ignore.has(n.j))) continue;
      const e = m.atoms[n.j].el;
      if (HALO.has(e)) pre.push({ en: HALO_PRE[e] });
      else if (e === 'O') {
        if (n.o === 2) dO = true;
        else if (H(n.j) === 1 && HN(n.j).length === 1) oh++;
        else bad = 'O가 두 탄소 사이에 있어요(에테르·에스터 모양)';
      } else if (e === 'N') {
        const os = HN(n.j).filter(x => m.atoms[x.j].el === 'O');
        if (m.atoms[n.j].q === 1 && os.length === 2) pre.push({ en: 'nitro' });
        else if (H(n.j) === 2 && HN(n.j).length === 1 && n.o === 1) pre.push({ en: 'amino' });
        else bad = '질소 작용기 모양이 22장 범위를 벗어나요';
      } else if (e !== 'C') bad = `${e}이(가) 들어 있어요`;
    }
    let type = null;
    if (dO && oh) { type = 'acid'; oh--; }
    else if (dO) type = HN(c).filter(n => isC(n.j)).length <= 1 ? 'al' : 'one';
    if (oh > 1) bad = '한 탄소에 OH가 두 개예요';
    if (oh === 1) { if (type) pre.push({ en: 'hydroxy' }); else type = hyb(m, A, c) === 'sp3' ? 'ol' : 'enol'; }
    if (type === 'enol') bad = '이중 결합 탄소에 OH가 붙은 엔올이에요';
    return { pre, type, bad };
  }
  const PRI = ['acid', 'oate', 'al', 'one', 'ol'];
  function groupPrefix(items, omit) {
    const g = new Map();
    for (const it of items) { const k = it.en; if (!g.has(k)) g.set(k, { en: it.en, ko: it.ko || PRE[it.en], locs: [] }); g.get(k).locs.push(it.loc); }
    const arr = [...g.values()].sort((x, y) => sortKeyOf(x.en) < sortKeyOf(y.en) ? -1 : sortKeyOf(x.en) > sortKeyOf(y.en) ? 1 : 0);
    if (arr.some(x => x.locs.length >= MULT.length)) return null;
    const en = arr.map(x => (omit ? '' : x.locs.sort((a, b) => a - b).join(',') + '-') + MULT[x.locs.length] + x.en).join(omit ? '' : '-');
    const ko = arr.map(x => (omit ? '' : x.locs.sort((a, b) => a - b).join(',') + '-') + K_MULT[x.locs.length] + x.ko).join(omit ? '' : '-');
    return { en, ko, alpha: arr.flatMap(x => x.locs.slice().sort((a, b) => a - b)) };
  }
  const joinName = (p, parent) => !p ? parent : (/^\d/.test(parent) ? p + '-' + parent : p + parent);

  // ── 사슬 이름 ──
  function chainName(S, opt) {
    opt = opt || {};
    const ignore = opt.ignore || new Set();
    const Cs = [...S];
    const info = new Map();
    for (const c of Cs) {
      const h = hetero(c, S, ignore); if (h.bad) return NO(h.bad);
      if (opt.oate === c) h.type = 'oate';
      info.set(c, h);
    }
    const types = Cs.map(c => info.get(c).type).filter(Boolean);
    let ptype = null; for (const t of PRI) if (types.includes(t)) { ptype = t; break; }
    if (ptype === 'acid' && types.includes('oate')) return NO('작용기가 너무 많아요');
    const totalP = types.filter(t => t === ptype).length;
    const nbrC = c => HN(c).filter(n => S.has(n.j)).map(n => n.j);
    const paths = [];
    for (const s of Cs) {
      const prev = new Map([[s, -1]]), q = [s];
      while (q.length) { const u = q.shift(); for (const v of nbrC(u)) if (!prev.has(v)) { prev.set(v, u); q.push(v); } }
      for (const t of Cs) { if (t < s) continue; const p = [t]; let u = t; while (u !== s) { u = prev.get(u); if (u === undefined) break; p.push(u); } if (u === s) paths.push(p); }
    }
    const ev = P => {
      const set = new Set(P);
      let pc = 0, mb = 0, ns = 0;
      P.forEach((c, k) => {
        const h = info.get(c);
        if (h.type === ptype && ptype) pc++;
        ns += h.pre.length + nbrC(c).filter(x => !set.has(x)).length + (h.type && h.type !== ptype ? 1 : 0);
        if (k < P.length - 1 && ord(c, P[k + 1]) > 1) mb++;
      });
      return [pc, mb, P.length, ns];
    };
    let best = null, cands = [];
    for (const P of paths) { const e = ev(P); const c = best ? cmpArr(e, best) : 1; if (c > 0) { best = e; cands = [P]; } else if (c === 0) cands.push(P); }
    if (!cands.length) return NO('탄소 사슬이 없어요');
    if (best[0] < totalP) return NO('주 작용기가 한 사슬에 다 들어가지 않아요');
    let bestN = null;
    for (const P0 of cands) for (const P of [P0, P0.slice().reverse()]) {
      const set = new Set(P), n = P.length;
      const items = [], ploc = [], dbl = [], tri = [];
      let bad = null;
      P.forEach((c, k) => {
        const h = info.get(c), loc = k + 1;
        if (h.type === ptype && ptype) ploc.push(loc);
        else if (h.type === 'al' || h.type === 'one') items.push({ en: 'oxo', loc });
        else if (h.type === 'ol') items.push({ en: 'hydroxy', loc });
        else if (h.type === 'acid' || h.type === 'oate') bad = '산 작용기가 사슬 끝이 아니에요';
        h.pre.forEach(p => items.push({ en: p.en, loc }));
        for (const x of nbrC(c)) if (!set.has(x)) { const al = alkyl(x, c); if (!al) { bad = '곁가지가 단순한 알킬기가 아니에요(이중 결합·작용기·복잡한 가지)'; } else items.push({ en: al.en, ko: al.ko, loc }); }
        if (k < n - 1) { const o = ord(c, P[k + 1]); if (o === 2) dbl.push(loc); if (o === 3) tri.push(loc); }
      });
      if (bad) return NO(bad);
      const pre = groupPrefix(items, false); if (!pre) return NO('같은 치환기가 너무 많아요');
      const desc = [ploc, [...dbl, ...tri].sort((a, b) => a - b), dbl, items.map(x => x.loc).sort((a, b) => a - b), pre.alpha];
      const cand = { P, desc, items, ploc, dbl, tri, n };
      if (!bestN || desc.reduce((r, d, i) => r || cmpArr(d, bestN.desc[i]), 0) < 0) bestN = cand;
    }
    const { P, items, ploc, dbl, tri, n } = bestN;
    if (ptype && (dbl.length || tri.length)) return NO('다중 결합과 작용기가 함께 있는 이름은 22장 범위 밖이에요');
    if (dbl.length && tri.length) return NO('이중·삼중 결합이 함께 있는 이름은 22장 범위 밖이에요');
    if (tri.length > 1) return NO('삼중 결합이 여러 개인 이름은 22장 범위 밖이에요');
    if (n >= STEM.length) return NO('사슬이 너무 길어요');
    let omit = n === 1 || (n === 2 && ['acid', 'al', 'oate'].includes(ptype)) || (n === 2 && !ptype && items.length === 1);
    const pre = groupPrefix(items, omit);
    let en, ko;
    const k = ploc.length;
    if (!ptype) {
      if (!dbl.length && !tri.length) { en = STEM[n] + 'ane'; ko = K_ANE[n]; }
      else if (dbl.length) {
        if (n < 2) return NO('');
        const loc = n <= 3 && dbl.length === 1 ? '' : dbl.join(',') + '-';
        if (dbl.length === 1) { en = loc + STEM[n] + 'ene'; ko = loc + K_ENE[n]; }
        else { if (!K_A[n] || dbl.length >= MULT.length) return NO('이중 결합이 너무 많아요'); en = loc + STEM[n] + 'a' + MULT[dbl.length] + 'ene'; ko = loc + K_A[n] + K_MULT[dbl.length] + '엔'; }
      } else { const loc = n <= 3 ? '' : tri[0] + '-'; en = loc + STEM[n] + 'yne'; ko = loc + K_YNE[n]; }
    } else if (ptype === 'ol') {
      const loc = (n <= 2 && k === 1) ? '' : ploc.join(',') + '-';
      if (k === 1) { en = loc + STEM[n] + 'anol'; ko = loc + K_STEM[n] + '올'; } else { en = loc + STEM[n] + 'ane' + MULT[k] + 'ol'; ko = loc + K_ANE[n] + K_MULT[k] + '올'; }
    } else if (ptype === 'al') {
      if (k === 1) { en = STEM[n] + 'anal'; ko = K_STEM[n] + '알'; } else { en = STEM[n] + 'anedial'; ko = K_ANE[n] + '다이알'; }
    } else if (ptype === 'one') {
      const loc = (n <= 4 && k === 1) ? '' : ploc.join(',') + '-';
      if (k === 1) { en = loc + STEM[n] + 'anone'; ko = loc + K_STEM[n] + '온'; } else { en = loc + STEM[n] + 'ane' + MULT[k] + 'one'; ko = loc + K_ANE[n] + K_MULT[k] + '온'; }
    } else if (ptype === 'acid') {
      if (k > 1) return NO('다이카복실산은 22장 범위 밖이에요');
      en = STEM[n] + 'anoic acid'; ko = K_STEM[n] + '산';
    } else if (ptype === 'oate') { en = STEM[n] + 'anoate'; ko = K_STEM[n] + '산'; }
    let out = { ok: true, en: joinName(pre.en, en), ko: joinName(pre.ko, ko), chain: P };
    // 시스·트랜스
    const st = [];
    for (const d of dbl) {
      const i = d - 1; if (i < 1 || i + 2 >= n) {
        const s = stereoAt(P[i], P[i + 1]); if (s && s.possible) return NO('시스·트랜스를 사슬로 정할 수 없어 E/Z 규칙이 필요해요(범위 밖)');
        continue;
      }
      const s = stereoAt(P[i], P[i + 1]); if (!s || !s.possible) continue;
      const dh = dihedral(m.atoms[P[i - 1]].p, m.atoms[P[i]].p, m.atoms[P[i + 1]].p, m.atoms[P[i + 2]].p);
      st.push(Math.abs(dh) < 90 ? 'cis' : 'trans');
    }
    if (st.length > 1) return NO('시스·트랜스 자리가 여러 개라 E/Z 규칙이 필요해요(범위 밖)');
    if (st.length === 1) { out.en = st[0] + '-' + out.en; out.ko = (st[0] === 'cis' ? '시스-' : '트랜스-') + out.ko; out.stereo = st[0]; }
    return out;
  }
  const DS = doubleStereo(m, A, W);
  const stereoAt = (a, b) => DS.find(s => (s.a === a && s.b === b) || (s.a === b && s.b === a));

  // ── 고리(사이클로) 이름 ──
  function ringName(r) {
    const n = r.length, S = new Set(r);
    if (n >= STEM.length) return NO('고리가 너무 커요');
    const dblIdx = [];
    for (let t = 0; t < n; t++) { const o = ord(r[t], r[(t + 1) % n]); if (o === 3) return NO('고리에 삼중 결합이 있어요'); if (o === 2) dblIdx.push(t); }
    if (dblIdx.length > 1) return NO('이중 결합이 여러 개인 고리는 22장 범위 밖이에요');
    const info = new Map();
    for (const c of r) { const h = hetero(c, S); if (h.bad) return NO(h.bad); if (h.type === 'acid' || h.type === 'al') return NO('고리에 붙은 이 작용기는 22장 범위 밖이에요'); info.set(c, h); }
    const types = r.map(c => info.get(c).type).filter(Boolean);
    const ptype = types.includes('one') ? 'one' : types.includes('ol') ? 'ol' : null;
    if (ptype && dblIdx.length) return NO('고리에 이중 결합과 작용기가 함께 있어요(범위 밖)');
    if (types.filter(t => t === ptype).length > 1) return NO('고리에 같은 작용기가 여러 개예요(범위 밖)');
    let bestN = null;
    for (let s = 0; s < n; s++) for (const dir of [1, -1]) {
      const P = [...Array(n).keys()].map(t => r[((s + dir * t) % n + n) % n]);
      if (dblIdx.length && ord(P[0], P[1]) !== 2) continue;
      const items = [], ploc = []; let bad = null;
      P.forEach((c, k) => {
        const h = info.get(c), loc = k + 1;
        if (h.type === ptype && ptype) ploc.push(loc);
        else if (h.type === 'ol') items.push({ en: 'hydroxy', loc }); else if (h.type === 'one') items.push({ en: 'oxo', loc });
        h.pre.forEach(p => items.push({ en: p.en, loc }));
        for (const x of HN(c)) if (!S.has(x.j) && isC(x.j)) { const al = alkyl(x.j, c); if (!al) bad = '고리에 붙은 곁가지가 단순한 알킬기가 아니에요'; else items.push({ en: al.en, ko: al.ko, loc }); }
      });
      if (bad) return NO(bad);
      const pre = groupPrefix(items, false); if (!pre) return NO('같은 치환기가 너무 많아요');
      const desc = [ploc, items.map(x => x.loc).sort((a, b) => a - b), pre.alpha];
      if (!bestN || desc.reduce((rr, d, i) => rr || cmpArr(d, bestN.desc[i]), 0) < 0) bestN = { P, desc, items };
    }
    if (!bestN) return NO('번호를 정할 수 없어요');
    const omit = !dblIdx.length && bestN.items.length === 1 && !ptype;
    const pre = groupPrefix(bestN.items, omit);
    let en, ko;
    if (dblIdx.length) { en = 'cyclo' + STEM[n] + 'ene'; ko = '사이클로' + K_ENE[n]; }
    else if (ptype === 'ol') { en = 'cyclo' + STEM[n] + 'anol'; ko = '사이클로' + K_STEM[n] + '올'; }
    else if (ptype === 'one') { en = 'cyclo' + STEM[n] + 'anone'; ko = '사이클로' + K_STEM[n] + '온'; }
    else { en = 'cyclo' + STEM[n] + 'ane'; ko = '사이클로' + K_ANE[n]; }
    return { ok: true, en: joinName(pre.en, en), ko: joinName(pre.ko, ko), chain: bestN.P };
  }

  // ── 벤젠 치환체 ──
  function benzeneName(r) {
    const S = new Set(r), subs = r.map(() => []);
    let acidAt = -1, ohAt = -1, nAcid = 0, nOH = 0;
    for (let t = 0; t < 6; t++) {
      const c = r[t];
      for (const x of HN(c)) {
        if (S.has(x.j)) continue;
        const e = m.atoms[x.j].el;
        if (HALO.has(e)) subs[t].push({ en: HALO_PRE[e] });
        else if (e === 'O' && H(x.j) === 1 && HN(x.j).length === 1) { subs[t].push({ en: 'hydroxy' }); nOH++; ohAt = t; }
        else if (e === 'N') {
          const os = HN(x.j).filter(y => m.atoms[y.j].el === 'O');
          if (m.atoms[x.j].q === 1 && os.length === 2) subs[t].push({ en: 'nitro' });
          else if (H(x.j) === 2 && HN(x.j).length === 1) subs[t].push({ en: 'amino' });
          else return NO('질소 작용기 모양이 범위를 벗어나요');
        } else if (e === 'C') {
          const hn = HN(x.j), dO = hn.find(y => y.o === 2 && m.atoms[y.j].el === 'O'), oh = hn.find(y => y.o === 1 && m.atoms[y.j].el === 'O' && H(y.j) === 1);
          if (dO && oh && hn.length === 3) { subs[t].push({ en: 'carboxy' }); nAcid++; acidAt = t; }
          else { const al = alkyl(x.j, c); if (!al) return NO('벤젠에 붙은 곁가지가 단순한 알킬기가 아니에요'); subs[t].push({ en: al.en, ko: al.ko }); }
        } else return NO(`${e}이(가) 붙어 있어요`);
      }
    }
    if (nAcid > 1) return NO('카복시기가 여러 개예요(범위 밖)');
    let parent = 'benzene', fixed = -1;
    if (nAcid === 1) { parent = 'benzoic acid'; fixed = acidAt; } else if (nOH === 1) { parent = 'phenol'; fixed = ohAt; }
    let bestN = null;
    for (let s = 0; s < 6; s++) for (const dir of [1, -1]) {
      if (fixed >= 0 && s !== fixed) continue;
      const P = [...Array(6).keys()].map(t => ((s + dir * t) % 6 + 6) % 6);
      const items = [];
      P.forEach((t, k) => subs[t].forEach(x => {
        if ((parent === 'benzoic acid' && x.en === 'carboxy') || (parent === 'phenol' && x.en === 'hydroxy' && k === 0)) return;
        items.push({ en: x.en, ko: x.ko, loc: k + 1 });
      }));
      const pre = groupPrefix(items, false); if (!pre) return NO('같은 치환기가 너무 많아요');
      const desc = [items.map(x => x.loc).sort((a, b) => a - b), pre.alpha];
      if (!bestN || desc.reduce((rr, d, i) => rr || cmpArr(d, bestN.desc[i]), 0) < 0) bestN = { desc, items, P: P.map(t => r[t]) };
    }
    const items = bestN.items;
    const omit = parent === 'benzene' && items.length === 1;
    const pre = groupPrefix(items, omit);
    const pen = parent, pko = parent === 'benzene' ? '벤젠' : parent === 'phenol' ? '페놀' : '벤조산';
    const out = { ok: true, en: pre.en ? pre.en + pen : pen, ko: pre.ko ? pre.ko + pko : pko, chain: bestN.P };
    if (parent === 'benzene' && items.length === 2) {
      const d = Math.abs(items[0].loc - items[1].loc), p = d === 1 ? 'o' : d === 2 ? 'm' : 'p';
      const g = groupPrefix(items, true);
      out.alt = { ko: `${p}-${g.ko}벤젠`, en: `${p}-${g.en}benzene` };
      out.omp = p;
    }
    return out;
  }

  // ── 전체 ──
  if (!heavy.length) return NO('무거운 원자가 없어요');
  if (components(m, A).n > 1) return NO('분자가 두 개 이상이에요');
  for (const i of heavy) if (!['C', 'O', 'N', 'F', 'Cl', 'Br', 'I'].includes(m.atoms[i].el)) return NO(`${m.atoms[i].el}이(가) 들어간 이름은 22장 범위 밖이에요`);
  const Cs = heavy.filter(isC);
  if (!Cs.length) return NO('탄소가 없는 분자예요');
  for (const i of heavy) {
    const a = m.atoms[i]; if (!a.q) continue;
    const nitroN = a.el === 'N' && a.q === 1 && HN(i).filter(n => m.atoms[n.j].el === 'O').length === 2;
    const nitroO = a.el === 'O' && a.q === -1 && HN(i).length === 1 && m.atoms[HN(i)[0].j].q === 1;
    if (!nitroN && !nitroO) return NO('이온(전하가 있는 원자)의 이름은 범위 밖이에요');
  }
  for (const i of heavy) if (freeValence(m, A, i) !== 0) return NO('원자가가 맞지 않는 원자가 있어요');
  const rs = rings(m, A);
  const arom = heavy.filter(i => A[i].some(n => n.o === 1.5));
  if (arom.length) {
    const pah = pahName(m); if (pah) return pah;
    if (arom.length !== 6 || rs.length !== 1) return NO('이 방향족 화합물의 이름은 범위 밖이에요');
    if (!rs[0].every(isC)) return NO('고리에 C가 아닌 원자가 있어요');
    return benzeneName(rs[0]);
  }
  // 에스터
  const esters = [];
  for (const c of Cs) {
    const hn = HN(c), dO = hn.find(n => n.o === 2 && m.atoms[n.j].el === 'O');
    if (!dO) continue;
    const so = hn.find(n => n.o === 1 && m.atoms[n.j].el === 'O' && HN(n.j).length === 2);
    if (so) esters.push({ c, o: so.j, r: HN(so.j).find(n => n.j !== c).j });
  }
  if (esters.length > 1) return NO('에스터가 여러 개예요(범위 밖)');
  if (esters.length === 1) {
    if (rs.length) return NO('고리가 있는 에스터는 범위 밖이에요');
    const { c, o, r } = esters[0];
    const al = alkyl(r, o); if (!al) return NO('에스터의 알코올 쪽이 단순한 알킬기가 아니에요');
    const side = sideOf(m, A, r, o); const S = new Set(Cs.filter(x => !side.has(x)));
    const acid = chainName(S, { oate: c, ignore: new Set([o]) });
    if (!acid.ok) return acid;
    return { ok: true, ko: acid.ko + ' ' + al.ko, en: al.en + ' ' + acid.en };
  }
  // 에테르 R–O–R′
  const ethers = heavy.filter(i => m.atoms[i].el === 'O' && HN(i).length === 2);
  if (ethers.length) {
    if (ethers.length > 1 || rs.length) return NO('이 에테르의 이름은 범위 밖이에요');
    const o = ethers[0], [x, y] = HN(o).map(n => n.j);
    const ax = alkyl(x, o), ay = alkyl(y, o);
    if (!ax || !ay) return NO('에테르 양쪽이 단순한 알킬기가 아니에요(범위 밖)');
    if (ax.en === ay.en) return { ok: true, en: 'di' + ax.en + ' ether', ko: '다이' + ax.ko + ' 에테르' };
    const [p, q] = [ax, ay].sort((u, v) => sortKeyOf(u.en) < sortKeyOf(v.en) ? -1 : 1);
    return { ok: true, en: `${p.en} ${q.en} ether`, ko: `${p.ko} ${q.ko} 에테르` };
  }
  // 이차·삼차 아민
  const amN = heavy.filter(i => m.atoms[i].el === 'N' && !m.atoms[i].q && HN(i).length >= 2);
  if (amN.length) {
    if (amN.length > 1 || rs.length) return NO('이 아민의 이름은 범위 밖이에요');
    const nn = amN[0], parts = HN(nn).map(n => alkyl(n.j, nn));
    if (parts.some(p => !p)) return NO('아민에 붙은 기가 단순한 알킬기가 아니에요');
    const g = new Map(); parts.forEach(p => g.set(p.en, { ...p, c: (g.get(p.en) ? g.get(p.en).c : 0) + 1 }));
    const arr = [...g.values()].sort((u, v) => sortKeyOf(u.en) < sortKeyOf(v.en) ? -1 : 1);
    return { ok: true, en: arr.map(p => MULT[p.c] + p.en).join('') + 'amine', ko: arr.map(p => K_MULT[p.c] + p.ko).join('') + '아민', amine: parts.length };
  }
  if (rs.length) {
    if (rs.length > 1) return NO('고리가 두 개 이상인 이름은 범위 밖이에요');
    if (!rs[0].every(isC)) return NO('고리에 C가 아닌 원자가 있어요');
    return ringName(rs[0]);
  }
  const res = chainName(new Set(Cs));
  if (res.ok) {
    const prim = heavy.filter(i => m.atoms[i].el === 'N' && !m.atoms[i].q && H(i) === 2 && HN(i).length === 1);
    if (prim.length === 1 && Cs.length) { const al = alkyl(HN(prim[0])[0].j, prim[0]); if (al) res.alt = { ko: al.ko + '아민', en: al.en + 'amine' }; }
  }
  return res;
}
function nameOf(m) {
  let r;
  try { r = namer(m); } catch (e) { r = NO('이름을 만들다 문제가 생겼어요'); }
  if (r.ok) { const c = COMMON[r.ko]; if (c && !r.alt) r.alt = { ko: c[0], en: c[1] }; else if (c) r.common = { ko: c[0], en: c[1] }; }
  return r;
}

/* ---------- 파일 ---------- */
function perceive(m) {
  const N = m.atoms.length;
  m.bonds = []; m.atoms.forEach(a => { a.q = 0; });
  for (let i = 0; i < N; i++) for (let j = i + 1; j < N; j++) {
    const a = m.atoms[i], b = m.atoms[j];
    if (a.el === 'H' && b.el === 'H') continue;
    const d = dist(a.p, b.p), r = (EL[a.el] ? EL[a.el].rc : 0.8) + (EL[b.el] ? EL[b.el].rc : 0.8);
    if (d > 0.4 && d < r * 1.18) addBond(m, i, j, 1);
  }
  let A = adj(m);
  // H가 두 개 이상 붙은 H 정리
  // 나이트로
  m.atoms.forEach((a, i) => {
    if (a.el !== 'N') return;
    const os = A[i].filter(n => m.atoms[n.j].el === 'O' && A[n.j].length === 1);
    if (os.length === 2 && A[i].length === 3) { a.q = 1; m.atoms[os[1].j].q = -1; m.bonds[os[0].k].o = 2; }
  });
  A = adj(m);
  // 방향족 6원 고리 (평면, 결합 1.33–1.45 Å, 원자마다 이웃 3개)
  rings(m, A).forEach(r => {
    if (r.length !== 6 || !r.every(i => m.atoms[i].el === 'C' && A[i].length === 3)) return;
    const ok = r.every((x, t) => { const d = dist(m.atoms[x].p, m.atoms[r[(t + 1) % 6]].p); return d > 1.33 && d < 1.45; });
    if (ok) r.forEach((x, t) => { m.bonds[bondIndex(m, x, r[(t + 1) % 6])].o = 1.5; });
  });
  A = adj(m);
  const free = i => freeValence(m, adj(m), i);
  const cand = m.bonds.map((b, k) => k).filter(k => m.bonds[k].o === 1 && !isH(m, m.bonds[k].a) && !isH(m, m.bonds[k].b))
    .sort((x, y) => dist(m.atoms[m.bonds[x].a].p, m.atoms[m.bonds[x].b].p) - dist(m.atoms[m.bonds[y].a].p, m.atoms[m.bonds[y].b].p));
  for (let pass = 0; pass < 2; pass++) for (const k of cand) {
    const b = m.bonds[k];
    while (b.o < 3 && free(b.a) > 0 && free(b.b) > 0) b.o++;
  }
  return m;
}
function toXYZ(m, title) {
  return `${m.atoms.length}\n${(title || 'molecule').replace(/\n/g, ' ')}\n` + m.atoms.map(a => `${a.el.padEnd(2)} ${a.p.map(v => v.toFixed(5).padStart(11)).join(' ')}`).join('\n') + '\n';
}
function fromXYZ(text) {
  const L = text.split(/\r?\n/);
  const n = parseInt(L[0], 10); if (!(n > 0)) throw new Error('XYZ 파일의 첫 줄에 원자 수가 없어요');
  const m = newMol();
  for (let i = 0; i < n; i++) {
    const t = (L[2 + i] || '').trim().split(/\s+/); if (t.length < 4) throw new Error(`${i + 3}번째 줄을 읽을 수 없어요`);
    const el = normEl(t[0]); addAtom(m, el, [+t[1], +t[2], +t[3]]);
  }
  return perceive(m);
}
function normEl(s) {
  s = String(s).replace(/[^A-Za-z]/g, ''); if (!s) throw new Error('원소 기호가 없어요');
  const e = s[0].toUpperCase() + (s[1] ? s[1].toLowerCase() : '');
  if (EL[e]) return e; if (EL[e[0]]) return e[0];
  throw new Error(`${e}은(는) 지원하지 않는 원소예요`);
}
function kekule(m) {
  const k = clone(m), A = adj(k);
  const ar = k.bonds.map((b, i) => i).filter(i => k.bonds[i].o === 1.5);
  if (!ar.length) return k;
  ar.forEach(i => { k.bonds[i].o = 1; });
  const need = new Set(); const A2 = adj(k);
  k.atoms.forEach((a, i) => { if (A[i].some(n => n.o === 1.5) && freeValence(k, A2, i) > 0) need.add(i); });
  const mate = new Map();
  const nbrs = i => A[i].filter(n => n.o === 1.5 && need.has(n.j)).map(n => n.j);
  const tryAug = (u, seen) => { for (const v of nbrs(u)) { if (seen.has(v)) continue; seen.add(v); if (!mate.has(v) || tryAug(mate.get(v), seen)) { mate.set(v, u); mate.set(u, v); return true; } } return false; };
  for (const u of need) if (!mate.has(u)) tryAug(u, new Set([u]));
  for (const [u, v] of mate) if (u < v) k.bonds[bondIndex(k, u, v)].o = 2;
  return k;
}
function toMOL(m, title) {
  const k = kekule(m), f = (v, w) => String(v).padStart(w);
  const L = [(title || 'molecule').replace(/\n/g, ' '), '  MolLab 3D', '', f(k.atoms.length, 3) + f(k.bonds.length, 3) + '  0  0  0  0  0  0  0  0999 V2000'];
  k.atoms.forEach(a => L.push(a.p.map(v => f(v.toFixed(4), 10)).join('') + ' ' + a.el.padEnd(3) + ' 0  0  0  0  0  0  0  0  0  0  0  0'));
  k.bonds.forEach(b => L.push(f(b.a + 1, 3) + f(b.b + 1, 3) + f(b.o, 3) + '  0  0  0  0'));
  const ch = k.atoms.map((a, i) => [i, a.q]).filter(x => x[1]);
  for (let s = 0; s < ch.length; s += 8) { const part = ch.slice(s, s + 8); L.push('M  CHG' + f(part.length, 3) + part.map(([i, q]) => f(i + 1, 4) + f(q, 4)).join('')); }
  L.push('M  END');
  return L.join('\n') + '\n';
}
function fromMOL(text) {
  const L = text.split(/\r?\n/);
  const c = L[3] || ''; const na = parseInt(c.slice(0, 3), 10), nb = parseInt(c.slice(3, 6), 10);
  if (!(na > 0) || /V3000/.test(c)) throw new Error('MOL(V2000) 형식이 아니에요');
  const m = newMol();
  for (let i = 0; i < na; i++) { const s = L[4 + i]; addAtom(m, normEl(s.slice(31, 34).trim()), [+s.slice(0, 10), +s.slice(10, 20), +s.slice(20, 30)]); }
  for (let i = 0; i < nb; i++) { const s = L[4 + na + i]; const t = +s.slice(6, 9); addBond(m, +s.slice(0, 3) - 1, +s.slice(3, 6) - 1, t === 4 ? 1.5 : t >= 1 && t <= 3 ? t : 1); }
  for (const s of L.slice(4 + na + nb)) {
    if (s.startsWith('M  CHG')) { const n = +s.slice(6, 9); for (let t = 0; t < n; t++) m.atoms[+s.slice(10 + 8 * t, 13 + 8 * t) - 1].q = +s.slice(14 + 8 * t, 17 + 8 * t); }
    if (s.startsWith('M  END')) break;
  }
  aromatize(m);
  const noH = !m.atoms.some(a => a.el === 'H');
  if (noH) { const n0 = m.atoms.length; for (let i = 0; i < n0; i++) fillH(m, i); clean(m); }
  if (m.atoms.every(a => Math.abs(a.p[2]) < 1e-4) && m.atoms.length > 3) { m.atoms.forEach((a, i) => { a.p[2] = 0.01 * Math.sin(i * 7.3); }); clean(m); }
  return m;
}
// 케쿨레 구조(1·2 번갈아)인 6원 탄소 고리 → 방향족(1.5)
function aromatize(m) {
  const A = adj(m), rs = rings(m, A).filter(r => r.length === 6 && r.every(i => m.atoms[i].el === 'C')), inR = new Set(rs.flat());
  const mark = rs.filter(r => r.every(i => A[i].some(n => (n.o === 2 || n.o === 1.5) && inR.has(n.j))));
  mark.forEach(r => r.forEach((x, t) => { m.bonds[bondIndex(m, x, r[(t + 1) % 6])].o = 1.5; }));
  return m;
}
function electrons(m) { return m.atoms.reduce((s, a) => s + (EL[a.el] ? EL[a.el].z : 0), 0) - m.atoms.reduce((s, a) => s + (a.q || 0), 0); }
function toGJF(m, o) {
  o = o || {};
  const q = o.charge != null ? o.charge : m.atoms.reduce((s, a) => s + (a.q || 0), 0);
  const mult = o.mult || (electrons(m) % 2 ? 2 : 1);
  const head = [];
  if (o.chk) head.push(`%chk=${o.chk}`);
  if (o.mem) head.push(`%mem=${o.mem}`);
  if (o.nproc) head.push(`%nprocshared=${o.nproc}`);
  const route = (o.route || '# opt freq b3lyp/6-31g(d)').trim();
  return [...head, route.startsWith('#') ? route : '# ' + route, '', (o.title || 'molecule').replace(/\n/g, ' ') || 'molecule', '', `${q} ${mult}`,
    ...m.atoms.map(a => ` ${a.el.padEnd(2)} ${a.p.map(v => v.toFixed(6).padStart(13)).join(' ')}`), '', ''].join('\n');
}
function fromGJF(text) {
  const L = text.split(/\r?\n/);
  let i = L.findIndex(s => /^\s*#/.test(s)); if (i < 0) throw new Error('# 로 시작하는 계산 줄(route)이 없어요');
  while (i < L.length && L[i].trim()) i++;          // route 끝
  i++; while (i < L.length && L[i].trim()) i++;      // 제목
  i++;
  const cm = (L[i] || '').trim().split(/[\s,]+/).map(Number); i++;
  const m = newMol();
  while (i < L.length && L[i].trim()) {
    const t = L[i].trim().split(/[\s,]+/);
    const nums = t.slice(1).map(Number).filter(x => !isNaN(x));
    if (nums.length < 3) throw new Error('Z-행렬 형식은 아직 읽을 수 없어요. 직교 좌표로 저장해 주세요');
    addAtom(m, normEl(t[0].split(/[-(]/)[0]), nums.slice(-3)); i++;
  }
  if (!m.atoms.length) throw new Error('원자 좌표가 없어요');
  perceive(m);
  const qTot = cm[0] || 0, qNow = m.atoms.reduce((s, a) => s + (a.q || 0), 0);
  void qTot; void qNow;
  return m;
}

return {
  EL, HALO, IDEAL, add, sub, mul, dot, cross, len, norm, dist, angle, dihedral, rotAxis,
  newMol, clone, adj, hyb, valence, usedValence, freeValence, bondLen, slotDirs, fillH, removeAtoms, components, rings,
  parseSmiles, fromSmiles, embed, clean, setCisTrans,
  replaceH, changeElement, setBondOrder, deleteAtom, deleteBond, makeFrag, attach, merge,
  canRotate, rotateBond, setTorsion, bondTorsion, flipDouble, flipRingAtom, toggleChair,
  formula, wl, canonKey, doubleStereo, functionalGroups, analyze, atomInfo, ringShape, nameOf,
  toXYZ, fromXYZ, toMOL, fromMOL, toGJF, fromGJF, kekule, perceive, aromatize, electrons, subN, bondIndex,
};
})();
if (typeof module !== 'undefined') module.exports = MOL;
