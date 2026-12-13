/* smiles.js — SMILES 읽기 */
import { EL } from './elements.js';
import { engineError } from './errors.js';
import { newMol, addAtom, addBond, adj, freeValence } from './mol.js';

export const ORG = ['Cl', 'Br', 'B', 'C', 'N', 'O', 'P', 'S', 'F', 'I'];
export const AROM = 'cnosp';
export function parseBracket(t) {
  const mm = t.match(/^(\d*)([A-Z][a-z]?|c|n|o|s|p)(@{0,2})(H\d*)?(\+\d*|-\d*|\++|-+)?(?::\d+)?$/);
  if (!mm) throw engineError(`[${t}]를 읽을 수 없어요`, 'smiBracket', { t });
  const ar = /^[a-z]/.test(mm[2]), el = ar ? mm[2].toUpperCase() : mm[2];
  if (!EL[el]) throw engineError(`${el}은(는) 지원하지 않는 원소예요`, 'unsupportedEl', { el });
  let h = 0; if (mm[4]) h = mm[4].length > 1 ? +mm[4].slice(1) : 1;
  let q = 0; const c = mm[5];
  if (c) { const sg = c[0] === '+' ? 1 : -1; q = /\d/.test(c) ? sg * +c.slice(1) : sg * c.length; }
  return { el, ar, q, h, chi: mm[3] === '@' ? 1 : mm[3] === '@@' ? -1 : 0 };
}
export function parseSmiles(str) {
  const s = String(str || '').trim();
  if (!s) throw engineError('SMILES가 비어 있어요', 'smiEmpty');
  const at = [], bd = [], dirb = [], stack = [], ringsOpen = {};
  let prev = null, bond = null, i = 0;
  const ord = [];   // 원자마다 SMILES에 적힌 이웃 순서 (@·@@ 배열에 쓴다). 'H'는 괄호 안의 수소, 열린 고리 번호는 { ring }
  const mk = (a, b, sym) => {
    let o;
    if (sym === '=') o = 2; else if (sym === '#') o = 3; else if (sym === ':') o = 1.5;
    else if (sym === '-' || sym === '/' || sym === '\\') o = 1;
    else o = at[a].ar && at[b].ar ? 1.5 : 1;
    if (bd.some(x => (x.a === a && x.b === b) || (x.a === b && x.b === a))) throw engineError('같은 두 원자 사이에 결합이 두 번 있어요', 'smiDupBond');
    bd.push({ a, b, o });
    if (sym === '/' || sym === '\\') dirb.push({ from: a, to: b, c: sym });
  };
  while (i < s.length) {
    const ch = s[i];
    if (ch === '(') { if (prev === null) throw engineError('괄호 앞에 원자가 없어요', 'smiParenStart'); stack.push(prev); i++; continue; }
    if (ch === ')') { if (!stack.length) throw engineError('괄호가 맞지 않아요', 'smiParenMismatch'); prev = stack.pop(); i++; continue; }
    if ('-=#:/\\'.includes(ch)) { bond = ch; i++; continue; }
    if (ch === '.') { prev = null; bond = null; i++; continue; }
    if (/[0-9%]/.test(ch)) {
      let num; if (ch === '%') { num = s.substr(i + 1, 2); i += 3; } else { num = ch; i++; }
      if (prev === null) throw engineError('고리 번호 앞에 원자가 없어요', 'smiRingStart');
      if (ringsOpen[num]) {
        const r = ringsOpen[num]; mk(r.a, prev, bond || r.bond); delete ringsOpen[num];
        ord[prev].push(r.a); ord[r.a][ord[r.a].indexOf(r.slot)] = prev;
      } else { const slot = { num }; ringsOpen[num] = { a: prev, bond, slot }; ord[prev].push(slot); }
      bond = null; continue;
    }
    let a;
    if (ch === '[') { const j = s.indexOf(']', i); if (j < 0) throw engineError('[ ]가 닫히지 않았어요', 'smiBracketOpen'); a = parseBracket(s.slice(i + 1, j)); i = j + 1; }
    else {
      const sym = ORG.find(t => s.startsWith(t, i));
      if (sym) { a = { el: sym, ar: false, q: 0, h: null }; i += sym.length; }
      else if (AROM.includes(ch)) { a = { el: ch.toUpperCase(), ar: true, q: 0, h: null }; i++; }
      else throw engineError(`SMILES에서 읽을 수 없는 글자: ${ch}`, 'smiChar', { ch });
    }
    if (!EL[a.el]) throw engineError(`${a.el}은(는) 지원하지 않는 원소예요`, 'unsupportedEl', { el: a.el });
    at.push(a); const k = at.length - 1;
    ord[k] = prev !== null ? [prev] : [];
    if (a.h) ord[k].push('H');
    if (prev !== null) { mk(prev, k, bond); ord[prev].push(k); }
    bond = null; prev = k;
  }
  if (Object.keys(ringsOpen).length) throw engineError('고리 번호가 닫히지 않았어요', 'smiRingOpen');
  if (stack.length) throw engineError('괄호가 닫히지 않았어요', 'smiParenOpen');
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
  // 사면체 배열(@·@@): [{ c, nb(이웃 세 개), s(chiral.parity의 부호) }]
  const chiral = [];
  const A2 = adj(m);
  at.forEach((a, c) => {
    if (!a.chi || A2[c].length !== 4) return;
    const hs = A2[c].filter(n => m.atoms[n.j].el === 'H' && !ord[c].includes(n.j)).map(n => n.j);
    const nb = ord[c].map(x => (x === 'H' ? hs.shift() : x));
    if (nb.length === 4) chiral.push({ c, nb: nb.slice(0, 3), s: a.chi });
  });
  return { m, stereo, chiral };
}
