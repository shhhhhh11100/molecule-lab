/* name.js — 이름 짓기 (줌달 22장 규칙: 가장 긴 사슬, 낮은 번호, 알파벳 순) */
import { dihedral } from './vec.js';
import { HALO } from './elements.js';
import { bondIndex, adj, isH, hCount, heavyNbrs, hyb, freeValence, components } from './mol.js';
import { rings } from './rings.js';
import { sideOf } from './geom.js';
import { parseSmiles } from './smiles.js';
import { wl, doubleStereo, canonKey } from './canon.js';

export const STEM = ['', 'meth', 'eth', 'prop', 'but', 'pent', 'hex', 'hept', 'oct', 'non', 'dec', 'undec', 'dodec'];
export const K_ANE = ['', '메테인', '에테인', '프로페인', '뷰테인', '펜테인', '헥세인', '헵테인', '옥테인', '노네인', '데케인', '운데케인', '도데케인'];
export const K_STEM = ['', '메탄', '에탄', '프로판', '뷰탄', '펜탄', '헥산', '헵탄', '옥탄', '노난', '데칸', '운데칸', '도데칸'];
export const K_ENE = ['', '', '에텐', '프로펜', '뷰텐', '펜텐', '헥센', '헵텐', '옥텐', '노넨', '데센', '운데센', '도데센'];
export const K_YNE = ['', '', '에타인', '프로파인', '뷰타인', '펜타인', '헥사인', '헵타인', '옥타인', '노나인', '데카인', '운데카인', '도데카인'];
export const K_A = ['', '', '', '프로파', '뷰타', '펜타', '헥사', '헵타', '옥타', '노나', '데카', '운데카', '도데카'];
export const K_ALKYL = ['', '메틸', '에틸', '프로필', '뷰틸', '펜틸', '헥실', '헵틸', '옥틸', '노닐', '데실', '운데실', '도데실'];
export const MULT = ['', '', 'di', 'tri', 'tetra', 'penta', 'hexa'];
export const K_MULT = ['', '', '다이', '트라이', '테트라', '펜타', '헥사'];
export const PRE = {
  fluoro: '플루오로', chloro: '클로로', bromo: '브로모', iodo: '아이오도', nitro: '나이트로', amino: '아미노', hydroxy: '하이드록시', oxo: '옥소',
};
export const HALO_PRE = { F: 'fluoro', Cl: 'chloro', Br: 'bromo', I: 'iodo' };
export const COMMON = {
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
export const PAH = [
  ['c1ccc2ccccc2c1', '나프탈렌', 'naphthalene'],
  ['c1ccc2cc3ccccc3cc2c1', '안트라센', 'anthracene'],
  ['c1ccc2c(c1)ccc1ccccc12', '페난트렌', 'phenanthrene'],
  ['c1ccc2c(c1)cc1ccc3cccc4ccc2c1c34', '3,4-벤즈피렌 (벤조[a]피렌)', 'benzo[a]pyrene'],
];
let PAHKEY = null;
export function pahName(m) {
  if (!PAHKEY) PAHKEY = PAH.map(([s, ko, en]) => [canonKey(parseSmiles(s).m), ko, en]);
  const k = canonKey(m), hit = PAHKEY.find(x => x[0] === k);
  return hit ? { ok: true, ko: hit[1], en: hit[2] } : null;
}
// why: 한국어 이유. code·params: 화면이 언어에 맞는 문장을 고르는 열쇠 (i18n 표의 'eng.' + code)
// why 자리에 BAD(...) 묶음을 넘겨도 된다
export const NO = (why, code, params) => (why && typeof why === 'object' ? { ok: false, ...why } : { ok: false, why, code, params });
const BAD = (why, code, params) => ({ why, code, params });
export function cmpArr(a, b) { for (let i = 0; i < Math.max(a.length, b.length); i++) { const x = a[i] === undefined ? -1 : a[i], y = b[i] === undefined ? -1 : b[i]; if (x !== y) return x - y; } return 0; }
export const sortKeyOf = en => en.replace(/^(sec|tert)-/, '');

export function namer(m) {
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
        else bad = BAD('O가 두 탄소 사이에 있어요(에테르·에스터 모양)', 'nmOBetween');
      } else if (e === 'N') {
        const os = HN(n.j).filter(x => m.atoms[x.j].el === 'O');
        if (m.atoms[n.j].q === 1 && os.length === 2) pre.push({ en: 'nitro' });
        else if (H(n.j) === 2 && HN(n.j).length === 1 && n.o === 1) pre.push({ en: 'amino' });
        else bad = BAD('질소 작용기 모양이 22장 범위를 벗어나요', 'nmNShape');
      } else if (e !== 'C') bad = BAD(`${e}이(가) 들어 있어요`, 'nmContains', { el: e });
    }
    let type = null;
    if (dO && oh) { type = 'acid'; oh--; }
    else if (dO) type = HN(c).filter(n => isC(n.j)).length <= 1 ? 'al' : 'one';
    if (oh > 1) bad = BAD('한 탄소에 OH가 두 개예요', 'nmTwoOH');
    if (oh === 1) { if (type) pre.push({ en: 'hydroxy' }); else type = hyb(m, A, c) === 'sp3' ? 'ol' : 'enol'; }
    if (type === 'enol') bad = BAD('이중 결합 탄소에 OH가 붙은 엔올이에요', 'nmEnol');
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
    if (ptype === 'acid' && types.includes('oate')) return NO('작용기가 너무 많아요', 'nmTooManyGroups');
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
    if (!cands.length) return NO('탄소 사슬이 없어요', 'nmNoChain');
    if (best[0] < totalP) return NO('주 작용기가 한 사슬에 다 들어가지 않아요', 'nmGroupsOffChain');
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
        else if (h.type === 'acid' || h.type === 'oate') bad = BAD('산 작용기가 사슬 끝이 아니에요', 'nmAcidNotEnd');
        h.pre.forEach(p => items.push({ en: p.en, loc }));
        for (const x of nbrC(c)) if (!set.has(x)) { const al = alkyl(x, c); if (!al) { bad = BAD('곁가지가 단순한 알킬기가 아니에요(이중 결합·작용기·복잡한 가지)', 'nmComplexBranch'); } else items.push({ en: al.en, ko: al.ko, loc }); }
        if (k < n - 1) { const o = ord(c, P[k + 1]); if (o === 2) dbl.push(loc); if (o === 3) tri.push(loc); }
      });
      if (bad) return NO(bad);
      const pre = groupPrefix(items, false); if (!pre) return NO('같은 치환기가 너무 많아요', 'nmTooManySame');
      const desc = [ploc, [...dbl, ...tri].sort((a, b) => a - b), dbl, items.map(x => x.loc).sort((a, b) => a - b), pre.alpha];
      const cand = { P, desc, items, ploc, dbl, tri, n };
      if (!bestN || desc.reduce((r, d, i) => r || cmpArr(d, bestN.desc[i]), 0) < 0) bestN = cand;
    }
    const { P, items, ploc, dbl, tri, n } = bestN;
    if (ptype && (dbl.length || tri.length)) return NO('다중 결합과 작용기가 함께 있는 이름은 22장 범위 밖이에요', 'nmMultiAndGroup');
    if (dbl.length && tri.length) return NO('이중·삼중 결합이 함께 있는 이름은 22장 범위 밖이에요', 'nmDoubleTriple');
    if (tri.length > 1) return NO('삼중 결합이 여러 개인 이름은 22장 범위 밖이에요', 'nmManyTriple');
    if (n >= STEM.length) return NO('사슬이 너무 길어요', 'nmChainLong');
    let omit = n === 1 || (n === 2 && ['acid', 'al', 'oate'].includes(ptype)) || (n === 2 && !ptype && items.length === 1);
    const pre = groupPrefix(items, omit);
    let en, ko;
    const k = ploc.length;
    if (!ptype) {
      if (!dbl.length && !tri.length) { en = STEM[n] + 'ane'; ko = K_ANE[n]; }
      else if (dbl.length) {
        if (n < 2) return NO('', 'nmNone');
        const loc = n <= 3 && dbl.length === 1 ? '' : dbl.join(',') + '-';
        if (dbl.length === 1) { en = loc + STEM[n] + 'ene'; ko = loc + K_ENE[n]; }
        else { if (!K_A[n] || dbl.length >= MULT.length) return NO('이중 결합이 너무 많아요', 'nmManyDouble'); en = loc + STEM[n] + 'a' + MULT[dbl.length] + 'ene'; ko = loc + K_A[n] + K_MULT[dbl.length] + '엔'; }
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
      if (k > 1) return NO('다이카복실산은 22장 범위 밖이에요', 'nmDiacid');
      en = STEM[n] + 'anoic acid'; ko = K_STEM[n] + '산';
    } else if (ptype === 'oate') { en = STEM[n] + 'anoate'; ko = K_STEM[n] + '산'; }
    let out = { ok: true, en: joinName(pre.en, en), ko: joinName(pre.ko, ko), chain: P };
    // 시스·트랜스
    const st = [];
    for (const d of dbl) {
      const i = d - 1; if (i < 1 || i + 2 >= n) {
        const s = stereoAt(P[i], P[i + 1]); if (s && s.possible) return NO('시스·트랜스를 사슬로 정할 수 없어 E/Z 규칙이 필요해요(범위 밖)', 'nmEZ');
        continue;
      }
      const s = stereoAt(P[i], P[i + 1]); if (!s || !s.possible) continue;
      const dh = dihedral(m.atoms[P[i - 1]].p, m.atoms[P[i]].p, m.atoms[P[i + 1]].p, m.atoms[P[i + 2]].p);
      st.push(Math.abs(dh) < 90 ? 'cis' : 'trans');
    }
    if (st.length > 1) return NO('시스·트랜스 자리가 여러 개라 E/Z 규칙이 필요해요(범위 밖)', 'nmManyStereo');
    if (st.length === 1) { out.en = st[0] + '-' + out.en; out.ko = (st[0] === 'cis' ? '시스-' : '트랜스-') + out.ko; out.stereo = st[0]; }
    return out;
  }
  const DS = doubleStereo(m, A, W);
  const stereoAt = (a, b) => DS.find(s => (s.a === a && s.b === b) || (s.a === b && s.b === a));

  // ── 고리(사이클로) 이름 ──
  function ringName(r) {
    const n = r.length, S = new Set(r);
    if (n >= STEM.length) return NO('고리가 너무 커요', 'nmRingBig');
    const dblIdx = [];
    for (let t = 0; t < n; t++) { const o = ord(r[t], r[(t + 1) % n]); if (o === 3) return NO('고리에 삼중 결합이 있어요', 'nmRingTriple'); if (o === 2) dblIdx.push(t); }
    if (dblIdx.length > 1) return NO('이중 결합이 여러 개인 고리는 22장 범위 밖이에요', 'nmRingManyDouble');
    const info = new Map();
    for (const c of r) { const h = hetero(c, S); if (h.bad) return NO(h.bad); if (h.type === 'acid' || h.type === 'al') return NO('고리에 붙은 이 작용기는 22장 범위 밖이에요', 'nmRingGroup'); info.set(c, h); }
    const types = r.map(c => info.get(c).type).filter(Boolean);
    const ptype = types.includes('one') ? 'one' : types.includes('ol') ? 'ol' : null;
    if (ptype && dblIdx.length) return NO('고리에 이중 결합과 작용기가 함께 있어요(범위 밖)', 'nmRingDoubleGroup');
    if (types.filter(t => t === ptype).length > 1) return NO('고리에 같은 작용기가 여러 개예요(범위 밖)', 'nmRingSameGroups');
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
        for (const x of HN(c)) if (!S.has(x.j) && isC(x.j)) { const al = alkyl(x.j, c); if (!al) bad = BAD('고리에 붙은 곁가지가 단순한 알킬기가 아니에요', 'nmRingComplexBranch'); else items.push({ en: al.en, ko: al.ko, loc }); }
      });
      if (bad) return NO(bad);
      const pre = groupPrefix(items, false); if (!pre) return NO('같은 치환기가 너무 많아요', 'nmTooManySame');
      const desc = [ploc, items.map(x => x.loc).sort((a, b) => a - b), pre.alpha];
      if (!bestN || desc.reduce((rr, d, i) => rr || cmpArr(d, bestN.desc[i]), 0) < 0) bestN = { P, desc, items };
    }
    if (!bestN) return NO('번호를 정할 수 없어요', 'nmNoNumbering');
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
          else return NO('질소 작용기 모양이 범위를 벗어나요', 'nmNShape');
        } else if (e === 'C') {
          const hn = HN(x.j), dO = hn.find(y => y.o === 2 && m.atoms[y.j].el === 'O'), oh = hn.find(y => y.o === 1 && m.atoms[y.j].el === 'O' && H(y.j) === 1);
          if (dO && oh && hn.length === 3) { subs[t].push({ en: 'carboxy' }); nAcid++; acidAt = t; }
          else { const al = alkyl(x.j, c); if (!al) return NO('벤젠에 붙은 곁가지가 단순한 알킬기가 아니에요', 'nmBenzeneBranch'); subs[t].push({ en: al.en, ko: al.ko }); }
        } else return NO(`${e}이(가) 붙어 있어요`, 'nmAttached', { el: e });
      }
    }
    if (nAcid > 1) return NO('카복시기가 여러 개예요(범위 밖)', 'nmManyCOOH');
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
      const pre = groupPrefix(items, false); if (!pre) return NO('같은 치환기가 너무 많아요', 'nmTooManySame');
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
  if (!heavy.length) return NO('무거운 원자가 없어요', 'nmNoHeavy');
  if (components(m, A).n > 1) return NO('분자가 두 개 이상이에요', 'nmMulti');
  for (const i of heavy) if (!['C', 'O', 'N', 'F', 'Cl', 'Br', 'I'].includes(m.atoms[i].el)) return NO(`${m.atoms[i].el}이(가) 들어간 이름은 22장 범위 밖이에요`, 'nmElement', { el: m.atoms[i].el });
  const Cs = heavy.filter(isC);
  if (!Cs.length) return NO('탄소가 없는 분자예요', 'nmNoCarbon');
  for (const i of heavy) {
    const a = m.atoms[i]; if (!a.q) continue;
    const nitroN = a.el === 'N' && a.q === 1 && HN(i).filter(n => m.atoms[n.j].el === 'O').length === 2;
    const nitroO = a.el === 'O' && a.q === -1 && HN(i).length === 1 && m.atoms[HN(i)[0].j].q === 1;
    if (!nitroN && !nitroO) return NO('이온(전하가 있는 원자)의 이름은 범위 밖이에요', 'nmIon');
  }
  for (const i of heavy) if (freeValence(m, A, i) !== 0) return NO('원자가가 맞지 않는 원자가 있어요', 'nmValence');
  const rs = rings(m, A);
  const arom = heavy.filter(i => A[i].some(n => n.o === 1.5));
  if (arom.length) {
    const pah = pahName(m); if (pah) return pah;
    if (arom.length !== 6 || rs.length !== 1) return NO('이 방향족 화합물의 이름은 범위 밖이에요', 'nmAromatic');
    if (!rs[0].every(isC)) return NO('고리에 C가 아닌 원자가 있어요', 'nmRingHetero');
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
  if (esters.length > 1) return NO('에스터가 여러 개예요(범위 밖)', 'nmManyEster');
  if (esters.length === 1) {
    if (rs.length) return NO('고리가 있는 에스터는 범위 밖이에요', 'nmRingEster');
    const { c, o, r } = esters[0];
    const al = alkyl(r, o); if (!al) return NO('에스터의 알코올 쪽이 단순한 알킬기가 아니에요', 'nmEsterAlkyl');
    const side = sideOf(m, A, r, o); const S = new Set(Cs.filter(x => !side.has(x)));
    const acid = chainName(S, { oate: c, ignore: new Set([o]) });
    if (!acid.ok) return acid;
    return { ok: true, ko: acid.ko + ' ' + al.ko, en: al.en + ' ' + acid.en };
  }
  // 에테르 R–O–R′
  const ethers = heavy.filter(i => m.atoms[i].el === 'O' && HN(i).length === 2);
  if (ethers.length) {
    if (ethers.length > 1 || rs.length) return NO('이 에테르의 이름은 범위 밖이에요', 'nmEther');
    const o = ethers[0], [x, y] = HN(o).map(n => n.j);
    const ax = alkyl(x, o), ay = alkyl(y, o);
    if (!ax || !ay) return NO('에테르 양쪽이 단순한 알킬기가 아니에요(범위 밖)', 'nmEtherAlkyl');
    if (ax.en === ay.en) return { ok: true, en: 'di' + ax.en + ' ether', ko: '다이' + ax.ko + ' 에테르' };
    const [p, q] = [ax, ay].sort((u, v) => sortKeyOf(u.en) < sortKeyOf(v.en) ? -1 : 1);
    return { ok: true, en: `${p.en} ${q.en} ether`, ko: `${p.ko} ${q.ko} 에테르` };
  }
  // 이차·삼차 아민
  const amN = heavy.filter(i => m.atoms[i].el === 'N' && !m.atoms[i].q && HN(i).length >= 2);
  if (amN.length) {
    if (amN.length > 1 || rs.length) return NO('이 아민의 이름은 범위 밖이에요', 'nmAmine');
    const nn = amN[0], parts = HN(nn).map(n => alkyl(n.j, nn));
    if (parts.some(p => !p)) return NO('아민에 붙은 기가 단순한 알킬기가 아니에요', 'nmAmineAlkyl');
    const g = new Map(); parts.forEach(p => g.set(p.en, { ...p, c: (g.get(p.en) ? g.get(p.en).c : 0) + 1 }));
    const arr = [...g.values()].sort((u, v) => sortKeyOf(u.en) < sortKeyOf(v.en) ? -1 : 1);
    return { ok: true, en: arr.map(p => MULT[p.c] + p.en).join('') + 'amine', ko: arr.map(p => K_MULT[p.c] + p.ko).join('') + '아민', amine: parts.length };
  }
  if (rs.length) {
    if (rs.length > 1) return NO('고리가 두 개 이상인 이름은 범위 밖이에요', 'nmManyRings');
    if (!rs[0].every(isC)) return NO('고리에 C가 아닌 원자가 있어요', 'nmRingHetero');
    return ringName(rs[0]);
  }
  const res = chainName(new Set(Cs));
  if (res.ok) {
    const prim = heavy.filter(i => m.atoms[i].el === 'N' && !m.atoms[i].q && H(i) === 2 && HN(i).length === 1);
    if (prim.length === 1 && Cs.length) { const al = alkyl(HN(prim[0])[0].j, prim[0]); if (al) res.alt = { ko: al.ko + '아민', en: al.en + 'amine' }; }
  }
  return res;
}
export function nameOf(m) {
  let r;
  try { r = namer(m); } catch (e) { r = NO('이름을 만들다 문제가 생겼어요', 'nmError'); }
  if (r.ok) { const c = COMMON[r.ko]; if (c && !r.alt) r.alt = { ko: c[0], en: c[1] }; else if (c) r.common = { ko: c[0], en: c[1] }; }
  return r;
}
