// 언어 표 검사 — 한국어·영어 표의 짝, 엔진 메시지 코드의 번역, 엔진 이름표와 표의 일치, 조사, 언어 저장,
// 도감 영어 이름, shell.html 고정 글자, 화면 코드(src/app·render·worker)에 한국어 문자열이 남지 않았는지
import { readFileSync, readdirSync } from 'node:fs';
import { fileURLToPath } from 'node:url';
import { dirname, join } from 'node:path';
import * as M from '../src/engine/index.js';
import { LIB, CHAL } from '../src/data/library.js';
import { TABLES, LANGS, LANG_NAMES, t, has, lang, josa, hasBatchim, fill, initLang, setLang, onLang } from '../src/i18n/index.js';

const root = join(dirname(fileURLToPath(import.meta.url)), '..');
const read = p => readFileSync(join(root, p), 'utf8').replace(/\r\n/g, '\n');
const HANGUL = /[가-힣ㄱ-ㆎ]/;
// 자리 표시 이름들 (조사 표시 {x|을/를}도 x로 센다)
const PH = s => [...new Set([...String(s).matchAll(/\{(\w+)(?:\|[^}]*)?\}/g)].map(m => m[1]))].sort().join(',');
// v1 화면의 조사 함수 그대로 (한국어 화면이 v1과 같은지 비교용)
const v1josa = (w, withB, noB) => { const c = String(w).replace(/[)\s]+$/, '').slice(-1), code = c.charCodeAt(0) - 0xac00; const hb = code >= 0 && code <= 11171 ? code % 28 !== 0 : /[0-9lmnLMN]$/.test(c) && !/[2459]$/.test(c); return hb ? withB : noB; };
const escHtml = s => String(s).replace(/[&<>"]/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' }[c]));

// JS 소스에서 문자열·템플릿 리터럴 조각을 줄 번호와 함께 뽑는다 (주석과 정규식 리터럴은 건너뛴다)
function literals(src) {
  const out = [], n = src.length, tpl = [];
  let i = 0, line = 1, prev = '', depth = 0;
  const KW = /^(return|typeof|case|do|else|in|of|new|delete|void|throw|yield|await|instanceof)$/;
  const chunk = j => { // 템플릿 조각: ` 또는 ${...}의 } 다음부터 ` 또는 ${ 앞까지
    let s = ''; const at = line;
    while (j < n && src[j] !== '`' && !(src[j] === '$' && src[j + 1] === '{')) { if (src[j] === '\\') { s += src.slice(j, j + 2); j += 2; continue; } if (src[j] === '\n') line++; s += src[j++]; }
    out.push({ text: s, line: at });
    if (src[j] === '$') { tpl.push(depth); prev = '('; return j + 2; }
    prev = 'a'; return j + 1;
  };
  while (i < n) {
    const c = src[i];
    if (c === '\n') { line++; i++; continue; }
    if (c === ' ' || c === '\t' || c === '\r') { i++; continue; }
    if (c === '/' && src[i + 1] === '/') { while (i < n && src[i] !== '\n') i++; continue; }
    if (c === '/' && src[i + 1] === '*') { const e = src.indexOf('*/', i + 2); line += (src.slice(i, e).match(/\n/g) || []).length; i = e + 2; continue; }
    if (c === '"' || c === "'") {
      let j = i + 1, s = '';
      while (j < n && src[j] !== c) { if (src[j] === '\\') { s += src.slice(j, j + 2); j += 2; continue; } s += src[j++]; }
      out.push({ text: s, line }); i = j + 1; prev = 'a'; continue;
    }
    if (c === '`') { i = chunk(i + 1); continue; }
    if (c === '}' && tpl.length && tpl[tpl.length - 1] === depth) { tpl.pop(); i = chunk(i + 1); continue; }
    if (c === '/' && (prev === '' || /[(,=:[!&|?{};+\-*%<>~^]/.test(prev))) { // 정규식 리터럴
      let j = i + 1, cls = false;
      while (j < n) { const d = src[j]; if (d === '\\') { j += 2; continue; } if (d === '[') cls = true; else if (d === ']') cls = false; else if (d === '/' && !cls) break; j++; }
      j++; while (j < n && /[a-z]/.test(src[j])) j++;
      i = j; prev = 'a'; continue;
    }
    if (/[\w$]/.test(c)) { let j = i; while (j < n && /[\w$]/.test(src[j])) j++; prev = KW.test(src.slice(i, j)) ? '(' : 'a'; i = j; continue; }
    if (c === '{') depth++; else if (c === '}') depth--;
    prev = c; i++;
  }
  return out;
}

export default async function ({ ok }) {
  const { ko, en } = TABLES;
  ok(LANGS.join() === 'ko,en' && LANG_NAMES.ko === '한국어' && LANG_NAMES.en === 'English', 'languages ko, en');

  // ---- 표의 짝: 키, 자리 표시, 글자 ----
  {
    const kk = Object.keys(ko), ek = Object.keys(en);
    ok(!kk.some(k => k.startsWith('eng.')), 'ko table has no eng.* keys (the Korean screen uses the engine sentence)');
    const missEn = kk.filter(k => !(k in en)), missKo = ek.filter(k => !k.startsWith('eng.') && !(k in ko));
    ok(!missEn.length, 'en has every ko key · missing ' + missEn.join(' '));
    ok(!missKo.length, 'ko has every en key · missing ' + missKo.join(' '));
    ok(kk.every(k => typeof ko[k] === 'string'), 'ko values are strings');
    for (const k of kk) {
      const a = ko[k], b = en[k];
      if (typeof b === 'function') {
        const ps = PH(a).split(',').filter(Boolean), p = Object.fromEntries(ps.map((x, i) => [x, `P${i}Q`])), out = b(p, 'en');
        ok(ps.every((x, i) => out.includes(`P${i}Q`)) && !out.includes('{'), `en function ${k} uses ${ps.join(',')}: ${out}`);
      } else if (typeof b === 'string') ok(PH(a) === PH(b), `placeholders ${k} · ko {${PH(a)}} en {${PH(b)}}`);
    }
    const hangulEn = ek.filter(k => typeof en[k] === 'string' && HANGUL.test(en[k]));
    ok(!hangulEn.length, 'en strings have no Hangul · ' + hangulEn.join(' '));
    ok(en['eng.valenceLimit']({ el: 'Cl', nv: 1, used: 3 }) === 'Cl can form only 1 bond. It has 3 bonds now, so it cannot be changed' && en['eng.overValence']({ el: 'C', v: 4 }).startsWith('C would have more than 4 bonds') && en['st.opened']({ file: 'a.xyz', n: 1 }).startsWith('Opened <b>a.xyz</b> · 1 atom.'), 'en plural bond(s), atom(s)');
    ok(en['ana.lp']({ n: 1 }) === '1 lone pair' && en['ana.lp']({ n: 2 }) === '2 lone pairs', 'en plural lone pair(s)');
    ok(en['ana.hybChip']({ h: 'sp³', n: 1, deg: 109.5 }) === 'sp³ carbon <small>1 · 109.5°</small>' && en['ana.hybChip']({ h: 'sp²', n: 2, deg: 120 }).startsWith('sp² carbons '), 'en plural carbon(s)');
  }

  // ---- 화면이 키 이름을 조립해 쓰는 묶음이 다 있는가 (main.js의 목록과 같다) ----
  {
    const want = [
      ...['select', 'bond', 'rotate', 'measure', 'erase'].flatMap(k => ['tool.' + k, `tool.${k}.d`]),
      ...['c3', 'c4', 'c5', 'c6', 'bz'].map(k => 'ring.' + k),
      ...['me', 'et', 'ipr', 'tbu', 'oh', 'cho', 'cooh', 'ester', 'ome', 'nh2', 'vin', 'eth', 'no2'].map(k => 'frag.' + k),
      'st.bond1', 'st.bond2', 'st.bond3', 'deg.1', 'deg.2', 'deg.3', 'deg.methanol',
      'bondKind.1', 'bondKind.2', 'bondKind.3', 'bondKind.1.5', 'save.gjf', 'save.xyz', 'save.mol',
    ];
    const miss = want.filter(k => !(k in ko) || !(k in en));
    ok(!miss.length, 'composed keys present · ' + miss.join(' '));
  }

  // ---- 화면 코드가 글자로 쓰는 키가 표에 다 있는가 ----
  {
    const used = new Set();
    for (const d of ['src/app', 'src/render']) for (const f of readdirSync(join(root, d)).filter(f => f.endsWith('.js'))) {
      for (const m of read(`${d}/${f}`).matchAll(/\b(?:t|has)\('([\w.]+)'\s*[,)]/g)) used.add(m[1]);
      for (const m of read(`${d}/${f}`).matchAll(/showNotice\('([\w.]+)'/g)) used.add(m[1]);
    }
    const miss = [...used].filter(k => !(k in ko));
    ok(used.size > 100 && !miss.length, `literal keys used in code exist (${used.size}) · missing ${miss.join(' ')}`);
  }

  // ---- 계산 결과: 경고 코드와 파일 형식은 화면이 t('res.warn.' + code), t('fmt.' + format)로 꺼낸다 → 소스에서 모아 두 표에 있는지 ----
  {
    const warns = new Set(), fmts = new Set();
    for (const d of ['src/qc', 'src/app']) for (const f of readdirSync(join(root, d)).filter(f => f.endsWith('.js'))) {
      const s = read(d + '/' + f);
      for (const m of s.matchAll(/\bwarn\(\s*[\w.]+\s*,\s*'(\w+)'/g)) warns.add(m[1]);
      for (const m of s.matchAll(/\bnewResult\(\s*'(\w+)'/g)) fmts.add(m[1]);
      for (const m of s.matchAll(/\.format\s*=\s*'(\w+)'/g)) fmts.add(m[1]);
    }
    const keys = [...[...warns].map(c => 'res.warn.' + c), ...[...fmts].map(c => 'fmt.' + c)];
    const miss = keys.filter(k => !(k in ko) || !(k in en));
    const stale = Object.keys(ko).filter(k => (k.startsWith('res.warn.') || k.startsWith('fmt.')) && !keys.includes(k));
    ok(warns.size >= 7 && fmts.size >= 9 && !miss.length, `result warning codes (${warns.size}) and formats (${fmts.size}) have text · missing ${miss.join(' ')}`);
    ok(!stale.length, 'no warning or format text without a code · ' + stale.join(' '));
  }

  // ---- 엔진 메시지 코드: 소스의 모든 코드에 영어 문장이 있고, 남는 영어 문장이 없다 ----
  const codes = new Map();
  {
    const re = /\b(fail|NO|BAD|engineError)\(\s*('(?:[^'\\]|\\.)*'|`[^`]*`)\s*,\s*'(\w+)'/g;
    for (const d of ['src/engine', 'src/qc', 'src/ff']) for (const f of readdirSync(join(root, d)).filter(f => f.endsWith('.js'))) for (const m of read(d + '/' + f).matchAll(re)) codes.set(m[3], f);
    const noEn = [...codes.keys()].filter(c => !(('eng.' + c) in en));
    const stale = Object.keys(en).filter(k => k.startsWith('eng.') && !codes.has(k.slice(4)));
    ok(codes.size >= 85, 'engine codes found in source ' + codes.size);
    ok(!noEn.length, 'every engine code has an English sentence · ' + noEn.join(' '));
    ok(!stale.length, 'no English sentence without an engine code · ' + stale.join(' '));
  }

  // ---- 실제 실패를 일으켜: 코드가 있고, 영어 문장에 빈 자리 표시나 한글이 없다 ----
  {
    const seen = new Set(), bad = [];
    const check = (r, what) => {
      if (!r || r.ok !== false && !(r instanceof Error)) { bad.push(what + ': did not fail'); return; }
      if (!r.code || !en['eng.' + r.code] && en['eng.' + r.code] !== '') { bad.push(`${what}: no code (${r.msg || r.why || r.message})`); return; }
      seen.add(r.code);
      const v = en['eng.' + r.code], s = typeof v === 'function' ? v(r.params || {}, 'en') : fill(v, r.params);
      if (s.includes('{') || HANGUL.test(s)) bad.push(`${what}: ${s}`);
      if (r instanceof Error ? !r.message : r.code !== 'nmNone' && !(r.msg || r.why)) bad.push(what + ': Korean text missing');
    };
    const thrown = (f, what) => { try { f(); bad.push(what + ': did not throw'); } catch (e) { check(e, what); } };
    // SMILES
    [['C1CC', 'smiRingOpen'], ['CX', 'smiChar'], ['', 'smiEmpty'], ['C(C', 'smiParenOpen'], ['CC)C', 'smiParenMismatch'], ['(C)C', 'smiParenStart'],
      ['1CC', 'smiRingStart'], ['C[CH4', 'smiBracketOpen'], ['C1C1', 'smiDupBond'], ['[Xe]', 'unsupportedEl'], ['C[?]', 'smiBracket']]
      .forEach(([s, want]) => { try { M.fromSmiles(s); bad.push(`SMILES ${s}: did not throw`); } catch (e) { check(e, 'SMILES ' + s); if (e.code !== want) bad.push(`SMILES ${s}: ${e.code} ≠ ${want}`); } });
    // 파일
    thrown(() => M.fromXYZ('hello\n'), 'xyz count');
    thrown(() => M.fromXYZ('2\ntitle\nC 0 0 0\nC 1.5\n'), 'xyz bad line');
    thrown(() => M.fromXYZ('1\ntitle\nXx 0 0 0\n'), 'xyz element');
    thrown(() => M.fromMOL('not a mol file'), 'mol');
    thrown(() => M.fromGJF('title only\n\n0 1\nC 0 0 0\n'), 'gjf route');
    thrown(() => M.fromGJF('# opt\n\ntitle\n\n0 1\nC\nH 1 1.09\n'), 'gjf z-matrix');
    thrown(() => M.fromGJF('# opt\n\ntitle\n\n0 1\n\n'), 'gjf no coords');
    // 조립
    const meth = () => M.fromSmiles('C'), Hof = m => m.atoms.findIndex(a => a.el === 'H'), Cof = m => m.atoms.findIndex(a => a.el === 'C');
    { const m = meth(); check(M.replaceH(m, Cof(m), 'O'), 'replaceH on C'); }
    { const m = meth(); check(M.changeElement(m, Cof(m), 'C'), 'same element'); }
    { const m = M.fromSmiles('CC(C)(C)C'); check(M.changeElement(m, 1, 'O'), 'valence limit'); }
    { const m = M.fromSmiles('c1ccccc1'); check(M.setBondOrder(m, m.bonds.findIndex(b => b.o === 1.5), 2), 'aromatic order'); }
    { const m = meth(); check(M.setBondOrder(m, 0, 2), 'H single'); }
    { const m = M.fromSmiles('CC(C)(C)C'); check(M.setBondOrder(m, 0, 2), 'over valence'); }
    { const m = M.fromSmiles('C1CCC1'); check(M.setBondOrder(m, m.bonds.findIndex(b => !M.isH || true), 3), 'small ring triple'); }
    { const m = meth(); check(M.deleteAtom(m, Hof(m)), 'erase H'); }
    { const m = meth(); check(M.deleteBond(m, 0), 'erase C-H'); }
    { const m = M.fromSmiles('c1ccccc1'); check(M.deleteBond(m, m.bonds.findIndex(b => b.o === 1.5)), 'erase aromatic'); }
    { const m = meth(); check(M.attach(m, Cof(m), M.makeFrag('C')), 'attach on C'); }
    { const m = M.fromSmiles('C=C'); check(M.canRotate(m, m.bonds.findIndex(b => b.o === 2)), 'rotate double'); }
    { const m = M.fromSmiles('C#C'); check(M.canRotate(m, m.bonds.findIndex(b => b.o === 3)), 'rotate triple'); }
    { const m = M.fromSmiles('c1ccccc1'); check(M.canRotate(m, m.bonds.findIndex(b => b.o === 1.5)), 'rotate aromatic'); }
    { const m = M.fromSmiles('C1CCCCC1'); check(M.canRotate(m, m.bonds.findIndex(b => m.atoms[b.a].el === 'C' && m.atoms[b.b].el === 'C')), 'rotate ring'); }
    { const m = M.fromSmiles('CO'); check(M.canRotate(m, m.bonds.findIndex(b => m.atoms[b.a].el === 'C' && m.atoms[b.b].el === 'H')), 'rotate terminal'); }
    { const m = M.fromSmiles('CC'); check(M.flipDouble(m, 0), 'flip single'); }
    { const m = M.fromSmiles('C1=CCCCC1'); check(M.flipDouble(m, m.bonds.findIndex(b => b.o === 2)), 'flip ring'); }
    { const m = M.fromSmiles('C1CCCC1'); check(M.toggleChair(m, M.rings(m)[0]), 'chair on 5 ring'); }
    // 이름
    for (const s of ['COC', 'CCOC(C)C', 'CC(=O)OC1CCCCC1', 'CN(C)C', 'NCC(N)C', 'CCS', 'OCC(O)O', 'C=CO', 'C=CC=O', 'C=CC#C', 'C#CC#C',
      'C/C=C/C=C/C', 'OC(=O)CC(=O)O', 'CC(C)=C(C)CC', 'C1CCCCCCCCCCC1', 'C1=CC=CC1', 'OC1CCC(O)C1', 'Cc1ccccc1C=C', 'CC(=O)Oc1ccccc1C(=O)O',
      'C[N+](C)(C)C', 'C1CC1C1CC1', 'CCOC(=O)CCOC', 'O', 'c1ccncc1', 'C1CCOC1', 'C.C', 'CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC', 'OC(=O)C(=O)O', 'CC(=O)CC(C)=O']) {
      const r = M.nameOf(M.fromSmiles(s));
      if (!r.ok) check(r, 'name ' + s);
    }
    ['needH', 'sameElement', 'valenceLimit', 'aromaticOrder', 'hSingle', 'overValence', 'eraseH', 'eraseCH', 'eraseAromatic', 'attachNeedH',
      'rotDouble', 'rotTriple', 'rotAromatic', 'rotRing', 'rotTerminal', 'pickDouble', 'flipRing', 'notSix',
      'xyzCount', 'badLine', 'unsupportedEl', 'notMol', 'noRoute', 'zmatrix', 'noCoords', 'nmOBetween', 'nmAttached']
      .forEach(c => { if (!seen.has(c)) bad.push('not triggered: ' + c); });
    ok(!bad.length, `engine failures carry codes with clean English (${seen.size} codes) · ` + bad.join(' | '));
    ok([...seen].every(c => codes.has(c)), 'triggered codes are the scanned ones');
  }

  // ---- 엔진의 한국어 이름표 = 한국어 표 (화면이 키로 바꿔 써도 한국어 화면은 그대로) ----
  {
    const bad = [], gk = new Set(), ck = new Set();
    for (const s of ['CC(=O)O', 'CC(=O)OC', 'CC(N)=O', 'CC=O', 'CC(C)=O', 'Oc1ccccc1', 'OC=C', 'CCO', 'COC', 'C[N+](=O)[O-]', 'CN', 'CCl', 'C=C', 'C#C', 'c1ccccc1',
      'C1=CCCC1', 'C1CC1', 'CC', 'CC(C)(C)O', 'CN(C)C']) {
      const an = M.analyze(M.fromSmiles(s));
      for (const g of an.groups) {
        gk.add(g.key);
        if (g.ko !== ko['grp.' + g.key]) bad.push(`grp.${g.key} ${g.ko} ≠ ${ko['grp.' + g.key]}`);
        if (g.suf && g.suf !== ko['suf.' + g.key]) bad.push(`suf.${g.key} ${g.suf} ≠ ${ko['suf.' + g.key]}`);
        if (!g.suf && ('suf.' + g.key) in ko) bad.push(`suf.${g.key} in table but engine has none`);
      }
      const c = an.cls; if (!c) continue;
      const key = c.key === 'alkene' && c.ring ? 'cls.ringAlkene' : 'cls.' + c.key;
      ck.add(key);
      if (c.ko !== ko[key]) bad.push(`${key} ${c.ko} ≠ ${ko[key]}`);
      if (c.note !== ko['clsNote.' + c.key]) bad.push(`clsNote.${c.key} ${c.note} ≠ ${ko['clsNote.' + c.key]}`);
    }
    const allG = Object.keys(ko).filter(k => k.startsWith('grp.')).map(k => k.slice(4)), allC = Object.keys(ko).filter(k => k.startsWith('cls.'));
    ok(allG.every(k => gk.has(k)) && gk.size === allG.length, 'every group key seen · ' + allG.filter(k => !gk.has(k)).join(' '));
    ok(allC.every(k => ck.has(k)), 'every class key seen · ' + allC.filter(k => !ck.has(k)).join(' '));
    // 고리 모양: canon.js의 { key, ko } 목록
    const shapes = [...read('src/engine/canon.js').matchAll(/\{ key: '(\w+)', ko: '([^']+)'/g)];
    ok(shapes.length === 4, 'ring shapes in canon.js ' + shapes.length);
    shapes.forEach(([, k, v]) => { if (ko['shape.' + k] !== v) bad.push(`shape.${k} ${v} ≠ ${ko['shape.' + k]}`); });
    const chair = M.analyze(M.fromSmiles('C1CCCCC1')).rings[0].shape, boat = M.analyze(M.fromSmiles('C1CCCCC1', { boat: true, noClean: true })).rings[0].shape;
    ok(chair.ko === ko['shape.chair'] && boat.ko === ko['shape.boat'], 'chair/boat names');
    // 원소
    for (const x of Object.keys(M.EL)) { if (M.EL[x].ko !== ko['el.' + x]) bad.push(`el.${x}`); if (!en['el.' + x]) bad.push('en el.' + x); }
    ok(Object.keys(ko).filter(k => k.startsWith('el.')).length === Object.keys(M.EL).length, 'one el.* per element');
    ok(!bad.length, 'engine Korean labels = ko table · ' + bad.join(' | '));
  }

  // ---- 조사와 채우기 ----
  {
    ok(hasBatchim('에탄올') && !hasBatchim('에테르') && hasBatchim('<b>뷰테인</b>') && !hasBatchim('<b>나이트로</b>'), 'batchim with tags');
    ok(hasBatchim('에탄올 (에틸 알코올)') && hasBatchim('1') && !hasBatchim('2') && hasBatchim('3') && !hasBatchim('9') && hasBatchim('N') && !hasBatchim('C'), 'batchim ) digits latin');
    ok(josa('에테르', '을', '를') === '를' && josa('벤젠', '이에요', '예요') === '이에요', 'josa');
    ok(fill('{name|을/를} 불러왔어요', { name: '<b>에테르</b>' }) === '<b>에테르</b>를 불러왔어요', 'fill josa after tags');
    ok(fill('이미 찾은 {name|이에요/예요}.', { name: '<b>trans-2-뷰텐</b>' }) === '이미 찾은 <b>trans-2-뷰텐</b>이에요.', 'fill josa 이에요');
    ok(fill('{a}-{b}-{c}', { a: 1, b: 0 }) === '1-0-', 'fill numbers and missing');
    ok(fill('{s}', { s: '{x} $& $1' }) === '{x} $& $1', 'fill inserts params literally');
    // 한국어 화면이 v1과 같은 조사를 고르는가: 도감·문제의 모든 이름
    const names = new Set();
    LIB.forEach(g => g.items.forEach(it => { names.add(it.n); if (it.nm) names.add(it.nm); }));
    CHAL.forEach(c => c.ans.forEach(s => { const r = M.nameOf(M.fromSmiles(s)); names.add(r.ok ? r.ko : s); if (r.ok && r.alt) names.add(r.alt.ko); }));
    ['1', '2', '3', '6', '9', '0', 'L', 'CH₄', 'sp³', 'C(C)C', 'x)'].forEach(w => names.add(w));
    const diff = [...names].filter(w => josa(`<b>${escHtml(w)}</b>`, 'A', 'B') !== v1josa(w, 'A', 'B') || josa(w, 'A', 'B') !== v1josa(w, 'A', 'B'));
    ok(names.size > 100 && !diff.length, `josa = v1 for ${names.size} names · ` + diff.join(' '));
  }

  // ---- 언어 저장: 저장소가 막혀도 동작, 고른 언어를 기억 ----
  {
    const desc = Object.getOwnPropertyDescriptor(globalThis, 'localStorage');
    const setStore = v => Object.defineProperty(globalThis, 'localStorage', { configurable: true, get: typeof v === 'function' ? v : () => v });
    const calls = [], off = onLang(l => calls.push(l));
    try {
      setStore(() => { throw new Error('SecurityError'); });
      let threw = false;
      try { ok(initLang() === 'ko' && lang() === 'ko', 'blocked storage → ko'); ok(setLang('en') === true && lang() === 'en', 'setLang works with blocked storage'); } catch (e) { threw = true; }
      ok(!threw, 'no exception when storage is blocked');
      ok(calls.join() === 'en', 'onLang subscribers told ' + calls.join());
      ok(setLang('en') === false && setLang('fr') === false && lang() === 'en' && calls.length === 1, 'same or unknown language ignored');
      ok(t('tab.ana') === 'Analysis' && t('eng.rotDouble').startsWith('A double bond') && has('eng.rotDouble'), 't in English');
      setLang('ko');
      ok(t('tab.ana') === '분석' && t('eng.rotDouble') === 'eng.rotDouble' && !has('eng.rotDouble'), 't in Korean; eng.* only in English');
      const box = new Map(), store = { getItem: k => (box.has(k) ? box.get(k) : null), setItem: (k, v) => box.set(k, String(v)) };
      setStore(store);
      setLang('en'); ok(box.get('mlab.lang') === 'en', 'choice saved');
      box.set('mlab.lang', 'ko'); ok(initLang() === 'ko', 'saved ko restored');
      box.set('mlab.lang', 'en'); ok(initLang() === 'en', 'saved en restored');
      box.set('mlab.lang', 'fr'); ok(initLang() === 'ko', 'unknown saved value → ko');
      ok(t('missing.key') === 'missing.key', 'unknown key → key itself');
    } finally {
      off(); setLang('ko');
      if (desc) Object.defineProperty(globalThis, 'localStorage', desc); else delete globalThis.localStorage;
    }
    ok(lang() === 'ko', 'language restored to ko');
  }

  // ---- 도감과 문제의 영어 ----
  {
    const bad = [];
    LIB.forEach(g => {
      if (!g.tEn || HANGUL.test(g.tEn)) bad.push('section ' + g.sec);
      g.items.forEach(it => {
        if (!it.en || HANGUL.test(it.en)) { bad.push('no en ' + it.s); return; }
        if (it.nm) return;   // 이름을 따로 적은 항목(아스피린)
        const r = M.nameOf(M.fromSmiles(it.s, it.boat ? { boat: true, noClean: true } : undefined));
        if (!r.ok || r.en !== it.en || r.ko !== it.n) bad.push(`${it.s}: ${r.ok ? r.ko + ' / ' + r.en : r.why} ≠ ${it.n} / ${it.en}`);
      });
    });
    CHAL.forEach(c => { if (!c.tEn || !c.hintEn || HANGUL.test(c.tEn + c.hintEn)) bad.push('challenge ' + c.id); });
    ok(!bad.length, 'library and challenges have English · ' + bad.join(' | '));
  }

  // ---- shell.html: 고정 글자가 한국어 표와 같고, 키가 영어 표에도 있다 ----
  {
    const sh = read('src/shell.html'), bad = [];
    let n = 0;
    for (const m of sh.matchAll(/<(\w+)\b([^>]*)>([^<]*)(?=<)/g)) {
      const attrs = m[2], key = (attrs.match(/\sdata-i18n="([\w.]+)"/) || [])[1], ak = (attrs.match(/\sdata-i18n-aria="([\w.]+)"/) || [])[1], tk = (attrs.match(/\sdata-i18n-title="([\w.]+)"/) || [])[1];
      if (key) { n++; if (m[3] !== ko[key] || !(key in en)) bad.push(`text ${key}: ${m[3]}`); }
      if (ak) { n++; const v = (attrs.match(/\saria-label="([^"]*)"/) || [])[1]; if (v !== ko[ak] || !(ak in en)) bad.push(`aria ${ak}: ${v}`); }
      if (tk) { n++; const v = (attrs.match(/\stitle="([^"]*)"/) || [])[1]; if (v !== ko[tk] || !(tk in en)) bad.push(`title ${tk}: ${v}`); }
    }
    ok((sh.match(/<title>([^<]*)<\/title>/) || [])[1] === ko['app.name'], 'shell <title> = app.name');
    ok((sh.match(/<meta name="description" content="([^"]*)"/) || [])[1] === ko['app.desc'], 'shell description = app.desc');
    // 한글이 든 글자 마디·속성은 모두 data-i18n 표시가 있어야 한다 (언어를 바꿀 때 빠짐없이 바뀌게)
    for (const m of sh.replace(/<!--[\s\S]*?-->/g, '').replace(/<(title|style|script)\b[\s\S]*?<\/\1>/g, '').matchAll(/<(\w+)\b([^>]*)>([^<]*)/g)) {
      const attrs = m[2], txt = m[3];
      if (HANGUL.test(txt) && !/\sdata-i18n="/.test(attrs)) bad.push('untagged text: ' + txt.trim());
      if (/\saria-label="[^"]*[가-힣]/.test(attrs) && !/\sdata-i18n-aria="/.test(attrs)) bad.push('untagged aria: ' + attrs.trim());
      if (/\stitle="[^"]*[가-힣]/.test(attrs) && !/\sdata-i18n-title="/.test(attrs)) bad.push('untagged title: ' + attrs.trim());
    }
    ok(n > 40 && !bad.length, `shell.html strings tagged and equal to ko (${n}) · ` + bad.join(' | '));
  }

  // ---- 화면 코드에 한국어 문자열이 없다 (주석은 괜찮다). 글자는 i18n 표에서 ----
  {
    // 토크나이저 자체 확인
    const probe = literals("const a = '가'; // '나'\n/* '다' */ const r = /[\"'`]/g, d = x / 2 / y; const t = `라${b ? '마' : `바${'사'}`}아`;");
    ok(probe.map(p => p.text).join('|') === '가|라|마|바|사||아', 'literal scanner ' + probe.map(p => p.text).join('|'));
    const bad = [];
    for (const d of ['src/app', 'src/render', 'src/worker']) for (const f of readdirSync(join(root, d)).filter(f => f.endsWith('.js'))) {
      literals(read(`${d}/${f}`)).forEach(p => { if (HANGUL.test(p.text)) bad.push(`${d}/${f}:${p.line} ${p.text.slice(0, 40)}`); });
    }
    ok(!bad.length, 'no Hangul string literals in src/app, src/render, src/worker · ' + bad.join(' | '));
  }
}
