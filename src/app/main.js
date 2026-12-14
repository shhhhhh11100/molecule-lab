/* app/main.js — 화면: 조립 도구, 3D 무대, 분석·22장 도감·이성질체 찾기·계산 결과(results.js), 파일
   화면 글자는 모두 i18n 표(src/i18n/ko.js·en.js)에서 t('키')로 꺼낸다. 이 파일에 한국어 문자열을 두지 않는다
   (test/i18n.test.js가 검사). 언어를 바꾸면 rerender()가 화면을 다시 그린다.
   엔진이 주는 문장(조립 실패·이름 실패·SMILES/파일 오류)은 engText()가 code로 번역한다. */
import * as MOL from '../engine/index.js';
import * as R3 from '../render/index.js';
import { LIB, CHAL } from '../data/library.js';
import { createCompute } from '../worker/client.js';
import { createResults } from './results.js';
import { createOrganic } from './organic.js';
import { createDraw } from './draw-ui.js';
import { createMO } from './mo-ui.js';
import { createFF } from './ff-ui.js';
import { createSemi } from './semi-ui.js';
import { createAb } from './ab-ui.js';
import { t, has, lang, initLang, setLang, onLang, LANGS, LANG_NAMES } from '../i18n/index.js';
const DATA = { LIB, CHAL };
const $ = s => document.querySelector(s);
const esc = s => String(s).replace(/[&<>"]/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' }[c]));
const fmt = (v, d) => (Math.round(v * 10 ** d) / 10 ** d).toFixed(d);
const SUP = { sp3: 'sp³', sp2: 'sp²', sp: 'sp' };

/* ---------- 언어 ---------- */
initLang();
const isEn = () => lang() === 'en';
// 데이터의 한국어/영어 짝에서 지금 언어 고르기 (영어가 없으면 한국어)
const L = (ko, en) => (isEn() && en != null ? en : ko);
// 영어 화면에서 한국어로만 있는 설명문에 붙인다 (읽기 프로그램이 한국어로 읽게)
const koOnly = () => (isEn() ? ' lang="ko"' : '');
// 엔진 문장: 한국어는 엔진이 준 그대로, 영어는 code로 표에서
const engText = o => {
  if (!o) return '';
  const raw = o.msg != null ? o.msg : o.why != null ? o.why : (o.message || '');
  return isEn() && o.code && has('eng.' + o.code) ? t('eng.' + o.code, o.params) : raw;
};
const nameText = nm => L(nm.ko, nm.en);
const itemName = it => L(it.nm || it.n, it.en);

/* ---------- 재료 ---------- */
const TOOLS = ['select', 'bond', 'rotate', 'measure', 'erase'];
const ELS = ['C', 'N', 'O', 'F', 'Cl', 'Br', 'I', 'S'];
const RINGS = [
  { k: 'c3', s: 'C1CC1', f: 'C₃' }, { k: 'c4', s: 'C1CCC1', f: 'C₄' },
  { k: 'c5', s: 'C1CCCC1', f: 'C₅' }, { k: 'c6', s: 'C1CCCCC1', f: 'C₆' },
  { k: 'bz', s: 'c1ccccc1', f: 'C₆H₅' },
];
const GRPS = [
  { k: 'me', s: 'C', t: '−CH₃' }, { k: 'et', s: 'CC', t: '−C₂H₅' },
  { k: 'ipr', s: 'C(C)C', t: '−CH(CH₃)₂' }, { k: 'tbu', s: 'C(C)(C)C', t: '−C(CH₃)₃' },
  { k: 'oh', s: 'O', t: '−OH' }, { k: 'cho', s: 'C=O', t: '−CHO' },
  { k: 'cooh', s: 'C(=O)O', t: '−COOH' }, { k: 'ester', s: 'C(=O)OC', t: '−COOCH₃' },
  { k: 'ome', s: 'OC', t: '−OCH₃' }, { k: 'nh2', s: 'N', t: '−NH₂' },
  { k: 'vin', s: 'C=C', t: '−CH=CH₂' }, { k: 'eth', s: 'C#C', t: '−C≡CH' },
  { k: 'no2', s: '[N+](=O)[O-]', t: '−NO₂' },
];
// 버튼·안내에 보이는 조각 이름: 고리는 이름, 작용기는 화학식
const fragLabel = d => (RINGS.includes(d) ? t('ring.' + d.k) : d.t);
const FRAG = new Map();
const frag = k => { if (!FRAG.has(k)) { const d = [...RINGS, ...GRPS].find(x => x.k === k); FRAG.set(k, MOL.makeFrag(d.s)); } return FRAG.get(k); };

/* ---------- 상태 ---------- */
const S = {
  m: MOL.newMol(), hist: [], fut: [], an: null,
  tool: 'select', el: 'C', frag: null,
  sel: -1, selBond: -1, rotBond: -1, measure: [], hl: new Set(), hlKey: null,
  tab: 'ana', lib: null, chal: null, verdict: null, reveal: false,
  res: null, resMol: null,   // 계산 결과(qc/index.js 모양)와 그 대표 구조로 만든 분자
  found: (() => { try { return JSON.parse(localStorage.getItem('mlab.found') || '{}'); } catch (e) { return {}; } })(),
};
const saveFound = () => { try { localStorage.setItem('mlab.found', JSON.stringify(S.found)); } catch (e) { /* 저장 못 해도 괜찮다 */ } };

/* ---------- 3D ---------- */
const cv = $('#cv');
let labelMode = 'none';   // 라벨 고르기 값 (V.labels는 그리기 방식)
const V = new R3.Viewer(cv, {
  onClick: (hit) => onCanvas(hit),
  clickWant: () => ({ elem: 'atom', frag: 'atom', bond: 'bond', rotate: 'bond', measure: 'atom' }[S.tool] || null),
  hoverWant: () => ({ elem: 'atom', frag: 'atom', bond: 'bond', rotate: 'bond', measure: 'atom', erase: null, select: null }[S.tool]),
});

/* ---------- 알림 ---------- */
let toastT = 0;
function toast(msg) { const el = $('#toast'); el.textContent = msg; el.classList.add('on'); clearTimeout(toastT); toastT = setTimeout(() => el.classList.remove('on'), 3200); }
// 상태줄: msg는 HTML 문자열 또는 HTML을 돌려주는 함수(언어를 바꾸면 다시 불러 새 언어로 쓴다)
let statusNow = { msg: '', kind: '' };
function status(msg, kind) { statusNow = { msg, kind }; paintStatus(); }
function paintStatus() { const s = $('#status'), { msg, kind } = statusNow; s.className = 'status' + (kind ? ' ' + kind : ''); s.innerHTML = (typeof msg === 'function' ? msg() : msg) || ''; }
function toolHint() {
  if (TOOLS.includes(S.tool)) { const k = S.tool; return status(() => t('hint.tool', { t: t('tool.' + k), d: t('tool.' + k + '.d') })); }
  if (S.tool === 'elem') { const el = S.el; return status(() => t('hint.elem', { el })); }
  if (S.tool === 'frag') { const d = [...RINGS, ...GRPS].find(x => x.k === S.frag); return status(() => t('hint.frag', { t: fragLabel(d) }) + (RINGS.includes(d) ? t('hint.fragRing') : '')); }
}

/* ---------- 바꾸기·기록 ----------
   계산 결과의 진동·단계 재생 중이면 먼저 RES.settle()로 멈추고 지금 단계 좌표로 돌려놓는다(흔들리던 좌표가 기록·파일에 들어가지 않게) */
function commit(next, opt) {
  RES.settle();
  opt = opt || {};
  S.hist.push(S.m); if (S.hist.length > 120) S.hist.shift();
  S.fut = []; S.m = next;
  S.measure = []; S.rotBond = -1; S.selBond = -1; S.hl = new Set(); S.hlKey = null;
  if (opt.sel != null) S.sel = opt.sel; else S.sel = -1;
  refresh(opt.fit, true);
}
// opt.msg: 성공했을 때 상태줄에 쓸 HTML(또는 그것을 돌려주는 함수)
function modify(fn, opt) {
  RES.settle();
  opt = opt || {};
  const c = MOL.clone(S.m), r = fn(c);
  if (!r || !r.ok) { status(() => esc(r && (r.msg || r.code) ? engText(r) : t('st.cantChange')), 'warn'); return false; }
  if (!opt.noClean) MOL.clean(c);
  commit(c, { fit: opt.fit, sel: S.tool === 'select' ? r.focus : null });
  if (opt.msg) status(opt.msg, 'good');
  return true;
}
function undo() { if (!S.hist.length) return; RES.settle(); S.fut.push(S.m); S.m = S.hist.pop(); S.measure = []; S.sel = -1; S.rotBond = -1; S.selBond = -1; refresh(false, true); }
function redo() { if (!S.fut.length) return; RES.settle(); S.hist.push(S.m); S.m = S.fut.pop(); S.measure = []; S.sel = -1; S.rotBond = -1; S.selBond = -1; refresh(false, true); }
function loadMol(m, opt) {
  RES.settle();
  opt = opt || {};
  if (S.m.atoms.length) { S.hist.push(S.m); S.fut = []; }
  S.m = m; S.sel = -1; S.selBond = -1; S.rotBond = -1; S.measure = []; S.hl = new Set(); S.hlKey = null;
  S.lib = opt.lib || null;
  refresh(true);
}

/* ---------- 캔버스 누르기 ---------- */
function onCanvas(hit) {
  const m = S.m;
  switch (S.tool) {
    case 'select':
      if (hit && hit.type === 'atom') { S.sel = S.sel === hit.i ? -1 : hit.i; S.selBond = -1; }
      else if (hit && hit.type === 'bond') { S.selBond = S.selBond === hit.k ? -1 : hit.k; S.sel = -1; }
      else { S.sel = -1; S.selBond = -1; }
      S.tab = 'ana'; renderSide(); syncViewer(); break;
    case 'elem':
      if (!hit) { modify(c => MOL.merge(c, MOL.fromSmiles(S.el)), { fit: !m.atoms.length }); break; }
      if (m.atoms[hit.i].el === 'H') modify(c => MOL.replaceH(c, hit.i, S.el));
      else modify(c => MOL.changeElement(c, hit.i, S.el));
      break;
    case 'frag': {
      const isRing = RINGS.some(x => x.k === S.frag);
      if (!hit) { if (isRing) modify(c => MOL.merge(c, frag(S.frag).m), { fit: !m.atoms.length, noClean: true }); else status(() => t('st.fragNeedH'), 'warn'); break; }
      if (m.atoms[hit.i].el !== 'H') { status(() => t('st.fragPickH'), 'warn'); break; }
      modify(c => MOL.attach(c, hit.i, frag(S.frag)));
      break;
    }
    case 'bond': {
      if (!hit) break;
      const b = m.bonds[hit.k];
      const nx = b.o === 1 ? 2 : b.o === 2 ? 3 : 1;
      if (!modify(c => MOL.setBondOrder(c, hit.k, nx), { msg: () => t('st.bond' + nx) }) && nx === 3) modify(c => MOL.setBondOrder(c, hit.k, 1), { msg: () => t('st.tripleBack') });
      break;
    }
    case 'rotate':
      S.rotBond = hit ? hit.k : -1; V.selBond = S.rotBond; renderRotbar(); V.draw(); break;
    case 'measure':
      if (!hit) { S.measure = []; } else { if (S.measure.length >= 4 || S.measure.includes(hit.i)) S.measure = []; S.measure.push(hit.i); }
      S.tab = 'ana'; renderSide(); syncViewer(); break;
    case 'erase':
      if (!hit) break;
      if (hit.type === 'atom') modify(c => MOL.deleteAtom(c, hit.i));
      else modify(c => MOL.deleteBond(c, hit.k));
      break;
  }
}

/* ---------- 왼쪽 도구 ---------- */
function renderPal() {
  const dot = el => `<i class="dot" style="background:${R3.colorFor(el)}"></i>`;
  const old = $('#smiIn'), typed = old ? old.value : '';
  $('#pal').innerHTML = `
    <h2>${t('pal.tools')}</h2>
    <div class="tgrid">${TOOLS.map(k => `<button type="button" class="tool" data-act="tool" data-v="${k}" aria-pressed="${S.tool === k}">${t('tool.' + k)}</button>`).join('')}</div>
    <h2>${t('pal.elements')} <small>${t('pal.elementsSub')}</small></h2>
    <div class="tgrid els">${ELS.map(e => `<button type="button" class="tool el" data-act="el" data-v="${e}" aria-pressed="${S.tool === 'elem' && S.el === e}">${dot(e)}${e}</button>`).join('')}</div>
    <h2>${t('pal.rings')} <small>${t('pal.ringsSub')}</small></h2>
    <div class="tgrid">${RINGS.map(r => `<button type="button" class="tool" data-act="frag" data-v="${r.k}" aria-pressed="${S.tool === 'frag' && S.frag === r.k}"><span>${t('ring.' + r.k)}</span></button>`).join('')}</div>
    <h2>${t('pal.groups')}</h2>
    <div class="tgrid">${GRPS.map(g => `<button type="button" class="tool" data-act="frag" data-v="${g.k}" aria-pressed="${S.tool === 'frag' && S.frag === g.k}"><span>${g.t}<br><small>${t('frag.' + g.k)}</small></span></button>`).join('')}</div>
    <h2>${t('pal.smiles')} <small>${esc(t('pal.smilesSub'))}</small></h2>
    <form class="smi" id="smiForm"><input id="smiIn" aria-label="SMILES" placeholder="CCO" spellcheck="false" autocomplete="off"><button class="btn sm" type="submit">${t('pal.make')}</button></form>
    <p class="hint">${t('pal.hint')}</p>`;
  if (typed) $('#smiIn').value = typed;
}

/* ---------- 머리글 ---------- */
function renderHead() {
  const an = S.an, h = $('#headline');
  if (!an) { h.innerHTML = t('head.empty'); return; }
  const nm = an.name && an.name.ok ? nameText(an.name) : an.formula.text;
  h.innerHTML = `${esc(nm)} <small>${an.formula.html} · ${fmt(an.formula.mass, 2)} g/mol</small>`;
  document.title = t('app.docTitle', { name: nm });
}

/* ---------- 오른쪽: 분석 ---------- */
const degLabel = (k, d) => {
  if (k === 'alcohol') return d === 0 ? t('deg.methanol') : d >= 1 && d <= 3 ? t('deg.' + d) : '';
  if (k === 'amine') return d >= 1 && d <= 3 ? t('deg.' + d) : '';
  return '';
};
const clsName = c => t(c.key === 'alkene' && c.ring ? 'cls.ringAlkene' : 'cls.' + c.key);
// 다른 이름·관용명: 지금 언어를 앞에, 다른 언어를 괄호에
const pairOf = x => (isEn() ? { a: esc(x.en), b: `<span lang="ko">${esc(x.ko)}</span>` } : { a: esc(x.ko), b: esc(x.en) });
function renderAna() {
  const an = S.an, m = S.m, el = $('#p-ana');
  if (!an) { el.innerHTML = `<div class="card memo"><h3>${t('ana.startTitle')}</h3><p>${t('ana.startBody')}</p></div>`; return; }
  const nm = an.name;
  let h = '';
  // 이름
  h += `<div class="card"><h3>${t('ana.name')} <span class="tag">${t('ana.nameTag')}</span></h3>`;
  if (nm && nm.ok) {
    h += isEn() ? `<div class="nm">${esc(nm.en)}</div><div class="nm-en" lang="ko">${esc(nm.ko)}</div>` : `<div class="nm">${esc(nm.ko)}</div><div class="nm-en">${esc(nm.en)}</div>`;
    if (nm.alt) h += `<p class="sub">${t('ana.alt', pairOf(nm.alt))}</p>`;
    if (nm.common) h += `<p class="sub">${t('ana.common', pairOf(nm.common))}</p>`;
    if (nm.chain) h += `<p class="sub">${t('ana.chainHint')}</p>`;
  } else h += `<p class="sub">${t('ana.noName', { why: esc(nm ? engText(nm) : '') })}</p><p class="sub">${t('ana.nameScope')}</p>`;
  h += `<dl class="kv"><dt>${t('ana.formula')}</dt><dd>${an.formula.html}${an.comps > 1 ? ` <span class="tag warm">${t('ana.comps', { n: an.comps })}</span>` : ''}</dd><dt>${t('ana.mass')}</dt><dd>${fmt(an.formula.mass, 2)} g/mol</dd>`;
  if (an.cls) {
    let g = '';
    if (an.cls.gen) g = ` <span class="tag ${an.cls.ok ? 'ok' : 'no'}">${t(an.cls.ok ? 'ana.genOk' : 'ana.genNo', { gen: an.cls.gen, n: an.cls.n })}</span>`;
    h += `<dt>${t('ana.class')}</dt><dd>${esc(clsName(an.cls))}${g}</dd>`;
  }
  h += `</dl>`;
  if (an.cls && an.cls.note) h += `<p class="sub">${esc(t('clsNote.' + an.cls.key))}</p>`;
  if (an.cls && an.cls.gen && !an.cls.ok && (an.cls.key === 'alkene' || an.cls.key === 'alkyne')) h += `<p class="sub">${t('ana.genNote')}</p>`;
  h += `</div>`;
  // 결합과 혼성
  const cc = an.cCount;
  h += `<div class="card"><h3>${t('ana.bonds')}</h3><div class="nums"><div><b>${an.sigma}</b><span>${t('ana.sigma')}</span></div><div><b>${an.pi}</b><span>${t('ana.pi')}</span></div><div><b>${an.rings.length}</b><span>${t('ana.rings')}</span></div></div>`;
  h += `<div class="chips2">${['sp3', 'sp2', 'sp'].filter(k => cc[k]).map(k => `<button type="button" class="chipb${S.hlKey === 'hyb:' + k ? ' on' : ''}" data-act="hl" data-v="hyb:${k}">${t('ana.hybChip', { h: SUP[k], n: cc[k], deg: MOL.IDEAL[k] })}</button>`).join('')}</div>`;
  const bt = an.bt, parts = [];
  if (bt.CC1) parts.push(`C–C ${bt.CC1}`); if (bt.CC2) parts.push(`C=C ${bt.CC2}`); if (bt.CC3) parts.push(`C≡C ${bt.CC3}`); if (bt.CCar) parts.push(t('ana.aromCC', { n: bt.CCar }));
  if (parts.length) h += `<p class="sub">${parts.join(' · ')}${bt.CCar ? t('ana.aromNote') : ''}</p>`;
  h += `<p class="sub">${t('ana.sigmaPi')}</p></div>`;
  // 작용기
  const gs = an.groups.filter(g => !['alkene', 'alkyne'].includes(g.key));
  if (gs.length) {
    h += `<div class="card"><h3>${t('ana.groups')} <span class="dim sub">${t('ana.groupsSub')}</span></h3><div class="chips2">`;
    gs.forEach((g, i) => {
      const d = degLabel(g.key, g.deg);
      h += `<button type="button" class="chipb${S.hlKey === 'g:' + i ? ' on' : ''}" data-act="hl" data-v="g:${i}">${esc(t('grp.' + g.key))}${g.el ? ` (${g.el})` : ''}${d ? ` <small>${d}</small>` : ''}${g.out ? ` <small>${t('ana.outScope')}</small>` : ''}</button>`;
    });
    h += `</div>`;
    if (gs.some(g => g.key === 'alcohol')) h += `<p class="sub">${t('ana.alcDeg')}</p>`;
    if (gs.some(g => g.key === 'amine')) h += `<p class="sub">${t('ana.amineDeg')}</p>`;
    const suf = [...new Set(gs.filter(g => g.suf).map(g => `${t('grp.' + g.key)} ${t('suf.' + g.key)}`))];
    if (suf.length) h += `<p class="sub">${t('ana.suffix', { list: esc(suf.join(' · ')) })}</p>`;
    h += `</div>`;
  }
  // 이성질 · 고리
  const st = an.stereo.filter(s => !s.ring);
  if (st.length || an.rings.length) {
    h += `<div class="card"><h3>${t('ana.shape')}</h3><ul class="list">`;
    st.forEach(s => {
      if (s.possible) h += `<li>C=C <span class="tag ${s.cis ? 'warm' : ''}">${t(s.cis ? 'ana.cis' : 'ana.trans')}</span>${s.clear ? '' : `<span class="sub">${t('ana.needEZ')}</span>`}<button type="button" class="btn sm v" data-act="flip" data-v="${s.k}">${t('ana.flip')}</button></li>`;
      else h += `<li>C=C <span class="sub">${t('ana.noCisTrans')}</span></li>`;
    });
    an.rings.forEach((r, i) => {
      let note = '';
      if (r.arom) note = t('ring.noteArom');
      else if (r.size === 3) note = t('ring.note3');
      else if (r.size === 4) note = t('ring.note4');
      else if (r.size === 5) note = t('ring.note5');
      h += `<li>${t('ana.ringN', { n: r.size })} <span class="sub">${t('ana.ringAngle', { a: fmt(r.angle, 1) })} ${note ? '· ' + note : ''}</span>${r.shape ? `<span class="tag ${r.shape.key === 'chair' ? 'ok' : 'warm'}">${t('shape.' + r.shape.key)}</span>` : ''}${r.shape && (r.shape.key === 'chair' || r.shape.key === 'boat') ? `<button type="button" class="btn sm v" data-act="chair" data-v="${i}">${t('ana.chairFlip')}</button>` : ''}</li>`;
    });
    h += `</ul>`;
    if (an.rings.some(r => r.shape && r.shape.key === 'boat')) h += `<p class="sub">${t('ana.boatNote')}</p>`;
    h += `</div>`;
  }
  // 고른 원자·결합
  if (S.sel >= 0 && S.sel < m.atoms.length) {
    const ai = MOL.atomInfo(m, S.sel), e = MOL.EL[ai.el];
    h += `<div class="card memo"><h3>${t('ana.selAtom', { el: ai.el })} <span class="dim sub">${e ? t('el.' + ai.el) : ''}</span>${ai.q ? `<span class="tag warm">${t('ana.charge', { q: (ai.q > 0 ? '+' : '') + ai.q })}</span>` : ''}</h3><dl class="kv">`;
    if (ai.hyb) h += `<dt>${t('ana.hyb')}</dt><dd><b>${SUP[ai.hyb]}</b> · ${t('ana.ideal', { deg: ai.ideal })}${ai.lp ? ` · ${t('ana.lp', { n: ai.lp })}` : ''}</dd>`;
    h += `<dt>${t('ana.bondsDt')}</dt><dd>${ai.nb.map(n => `${ai.el}${n.o === 2 ? '=' : n.o === 3 ? '≡' : n.o === 1.5 ? '⋯' : '–'}${n.el} ${fmt(n.d, 2)} Å`).join('<br>') || t('ana.none')}</dd>`;
    if (ai.angs.length) h += `<dt>${t('ana.angles')}</dt><dd>${ai.angs.slice(0, 8).map(a => `${m.atoms[a.x].el}–${ai.el}–${m.atoms[a.y].el} ${fmt(a.deg, 1)}°`).join('<br>')}${ai.angs.length > 8 ? '<br>…' : ''}</dd>`;
    h += `</dl></div>`;
  } else if (S.selBond >= 0 && S.selBond < m.bonds.length) {
    const b = m.bonds[S.selBond], a1 = m.atoms[b.a], a2 = m.atoms[b.b], d = MOL.dist(a1.p, a2.p);
    const kind = has('bondKind.' + b.o) ? t('bondKind.' + b.o) : '';
    h += `<div class="card memo"><h3>${t('ana.selBond', { a: a1.el, b: a2.el })}</h3><p>${kind}</p><p>${t('ana.length', { d: fmt(d, 3) })}</p></div>`;
  }
  // 측정
  if (S.measure.length) {
    const P = S.measure.map(i => m.atoms[i].p), Ls = S.measure.map(i => m.atoms[i].el).join('–');
    let v = '';
    if (P.length === 1) v = t('meas.more');
    else if (P.length === 2) v = t('meas.dist', { d: fmt(MOL.dist(P[0], P[1]), 3) });
    else if (P.length === 3) v = t('meas.angle', { a: fmt(MOL.angle(P[0], P[1], P[2]), 1) });
    else v = t('meas.dihedral', { a: fmt(MOL.dihedral(P[0], P[1], P[2], P[3]), 1) });
    h += `<div class="card memo"><h3>${t('meas.title', { L: Ls })}</h3><p>${v}</p><button type="button" class="link" data-act="mclear">${t('meas.clear')}</button></div>`;
  }
  el.innerHTML = h + ORG.html();
}

/* ---------- 오른쪽: 도감 ---------- */
const FCACHE = new Map();
const formulaOf = s => { if (!FCACHE.has(s)) { try { FCACHE.set(s, MOL.formula(MOL.parseSmiles(s).m).text); } catch (e) { FCACHE.set(s, ''); } } return FCACHE.get(s); };
function renderLib() {
  let h = '';
  if (S.lib) {
    const g = DATA.LIB[S.lib.g], it = g.items[S.lib.i];
    h += `<div class="card memo"><h3>${esc(itemName(it))} <span class="tag">${g.sec}</span></h3>`;
    if (it.x) h += `<p${koOnly()}>${esc(it.x)}</p>`;
    if (it.bp != null) h += `<p class="sub">${t('lib.bp', { bp: it.bp })}</p>`;
    h += `<p class="sub"${koOnly()}>${esc(g.note)}</p><p class="sub">${t('lib.edit')}</p>`;
    if (isEn()) h += `<p class="sub dim">${t('lib.descKo')}</p>`;
    h += `</div>`;
  }
  DATA.LIB.forEach((g, gi) => {
    h += `<details class="lib-sec"${S.lib ? (S.lib.g === gi ? ' open' : '') : (gi === 0 ? ' open' : '')}><summary><span class="tag">${g.sec}</span>${esc(L(g.t, g.tEn))}</summary><div class="items">`;
    g.items.forEach((it, ii) => {
      const on = S.lib && S.lib.g === gi && S.lib.i === ii;
      h += `<button type="button" class="lib-it${on ? ' on' : ''}" data-act="lib" data-g="${gi}" data-i="${ii}">${esc(itemName(it))}${it.boat ? t('lib.boat') : it.key === 'chair' ? t('lib.chair') : ''}<small>${formulaOf(it.s)}${it.bp != null ? ` · ${it.bp} °C` : ''}</small></button>`;
    });
    h += `</div></details>`;
  });
  $('#p-lib').innerHTML = h;
}
function loadLib(gi, ii) {
  const it = DATA.LIB[gi].items[ii];
  try { const m = MOL.fromSmiles(it.s, it.boat ? { boat: true, noClean: true } : undefined);
    loadMol(it.chair ? MOL.relaxedChair(m) : m, { lib: { g: gi, i: ii } }); status(() => t('st.loaded', { name: `<b>${esc(itemName(it))}</b>` })); }
  catch (e) { status(() => esc(engText(e)), 'warn'); }
}

/* ---------- 오른쪽: 이성질체 찾기 ---------- */
const CKEY = new Map();
function chalData(c) {
  if (!CKEY.has(c.id)) CKEY.set(c.id, c.ans.map(s => { const m = MOL.fromSmiles(s); const n = MOL.nameOf(m); return { s, key: MOL.canonKey(m), name: n.ok ? { ko: n.ko, en: n.en } : { ko: s, en: s }, alt: n.ok && n.alt ? n.alt : null }; }));
  return CKEY.get(c.id);
}
// 채점 결과: 글자는 그릴 때 만든다(언어를 바꿔도 맞게)
function checkIso() {
  if (!S.chal || !S.an) return;
  const c = DATA.CHAL.find(x => x.id === S.chal), d = chalData(c), an = S.an;
  if (an.comps !== 1) return;
  if (an.formula.hill !== c.f) { const now = an.formula.text, goal = MOL.formula(MOL.parseSmiles(c.ans[0]).m).text; S.verdict = { k: 'info', f: () => t('iso.wrongFormula', { now, goal }) }; return; }
  if (c.need === 'benzene' && !an.groups.some(g => g.key === 'benzene')) { S.verdict = { k: 'no', f: () => t('iso.needBenzene') }; return; }
  const idx = d.findIndex(x => x.key === an.key);
  if (idx < 0) { S.verdict = { k: 'no', f: () => t('iso.notListed') }; return; }
  const got = S.found[c.id] || (S.found[c.id] = []), x = d[idx];
  if (got.includes(idx)) S.verdict = { k: 'no', f: () => t('iso.already', { name: `<b>${esc(nameText(x.name))}</b>` }) };
  else {
    got.push(idx); saveFound();
    const n = got.length, all = d.length;
    S.verdict = { k: 'ok', f: () => (n === all ? t('iso.all', { name: esc(nameText(x.name)), n: all }) : t('iso.new', { name: esc(nameText(x.name)), got: n, n: all })) };
  }
}
function renderIso() {
  let h = '';
  if (!S.chal) {
    h += `<div class="card memo"><h3>${t('iso.title')}</h3><p>${t('iso.intro')}</p></div><div class="chal">`;
    DATA.CHAL.forEach(c => { const n = (S.found[c.id] || []).length; h += `<button type="button" class="lib-it" data-act="chal" data-v="${c.id}">${esc(L(c.t, c.tEn))}<small>${n}/${c.ans.length}${n === c.ans.length ? ' ✓' : ''}</small></button>`; });
    h += `</div>`;
  } else {
    const c = DATA.CHAL.find(x => x.id === S.chal), d = chalData(c), got = S.found[c.id] || [];
    h += `<div class="card"><h3>${esc(L(c.t, c.tEn))}</h3><p class="sub">${t('iso.hint', { hint: esc(L(c.hint, c.hintEn)) })}</p><div class="bar"><i style="width:${100 * got.length / d.length}%"></i></div><p class="sub">${t('iso.count', { got: got.length, n: d.length })}</p><ol class="found">`;
    d.forEach((x, i) => {
      const g = got.includes(i);
      h += `<li class="${g ? 'got' : ''}"><span class="n">${i + 1}</span>${g || S.reveal ? esc(nameText(x.name)) + (x.alt ? ` <small class="sub">(${esc(nameText(x.alt))})</small>` : '') : '?'}${g || S.reveal ? `<button type="button" class="btn sm" data-act="chalshow" data-v="${i}">${t('iso.show')}</button>` : ''}</li>`;
    });
    h += `</ol>`;
    if (S.verdict) h += `<div class="verdict ${S.verdict.k}">${S.verdict.f()}</div>`;
    h += `<div class="row" style="display:flex;gap:6px;flex-wrap:wrap;margin-top:10px">
      <button type="button" class="btn sm primary" data-act="chalstart">${t('iso.start')}</button>
      <button type="button" class="btn sm" data-act="chalreveal">${t(S.reveal ? 'iso.hide' : 'iso.reveal')}</button>
      <button type="button" class="btn sm" data-act="chalreset">${t('iso.reset')}</button>
      <button type="button" class="btn sm" data-act="chalback">${t('iso.back')}</button></div></div>`;
    h += `<p class="sub">${t('iso.help')}</p>`;
  }
  $('#p-iso').innerHTML = h;
}

/* ---------- 회전 막대 ---------- */
function renderRotbar() {
  const bar = $('#rotbar');
  if (S.tool !== 'rotate') { bar.hidden = true; return; }
  bar.hidden = false;
  if (S.rotBond < 0 || !S.m.bonds[S.rotBond]) { bar.innerHTML = `<span class="sub">${t('rot.pick')}</span>`; return; }
  const k = S.rotBond, c = MOL.canRotate(S.m, k), b = S.m.bonds[k];
  if (!c.ok) {
    bar.innerHTML = `<span class="conf">${esc(engText(c))}</span>` + (b.o === 2 ? `<button type="button" class="btn sm" data-act="flip" data-v="${k}">${t('rot.flip')}</button>` : '');
    return;
  }
  const tor = MOL.bondTorsion(S.m, k), m = S.m;
  bar.innerHTML = `<label for="rot">${t('rot.label', { x: m.atoms[tor.x].el, a: m.atoms[tor.a].el, b: m.atoms[tor.b].el, y: m.atoms[tor.y].el })}</label>
    <input type="range" id="rot" min="-180" max="180" step="1" value="${Math.round(tor.deg)}"><output id="rotv">${Math.round(tor.deg)}°</output><span class="sub">${t('rot.note')}</span>`;
}

/* ---------- 오른쪽 칸 전체 ---------- */
function renderSide() {
  document.querySelectorAll('.stabs button').forEach(b => b.setAttribute('aria-selected', String(b.dataset.tab === S.tab)));
  ['ana', 'd2', 'mo', 'lib', 'iso', 'ff', 'semi', 'ab', 'res'].forEach(k => { $('#p-' + k).hidden = S.tab !== k; });
  if (S.tab !== 'semi') SEMI.leave();
  if (S.tab === 'ana') renderAna(); else if (S.tab === 'd2') DRAW.render(); else if (S.tab === 'mo') MODIAG.render(); else if (S.tab === 'lib') renderLib(); else if (S.tab === 'iso') renderIso(); else if (S.tab === 'ff') FF.render(); else if (S.tab === 'semi') SEMI.render(); else if (S.tab === 'ab') AB.render(); else RES.render();
}
function syncViewer() {
  V.sel = new Set(S.sel >= 0 ? [S.sel] : []); V.selBond = S.tool === 'rotate' ? S.rotBond : S.selBond; V.measure = S.measure.slice(); V.hl = S.hl;
  const nm = S.an && S.an.name;
  V.chainNo = nm && nm.ok && nm.chain ? new Map(nm.chain.map((a, i) => [a, i + 1])) : null;
  // 라벨 'R/S·E/Z': 이름 번호 라벨 자리에 입체 표시를 쓴다
  if (labelMode === 'rs') { const l = MOL.stereoLabels(S.m); V.chainNo = new Map(l.centers.map(c => [c.i, c.rs])); l.bonds.forEach(b => { V.chainNo.set(b.a, b.ez); V.chainNo.set(b.b, b.ez); }); }
  V.labels = labelMode === 'rs' ? 'chain' : labelMode;
  cv.classList.toggle('aim', S.tool !== 'select');
  RES.decorate();   // 계산 결과 위에 그리는 것(화살표·전하·표면): 지금 분자가 결과 구조일 때만
  const cap = $('#vcap');
  if (labelMode === 'chain' && !V.chainNo) { cap.hidden = false; cap.textContent = t('cap.noChain'); }
  else if (S.an && S.an.rings.some(r => r.shape)) { const r = S.an.rings.find(x => x.shape); cap.hidden = false; cap.textContent = t('cap.ring', { n: r.size, shape: t('shape.' + r.shape.key) }); }
  else cap.hidden = true;
  V.draw();
}
// check: 사용자가 직접 고쳤을 때만 이성질체 찾기 채점 (도감·정답 보기·파일로 불러온 분자는 세지 않음)
function refresh(fit, check) {
  S.an = S.m.atoms.length ? MOL.analyze(S.m) : null;
  if (S.sel >= S.m.atoms.length) S.sel = -1;
  RES.decorate();   // 화면 맞추기(fit)가 지금 분자의 것만 보도록 결과 표시를 먼저 정한다
  V.setMol(S.m, fit);
  if (check) checkIso();
  renderHead(); renderSide(); renderRotbar(); syncViewer();
  $('[data-act="undo"]').disabled = !S.hist.length; $('[data-act="redo"]').disabled = !S.fut.length;
}
function setTool(tool, extra) {
  S.tool = tool;
  if (tool === 'elem') S.el = extra; if (tool === 'frag') S.frag = extra;
  if (tool !== 'measure') S.measure = [];
  if (tool !== 'rotate') S.rotBond = -1;
  if ((tool === 'elem' || tool === 'frag') && !V.showH) { V.showH = true; $('#showH').checked = true; toast(t('toast.showH')); }
  renderPal(); toolHint(); renderRotbar(); syncViewer();
}

/* ---------- 언어 바꾸기 ---------- */
// shell.html의 고정 글자: data-i18n(글자), data-i18n-aria(aria-label), data-i18n-title(title)
function applyStatic() {
  document.documentElement.lang = lang();
  document.querySelectorAll('[data-i18n]').forEach(e => { e.textContent = t(e.dataset.i18n); });
  document.querySelectorAll('[data-i18n-aria]').forEach(e => { e.setAttribute('aria-label', t(e.dataset.i18nAria)); });
  document.querySelectorAll('[data-i18n-title]').forEach(e => { e.title = t(e.dataset.i18nTitle); });
  const md = $('meta[name="description"]'); if (md) md.content = t('app.desc');
  // 언어 버튼은 다른 언어의 이름을 그 언어로 보여 준다 (한국어 화면에서는 'English')
  const other = LANGS.find(l => l !== lang()), lb = $('[data-act="lang"]');
  if (lb) { lb.dataset.v = other; lb.lang = other; lb.textContent = LANG_NAMES[other]; }
  if (!S.an) document.title = t('app.name');
}
function rerender() {
  applyStatic(); renderPal(); renderHead(); renderSide(); renderRotbar(); syncViewer(); paintStatus(); syncSaveFmt();
  R3.relabelAll();
}
onLang(rerender);

/* ---------- 파일 ---------- */
function download(name, text, type) {
  const blob = text instanceof Blob ? text : new Blob([text], { type: type || 'text/plain' });
  const a = document.createElement('a'); a.href = URL.createObjectURL(blob); a.download = name;
  document.body.appendChild(a); a.click(); setTimeout(() => { URL.revokeObjectURL(a.href); a.remove(); }, 500);
}
const baseName = () => { const n = S.an && S.an.name && S.an.name.ok ? S.an.name.en : (S.an ? S.an.formula.hill : 'molecule'); return n.replace(/[^\w\-]+/g, '_').replace(/^_+|_+$/g, '') || 'molecule'; };
let saveFmt = 'gjf';
function openSave() {
  if (!S.m.atoms.length) { toast(t('toast.nothingSave')); return; }
  RES.settle();
  const q = S.m.atoms.reduce((s, a) => s + (a.q || 0), 0);
  // 계산 결과의 구조면 그 계산의 전하·다중도를 쓴다(이온·라디칼)
  const rq = RES.live() && S.res.charge != null ? S.res : null;
  $('#charge').value = rq ? rq.charge : q; $('#mult').value = rq && rq.mult ? rq.mult : MOL.electrons(S.m) % 2 ? 2 : 1;
  $('#route').value = $('#routePreset').value; $('#fname').value = baseName();
  syncSaveFmt(); $('#saveDlg').showModal();
}
function syncSaveFmt() {
  document.querySelectorAll('#fmtSeg button').forEach(b => b.setAttribute('aria-pressed', String(b.dataset.fmt === saveFmt)));
  $('#gjfOpts').hidden = saveFmt !== 'gjf';
  $('#saveNote').textContent = t('save.' + saveFmt);
}
function doSave() {
  const name = ($('#fname').value.trim() || 'molecule').replace(/\.(gjf|xyz|mol)$/i, ''), title = S.an && S.an.name && S.an.name.ok ? S.an.name.en : name;
  if (saveFmt === 'gjf') download(name + '.gjf', MOL.toGJF(S.m, { route: $('#route').value, charge: +$('#charge').value || 0, mult: Math.max(1, +$('#mult').value || 1), title, chk: name + '.chk' }));
  else if (saveFmt === 'xyz') download(name + '.xyz', MOL.toXYZ(S.m, title));
  else download(name + '.mol', MOL.toMOL(S.m, title));
  $('#saveDlg').close(); toast(t('toast.saved', { file: `${name}.${saveFmt}` }));
}
// v1 구조 파일(XYZ 하나, MOL, Gaussian 입력). 계산 결과 파일은 results.js가 내용으로 알아보고 먼저 가져간다
function readV1(name, tx) {
  const ext = (name.split('.').pop() || '').toLowerCase();
  if (ext === 'xyz') return MOL.fromXYZ(tx);
  if (ext === 'mol' || ext === 'sdf') return MOL.fromMOL(tx);
  if (ext === 'gjf' || ext === 'com') return MOL.fromGJF(tx);
  if (/^\s*\d+\s*$/.test(tx.split(/\r?\n/)[0])) return MOL.fromXYZ(tx);
  if (/V2000/.test(tx.split(/\r?\n/)[3] || '')) return MOL.fromMOL(tx);
  return MOL.fromGJF(tx);
}
// 결과의 단계 구조를 바꿨을 때: 분석(시스/트랜스·고리 모양 등)을 지금 좌표로 다시
function reanalyze() { S.an = S.m.atoms.length ? MOL.analyze(S.m) : null; renderHead(); }
// 계산 작업자: 격자·등치면·ESP, MO 계수 검사·전하·쌍극자 (worker/qc.js)
const compute = createCompute();
const RES = createResults({ S, V, MOL, $, esc, fmt, status, toast, engText, loadMol, renderSide, syncViewer, readV1, compute, reanalyze });

const ORG = createOrganic({ S, V, MOL, $, esc, fmt, status, toast, engText, loadMol, modify, renderSide, syncViewer });
const DRAW = createDraw({ S, MOL, esc, loadMol, status, engText });
const MODIAG = createMO({ MOL });
// 역장(MMFF94) 계산 탭 (worker/ff.js)
const FF = createFF({ S, V, MOL, $, esc, status, engText, commit, compute, RES, renderSide });
// 반경험 양자 계산 탭: 휘켈·확장 휘켈·AM1·PM3 (worker/semi.js)
const SEMI = createSemi({ S, V, MOL, $, esc, status, engText, compute, RES, renderSide });
// 비경험 계산 탭: HF·B3LYP (worker/ab.js)
const AB = createAb({ S, MOL, $, esc, status, engText, compute, RES });

/* ---------- 이벤트 ---------- */
document.addEventListener('click', e => {
  const b = e.target.closest('[data-act], [data-tab]'); if (!b) return;
  if (b.dataset.tab && !b.dataset.act) { S.tab = b.dataset.tab; renderSide(); return; }
  const v = b.dataset.v;
  switch (b.dataset.act) {
    case 'tool': setTool(v); break;
    case 'el': setTool('elem', v); break;
    case 'frag': setTool('frag', v); break;
    case 'undo': undo(); break;
    case 'redo': redo(); break;
    case 'clean': if (S.m.atoms.length) { const c = MOL.clone(S.m); MOL.clean(c, { iters: 2000 }); commit(c); status(() => t('st.cleaned'), 'good'); } break;
    case 'clear': if (S.m.atoms.length) { commit(MOL.newMol(), { fit: true }); S.lib = null; renderSide(); } break;
    case 'style': V.style = v; document.querySelectorAll('#styleSeg button').forEach(x => x.setAttribute('aria-pressed', String(x.dataset.v === v))); V.draw(); break;
    case 'zoom': if (v === '0') V.resetView(); else { V.zoom = Math.max(0.3, Math.min(6, V.zoom * (v === '1' ? 1.2 : 1 / 1.2))); V.draw(); } break;
    case 'hl': {
      if (S.hlKey === v) { S.hlKey = null; S.hl = new Set(); }
      else {
        S.hlKey = v;
        if (v.startsWith('hyb:')) { const k = v.slice(4); S.hl = new Set(S.m.atoms.map((a, i) => i).filter(i => S.m.atoms[i].el === 'C' && S.an.hyb[i] === k)); }
        else { const gs = S.an.groups.filter(g => !['alkene', 'alkyne'].includes(g.key)); S.hl = new Set(gs[+v.slice(2)].atoms); }
      }
      renderAna(); syncViewer(); break;
    }
    case 'flip': modify(c => MOL.flipDouble(c, +v), { msg: () => t('st.flipped') }); break;
    case 'chair': { const r = S.an.rings[+v]; modify(c => MOL.toggleChair(c, r.atoms), { noClean: true }); break; }
    case 'chainlab': $('#labels').value = 'chain'; labelMode = 'chain'; syncViewer(); break;
    case 'mclear': S.measure = []; renderAna(); syncViewer(); break;
    case 'lib': loadLib(+b.dataset.g, +b.dataset.i); break;
    case 'chal': S.chal = v; S.verdict = null; S.reveal = false; renderIso(); break;
    case 'chalback': S.chal = null; S.verdict = null; renderIso(); break;
    case 'chalreset': S.found[S.chal] = []; saveFound(); S.verdict = null; renderIso(); break;
    case 'chalreveal': S.reveal = !S.reveal; renderIso(); break;
    case 'chalstart': loadMol(MOL.fromSmiles('C')); setTool('elem', 'C'); S.verdict = null; renderIso(); break;
    case 'chalshow': { const c = DATA.CHAL.find(x => x.id === S.chal); const d = chalData(c)[+v]; const keep = S.verdict; loadMol(MOL.fromSmiles(d.s)); S.verdict = keep; renderIso(); break; }
    case 'open': $('#file').click(); break;
    case 'save': openSave(); break;
    case 'png': if (!S.m.atoms.length) toast(t('toast.nothingDraw')); else V.toPNG(blob => { if (blob) download(baseName() + '.png', blob); else toast(t('toast.noPng')); }); break;
    case 'lang': setLang(v); break;
    case 'drawNew': case 'drawEdit': DRAW.acts[b.dataset.act](); break;
    case 'moPick': MODIAG.acts.moPick(b); break;
    default: if (!ORG.act(b.dataset.act, b) && !FF.act(b.dataset.act, b) && !SEMI.act(b.dataset.act, b) && !AB.act(b.dataset.act, b)) RES.act(b.dataset.act, b);
  }
});
document.addEventListener('submit', e => {
  if (e.target.id !== 'smiForm') return;
  e.preventDefault();
  const s = $('#smiIn').value.trim(); if (!s) return;
  try { loadMol(MOL.fromSmiles(s)); status(() => t('st.smiles', { s: esc(s) }), 'good'); } catch (err) { status(() => esc(engText(err)), 'warn'); }
});
// 회전 막대: 처음 움직일 때 지금 분자를 기록에 넣고 복사본을 돌린다
// (계산 결과 구조 S.resMol을 제자리에서 바꾸지 않게. 키보드로 움직여도 기록된다)
let rotEdit = false;
$('#rotbar').addEventListener('input', e => {
  if (e.target.id !== 'rot') return;
  if (!rotEdit) {
    RES.settle();
    S.hist.push(S.m); if (S.hist.length > 120) S.hist.shift();
    S.fut = []; S.m = MOL.clone(S.m); V.setMol(S.m, false); rotEdit = true;
  }
  const v = +e.target.value; MOL.setTorsion(S.m, S.rotBond, v);
  $('#rotv').textContent = v + '°';
  V.porbCache = null; V.draw(); ORG.live(S.rotBond);
});
$('#rotbar').addEventListener('change', e => {
  if (e.target.id !== 'rot') return;
  rotEdit = false; S.an = MOL.analyze(S.m); renderHead(); renderSide(); syncViewer();
  $('[data-act="undo"]').disabled = !S.hist.length; $('[data-act="redo"]').disabled = !S.fut.length;
});
$('#showH').addEventListener('change', e => { V.showH = e.target.checked; V.draw(); });
$('#porb').addEventListener('change', e => { V.porb = e.target.checked; V.porbCache = null; V.draw(); if (V.porb) status(() => t('st.porb')); });
$('#labels').addEventListener('change', e => { labelMode = e.target.value; syncViewer(); });
$('#file').addEventListener('change', e => { const fs = [...e.target.files]; e.target.value = ''; if (fs.length) RES.openFiles(fs); });
document.querySelectorAll('#fmtSeg button').forEach(b => b.addEventListener('click', () => { saveFmt = b.dataset.fmt; syncSaveFmt(); }));
$('#routePreset').addEventListener('change', e => { $('#route').value = e.target.value; });
$('#doSave').addEventListener('click', doSave);
document.addEventListener('keydown', e => {
  if (e.target.closest && e.target.closest('input, select, textarea, dialog')) return;
  if ((e.ctrlKey || e.metaKey) && e.key.toLowerCase() === 'z') { e.preventDefault(); if (e.shiftKey) redo(); else undo(); }
  else if ((e.ctrlKey || e.metaKey) && e.key.toLowerCase() === 'y') { e.preventDefault(); redo(); }
  else if (e.key === 'Escape') setTool('select');
  else if ((e.key === 'Delete' || e.key === 'Backspace') && S.sel >= 0) { const i = S.sel; modify(c => MOL.deleteAtom(c, i)); }
});
const viewDrop = $('.view');
viewDrop.addEventListener('dragover', e => { e.preventDefault(); });
viewDrop.addEventListener('drop', e => { e.preventDefault(); if (e.dataTransfer.files.length) RES.openFiles(e.dataTransfer.files); });
if (window.matchMedia) window.matchMedia('(prefers-color-scheme: dark)').addEventListener('change', () => R3.redrawAll());

/* ---------- 시작 ---------- */
R3.refreshTheme();
applyStatic();
renderPal();
document.querySelector('#styleSeg [data-v="ball"]').setAttribute('aria-pressed', 'true');
document.querySelectorAll('#styleSeg button:not([data-v="ball"])').forEach(b => b.setAttribute('aria-pressed', 'false'));
const start = DATA.LIB.findIndex(g => g.sec === '22.2');
loadMol(MOL.fromSmiles('C/C=C\\C'), { lib: { g: start, i: DATA.LIB[start].items.findIndex(x => x.s === 'C/C=C\\C') } });
S.hist = [];
refresh(true);
toolHint();
window.MLAB = { S, V, MOL, R3, compute, refresh, RES, i18n: { t, lang, setLang } };   // 콘솔에서 살펴보기용
