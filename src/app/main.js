/* app/main.js — 화면: 조립 도구, 3D 무대, 분석·22장 도감·이성질체 찾기, 파일 */
import * as MOL from '../engine/index.js';
import * as R3 from '../render/index.js';
import { LIB, CHAL } from '../data/library.js';
import { createCompute } from '../worker/client.js';
const DATA = { LIB, CHAL };
const $ = s => document.querySelector(s);
const esc = s => String(s).replace(/[&<>"]/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' }[c]));
const fmt = (v, d) => (Math.round(v * 10 ** d) / 10 ** d).toFixed(d);
const SUP = { sp3: 'sp³', sp2: 'sp²', sp: 'sp' };
// 받침에 따라 조사 고르기: josa('뷰테인', '이에요', '예요') → '이에요'
const josa = (w, withB, noB) => { const c = String(w).replace(/[)\s]+$/, '').slice(-1), code = c.charCodeAt(0) - 0xac00; const has = code >= 0 && code <= 11171 ? code % 28 !== 0 : /[0-9lmnLMN]$/.test(c) && !/[2459]$/.test(c); return has ? withB : noB; };

/* ---------- 재료 ---------- */
const TOOLS = [
  { k: 'select', t: '보기·고르기', d: '원자나 결합을 눌러 혼성·결합각·길이를 봐요. 끌면 돌아가요.' },
  { k: 'bond', t: '결합 차수', d: '결합을 누를 때마다 단일 → 이중 → 삼중으로 바뀌어요.' },
  { k: 'rotate', t: '결합 회전', d: '결합을 눌러 고른 뒤 아래 막대로 돌려요. 이중 결합은 안 돌아가요.' },
  { k: 'measure', t: '측정', d: '원자를 차례로 2·3·4개 누르면 거리·결합각·이면각을 재요.' },
  { k: 'erase', t: '지우기', d: '원자나 결합을 누르면 지우고 빈자리는 수소로 채워요.' },
];
const ELS = ['C', 'N', 'O', 'F', 'Cl', 'Br', 'I', 'S'];
const RINGS = [
  { k: 'c3', s: 'C1CC1', t: '사이클로프로페인', f: 'C₃' }, { k: 'c4', s: 'C1CCC1', t: '사이클로뷰테인', f: 'C₄' },
  { k: 'c5', s: 'C1CCCC1', t: '사이클로펜테인', f: 'C₅' }, { k: 'c6', s: 'C1CCCCC1', t: '사이클로헥세인', f: 'C₆' },
  { k: 'bz', s: 'c1ccccc1', t: '벤젠 (페닐기)', f: 'C₆H₅' },
];
const GRPS = [
  { k: 'me', s: 'C', t: '−CH₃', d: '메틸' }, { k: 'et', s: 'CC', t: '−C₂H₅', d: '에틸' },
  { k: 'ipr', s: 'C(C)C', t: '−CH(CH₃)₂', d: '아이소프로필' }, { k: 'tbu', s: 'C(C)(C)C', t: '−C(CH₃)₃', d: 'tert-뷰틸' },
  { k: 'oh', s: 'O', t: '−OH', d: '알코올' }, { k: 'cho', s: 'C=O', t: '−CHO', d: '알데하이드' },
  { k: 'cooh', s: 'C(=O)O', t: '−COOH', d: '카복실산' }, { k: 'ester', s: 'C(=O)OC', t: '−COOCH₃', d: '에스터' },
  { k: 'ome', s: 'OC', t: '−OCH₃', d: '에테르' }, { k: 'nh2', s: 'N', t: '−NH₂', d: '아민' },
  { k: 'vin', s: 'C=C', t: '−CH=CH₂', d: '알켄' }, { k: 'eth', s: 'C#C', t: '−C≡CH', d: '알카인' },
  { k: 'no2', s: '[N+](=O)[O-]', t: '−NO₂', d: '나이트로' },
];
const FRAG = new Map();
const frag = k => { if (!FRAG.has(k)) { const d = [...RINGS, ...GRPS].find(x => x.k === k); FRAG.set(k, MOL.makeFrag(d.s)); } return FRAG.get(k); };

/* ---------- 상태 ---------- */
const S = {
  m: MOL.newMol(), hist: [], fut: [], an: null,
  tool: 'select', el: 'C', frag: null,
  sel: -1, selBond: -1, rotBond: -1, measure: [], hl: new Set(), hlKey: null,
  tab: 'ana', lib: null, chal: null, verdict: null, reveal: false,
  found: (() => { try { return JSON.parse(localStorage.getItem('mlab.found') || '{}'); } catch (e) { return {}; } })(),
};
const saveFound = () => { try { localStorage.setItem('mlab.found', JSON.stringify(S.found)); } catch (e) { /* 저장 못 해도 괜찮다 */ } };

/* ---------- 3D ---------- */
const cv = $('#cv');
const V = new R3.Viewer(cv, {
  onClick: (hit) => onCanvas(hit),
  clickWant: () => ({ elem: 'atom', frag: 'atom', bond: 'bond', rotate: 'bond', measure: 'atom' }[S.tool] || null),
  hoverWant: () => ({ elem: 'atom', frag: 'atom', bond: 'bond', rotate: 'bond', measure: 'atom', erase: null, select: null }[S.tool]),
});

/* ---------- 알림 ---------- */
let toastT = 0;
function toast(msg) { const t = $('#toast'); t.textContent = msg; t.classList.add('on'); clearTimeout(toastT); toastT = setTimeout(() => t.classList.remove('on'), 3200); }
function status(msg, kind) { const s = $('#status'); s.className = 'status' + (kind ? ' ' + kind : ''); s.innerHTML = msg || ''; }
function toolHint() {
  const t = TOOLS.find(x => x.k === S.tool);
  if (t) return status(`<b>${t.t}</b> · ${t.d}`);
  if (S.tool === 'elem') return status(`<b>${S.el}</b> 넣기 · 수소(흰 공)를 누르면 ${S.el}로 바뀌고, 다른 원자를 누르면 원소가 바뀌어요. 빈 곳을 누르면 새 분자를 시작해요.`);
  if (S.tool === 'frag') { const d = [...RINGS, ...GRPS].find(x => x.k === S.frag); return status(`<b>${d.t}</b> 붙이기 · 붙일 자리의 수소(흰 공)를 누르세요.${RINGS.includes(d) ? ' 빈 곳을 누르면 고리만 새로 놓아요.' : ''}`); }
}

/* ---------- 바꾸기·기록 ---------- */
function commit(next, opt) {
  opt = opt || {};
  S.hist.push(S.m); if (S.hist.length > 120) S.hist.shift();
  S.fut = []; S.m = next;
  S.measure = []; S.rotBond = -1; S.selBond = -1; S.hl = new Set(); S.hlKey = null;
  if (opt.sel != null) S.sel = opt.sel; else S.sel = -1;
  refresh(opt.fit, true);
}
function modify(fn, opt) {
  opt = opt || {};
  const c = MOL.clone(S.m), r = fn(c);
  if (!r || !r.ok) { status(esc(r && r.msg ? r.msg : '바꿀 수 없어요'), 'warn'); return false; }
  if (!opt.noClean) MOL.clean(c);
  commit(c, { fit: opt.fit, sel: S.tool === 'select' ? r.focus : null });
  if (opt.msg) status(opt.msg, 'good');
  return true;
}
function undo() { if (!S.hist.length) return; S.fut.push(S.m); S.m = S.hist.pop(); S.measure = []; S.sel = -1; S.rotBond = -1; S.selBond = -1; refresh(false, true); }
function redo() { if (!S.fut.length) return; S.hist.push(S.m); S.m = S.fut.pop(); S.measure = []; S.sel = -1; S.rotBond = -1; S.selBond = -1; refresh(false, true); }
function loadMol(m, opt) {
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
      if (!hit) { if (isRing) modify(c => MOL.merge(c, frag(S.frag).m), { fit: !m.atoms.length, noClean: true }); else status('작용기는 붙일 자리의 수소(흰 공)를 눌러 붙여요', 'warn'); break; }
      if (m.atoms[hit.i].el !== 'H') { status('붙일 자리의 <b>수소(흰 공)</b>를 누르세요. 수소 하나가 떨어지고 그 자리에 붙어요.', 'warn'); break; }
      modify(c => MOL.attach(c, hit.i, frag(S.frag)));
      break;
    }
    case 'bond': {
      if (!hit) break;
      const b = m.bonds[hit.k];
      const nx = b.o === 1 ? 2 : b.o === 2 ? 3 : 1;
      const names = { 1: '단일', 2: '이중', 3: '삼중' };
      if (!modify(c => MOL.setBondOrder(c, hit.k, nx), { msg: `${names[nx]} 결합으로 바꿨어요` }) && nx === 3) modify(c => MOL.setBondOrder(c, hit.k, 1), { msg: '삼중 결합은 안 돼서 단일 결합으로 돌렸어요' });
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
  const dot = el => `<i class="dot" style="background:${R3.COL[el] || '#888'}"></i>`;
  $('#pal').innerHTML = `
    <h2>도구</h2>
    <div class="tgrid">${TOOLS.map(t => `<button type="button" class="tool" data-act="tool" data-v="${t.k}" aria-pressed="${S.tool === t.k}">${t.t}</button>`).join('')}</div>
    <h2>원소 <small>수소(흰 공)를 누르면 그 원소로 바뀌어요</small></h2>
    <div class="tgrid els">${ELS.map(e => `<button type="button" class="tool el" data-act="el" data-v="${e}" aria-pressed="${S.tool === 'elem' && S.el === e}">${dot(e)}${e}</button>`).join('')}</div>
    <h2>고리 <small>수소를 누르면 그 자리에 붙어요</small></h2>
    <div class="tgrid">${RINGS.map(r => `<button type="button" class="tool" data-act="frag" data-v="${r.k}" aria-pressed="${S.tool === 'frag' && S.frag === r.k}"><span>${r.t}</span></button>`).join('')}</div>
    <h2>작용기·알킬기</h2>
    <div class="tgrid">${GRPS.map(g => `<button type="button" class="tool" data-act="frag" data-v="${g.k}" aria-pressed="${S.tool === 'frag' && S.frag === g.k}"><span>${g.t}<br><small>${g.d}</small></span></button>`).join('')}</div>
    <h2>SMILES로 만들기 <small>예: CC(C)CC, C/C=C\\C, c1ccccc1O</small></h2>
    <form class="smi" id="smiForm"><input id="smiIn" aria-label="SMILES" placeholder="CCO" spellcheck="false" autocomplete="off"><button class="btn sm" type="submit">만들기</button></form>
    <p class="hint"><b>끌기</b> 회전 · <b>휠</b> 확대 · <b>Shift+끌기</b>·오른쪽 끌기 이동 · <b>Ctrl+Z</b> 되돌리기 · <b>Esc</b> 보기 도구</p>`;
}

/* ---------- 머리글 ---------- */
function renderHead() {
  const an = S.an, h = $('#headline');
  if (!an) { h.innerHTML = '빈 작업대 <small>원소나 고리를 골라 빈 곳을 누르세요</small>'; return; }
  const nm = an.name && an.name.ok ? an.name.ko : an.formula.text;
  h.innerHTML = `${esc(nm)} <small>${an.formula.html} · ${fmt(an.formula.mass, 2)} g/mol</small>`;
  document.title = `${nm} · 분자 실험실`;
}

/* ---------- 오른쪽: 분석 ---------- */
const degKo = (k, d) => {
  if (k === 'alcohol') return d === 0 ? 'R 없음 (메탄올)' : ['', '일차(1°)', '이차(2°)', '삼차(3°)'][d] || '';
  if (k === 'amine') return ['', '일차(1°)', '이차(2°)', '삼차(3°)'][d] || '';
  return '';
};
function renderAna() {
  const an = S.an, m = S.m, el = $('#p-ana');
  if (!an) { el.innerHTML = `<div class="card memo"><h3>시작하기</h3><p>왼쪽에서 <b>C</b>를 고르고 가운데 빈 곳을 누르면 메테인이 생겨요. 흰 공(수소)을 누를 때마다 탄소가 이어져요. 또는 <button class="link" data-tab="lib">22장 도감</button>에서 분자를 골라 보세요.</p></div>`; return; }
  const nm = an.name;
  let h = '';
  // 이름
  h += `<div class="card"><h3>이름 <span class="tag">IUPAC · 22장 규칙</span></h3>`;
  if (nm && nm.ok) {
    h += `<div class="nm">${esc(nm.ko)}</div><div class="nm-en">${esc(nm.en)}</div>`;
    if (nm.alt) h += `<p class="sub">다른 이름 · <b>${esc(nm.alt.ko)}</b> (${esc(nm.alt.en)})</p>`;
    if (nm.common) h += `<p class="sub">관용명 · <b>${esc(nm.common.ko)}</b> (${esc(nm.common.en)})</p>`;
    if (nm.chain) h += `<p class="sub">라벨을 <button class="link" data-act="chainlab">이름 번호</button>로 바꾸면 주 사슬 번호를 볼 수 있어요.</p>`;
  } else h += `<p class="sub">자동 이름을 만들 수 없어요 · ${esc(nm ? nm.why : '')}</p><p class="sub">이름 짓기는 줌달 22장 범위(사슬·고리 하나·벤젠 치환체, 22.4의 작용기)를 다뤄요.</p>`;
  h += `<dl class="kv"><dt>분자식</dt><dd>${an.formula.html}${an.comps > 1 ? ` <span class="tag warm">분자 ${an.comps}개</span>` : ''}</dd><dt>몰질량</dt><dd>${fmt(an.formula.mass, 2)} g/mol</dd>`;
  if (an.cls) {
    let g = '';
    if (an.cls.gen) g = ` <span class="tag ${an.cls.ok ? 'ok' : 'no'}">${an.cls.gen} ${an.cls.ok ? '✓' : '와 다름'} · n = ${an.cls.n}</span>`;
    h += `<dt>분류</dt><dd>${esc(an.cls.ko)}${g}</dd>`;
  }
  h += `</dl>`;
  if (an.cls && an.cls.note) h += `<p class="sub">${esc(an.cls.note)}</p>`;
  if (an.cls && an.cls.gen && !an.cls.ok && (an.cls.key === 'alkene' || an.cls.key === 'alkyne')) h += `<p class="sub">일반식은 다중 결합이 하나인 사슬형일 때 맞아요.</p>`;
  h += `</div>`;
  // 결합과 혼성
  const cc = an.cCount;
  h += `<div class="card"><h3>결합과 혼성</h3><div class="nums"><div><b>${an.sigma}</b><span>σ 결합</span></div><div><b>${an.pi}</b><span>π 결합</span></div><div><b>${an.rings.length}</b><span>고리</span></div></div>`;
  h += `<div class="chips2">${['sp3', 'sp2', 'sp'].filter(k => cc[k]).map(k => `<button type="button" class="chipb${S.hlKey === 'hyb:' + k ? ' on' : ''}" data-act="hl" data-v="hyb:${k}">${SUP[k]} 탄소 <small>${cc[k]}개 · ${MOL.IDEAL[k]}°</small></button>`).join('')}</div>`;
  const bt = an.bt, parts = [];
  if (bt.CC1) parts.push(`C–C ${bt.CC1}`); if (bt.CC2) parts.push(`C=C ${bt.CC2}`); if (bt.CC3) parts.push(`C≡C ${bt.CC3}`); if (bt.CCar) parts.push(`방향족 C–C ${bt.CCar}`);
  if (parts.length) h += `<p class="sub">${parts.join(' · ')}${bt.CCar ? ' (π 전자가 고리 전체에 퍼져 결합 길이가 모두 같아요)' : ''}</p>`;
  h += `<p class="sub">단일 = σ 1 · 이중 = σ 1 + π 1 · 삼중 = σ 1 + π 2</p></div>`;
  // 작용기
  const gs = an.groups.filter(g => !['alkene', 'alkyne'].includes(g.key));
  if (gs.length) {
    h += `<div class="card"><h3>작용기 <span class="dim sub">눌러서 위치 보기</span></h3><div class="chips2">`;
    gs.forEach((g, i) => {
      const d = degKo(g.key, g.deg);
      h += `<button type="button" class="chipb${S.hlKey === 'g:' + i ? ' on' : ''}" data-act="hl" data-v="g:${i}">${esc(g.ko)}${g.el ? ` (${g.el})` : ''}${d ? ` <small>${d}</small>` : ''}${g.out ? ' <small>범위 밖</small>' : ''}</button>`;
    });
    h += `</div>`;
    if (gs.some(g => g.key === 'alcohol')) h += `<p class="sub">알코올 1°·2°·3°: −OH가 붙은 <b>탄소</b>에 결합한 탄소 수</p>`;
    if (gs.some(g => g.key === 'amine')) h += `<p class="sub">아민 1°·2°·3°: <b>질소</b>에 결합한 탄소 수</p>`;
    const suf = [...new Set(gs.filter(g => g.suf).map(g => `${g.ko} ${g.suf}`))];
    if (suf.length) h += `<p class="sub">이름 끝: ${esc(suf.join(' · '))}</p>`;
    h += `</div>`;
  }
  // 이성질 · 고리
  const st = an.stereo.filter(s => !s.ring);
  if (st.length || an.rings.length) {
    h += `<div class="card"><h3>모양과 이성질</h3><ul class="list">`;
    st.forEach(s => {
      if (s.possible) h += `<li>C=C <span class="tag ${s.cis ? 'warm' : ''}">${s.cis ? '시스 (같은 쪽)' : '트랜스 (반대쪽)'}</span>${s.clear ? '' : '<span class="sub">기준 원자단이 둘 다 무거워 E/Z가 필요할 수 있어요(범위 밖)</span>'}<button type="button" class="btn sm v" data-act="flip" data-v="${s.k}">시스 ↔ 트랜스</button></li>`;
      else h += `<li>C=C <span class="sub">시스·트랜스 이성질체 없음 · 한쪽 탄소에 같은 기가 두 개</span></li>`;
    });
    an.rings.forEach((r, i) => {
      let note = '';
      if (r.arom) note = '방향족 · 평면 · 120°';
      else if (r.size === 3) note = '60° · 109.5°와 차이가 커서 불안정(각 무리)';
      else if (r.size === 4) note = '약 90° · 불안정(각 무리)';
      else if (r.size === 5) note = '거의 109.5° · 안정';
      h += `<li>${r.size}원 고리 <span class="sub">평균 결합각 ${fmt(r.angle, 1)}° ${note ? '· ' + note : ''}</span>${r.shape ? `<span class="tag ${r.shape.key === 'chair' ? 'ok' : 'warm'}">${r.shape.ko}</span>` : ''}${r.shape && (r.shape.key === 'chair' || r.shape.key === 'boat') ? `<button type="button" class="btn sm v" data-act="chair" data-v="${i}">의자형 ↔ 보트형</button>` : ''}</li>`;
    });
    h += `</ul>`;
    if (an.rings.some(r => r.shape && r.shape.key === 'boat')) h += `<p class="sub">보트형은 뱃머리 두 H가 가까워 반발해요 → 의자형이 더 안정(25 °C에서 99% 이상).</p>`;
    h += `</div>`;
  }
  // 고른 원자·결합
  if (S.sel >= 0 && S.sel < m.atoms.length) {
    const ai = MOL.atomInfo(m, S.sel), e = MOL.EL[ai.el];
    h += `<div class="card memo"><h3>고른 원자 · ${ai.el} <span class="dim sub">${e ? e.ko : ''}</span>${ai.q ? `<span class="tag warm">전하 ${ai.q > 0 ? '+' : ''}${ai.q}</span>` : ''}</h3><dl class="kv">`;
    if (ai.hyb) h += `<dt>혼성</dt><dd><b>${SUP[ai.hyb]}</b> · 이상적 결합각 ${ai.ideal}°${ai.lp ? ` · 고립 전자쌍 ${ai.lp}개` : ''}</dd>`;
    h += `<dt>결합</dt><dd>${ai.nb.map(n => `${ai.el}${n.o === 2 ? '=' : n.o === 3 ? '≡' : n.o === 1.5 ? '⋯' : '–'}${n.el} ${fmt(n.d, 2)} Å`).join('<br>') || '없음'}</dd>`;
    if (ai.angs.length) h += `<dt>결합각</dt><dd>${ai.angs.slice(0, 8).map(a => `${m.atoms[a.x].el}–${ai.el}–${m.atoms[a.y].el} ${fmt(a.deg, 1)}°`).join('<br>')}${ai.angs.length > 8 ? '<br>…' : ''}</dd>`;
    h += `</dl></div>`;
  } else if (S.selBond >= 0 && S.selBond < m.bonds.length) {
    const b = m.bonds[S.selBond], a1 = m.atoms[b.a], a2 = m.atoms[b.b], d = MOL.dist(a1.p, a2.p);
    const kind = { 1: '단일 결합 · σ 1개', 2: '이중 결합 · σ 1개 + π 1개', 3: '삼중 결합 · σ 1개 + π 2개', 1.5: '방향족 결합 · 단일과 이중의 중간' }[b.o];
    h += `<div class="card memo"><h3>고른 결합 · ${a1.el}–${a2.el}</h3><p>${kind}</p><p>길이 <b>${fmt(d, 3)} Å</b></p></div>`;
  }
  // 측정
  if (S.measure.length) {
    const P = S.measure.map(i => m.atoms[i].p), L = S.measure.map(i => m.atoms[i].el).join('–');
    let v = '';
    if (P.length === 1) v = '원자를 하나 더 누르세요';
    else if (P.length === 2) v = `거리 <b>${fmt(MOL.dist(P[0], P[1]), 3)} Å</b>`;
    else if (P.length === 3) v = `각 <b>${fmt(MOL.angle(P[0], P[1], P[2]), 1)}°</b> (가운데가 2번 원자)`;
    else v = `이면각 <b>${fmt(MOL.dihedral(P[0], P[1], P[2], P[3]), 1)}°</b>`;
    h += `<div class="card memo"><h3>측정 · ${L}</h3><p>${v}</p><button type="button" class="link" data-act="mclear">측정 지우기</button></div>`;
  }
  el.innerHTML = h;
}

/* ---------- 오른쪽: 도감 ---------- */
const FCACHE = new Map();
const formulaOf = s => { if (!FCACHE.has(s)) { try { FCACHE.set(s, MOL.formula(MOL.parseSmiles(s).m).text); } catch (e) { FCACHE.set(s, ''); } } return FCACHE.get(s); };
function renderLib() {
  let h = '';
  if (S.lib) {
    const g = DATA.LIB[S.lib.g], it = g.items[S.lib.i];
    h += `<div class="card memo"><h3>${esc(it.nm || it.n)} <span class="tag">${g.sec}</span></h3>`;
    if (it.x) h += `<p>${esc(it.x)}</p>`;
    if (it.bp != null) h += `<p class="sub">끓는점(참고값) <b>${it.bp} °C</b></p>`;
    h += `<p class="sub">${esc(g.note)}</p><p class="sub">가운데 모형을 바로 고쳐 볼 수 있어요. 고친 뒤 이름이 어떻게 바뀌는지 보세요.</p></div>`;
  }
  DATA.LIB.forEach((g, gi) => {
    h += `<details class="lib-sec"${S.lib ? (S.lib.g === gi ? ' open' : '') : (gi === 0 ? ' open' : '')}><summary><span class="tag">${g.sec}</span>${esc(g.t)}</summary><div class="items">`;
    g.items.forEach((it, ii) => {
      const on = S.lib && S.lib.g === gi && S.lib.i === ii;
      h += `<button type="button" class="lib-it${on ? ' on' : ''}" data-act="lib" data-g="${gi}" data-i="${ii}">${esc(it.nm || it.n)}${it.boat ? ' (보트형)' : it.key === 'chair' ? ' (의자형)' : ''}<small>${formulaOf(it.s)}${it.bp != null ? ` · ${it.bp} °C` : ''}</small></button>`;
    });
    h += `</div></details>`;
  });
  $('#p-lib').innerHTML = h;
}
function loadLib(gi, ii) {
  const it = DATA.LIB[gi].items[ii];
  try { loadMol(MOL.fromSmiles(it.s, it.boat ? { boat: true, noClean: true } : undefined), { lib: { g: gi, i: ii } }); status(`<b>${esc(it.nm || it.n)}</b>${josa(it.nm || it.n, '을', '를')} 불러왔어요. 끌어서 돌려 보세요.`); }
  catch (e) { status(esc(e.message), 'warn'); }
}

/* ---------- 오른쪽: 이성질체 찾기 ---------- */
const CKEY = new Map();
function chalData(c) {
  if (!CKEY.has(c.id)) CKEY.set(c.id, c.ans.map(s => { const m = MOL.fromSmiles(s); const n = MOL.nameOf(m); return { s, key: MOL.canonKey(m), name: n.ok ? n.ko : s, alt: n.ok && n.alt ? n.alt.ko : '' }; }));
  return CKEY.get(c.id);
}
function checkIso() {
  if (!S.chal || !S.an) return;
  const c = DATA.CHAL.find(x => x.id === S.chal), d = chalData(c), an = S.an;
  if (an.comps !== 1) return;
  if (an.formula.hill !== c.f) { S.verdict = { k: 'info', t: `지금 분자식은 ${an.formula.text}, 목표는 ${MOL.formula(MOL.parseSmiles(c.ans[0]).m).text}이에요.` }; return; }
  if (c.need === 'benzene' && !an.groups.some(g => g.key === 'benzene')) { S.verdict = { k: 'no', t: '분자식은 맞지만 이 문제는 벤젠 고리를 가진 것만 세요.' }; return; }
  const idx = d.findIndex(x => x.key === an.key);
  if (idx < 0) { S.verdict = { k: 'no', t: '분자식은 맞는데 목록에 없는 구조예요. 원자가를 다시 확인해 보세요.' }; return; }
  const got = S.found[c.id] || (S.found[c.id] = []);
  if (got.includes(idx)) S.verdict = { k: 'no', t: `이미 찾은 <b>${esc(d[idx].name)}</b>${josa(d[idx].name, '이에요', '예요')}. 돌리거나 뒤집어도 같은 분자예요.` };
  else {
    got.push(idx); saveFound();
    S.verdict = { k: 'ok', t: got.length === d.length ? `🎉 <b>${esc(d[idx].name)}</b>! ${d.length}개를 모두 찾았어요.` : `새 이성질체 <b>${esc(d[idx].name)}</b>! (${got.length}/${d.length})` };
  }
}
function renderIso() {
  let h = '';
  if (!S.chal) {
    h += `<div class="card memo"><h3>이성질체 찾기</h3><p>분자식이 같은 이성질체를 직접 조립해서 모두 찾아요. 분자식이 맞으면 자동으로 확인하고, 이미 찾은 것과 같은 분자인지도 알려 줘요.</p></div><div class="chal">`;
    DATA.CHAL.forEach(c => { const n = (S.found[c.id] || []).length; h += `<button type="button" class="lib-it" data-act="chal" data-v="${c.id}">${esc(c.t)}<small>${n}/${c.ans.length}${n === c.ans.length ? ' ✓' : ''}</small></button>`; });
    h += `</div>`;
  } else {
    const c = DATA.CHAL.find(x => x.id === S.chal), d = chalData(c), got = S.found[c.id] || [];
    h += `<div class="card"><h3>${esc(c.t)}</h3><p class="sub">힌트 · ${esc(c.hint)}</p><div class="bar"><i style="width:${100 * got.length / d.length}%"></i></div><p class="sub">${got.length} / ${d.length}개 찾음</p><ol class="found">`;
    d.forEach((x, i) => {
      const g = got.includes(i);
      h += `<li class="${g ? 'got' : ''}"><span class="n">${i + 1}</span>${g || S.reveal ? esc(x.name) + (x.alt ? ` <small class="sub">(${esc(x.alt)})</small>` : '') : '?'}${g || S.reveal ? `<button type="button" class="btn sm" data-act="chalshow" data-v="${i}">보기</button>` : ''}</li>`;
    });
    h += `</ol>`;
    if (S.verdict) h += `<div class="verdict ${S.verdict.k}">${S.verdict.t}</div>`;
    h += `<div class="row" style="display:flex;gap:6px;flex-wrap:wrap;margin-top:10px">
      <button type="button" class="btn sm primary" data-act="chalstart">메테인부터 새로 조립</button>
      <button type="button" class="btn sm" data-act="chalreveal">${S.reveal ? '정답 숨기기' : '정답 보기'}</button>
      <button type="button" class="btn sm" data-act="chalreset">처음부터</button>
      <button type="button" class="btn sm" data-act="chalback">다른 문제</button></div></div>`;
    h += `<p class="sub">C를 고르고 흰 공(수소)을 눌러 탄소를 이어요. 이중 결합은 <b>결합 차수</b> 도구, 고리는 왼쪽 <b>고리</b>로 만들어요. 시스·트랜스는 분석 칸의 <b>시스 ↔ 트랜스</b> 버튼으로 바꿔요.</p>`;
  }
  $('#p-iso').innerHTML = h;
}

/* ---------- 회전 막대 ---------- */
function renderRotbar() {
  const bar = $('#rotbar');
  if (S.tool !== 'rotate') { bar.hidden = true; return; }
  bar.hidden = false;
  if (S.rotBond < 0 || !S.m.bonds[S.rotBond]) { bar.innerHTML = '<span class="sub">돌릴 결합을 누르세요. 에테인·뷰테인의 C–C 결합을 돌려 보고, 이중 결합도 눌러 보세요.</span>'; return; }
  const k = S.rotBond, c = MOL.canRotate(S.m, k), b = S.m.bonds[k];
  if (!c.ok) {
    bar.innerHTML = `<span class="conf">${esc(c.msg)}</span>` + (b.o === 2 ? `<button type="button" class="btn sm" data-act="flip" data-v="${k}">π 결합을 끊고 180° 뒤집기 (시스 ↔ 트랜스)</button>` : '');
    return;
  }
  const t = MOL.bondTorsion(S.m, k), m = S.m;
  bar.innerHTML = `<label for="rot">이면각 ${m.atoms[t.x].el}–${m.atoms[t.a].el}–${m.atoms[t.b].el}–${m.atoms[t.y].el}</label>
    <input type="range" id="rot" min="-180" max="180" step="1" value="${Math.round(t.deg)}"><output id="rotv">${Math.round(t.deg)}°</output><span class="sub">단일 결합(σ)은 돌려도 결합이 끊어지지 않아요</span>`;
}

/* ---------- 오른쪽 칸 전체 ---------- */
function renderSide() {
  document.querySelectorAll('.stabs button').forEach(b => b.setAttribute('aria-selected', String(b.dataset.tab === S.tab)));
  ['ana', 'lib', 'iso'].forEach(k => { $('#p-' + k).hidden = S.tab !== k; });
  if (S.tab === 'ana') renderAna(); else if (S.tab === 'lib') renderLib(); else renderIso();
}
function syncViewer() {
  V.sel = new Set(S.sel >= 0 ? [S.sel] : []); V.selBond = S.tool === 'rotate' ? S.rotBond : S.selBond; V.measure = S.measure.slice(); V.hl = S.hl;
  const nm = S.an && S.an.name;
  V.chainNo = nm && nm.ok && nm.chain ? new Map(nm.chain.map((a, i) => [a, i + 1])) : null;
  cv.classList.toggle('aim', S.tool !== 'select');
  const cap = $('#vcap');
  if (V.labels === 'chain' && !V.chainNo) { cap.hidden = false; cap.textContent = '이 분자는 번호를 매길 주 사슬이 없어요'; }
  else if (S.an && S.an.rings.some(r => r.shape)) { const r = S.an.rings.find(x => x.shape); cap.hidden = false; cap.textContent = `${r.size}원 고리 · ${r.shape.ko}`; }
  else cap.hidden = true;
  V.draw();
}
// check: 사용자가 직접 고쳤을 때만 이성질체 찾기 채점 (도감·정답 보기·파일로 불러온 분자는 세지 않음)
function refresh(fit, check) {
  S.an = S.m.atoms.length ? MOL.analyze(S.m) : null;
  if (S.sel >= S.m.atoms.length) S.sel = -1;
  V.setMol(S.m, fit);
  if (check) checkIso();
  renderHead(); renderSide(); renderRotbar(); syncViewer();
  $('[data-act="undo"]').disabled = !S.hist.length; $('[data-act="redo"]').disabled = !S.fut.length;
}
function setTool(t, extra) {
  S.tool = t;
  if (t === 'elem') S.el = extra; if (t === 'frag') S.frag = extra;
  if (t !== 'measure') S.measure = [];
  if (t !== 'rotate') S.rotBond = -1;
  if ((t === 'elem' || t === 'frag') && !V.showH) { V.showH = true; $('#showH').checked = true; toast('수소를 눌러 붙이려고 수소 보기를 켰어요'); }
  renderPal(); toolHint(); renderRotbar(); syncViewer();
}

/* ---------- 파일 ---------- */
function download(name, text, type) {
  const blob = text instanceof Blob ? text : new Blob([text], { type: type || 'text/plain' });
  const a = document.createElement('a'); a.href = URL.createObjectURL(blob); a.download = name;
  document.body.appendChild(a); a.click(); setTimeout(() => { URL.revokeObjectURL(a.href); a.remove(); }, 500);
}
const baseName = () => { const n = S.an && S.an.name && S.an.name.ok ? S.an.name.en : (S.an ? S.an.formula.hill : 'molecule'); return n.replace(/[^\w\-]+/g, '_').replace(/^_+|_+$/g, '') || 'molecule'; };
let saveFmt = 'gjf';
function openSave() {
  if (!S.m.atoms.length) { toast('저장할 분자가 없어요'); return; }
  const q = S.m.atoms.reduce((s, a) => s + (a.q || 0), 0);
  $('#charge').value = q; $('#mult').value = MOL.electrons(S.m) % 2 ? 2 : 1;
  $('#route').value = $('#routePreset').value; $('#fname').value = baseName();
  syncSaveFmt(); $('#saveDlg').showModal();
}
function syncSaveFmt() {
  document.querySelectorAll('#fmtSeg button').forEach(b => b.setAttribute('aria-pressed', String(b.dataset.fmt === saveFmt)));
  $('#gjfOpts').hidden = saveFmt !== 'gjf';
  $('#saveNote').textContent = saveFmt === 'gjf' ? 'Gaussian 입력 파일이에요. GaussView나 Gaussian에서 열어 바로 계산할 수 있어요. 이 앱은 계산을 하지 않아요.' : saveFmt === 'xyz' ? '원소와 좌표만 담는 가장 단순한 형식이에요. 대부분의 분자 프로그램이 읽어요.' : '결합 정보까지 담는 MDL MOL(V2000) 형식이에요. 벤젠 고리는 케쿨레 구조로 저장돼요.';
}
function doSave() {
  const name = ($('#fname').value.trim() || 'molecule').replace(/\.(gjf|xyz|mol)$/i, ''), title = S.an && S.an.name && S.an.name.ok ? S.an.name.en : name;
  if (saveFmt === 'gjf') download(name + '.gjf', MOL.toGJF(S.m, { route: $('#route').value, charge: +$('#charge').value || 0, mult: Math.max(1, +$('#mult').value || 1), title, chk: name + '.chk' }));
  else if (saveFmt === 'xyz') download(name + '.xyz', MOL.toXYZ(S.m, title));
  else download(name + '.mol', MOL.toMOL(S.m, title));
  $('#saveDlg').close(); toast(`${name}.${saveFmt}로 저장했어요`);
}
function openFile(file) {
  const rd = new FileReader();
  rd.onload = () => {
    try {
      const t = String(rd.result), ext = (file.name.split('.').pop() || '').toLowerCase();
      let m;
      if (ext === 'xyz') m = MOL.fromXYZ(t);
      else if (ext === 'mol' || ext === 'sdf') m = MOL.fromMOL(t);
      else if (ext === 'gjf' || ext === 'com') m = MOL.fromGJF(t);
      else if (/^\s*\d+\s*$/.test(t.split(/\r?\n/)[0])) m = MOL.fromXYZ(t);
      else m = MOL.fromGJF(t);
      loadMol(m); status(`<b>${esc(file.name)}</b> 파일을 열었어요 · 원자 ${m.atoms.length}개. 결합은 원자 사이 거리로 추정했어요.`, 'good');
    } catch (e) { status(`파일을 열 수 없어요 · ${esc(e.message)}`, 'warn'); }
  };
  rd.readAsText(file);
}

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
    case 'clean': if (S.m.atoms.length) { const c = MOL.clone(S.m); MOL.clean(c, { iters: 2000 }); commit(c); status('결합 길이와 결합각을 혼성에 맞는 값으로 정리했어요', 'good'); } break;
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
    case 'flip': modify(c => MOL.flipDouble(c, +v), { msg: 'π 결합을 끊었다가 반대쪽으로 다시 만든 셈이에요. 실온에서는 저절로 일어나지 않아요.' }); break;
    case 'chair': { const r = S.an.rings[+v]; modify(c => MOL.toggleChair(c, r.atoms), { noClean: true }); break; }
    case 'chainlab': $('#labels').value = 'chain'; V.labels = 'chain'; syncViewer(); break;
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
    case 'png': if (!S.m.atoms.length) toast('그릴 분자가 없어요'); else V.toPNG(blob => { if (blob) download(baseName() + '.png', blob); else toast('3D 보기를 쓸 수 없어 PNG로 저장하지 못했어요'); }); break;
  }
});
document.addEventListener('submit', e => {
  if (e.target.id !== 'smiForm') return;
  e.preventDefault();
  const s = $('#smiIn').value.trim(); if (!s) return;
  try { loadMol(MOL.fromSmiles(s)); status(`SMILES <b>${esc(s)}</b>로 만들었어요`, 'good'); } catch (err) { status(esc(err.message), 'warn'); }
});
$('#rotbar').addEventListener('pointerdown', e => { if (e.target.id === 'rot') { S.hist.push(MOL.clone(S.m)); S.fut = []; } });
$('#rotbar').addEventListener('input', e => {
  if (e.target.id !== 'rot') return;
  const v = +e.target.value; MOL.setTorsion(S.m, S.rotBond, v);
  $('#rotv').textContent = v + '°';
  V.porbCache = null; V.draw();
});
$('#rotbar').addEventListener('change', e => { if (e.target.id === 'rot') { S.an = MOL.analyze(S.m); renderHead(); renderSide(); syncViewer(); } });
$('#showH').addEventListener('change', e => { V.showH = e.target.checked; V.draw(); });
$('#porb').addEventListener('change', e => { V.porb = e.target.checked; V.porbCache = null; V.draw(); if (V.porb) status('파란·주황 아령이 p 오비탈이에요. 이웃 p 오비탈이 나란히 겹친 곳이 π 결합이에요.'); });
$('#labels').addEventListener('change', e => { V.labels = e.target.value; syncViewer(); });
$('#file').addEventListener('change', e => { const f = e.target.files[0]; if (f) openFile(f); e.target.value = ''; });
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
viewDrop.addEventListener('drop', e => { e.preventDefault(); const f = e.dataTransfer.files[0]; if (f) openFile(f); });
if (window.matchMedia) window.matchMedia('(prefers-color-scheme: dark)').addEventListener('change', () => R3.redrawAll());

/* ---------- 시작 ---------- */
R3.refreshTheme();
renderPal();
document.querySelector('#styleSeg [data-v="ball"]').setAttribute('aria-pressed', 'true');
document.querySelectorAll('#styleSeg button:not([data-v="ball"])').forEach(b => b.setAttribute('aria-pressed', 'false'));
const start = DATA.LIB.findIndex(g => g.sec === '22.2');
loadMol(MOL.fromSmiles('C/C=C\\C'), { lib: { g: start, i: DATA.LIB[start].items.findIndex(x => x.n === '시스-2-뷰텐') } });
S.hist = [];
refresh(true);
toolHint();
// 계산 작업자 (M0: 뼈대만. 무거운 계산이 생기면 여기로 보낸다)
const compute = createCompute();
window.MLAB = { S, V, MOL, R3, compute, refresh };   // 콘솔에서 살펴보기용
