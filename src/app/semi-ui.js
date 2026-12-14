/* app/semi-ui.js — '반경험' 탭: 휘켈 π MO(이 탭에 준위 도표와 계수 크기 로브), 확장 휘켈·AM1·PM3(계산 결과 탭으로)
   계산은 작업자(worker/semi.js)가 한다. 결과 탭에서는 오비탈 준위·등치면·밀도 위 ESP·전하·쌍극자·(최적화면) 단계 재생을 쓴다. */
import { t, has } from '../i18n/index.js';

const MINUS = '−';
const sg = (v, d) => (v < -0.5 * 10 ** -d ? MINUS : '') + Math.abs(v).toFixed(d);
const sigOf = m => m.atoms.map(a => a.el + (a.q || '')).join(',') + '|' + m.bonds.map(b => `${b.a}-${b.b}:${b.o}`).join(',') + '|' + m.atoms.map(a => a.p.map(x => x.toFixed(3)).join(',')).join(';');
// α + xβ 글자 (x는 β 단위)
const ab = x => (Math.abs(x) < 5e-4 ? 'α' : `α ${x > 0 ? '+' : MINUS} ${Math.abs(x).toFixed(3)}β`);

export function createSemi(ctx) {
  const { S, V, MOL, $, esc, status, engText, compute, RES, renderSide } = ctx;
  const U = { job: null, kind: null, prog: 0, method: 'AM1', mult: 0, opt: false, hk: null, sys: 0, mo: -1 };
  const el = () => $('#p-semi');
  const snap = () => { RES.settle(); return MOL.clone(S.m); };
  const label = (m, i) => m.atoms[i].el + (i + 1);
  const errText = e => (e && e.code && has('semi.err.' + e.code) ? t('semi.err.' + e.code, e.params) : esc(engText(e) || String(e && e.message || e)));
  const formal = m => m.atoms.reduce((s, a) => s + (a.q || 0), 0);

  /* ---------- 작업 ---------- */
  function run(kind) {
    if (U.job || !S.m.atoms.length) return;
    const mol = snap(), sig = sigOf(mol);
    let task, args;
    if (kind === 'huckel') { task = 'semi.huckel'; args = { mol }; }
    else if (kind === 'eht') { task = 'semi.eht'; args = { mol }; }
    else { task = 'semi.nddo'; args = { mol, method: U.method, mult: U.mult || undefined, opt: U.opt }; }
    U.kind = kind === 'nddo' && U.opt ? 'opt' : kind; U.prog = 0;
    const job = compute.run(task, args, { onProgress: v => { U.prog = v; paint(); } });
    U.job = job;
    render();
    job.done.then(out => {
      if (U.job !== job) return;
      U.job = null;
      if (kind === 'huckel') {
        U.hk = { out, mol, sig, normals: new Map(out.normals) }; U.sys = 0; U.mo = -1; lobes();
        status(() => (out.systems.length ? t('semi.st.huckel', { n: out.systems.length }) : t('semi.hNone')), out.systems.length ? 'good' : 'warn');
        render();
        return;
      }
      RES.openComputed(out, 'sum');
      const s = out.semi;
      if (kind === 'eht') status(() => t('semi.st.eht', { e: sg(s.Etot, 2), n: s.nel }), 'good');
      else if (out.opt) status(() => t('semi.st.opt', { m: s.method, hof: sg(s.hof, 2), n: s.optIter }) + (out.opt.converged ? '' : ' ' + t('ff.st.notConv')), out.opt.converged && s.converged ? 'good' : 'warn');
      else status(() => t('semi.st.nddo', { m: s.method, hof: sg(s.hof, 2), n: s.iter }) + (s.converged ? '' : ' ' + t('semi.st.notConv')), s.converged ? 'good' : 'warn');
    }).catch(e => {
      if (U.job !== job) return;
      U.job = null;
      if (e && e.code === 'cancelled') status(() => t('ff.st.cancelled'));
      else status(() => t('semi.st.fail', { msg: errText(e) }), 'warn');
      render();
    });
  }
  function cancel() { if (U.job) { U.job.cancel(); U.job = null; status(() => t('ff.st.cancelled')); render(); } }

  // 휘켈 MO 로브: 고른 π 계의 고른 오비탈 (분자가 바뀌었으면 끈다)
  function lobes() {
    const H = U.hk, sys = H && H.out.systems[U.sys];
    if (!sys || U.mo < 0 || sigOf(S.m) !== H.sig) { if (V.moLobes) { V.moLobes = null; V.draw(); } return; }
    V.moLobes = sys.atoms.map((a, i) => ({ atom: a, n: H.normals.get(a) || [0, 0, 1], c: sys.C[U.mo][i] }));
    V.draw();
  }

  /* ---------- 그리기 ---------- */
  function paint() {
    const b = $('#semiProgBar'), s = $('#semiProgTxt');
    if (b) b.style.width = Math.round(U.prog * 100) + '%';
    if (s) s.textContent = t('semi.running.' + U.kind, { p: Math.round(U.prog * 100) });
  }
  // 휘켈 준위 도표: 세로축 x (위가 높은 에너지 = 작은 x, β < 0)
  function levelSVG(sys) {
    const x = sys.x, n = x.length, W = 360, H = Math.min(330, 120 + 26 * n), T = 14, B = 14, L = 92, Rr = 300;
    let lo = Math.min(...x), hi = Math.max(...x); if (hi - lo < 1) { lo -= 0.5; hi += 0.5; }
    const Y = v => T + (v - lo) / (hi - lo) * (H - T - B);   // x가 클수록 아래(낮은 에너지)
    let g = `<line class="ax" x1="${L - 8}" y1="${T}" x2="${L - 8}" y2="${H - B}"/>`;
    g += `<text class="lab" transform="translate(11 ${H / 2}) rotate(-90)" text-anchor="middle">${t('semi.hAxis')}</text>`;
    const groups = []; for (let k = 0; k < n; k++) { const q = groups[groups.length - 1]; if (q && Math.abs(x[k] - x[q[0]]) < 1e-6) q.push(k); else groups.push([k]); }
    for (const q of groups) {
      const y = Y(x[q[0]]), w = (Rr - L - (q.length - 1) * 8) / q.length;
      g += `<text class="tk" x="${L - 12}" y="${(y + 4).toFixed(1)}" text-anchor="end">${ab(x[q[0]])}</text>`;
      q.forEach((k, j) => {
        const x0 = L + j * (w + 8), o = sys.occ[k], on = U.mo === k;
        g += `<g class="lvl${o > 1e-9 ? ' occ' : ''}${on ? ' on' : ''}" data-act="semiMO" data-v="${k}"><rect class="hit" x="${x0.toFixed(1)}" y="${(y - 7).toFixed(1)}" width="${w.toFixed(1)}" height="14"/><line x1="${x0.toFixed(1)}" y1="${y.toFixed(1)}" x2="${(x0 + w).toFixed(1)}" y2="${y.toFixed(1)}"/>`;
        if (o > 1e-9) g += `<text class="el" x="${(x0 + w / 2).toFixed(1)}" y="${(y - 3).toFixed(1)}" text-anchor="middle">${Math.abs(o - 2) < 1e-9 ? '↑↓' : Math.abs(o - 1) < 1e-9 ? '↑' : +o.toFixed(2)}</text>`;
        g += `<title>${t('semi.hMoTitle', { n: k + 1, e: ab(x[k]), o: +o.toFixed(2) })}</title></g>`;
      });
      const tag = q.includes(sys.homo) ? 'HOMO' : q.includes(sys.lumo) ? 'LUMO' : '';
      if (tag) g += `<text class="tk mo-tag" x="${Rr + 6}" y="${(y + 4).toFixed(1)}">${tag}</text>`;
    }
    return `<svg class="chart mo" viewBox="0 0 ${W} ${H}" role="img" aria-label="${t('semi.hAria')}"><desc>${t('semi.hAria')}</desc>${g}</svg>`;
  }
  function huckelCard(m) {
    let h = `<div class="card"><h3>${t('semi.hTitle')}</h3><p class="sub">${t('semi.hIntro')}</p>`;
    h += `<div class="ctl wrap"><button type="button" class="btn sm primary" data-act="semiRun" data-v="huckel"${!m.atoms.length || U.job ? ' disabled' : ''}>${t('semi.hRun')}</button>${V.moLobes ? `<button type="button" class="btn sm" data-act="semiLobesOff">${t('semi.hLobesOff')}</button>` : ''}</div>`;
    const H = U.hk;
    if (H) {
      const stale = sigOf(m) !== H.sig, o = H.out;
      if (stale) h += `<p class="sub">${t('semi.stale')}</p>`;
      else if (!o.systems.length) h += `<p class="sub">${t('semi.hNone')}</p>`;
      else {
        if (o.systems.length > 1) h += `<div class="seg wide" role="group" aria-label="${t('semi.hSystems')}">${o.systems.map((s, i) => `<button type="button" data-act="semiSys" data-v="${i}" aria-pressed="${U.sys === i}">${t('semi.hSys', { i: i + 1, n: s.atoms.length })}</button>`).join('')}</div>`;
        const sys = o.systems[U.sys], A = sys.atoms;
        h += levelSVG(sys);
        h += `<p class="cap">${t('semi.hCap')}</p>`;
        h += `<dl class="kv res">`;
        h += `<dt>${t('semi.hAtoms')}</dt><dd>${A.map(i => label(m, i)).join(' ')}</dd>`;
        h += `<dt>${t('semi.hElec')}</dt><dd>${sys.n}</dd>`;
        h += `<dt>${t('semi.hEpi')}</dt><dd>${sys.Epi.a}α ${sys.Epi.b < 0 ? MINUS : '+'} ${Math.abs(sys.Epi.b).toFixed(3)}β</dd>`;
        if (sys.deloc != null) h += `<dt>${t('semi.hDeloc')}</dt><dd>${sg(sys.deloc, 3)}β <span class="sub">${t('semi.hDelocNote', { n: sys.nLoc })}</span></dd>`;
        if (sys.homo >= 0 && sys.lumo >= 0 && sys.lumo !== sys.homo) h += `<dt>${t('semi.hGap')}</dt><dd>${(sys.x[sys.homo] - sys.x[sys.lumo]).toFixed(3)}|β|</dd>`;
        if (sys.ring) h += `<dt>${t('semi.hRing')}</dt><dd>${t(sys.ring.aromatic === '4n+2' ? 'semi.hArom' : sys.ring.aromatic === '4n' ? 'semi.hAnti' : 'semi.hOdd', { s: sys.ring.size, n: sys.n })}</dd>`;
        h += `</dl>`;
        if (sys.degenerate) h += `<p class="sub warnline">${t('semi.hDegen')}</p>`;
        if (sys.kinds.some(k => k !== 'C' && k !== 'C+' && k !== 'C-')) h += `<p class="sub">${t('semi.hHetero')}</p>`;
        if (U.mo >= 0) {
          const c = sys.C[U.mo];
          h += `<p><b>${t('semi.hMo', { n: U.mo + 1, e: ab(sys.x[U.mo]) })}</b></p><p class="sub">${A.map((a, i) => `<span class="nw">${label(m, a)} ${sg(c[i], 3)}</span>`).join(' · ')}</p><p class="sub">${t('semi.hLobeNote')}</p>`;
        } else h += `<p class="sub">${t('semi.hPick')}</p>`;
        // π 전하·결합 차수
        h += `<table class="otab"><thead><tr><th>${t('semi.hAtom')}</th><th>${t('semi.hDens')}</th><th>${t('semi.hQ')}</th><th>${t('semi.hFree')}</th></tr></thead><tbody>${A.map((a, i) => `<tr><th>${label(m, a)}</th><td>${sys.dens[i].toFixed(3)}</td><td>${sg(sys.charges[i], 3)}</td><td>${sys.free[i] == null ? '' : sys.free[i].toFixed(3)}</td></tr>`).join('')}</tbody></table>`;
        h += `<table class="otab"><thead><tr><th>${t('semi.hBond')}</th><th>${t('semi.hOrder')}</th></tr></thead><tbody>${sys.bonds.map(b => `<tr><th>${label(m, b.a)}–${label(m, b.b)}</th><td>${b.p.toFixed(3)}</td></tr>`).join('')}</tbody></table>`;
      }
      if (!stale && o.skipped.length) h += `<p class="sub">${t('semi.hSkipped', { a: o.skipped.map(i => label(m, i)).join(', ') })}</p>`;
    }
    return h + `</div>`;
  }
  function render() {
    const root = el(); if (!root || root.hidden) return;
    const m = S.m, n = m.atoms.length, dis = !n || U.job ? ' disabled' : '';
    if (U.hk && sigOf(m) !== U.hk.sig && V.moLobes) { V.moLobes = null; V.draw(); }
    let h = `<div class="card memo"><h3>${t('semi.title')}</h3><p>${t('semi.intro')}</p><p class="sub">${t('semi.approx')}</p></div>`;
    if (!n) h += `<p class="sub">${t('ff.empty')}</p>`;
    h += huckelCard(m);
    // 확장 휘켈
    h += `<div class="card"><h3>${t('semi.eTitle')}</h3><p class="sub">${t('semi.eIntro')}</p>`;
    h += `<div class="ctl wrap"><button type="button" class="btn sm primary" data-act="semiRun" data-v="eht"${dis}>${t('semi.eRun')}</button></div></div>`;
    // AM1·PM3
    h += `<div class="card"><h3>${t('semi.nTitle')}</h3><p class="sub">${t('semi.nIntro')}</p>`;
    h += `<div class="seg" role="group" aria-label="${t('semi.nMethod')}">${['AM1', 'PM3'].map(k => `<button type="button" data-act="semiMethod" data-v="${k}" aria-pressed="${U.method === k}">${k}</button>`).join('')}</div>`;
    h += `<div class="rrow"><span>${t('semi.nCharge')}</span><b>${formal(m) > 0 ? '+' : formal(m) < 0 ? MINUS : ''}${Math.abs(formal(m))}</b> <span class="sub">${t('semi.nChargeNote')}</span></div>`;
    h += `<div class="rrow"><label for="semiMult">${t('semi.nMult')}</label><select id="semiMult">${[0, 1, 2, 3].map(v => `<option value="${v}"${U.mult === v ? ' selected' : ''}>${v ? t('semi.mult.' + v) : t('semi.mult.auto')}</option>`).join('')}</select></div>`;
    h += `<label class="chk"><input type="checkbox" id="semiOpt"${U.opt ? ' checked' : ''}> ${t('semi.nOpt')}</label>`;
    h += `<div class="ctl wrap"><button type="button" class="btn sm primary" data-act="semiRun" data-v="nddo"${dis}>${t('semi.nRun', { m: U.method })}</button></div>`;
    h += `<p class="sub">${t('semi.nNote')}</p></div>`;
    if (U.job) h += `<div class="card"><div class="prog"><i id="semiProgBar" style="width:${Math.round(U.prog * 100)}%"></i></div><div class="ctl"><span class="sub" id="semiProgTxt">${t('semi.running.' + U.kind, { p: Math.round(U.prog * 100) })}</span><button type="button" class="btn sm" data-act="semiCancel">${t('res.cancel')}</button></div></div>`;
    root.innerHTML = h;
  }

  const acts = {
    semiRun: b => run(b.dataset.v),
    semiCancel: () => cancel(),
    semiMethod: b => { U.method = b.dataset.v; render(); },
    semiSys: b => { U.sys = +b.dataset.v; U.mo = -1; lobes(); render(); },
    semiMO: b => { const k = +b.dataset.v; U.mo = U.mo === k ? -1 : k; lobes(); render(); },
    semiLobesOff: () => { U.mo = -1; lobes(); render(); },
  };
  function act(name, b) { if (!acts[name]) return false; acts[name](b); return true; }
  el().addEventListener('change', e => {
    if (e.target.id === 'semiMult') U.mult = +e.target.value;
    else if (e.target.id === 'semiOpt') U.opt = e.target.checked;
  });
  // 다른 탭으로 가면 휘켈 로브를 끈다(p 오비탈 보기와 섞이지 않게)
  function leave() { if (V.moLobes) { V.moLobes = null; U.mo = -1; V.draw(); } }
  return { render, act, leave, get busy() { return !!U.job; } };
}
