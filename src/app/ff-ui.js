/* app/ff-ui.js — '역장' 탭: MMFF94 구조 최적화·진동수(IR)·형태 이성질체 찾기·이면각 스캔
   계산은 작업자(worker/ff.js)가 한다. 최적화·진동수 결과는 계산 결과 탭(results.js)으로 보내 단계 재생·진동 움직임·IR을 쓴다.
   형태 목록과 스캔 곡선은 이 탭에 두고, 누르면 그 구조를 3D에 놓는다(되돌리기로 돌아갈 수 있다). */
import { t } from '../i18n/index.js';
import * as Q from '../qc/index.js';
import { rotors } from '../ff/conf.js';

const MINUS = '−';
const sg = (v, d) => (v < 0 ? MINUS : '') + Math.abs(v).toFixed(d);
const sigOf = m => m.atoms.map(a => a.el + (a.q || '')).join(',') + '|' + m.bonds.map(b => `${b.a}-${b.b}:${b.o}`).join(',');

export function createFF(ctx) {
  const { S, V, MOL, $, esc, status, engText, commit, compute, RES, renderSide } = ctx;
  const F = { job: null, kind: null, prog: 0, conf: null, confSel: -1, scan: null, scanSel: -1, step: 10 };
  const el = () => $('#p-ff');
  const snap = () => { RES.settle(); return MOL.clone(S.m); };
  const label = (m, i) => m.atoms[i].el + (i + 1);

  // 스캔할 이면각: 회전 도구로 고른 결합, 없으면 가운데에 가까운 돌릴 수 있는 결합, 그것도 없으면 휘는 고리의 결합
  function scanQuad(m) {
    if (!m.atoms.length) return null;
    const A = MOL.adj(m), heavy = i => m.atoms[i].el !== 'H';
    const ringOf = (a, b) => (S.an && S.an.rings || []).find(r => r.atoms.includes(a) && r.atoms.includes(b) && !r.arom);
    const quadFor = (a, b) => {
      const r = ringOf(a, b);
      if (r) {
        const R = r.atoms, n = R.length, ia = R.indexOf(a), ib = R.indexOf(b);
        if (Math.abs(ia - ib) !== 1 && Math.abs(ia - ib) !== n - 1) return null;
        const dir = (ib - ia + n) % n === 1 ? 1 : -1;
        return [R[(ia - dir + n) % n], a, b, R[(ib + dir + n) % n]];
      }
      const pick = (i, not) => { const l = A[i].map(x => x.j).filter(j => j !== not); l.sort((x, y) => heavy(y) - heavy(x)); return l[0]; };
      const x = pick(a, b), y = pick(b, a);
      return x == null || y == null ? null : [x, a, b, y];
    };
    if (S.rotBond >= 0 && m.bonds[S.rotBond]) { const b = m.bonds[S.rotBond]; return { q: quadFor(b.a, b.b), picked: true }; }
    const R = rotors(m, A).filter(r => heavy(r.a) && heavy(r.b));
    if (R.length) {
      const nHeavy = m.atoms.filter((a, i) => heavy(i)).length;
      const bal = r => { const s = r.side.filter(heavy).length; return Math.abs(nHeavy - 2 * s); };
      R.sort((p, q) => bal(p) - bal(q));
      return { q: quadFor(R[0].a, R[0].b), picked: false };
    }
    const ring = (S.an && S.an.rings || []).find(r => !r.arom && r.atoms.length >= 5);
    if (ring) return { q: quadFor(ring.atoms[0], ring.atoms[1]), picked: false };
    return null;
  }

  /* ---------- 작업 ---------- */
  function run(kind) {
    if (F.job || !S.m.atoms.length) return;
    const mol = snap(), sig = sigOf(mol);
    let task, args;
    if (kind === 'opt') { task = 'ff.opt'; args = { mol, keep: 60 }; }
    else if (kind === 'freq') { task = 'ff.freq'; args = { mol }; }
    else if (kind === 'conf') { task = 'ff.conf'; args = { mol, window: 10 }; }
    else {
      const sq = scanQuad(mol);
      if (!sq || !sq.q) { status(() => t('ff.scanNone'), 'warn'); return; }
      task = 'ff.scan'; args = { mol, quad: sq.q, step: F.step };
    }
    F.kind = kind; F.prog = 0;
    const job = compute.run(task, args, { onProgress: v => { F.prog = v; paint(); } });
    F.job = job;
    render();
    job.done.then(out => {
      if (F.job !== job) return;
      F.job = null;
      if (kind === 'opt' || kind === 'freq') {
        const res = Q.ffResult(mol, out, kind);
        RES.openComputed(res, kind === 'opt' ? 'opt' : 'vib');
        const e = sg(out.E, 2);
        if (kind === 'opt') status(() => t('ff.st.opt', { e, n: out.iter }) + (out.converged ? '' : ' ' + t('ff.st.notConv')), out.converged ? 'good' : 'warn');
        else status(() => t('ff.st.freq', { e, n: out.freq.length, i: out.nImag }), out.nImag ? 'warn' : 'good');
        return;
      }
      if (kind === 'conf') { F.conf = { out, mol, sig }; F.confSel = -1; status(() => t('ff.st.conf', { n: out.conformers.length }), 'good'); }
      else { F.scan = { out, mol, sig, quad: args.quad }; F.scanSel = -1; status(() => t('ff.st.scan', { n: out.points.length }), 'good'); }
      render();
    }).catch(e => {
      if (F.job !== job) return;
      F.job = null;
      if (e && e.code === 'cancelled') status(() => t('ff.st.cancelled'));
      else status(() => t('ff.st.fail', { msg: esc(engText(e) || String(e && e.message || e)) }), 'warn');
      render();
    });
  }
  function cancel() { if (F.job) { F.job.cancel(); F.job = null; status(() => t('ff.st.cancelled')); render(); } }
  // 목록·곡선의 구조를 3D에 놓기 (분자가 바뀌었으면 안 놓는다)
  function place(rec, x) {
    if (sigOf(S.m) !== rec.sig) { render(); return; }
    const c = MOL.clone(rec.mol);
    c.atoms.forEach((a, i) => { a.p = [x[3 * i], x[3 * i + 1], x[3 * i + 2]]; });
    commit(c);
  }

  /* ---------- 그리기 ---------- */
  function paint() {
    const b = $('#ffProgBar'), s = $('#ffProgTxt');
    if (b) b.style.width = Math.round(F.prog * 100) + '%';
    if (s) s.textContent = t('ff.running.' + F.kind, { p: Math.round(F.prog * 100) });
  }
  function scanChart(sc) {
    const P = sc.out.points, W = 360, H = 180, L = 44, Rm = 12, T = 10, B = 36;
    const xs = P.map(p => p.target), lo = Math.min(...xs), hi = Math.max(...xs), ys = P.map(p => p.dE), ymax = Math.max(1, ...ys) * 1.08;
    const X = v => L + (sc.out.ring ? (v - xs[0]) / (xs[xs.length - 1] - xs[0] || 1) : (v - lo) / (hi - lo || 1)) * (W - L - Rm), Y = v => T + (1 - v / ymax) * (H - T - B);
    let g = `<line class="ax" x1="${L}" y1="${T}" x2="${L}" y2="${H - B}"/><line class="ax" x1="${L}" y1="${H - B}" x2="${W - Rm}" y2="${H - B}"/>`;
    const st = ymax > 12 ? 4 : ymax > 6 ? 2 : 1;
    for (let v = 0; v <= ymax; v += st) g += `<line class="grid" x1="${L}" y1="${Y(v).toFixed(1)}" x2="${W - Rm}" y2="${Y(v).toFixed(1)}"/><text class="tk" x="${L - 5}" y="${(Y(v) + 4).toFixed(1)}" text-anchor="end">${v}</text>`;
    const xt = sc.out.ring ? [xs[0], (xs[0] + xs[xs.length - 1]) / 2, xs[xs.length - 1]] : [-180, -120, -60, 0, 60, 120, 180];
    for (const v of xt) g += `<text class="tk" x="${X(v).toFixed(1)}" y="${H - B + 14}" text-anchor="middle">${sg(Math.round(v), 0)}°</text>`;
    g += `<text class="lab" x="${(L + W - Rm) / 2}" y="${H - 2}" text-anchor="middle">${t('ff.scanX')}</text>`;
    g += `<text class="lab" transform="translate(11 ${(T + H - B) / 2}) rotate(-90)" text-anchor="middle">${t('ff.scanY')}</text>`;
    if (F.scanSel >= 0) g += `<line class="cur" x1="${X(xs[F.scanSel]).toFixed(1)}" y1="${T}" x2="${X(xs[F.scanSel]).toFixed(1)}" y2="${H - B}"/>`;
    g += `<polyline fill="none" stroke="#1c7ed6" stroke-width="2" points="${P.map((p, i) => `${X(xs[i]).toFixed(1)},${Y(p.dE).toFixed(1)}`).join(' ')}"/>`;
    P.forEach((p, i) => { g += `<circle cx="${X(xs[i]).toFixed(1)}" cy="${Y(p.dE).toFixed(1)}" r="3" fill="#1c7ed6"/>`; });
    const wd = Math.max(6, (W - L - Rm) / P.length);
    P.forEach((p, i) => { g += `<rect class="hit" data-act="ffScanPt" data-v="${i}" x="${(X(xs[i]) - wd / 2).toFixed(1)}" y="${T}" width="${wd.toFixed(1)}" height="${H - T - B}"><title>${sg(p.phi, 0)}° · ${p.dE.toFixed(2)} kcal/mol</title></rect>`; });
    return `<svg class="chart" viewBox="0 0 ${W} ${H}" role="img" aria-label="${t('ff.scanAria')}"><desc>${t('ff.scanAria')}</desc>${g}</svg>`;
  }
  // 에너지가 같은 형태(거울상·대칭으로 같은 것)는 한 줄로 묶는다
  function groups(list) {
    const G = [];
    list.forEach((c, k) => { const g = G.find(x => Math.abs(x.dE - c.dE) < 0.01); if (g) { g.ks.push(k); g.pop += c.pop; } else G.push({ dE: c.dE, E: c.E, pop: c.pop, ks: [k] }); });
    return G;
  }
  function render() {
    const root = el(); if (!root || root.hidden) return;
    const m = S.m, n = m.atoms.length;
    let h = `<div class="card memo"><h3>${t('ff.title')}</h3><p>${t('ff.intro')}</p><p class="sub">${t('ff.approx')}</p></div>`;
    h += `<div class="card"><h3>${t('ff.runTitle')}</h3>`;
    if (!n) h += `<p class="sub">${t('ff.empty')}</p>`;
    const dis = !n || F.job ? ' disabled' : '';
    h += `<div class="ctl wrap"><button type="button" class="btn sm primary" data-act="ffRun" data-v="opt"${dis}>${t('ff.opt')}</button><button type="button" class="btn sm" data-act="ffRun" data-v="freq"${dis}>${t('ff.freq')}</button><button type="button" class="btn sm" data-act="ffRun" data-v="conf"${dis}>${t('ff.conf')}</button><button type="button" class="btn sm" data-act="ffRun" data-v="scan"${dis}>${t('ff.scan')}</button></div>`;
    h += `<p class="sub">${t('ff.runNote')}</p>`;
    if (F.job) h += `<div class="prog"><i id="ffProgBar" style="width:${Math.round(F.prog * 100)}%"></i></div><div class="ctl"><span class="sub" id="ffProgTxt">${t('ff.running.' + F.kind, { p: Math.round(F.prog * 100) })}</span><button type="button" class="btn sm" data-act="ffCancel">${t('res.cancel')}</button></div>`;
    h += `</div>`;
    // 이면각 스캔
    {
      const sq = n ? scanQuad(m) : null;
      h += `<div class="card"><h3>${t('ff.scanTitle')}</h3>`;
      h += `<p class="sub">${sq && sq.q ? t(sq.picked ? 'ff.scanPicked' : 'ff.scanAuto', { d: sq.q.map(i => label(m, i)).join('–') }) : t('ff.scanHow')}</p>`;
      h += `<div class="rrow"><label for="ffStep">${t('ff.step')}</label><select id="ffStep">${[5, 10, 15, 30].map(v => `<option value="${v}"${F.step === v ? ' selected' : ''}>${v}°</option>`).join('')}</select></div>`;
      const sc = F.scan;
      if (sc) {
        const stale = sigOf(m) !== sc.sig, P = sc.out.points;
        h += `<p class="sub"><b>${sc.quad.map(i => label(sc.mol, i)).join('–')}</b> · ${t(sc.out.ring ? 'ff.scanRing' : 'ff.scanFree')}</p>`;
        h += scanChart(sc);
        const top = P.reduce((b, p, i) => (p.dE > P[b].dE ? i : b), 0);
        h += `<p class="cap">${t('ff.scanCap', { max: P[top].dE.toFixed(2), at: sg(P[top].phi, 0) })}</p>`;
        if (F.scanSel >= 0) { const p = P[F.scanSel]; h += `<p class="sub">${t('ff.scanNow', { phi: sg(p.phi, 1), e: p.dE.toFixed(2) })}</p>`; }
        h += `<p class="sub">${stale ? t('ff.stale') : t('ff.scanNote')}</p>`;
      }
      h += `</div>`;
    }
    // 형태 이성질체
    if (F.conf) {
      const C = F.conf, o = C.out, stale = sigOf(m) !== C.sig, G = groups(o.conformers);
      h += `<div class="card"><h3>${t('ff.confTitle', { n: o.conformers.length })}</h3>`;
      h += `<p class="sub">${t(o.systematic ? 'ff.confSys' : 'ff.confRand', { s: o.nStart, r: o.nRot, g: o.nRing })}${o.rejected ? ' ' + t('ff.confRej', { n: o.rejected }) : ''}</p>`;
      h += `<div class="vhead ff"><span>#</span><span>${t('ff.dE')}</span><span>${t('ff.pop')}</span><span></span></div><div class="vlist">`;
      G.forEach((g, gi) => {
        const on = g.ks.includes(F.confSel);
        h += `<button type="button" class="vrow ff" aria-pressed="${on}" data-act="ffConf" data-v="${g.ks[on ? (g.ks.indexOf(F.confSel) + 1) % g.ks.length : 0]}"${stale ? ' disabled' : ''}><span>${gi + 1}</span><span>${g.dE.toFixed(2)}</span><span>${(g.pop * 100).toFixed(1)}%</span><span>${g.ks.length > 1 ? t('ff.same', { n: g.ks.length }) : ''}</span></button>`;
      });
      h += `</div><p class="sub">${stale ? t('ff.stale') : t('ff.confNote')}</p></div>`;
    }
    root.innerHTML = h;
  }

  const acts = {
    ffRun: b => run(b.dataset.v),
    ffCancel: () => cancel(),
    ffConf: b => { const k = +b.dataset.v; F.confSel = k; place(F.conf, F.conf.out.conformers[k].x); S.tab = 'ff'; renderSide(); },
    ffScanPt: b => { const k = +b.dataset.v; F.scanSel = k; place(F.scan, F.scan.out.points[k].x); S.tab = 'ff'; renderSide(); },
  };
  function act(name, b) { if (!acts[name]) return false; acts[name](b); return true; }
  el().addEventListener('change', e => { if (e.target.id === 'ffStep') F.step = +e.target.value; });
  return { render, act, get busy() { return !!F.job; } };
}
