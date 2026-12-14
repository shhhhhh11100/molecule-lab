/* app/ab-ui.js — '비경험 계산' 탭: HF·B3LYP, 기저 STO-3G·3-21G·6-31G(d), 한 점·구조 최적화·진동수(계산 결과 탭으로)
   계산은 작업자(worker/ab.js → src/ab/)가 한다. 기저 함수 수는 화면에서 바로 센다(한계를 넘으면 단추를 끈다). */
import { t, has } from '../i18n/index.js';
import { BASIS_NAMES, countBasis, abLimit, abCost, AB_MAX_ATOMS } from '../ab/basis.js';

const MINUS = '−';
const sg = (v, d) => (v < -0.5 * 10 ** -d ? MINUS : '') + Math.abs(v).toFixed(d);
const TASKS = ['sp', 'opt', 'freq', 'optfreq'];

export function createAb(ctx) {
  const { S, MOL, $, esc, status, engText, compute, RES } = ctx;
  const U = { job: null, task: 'sp', prog: 0, method: 'HF', basis: 'STO-3G', mult: 0, run: null };
  const el = () => $('#p-ab');
  const snap = () => { RES.settle(); return MOL.clone(S.m); };
  const errText = e => (e && e.code && has('ab.err.' + e.code) ? t('ab.err.' + e.code, e.params) : esc(engText(e) || String(e && e.message || e)));
  const formal = m => m.atoms.reduce((s, a) => s + (a.q || 0), 0);
  // 기저 함수 수 (기저가 없는 원소면 그 원소)
  function size(m) {
    try { return { n: countBasis(m.atoms, U.basis) }; } catch (e) { return { err: e }; }
  }
  // 대강 걸리는 시간 글자 (컴퓨터에 따라 몇 배 다르다)
  function costText(n, m) {
    const s = abCost(U.method, U.task, n, m.atoms.length);
    if (s < 5) return t('ab.cost.fast');
    if (s < 90) return t('ab.cost.sec', { s: Math.max(10, Math.round(s / 10) * 10) });
    return t('ab.cost.min', { m: Math.round(s / 60) }) + (s > 600 ? ' ' + t('ab.cost.long') : '');
  }

  function run() {
    if (U.job || !S.m.atoms.length) return;
    const mol = snap();
    const args = { mol, method: U.method, basis: U.basis, mult: U.mult || undefined, task: U.task };
    U.run = { method: U.method, basis: U.basis, task: U.task }; U.prog = 0;
    const job = compute.run('ab.run', args, { onProgress: v => { U.prog = v; paint(); } });
    U.job = job;
    render();
    job.done.then(out => {
      if (U.job !== job) return;
      U.job = null;
      RES.openComputed(out, out.vib ? 'vib' : 'sum');
      const a = out.ab, good = a.converged && (!out.opt || out.opt.converged);
      status(() => {
        let msg = t('ab.st.done', { m: esc(out.method), b: esc(a.basis), e: sg(a.energy, 6), n: a.iter });
        if (out.opt) msg += ' ' + t(out.opt.converged ? 'ab.st.opt' : 'ab.st.optNo', { n: a.optIter });
        if (out.vib) msg += ' ' + t('ab.st.freq', { n: out.vib.freq.filter(f => f < -20).length });
        return msg;
      }, good ? 'good' : 'warn');
    }).catch(e => {
      if (U.job !== job) return;
      U.job = null;
      if (e && e.code === 'cancelled') status(() => t('ff.st.cancelled'));
      else status(() => t('ab.st.fail', { msg: errText(e) }), 'warn');
      render();
    });
  }
  function cancel() { if (U.job) { U.job.cancel(); U.job = null; status(() => t('ff.st.cancelled')); render(); } }

  function paint() {
    const b = $('#abProgBar'), s = $('#abProgTxt');
    if (b) b.style.width = Math.round(U.prog * 100) + '%';
    if (s) s.textContent = t('ab.running.' + U.run.task, { p: Math.round(U.prog * 100) });
  }
  const seg = (label, act, list, cur, txt = k => k) => `<div class="seg" role="group" aria-label="${label}">${list.map(k => `<button type="button" data-act="${act}" data-v="${k}" aria-pressed="${cur === k}">${txt(k)}</button>`).join('')}</div>`;

  function render() {
    const root = el(); if (!root || root.hidden) return;
    const m = S.m, nat = m.atoms.length;
    let h = `<div class="card memo"><h3>${t('ab.title')}</h3><p>${t('ab.intro')}</p><p class="sub">${t('ab.approx')}</p></div>`;
    if (!nat) h += `<p class="sub">${t('ff.empty')}</p>`;
    h += `<div class="card"><h3>${t('ab.setup')}</h3>`;
    h += `<div class="rrow"><span>${t('ab.method')}</span>${seg(t('ab.method'), 'abMethod', ['HF', 'B3LYP'], U.method)}</div>`;
    h += `<p class="sub">${t('ab.methodNote.' + U.method)}</p>`;
    h += `<div class="rrow"><span>${t('ab.basis')}</span>${seg(t('ab.basis'), 'abBasis', BASIS_NAMES, U.basis)}</div>`;
    h += `<p class="sub">${t('ab.basisNote.' + U.basis.replace(/\W/g, ''))}</p>`;
    h += `<div class="rrow"><span>${t('semi.nCharge')}</span><b>${formal(m) > 0 ? '+' : formal(m) < 0 ? MINUS : ''}${Math.abs(formal(m))}</b> <span class="sub">${t('semi.nChargeNote')}</span></div>`;
    h += `<div class="rrow"><label for="abMult">${t('semi.nMult')}</label><select id="abMult">${[0, 1, 2, 3].map(v => `<option value="${v}"${U.mult === v ? ' selected' : ''}>${v ? t('ab.mult.' + v) : t('semi.mult.auto')}</option>`).join('')}</select></div>`;
    h += `<div class="rrow"><span>${t('ab.task')}</span></div>${seg(t('ab.task'), 'abTask', TASKS, U.task, k => t('ab.task.' + k))}`;
    // 크기·한계
    let ok = nat > 0 && !U.job;
    if (nat) {
      const z = size(m), lim = abLimit(U.method, U.task);
      if (z.err) { ok = false; h += `<p class="sub warnline">${errText(z.err)}</p>`; }
      else if (nat > AB_MAX_ATOMS) { ok = false; h += `<p class="sub warnline">${t('ab.err.abTooBig', { n: nat, max: AB_MAX_ATOMS })}</p>`; }
      else if (z.n > lim) { ok = false; h += `<p class="sub warnline">${t('ab.err.abTooBigBasis', { n: z.n, max: lim })}</p>`; }
      else h += `<p class="sub">${t('ab.size', { n: z.n, max: lim })} ${costText(z.n, m)}</p>`;
    }
    h += `<div class="ctl wrap"><button type="button" class="btn sm primary" data-act="abRun"${ok ? '' : ' disabled'}>${t('ab.run', { m: U.method, b: U.basis })}</button></div>`;
    h += `<p class="sub">${t('ab.note')}</p></div>`;
    if (U.job) h += `<div class="card"><div class="prog"><i id="abProgBar" style="width:${Math.round(U.prog * 100)}%"></i></div><div class="ctl"><span class="sub" id="abProgTxt">${t('ab.running.' + U.run.task, { p: Math.round(U.prog * 100) })}</span><button type="button" class="btn sm" data-act="abCancel">${t('res.cancel')}</button></div></div>`;
    root.innerHTML = h;
  }

  const acts = {
    abRun: () => run(),
    abCancel: () => cancel(),
    abMethod: b => { U.method = b.dataset.v; render(); },
    abBasis: b => { U.basis = b.dataset.v; render(); },
    abTask: b => { U.task = b.dataset.v; render(); },
  };
  function act(name, b) { if (!acts[name]) return false; acts[name](b); return true; }
  el().addEventListener('change', e => { if (e.target.id === 'abMult') U.mult = +e.target.value; });
  return { render, act, get busy() { return !!U.job; } };
}
