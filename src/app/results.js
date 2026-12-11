/* app/results.js — 오른쪽 '계산 결과' 칸: 결과 파일 열기·합치기와 요약
   · 파일 형식은 내용으로 알아본다(qc/index.js detect). 여러 파일을 한꺼번에 열면 같은 분자끼리 합친다.
   · 결과의 대표 구조(마지막 구조)를 v1 분자로 바꿔 3D에 올린다(S.resMol). 분석·이름·측정·저장은 v1 그대로.
   · 결과 위에 그리는 것(최적화 단계, 진동, 표면, 전하, 쌍극자)은 지금 3D 분자가 S.resMol일 때만 보인다.
     사용자가 분자를 고치면 S.m이 새 객체가 되어 저절로 꺼지고, 되돌리기로 돌아오면 다시 보인다.
   화면 글자는 i18n 표에서(test/i18n.test.js가 이 폴더의 한국어 문자열을 막는다). */
import * as Q from '../qc/index.js';
import { t } from '../i18n/index.js';

const MINUS = '−';
const sgn = (v, d) => (v < 0 ? MINUS : '') + Math.abs(v).toFixed(d);
const signed = v => (v > 0 ? '+' : v < 0 ? MINUS : '') + Math.abs(v);
// v1 구조 파일로만 여는 형식과, 지금 결과에 더하기만 하는 형식
const ADDON = new Set(['cube', 'vibspectrum', 'g98']);

export function createResults(ctx) {
  const { S, $, esc, status, engText, loadMol, renderSide, readV1 } = ctx;
  const live = () => !!(S.res && S.resMol && S.m === S.resMol);

  /* ---------- 열기 ---------- */
  async function openFiles(list) {
    const files = [...list];
    if (!files.length) return;
    status(() => t('st.reading'));
    const texts = await Promise.all(files.map(f => f.text().then(tx => ({ name: f.name, tx }), e => ({ name: f.name, e }))));
    const rs = [], v1 = [], errs = [];
    for (const it of texts) {
      if (it.e) { errs.push(it); continue; }
      try {
        const r = Q.parseResult(it.name, it.tx, { asResult: files.length > 1 });
        if (r) rs.push(r); else v1.push(it);
      } catch (e) { errs.push({ name: it.name, e }); }
    }
    const errText = () => errs.map(x => t('st.openErrFile', { file: esc(x.name), msg: esc(engText(x.e) || String(x.e)) })).join('<br>');
    // 결과 파일이 없으면 v1처럼 구조 파일 하나를 연다
    if (!rs.length) {
      if (v1.length) {
        const it = v1[0];
        try { const m = readV1(it.name, it.tx); loadMol(m); const n = m.atoms.length; status(() => t('st.opened', { file: esc(it.name), n }) + (errs.length ? '<br>' + errText() : ''), 'good'); }
        catch (e) { status(() => t('st.openErr', { msg: esc(engText(e)) }), 'warn'); }
      } else if (errs.length) status(() => (errs.length === 1 ? t('st.openErr', { msg: esc(engText(errs[0].e) || String(errs[0].e)) }) : errText()), 'warn');
      return;
    }
    // cube·vibspectrum·g98.out만 열었고 지금 결과와 원자가 같으면 지금 결과에 더한다
    const addTo = S.res && rs.every(r => ADDON.has(r.format)) && rs.every(r => !r.atoms || sameAtoms(S.res.atoms, r.atoms));
    const { res, extra } = Q.mergeResults(addTo ? [S.res, ...rs] : rs);
    if (!res.atoms && S.m.atoms.length) Q.withGeometry(res, S.m.atoms);
    const names = res.files.map(esc).join(', ');
    const skip = extra.length ? '<br>' + t('st.resSkip', { files: extra.map(r => esc(r.files.join(', '))).join(', ') }) : '';
    const fail = errs.length ? '<br>' + errText() : '';
    S.res = res;
    S.tab = 'res';
    if (addTo && res.atoms && S.resMol && S.resMol.atoms.length === res.atoms.length) {
      renderSide(); ctx.syncViewer();
      status(() => t('st.resAdded', { files: esc(rs.map(r => r.files.join(', ')).join(', ')) }) + skip + fail, 'good');
      return;
    }
    if (res.atoms) {
      S.resMol = Q.resultMol(res);
      loadMol(S.resMol);
      const n = res.atoms.length;
      status(() => t('st.resOpened', { files: names, n }) + skip + fail, 'good');
    } else {
      S.resMol = null;
      renderSide(); ctx.syncViewer();
      status(() => t('st.resNoGeom', { files: names }) + skip + fail, 'warn');
    }
  }
  const sameAtoms = (a, b) => !a || !b || (a.length === b.length && a.every((x, i) => x.z === b[i].z));

  /* ---------- 칸 그리기 ---------- */
  function render() {
    const el = $('#p-res');
    const R = S.res;
    if (!R) { el.innerHTML = `<div class="card memo"><h3>${t('res.introTitle')}</h3><p>${t('res.introBody')}</p><p class="sub">${t('res.introNote')}</p></div>`; return; }
    let h = '';
    if (R.atoms && !live()) h += `<div class="card memo"><p>${t('res.offNote')}</p><button type="button" class="btn sm" data-act="resback">${t('res.back')}</button></div>`;
    h += summaryCard(R);
    el.innerHTML = h;
  }

  function summaryCard(R) {
    const s = Q.summary(R), E = R.energy, rows = [];
    const row = (k, v) => rows.push(`<dt>${k}</dt><dd>${v}</dd>`);
    if (R.program) row(t('res.program'), esc(R.program + (R.version ? ' ' + R.version : '')));
    if (R.method || R.basisSet) row(t('res.method'), esc([R.method, R.basisSet].filter(Boolean).join(' / ')));
    if (R.atoms) row(t('res.atoms'), t('res.atomsV', { n: R.atoms.length }));
    if (R.charge != null) row(t('res.chargeMult'), R.mult != null ? t('res.chargeMultV', { q: signed(R.charge), m: R.mult }) : t('res.chargeV', { q: signed(R.charge) }));
    if (E.total != null) row(t('res.energy'), `${sgn(E.total, 6)} E<sub>h</sub>`);
    if (E.mp2 != null && E.scf != null) row(t('res.scf'), `${sgn(E.scf, 6)} E<sub>h</sub>`);
    if (E.zpeCorr != null) row(t('res.zpe'), `${sgn(E.zpeCorr, 6)} E<sub>h</sub> <span class="sub">(${(E.zpeCorr * Q.KCAL).toFixed(2)} kcal/mol)</span>`);
    if (E.h != null) row(t('res.h'), `${sgn(E.h, 6)} E<sub>h</sub>`);
    if (E.g != null) row(t('res.g'), `${sgn(E.g, 6)} E<sub>h</sub>`);
    if (R.opt) {
      const n = R.frames.length, k = R.opt.converged ? 'res.optYes' : R.opt.converged === false ? 'res.optNo' : 'res.optSteps';
      row(t('res.opt'), `<span class="tag ${R.opt.converged ? 'ok' : R.opt.converged === false ? 'no' : ''}">${t(k, { n })}</span>`);
    }
    if (R.stationary != null) row(t('res.stationary'), t(R.stationary ? 'res.stationaryYes' : 'res.stationaryNo'));
    if (R.normal != null) row(t('res.end'), `<span class="tag ${R.normal ? 'ok' : 'no'}">${t(R.normal ? 'res.endOk' : 'res.endBad')}</span>`);
    if (s.homo) row('HOMO', `${sgn(s.homo.e * Q.EV, 2)} eV`);
    if (s.lumo) row('LUMO', `${sgn(s.lumo.e * Q.EV, 2)} eV`);
    if (s.gap != null) row(t('res.gap'), `${s.gap.toFixed(2)} eV`);
    let h = `<div class="card"><h3>${t('res.summary')} <span class="tag">${t('fmt.' + R.format)}</span></h3>`;
    h += `<p class="sub">${t('res.files', { files: esc(R.files.join(', ')) })}</p>`;
    h += `<dl class="kv res">${rows.join('')}</dl>`;
    if (R.warnings.length) h += `<ul class="warns">${R.warnings.map(w => `<li>${t('res.warn.' + w.code, w.params)}</li>`).join('')}</ul>`;
    if (R.atoms) h += `<p class="sub">${t('res.bondsNote')}</p>`;
    h += `<div class="row"><button type="button" class="btn sm" data-act="resclose">${t('res.close')}</button></div></div>`;
    return h;
  }

  /* ---------- 단추 ---------- */
  function act(a) {
    switch (a) {
      case 'resback': if (S.resMol) { loadMol(S.resMol); S.tab = 'res'; renderSide(); } return true;
      case 'resclose': S.res = null; S.resMol = null; renderSide(); ctx.syncViewer(); return true;
    }
    return false;
  }

  return { openFiles, render, act, live };
}
