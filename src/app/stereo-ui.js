/* app/stereo-ui.js — 입체화학 카드: R/S·E/Z, 카이랄·메소, 입체 이성질체 수, 뒤집기, 기준 분자와 비교 */
import { t } from '../i18n/index.js';

export function stereoSection(ctx) {
  const { S, MOL, esc, loadMol, modify, renderSide, syncViewer, status } = ctx;
  let ref = null;   // 비교 기준 분자
  const atom = i => `${S.m.atoms[i].el}<sub>${i + 1}</sub>`;
  function body() {
    const m = S.m;
    const l = MOL.stereoLabels(m), sum = MOL.stereoSummary(m);
    let h = '';
    if (l.centers.length) h += `<p class="sub">${t('st3.centers')}</p><ul class="olist">${l.centers.map(c => `<li><button type="button" class="link" data-act="stAtom" data-v="${c.i}">${atom(c.i)}</button> <span class="tag">${c.rs}</span> <span class="sub">${c.order.map(j => m.atoms[j].el).join(' &gt; ')}</span> <button type="button" class="btn sm v" data-act="stFlip" data-v="${c.i}">${t('st3.flip')}</button></li>`).join('')}</ul>`;
    if (l.bonds.length) h += `<p class="sub">${t('st3.bonds')}</p><ul class="olist">${l.bonds.map(b => `<li><button type="button" class="link" data-act="stBond" data-v="${b.high.join(',')}">${atom(b.a)}=${atom(b.b)}</button> <span class="tag">${b.ez}</span> <button type="button" class="btn sm v" data-act="flip" data-v="${b.k}">${t('st3.flip')}</button></li>`).join('')}</ul>`;
    if (!l.centers.length && !l.bonds.length) h += `<p class="sub">${t('st3.noLabel')}</p>`;
    if (sum) {
      h += `<dl class="kv"><dt>${t('st3.kind')}</dt><dd><b>${t(sum.meso ? 'st3.meso' : sum.chiral ? 'st3.chiral' : 'st3.achiral')}</b></dd><dt>${t('st3.count')}</dt><dd>${t('st3.countV', { n: sum.total, p: sum.pairs, a: sum.achiralCount, meso: sum.mesoCount })}</dd></dl>`;
    } else h += `<p class="sub">${t('st3.tooBig')}</p>`;
    h += `<div class="orow"><button type="button" class="btn sm" data-act="stMirror">${t('st3.mirror')}</button><button type="button" class="btn sm" data-act="stRef">${t(ref ? 'st3.refReset' : 'st3.ref')}</button></div>`;
    if (ref) {
      const r = MOL.relation(ref, m);
      h += `<div class="verdict ${r === 'same' ? 'ok' : 'info'}">${t('st3.rel.' + (r || 'unknown'), { name: esc(MOL.formula(ref).text) })}</div>`;
    }
    h += `<p class="sub dim">${t('st3.note')}</p>`;
    return h;
  }
  const mark = list => { S.hlKey = 'org'; S.hl = new Set(list); syncViewer(); };
  return {
    id: 'stereo',
    body,
    acts: {
      stAtom: b => mark([+b.dataset.v]),
      stBond: b => mark(b.dataset.v.split(',').map(Number)),
      stFlip: b => {
        const i = +b.dataset.v;
        const c = MOL.clone(S.m);
        if (!MOL.invertCenter(c, i)) { status(() => t('st3.cantFlip'), 'warn'); return; }
        modify(x => { x.atoms = c.atoms; return { ok: true, focus: i }; }, { noClean: true, msg: () => t('st3.flipped') });
      },
      stMirror: () => { loadMol(MOL.mirrorMol(S.m)); status(() => t('st3.mirrored'), 'good'); },
      stRef: () => { ref = ref ? null : MOL.clone(S.m); renderSide(); },
    },
  };
}
