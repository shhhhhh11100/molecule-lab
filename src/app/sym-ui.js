/* app/sym-ui.js — 점군·대칭 카드: 점군 판정, 대칭 요소 목록과 3D 표시, VSEPR 예제 */
import { t } from '../i18n/index.js';

const sub = s => s.replace(/^([CDS])(\d+|∞)?(.*)$/, (m, a, b, c) => `${a}<sub>${(b || '') + c}</sub>`).replace(/^([TOIK])(.+)$/, '$1<sub>$2</sub>');

export function symSection(ctx) {
  const { S, V, MOL, loadMol, status } = ctx;
  let tol = 0.25, show = null;   // show: 'all' | 'axis:i' | 'plane:i' | null
  function mark(pg) {
    if (!show || !pg) { V.symEl = null; V.draw(); return; }
    const els = [];
    pg.axes.forEach((a, i) => { if (show === 'all' || show === 'axis:' + i) els.push({ type: 'axis', dir: a.dir, label: 'C' + (a.n === Infinity ? '∞' : a.n) }); });
    // S축: 따로 고르면 S만, 모두 보기에서 Cₙ 축과 겹치면 이름표를 합친다 (C3/S6)
    pg.sAxes.forEach((a, i) => {
      if (show !== 'all' && show !== 'saxis:' + i) return;
      const same = show === 'all' && els.find(e => e.type === 'axis' && Math.abs(e.dir[0] * a.dir[0] + e.dir[1] * a.dir[1] + e.dir[2] * a.dir[2]) > 0.97);
      if (same) same.label += '/S' + a.n; else els.push({ type: 'saxis', dir: a.dir, label: 'S' + a.n });
    });
    pg.planes.forEach((p, i) => { if (show === 'all' || show === 'plane:' + i) els.push({ type: 'plane', normal: p.normal, label: 'σ' + (p.kind || '') }); });
    if (pg.inversion && (show === 'all' || show === 'inv')) els.push({ type: 'center', label: 'i' });
    V.symEl = { mol: S.m, center: pg.center, list: els }; V.draw();
  }
  let pg = null;
  function body() {
    pg = MOL.pointGroup(S.m, tol);
    let h = '';
    if (!pg) h += `<p class="sub">${t('sym.tooBig')}</p>`;
    else {
      h += `<div class="nm pg">${sub(pg.group)}</div>`;
      const btn = (key, label) => `<button type="button" class="chipb" data-act="symShow" data-v="${key}" aria-pressed="${show === key}">${label}</button>`;
      const items = [
        ...pg.axes.map((a, i) => btn('axis:' + i, `C<sub>${a.n === Infinity ? '∞' : a.n}</sub>`)),
        ...pg.sAxes.map((a, i) => btn('saxis:' + i, `S<sub>${a.n}</sub>`)),
        ...pg.planes.map((p, i) => btn('plane:' + i, `σ<sub>${p.kind || ''}</sub>`)),
        ...(pg.inversion ? [btn('inv', 'i')] : []),
      ];
      const s = pg.sAxes.map(a => `S<sub>${a.n}</sub>`);
      h += pg.linear ? `<p class="sub">${t('sym.linear')}</p>` : '';
      h += items.length ? `<div class="orow">${btn('all', t('sym.all'))}${items.join('')}</div>` : `<p class="sub">${t('sym.none')}</p>`;
      if (s.length) h += `<p class="sub">${t('sym.improper', { list: s.join(', ') })}</p>`;
      const chiral = /^(C\d*|D\d+|T|O|I|C1)$/.test(pg.group);
      const polar = /^(C1|Cs|C\d+|C\d+v|C∞v)$/.test(pg.group);
      h += `<p class="sub">${t(polar ? 'sym.polar' : 'sym.nonpolar')} ${t(chiral ? 'sym.chiral' : 'sym.achiral')}</p>`;
    }
    h += `<label class="fld"><span>${t('sym.tol')}</span><select id="symTol">${[0.1, 0.25, 0.5].map(v => `<option value="${v}"${v === tol ? ' selected' : ''}>${v} Å</option>`).join('')}</select></label>`;
    h += `<p class="sub">${t('sym.examples')}</p><div class="orow">${Object.keys(MOL.SHAPES).map(k => `<button type="button" class="chipb" data-act="symEx" data-v="${k}">${k.replace(/\d/g, d => '₀₁₂₃₄₅₆₇₈₉'[+d])}</button>`).join('')}</div>`;
    h += `<p class="sub dim">${t('sym.note')}</p>`;
    mark(pg);
    return h;
  }
  document.getElementById('p-ana').addEventListener('change', e => { if (e.target.id !== 'symTol') return; tol = +e.target.value; show = null; e.target.closest('.org-body').innerHTML = body(); });
  return {
    id: 'sym', body,
    close: () => { show = null; V.symEl = null; V.draw(); },
    acts: {
      symShow: b => { const k = b.dataset.v; show = show === k ? null : k; b.closest('.org-body').innerHTML = body(); },
      symEx: b => { show = null; loadMol(MOL.shapeMol(b.dataset.v)); status(() => t('sym.loaded', { name: b.dataset.v })); },
    },
  };
}
