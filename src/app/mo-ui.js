/* app/mo-ui.js — 이원자 분자 MO 도표 탭 */
import { t } from '../i18n/index.js';

const SUBS = '₀₁₂₃₄₅₆₇₈₉';
export const PRESETS = [['H', 'H', 0], ['He', 'He', 0], ['Li', 'Li', 0], ['B', 'B', 0], ['C', 'C', 0], ['N', 'N', 0], ['O', 'O', 0], ['O', 'O', -1], ['F', 'F', 0], ['Ne', 'Ne', 0], ['C', 'O', 0], ['N', 'O', 0], ['C', 'N', -1]];
const chargeText = q => (q ? (Math.abs(q) > 1 ? Math.abs(q) : '') + (q > 0 ? '⁺' : '⁻') : '').replace('2', '²');
export const species = (a, b, q) => (a === b ? a + SUBS[2] : a + b) + chargeText(q);
const dataKey = (a, b, q) => (a === b ? a + '2' : a + b) + (q ? (Math.abs(q) > 1 ? '^' + Math.abs(q) : '') + (q > 0 ? '+' : '-') : '');
const label = s => s.replace(/(\d)([sp])$/, '<tspan class="sm" dy="4">$1$2</tspan>');

function diagram(r, aria) {
  const W = 320, H = 330, top = 24, bottom = 300, max = r.levels.some(l => l.y > 2) ? 7 : 2;
  const Y = v => bottom - (v / max) * (bottom - top);
  const line = (x, y, w) => `<line class="ln" x1="${x}" y1="${y}" x2="${x + w}" y2="${y}"/>`;
  const arrows = (x, y, n) => (n ? `<text class="e" x="${x}" y="${y - 3}" text-anchor="middle">${n === 2 ? '↑↓' : '↑'}</text>` : '');
  let h = `<svg class="mo" viewBox="0 0 ${W} ${H}" role="img" aria-label="${aria}">`;
  // 원자 궤도 (양쪽): 2s·2p 또는 1s
  const period1 = max === 2;
  const ao = (el, v, x) => {
    const list = period1 ? [['1s', 1, 1, v]] : [['2s', 0.8, 1, Math.min(2, v)], ['2p', 4.6, 3, Math.max(0, v - 2)]];
    let s = `<text class="el" x="${x + 24}" y="${H - 6}" text-anchor="middle">${el}</text>`;
    for (const [name, e, deg, n] of list) {
      const y = Y(e), w = deg === 3 ? 18 : 28, x0 = x + 24 - (deg * (w + 3)) / 2;
      for (let i = 0; i < deg; i++) { const k = n > deg + i ? 2 : n > i ? 1 : 0; s += line(x0 + i * (w + 3), y, w) + arrows(x0 + i * (w + 3) + w / 2, y, k); }
      s += `<text class="lb" x="${x + 24}" y="${y + 16}" text-anchor="middle">${name}</text>`;
    }
    return s;
  };
  h += ao(r.a, r.valence[0], 4) + ao(r.b, r.valence[1], W - 56);
  for (const l of r.levels) {
    const y = Y(l.y), w = 28, x0 = W / 2 - (l.deg * (w + 4)) / 2;
    l.orbitals.forEach((n, i) => { h += line(x0 + i * (w + 4), y, w) + arrows(x0 + i * (w + 4) + w / 2, y, n); });
    h += `<text class="lb${l.bonding < 0 ? ' anti' : ''}" x="${W / 2}" y="${y + 15}" text-anchor="middle">${label(l.label)}</text>`;
  }
  return h + '</svg>';
}
export function createMO(ctx) {
  const { MOL } = ctx;
  let a = 'O', b = 'O', q = 0;
  const el = () => document.getElementById('p-mo');
  function render() {
    const r = MOL.diatomic(a, b, q);
    const sel = (id, v, list, f) => `<select id="${id}">${list.map(x => `<option value="${x}"${x === v ? ' selected' : ''}>${f ? f(x) : x}</option>`).join('')}</select>`;
    let h = `<div class="card memo"><h3>${t('mo.title')}</h3><p>${t('mo.intro')}</p><div class="orow">${PRESETS.map(p => `<button type="button" class="chipb" data-act="moPick" data-v="${p.join(',')}" aria-pressed="${p[0] === a && p[1] === b && p[2] === q}">${species(...p)}</button>`).join('')}</div>`;
    h += `<div class="frow"><label class="fld"><span>${t('mo.atom1')}</span>${sel('moA', a, MOL.MO_ELEMENTS)}</label><label class="fld"><span>${t('mo.atom2')}</span>${sel('moB', b, MOL.MO_ELEMENTS)}</label><label class="fld"><span>${t('mo.charge')}</span>${sel('moQ', q, [-2, -1, 0, 1, 2], v => (v > 0 ? '+' + v : v))}</label></div></div>`;
    if (!r) h += `<p class="sub">${t('mo.cant')}</p>`;
    else {
      const data = MOL.DIATOMIC_DATA[dataKey(a, b, q)] || MOL.DIATOMIC_DATA[dataKey(b, a, q)];
      h += `<div class="card"><h3>${species(a, b, q)}</h3>${diagram(r, t('mo.aria', { name: species(a, b, q) }))}<dl class="kv">`;
      h += `<dt>${t('mo.config')}</dt><dd>${r.levels.filter(l => l.n).map(l => `(${l.label})<sup>${l.n}</sup>`).join(' ')}</dd>`;
      h += `<dt>${t('mo.order')}</dt><dd><b>${r.order}</b> = (${r.bonding} − ${r.anti}) / 2${r.order <= 0 ? ` <span class="tag no">${t('mo.unstable')}</span>` : ''}</dd>`;
      h += `<dt>${t('mo.magnet')}</dt><dd>${t(r.paramagnetic ? 'mo.para' : 'mo.dia', { n: r.unpaired })}</dd>`;
      if (data) h += `<dt>${t('mo.length')}</dt><dd>${data[0]} pm${data[1] ? ` · ${data[1]} kJ/mol` : ''}</dd>`;
      h += `</dl>${r.mixing === null ? '' : `<p class="sub">${t(r.mixing ? 'mo.mixing' : 'mo.noMixing')}</p>`}${a !== b ? `<p class="sub">${t('mo.hetero')}</p>` : ''}<p class="sub dim">${t('mo.note')}</p></div>`;
    }
    el().innerHTML = h;
  }
  el().addEventListener('change', e => {
    if (e.target.id === 'moA') a = e.target.value; else if (e.target.id === 'moB') b = e.target.value; else if (e.target.id === 'moQ') q = +e.target.value; else return;
    render();
  });
  return { render, acts: { moPick: btn => { const [x, y, z] = btn.dataset.v.split(','); a = x; b = y; q = +z; render(); } } };
}
