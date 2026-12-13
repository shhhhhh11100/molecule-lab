/* app/reso-ui.js — 형식 전하·공명 카드: 형식 전하 계산표, 공명 구조(비공유 전자쌍·전하)와 기여 순위, 예제 */
import { t } from '../i18n/index.js';
import { svg2d } from './svg2d.js';

export function resoSection(ctx) {
  const { S, MOL, esc, loadMol, status } = ctx;
  function body() {
    const m = S.m, r = MOL.resonance(m);
    let h = '';
    if (!r) h += `<p class="sub">${t('rs.cant')}</p>`;
    else {
      const A = MOL.adj(m), d = MOL.depict(m), box = bounds(d);
      // 형식 전하: 전하가 있는 원자, 없으면 무거운 원자
      const cur = r.list[r.start] || r.list[0], c = MOL.lewisCounts(m, A, cur);
      let atoms = m.atoms.map((a, i) => i).filter(i => cur.q[i]);
      if (!atoms.length) atoms = m.atoms.map((a, i) => i).filter(i => m.atoms[i].el !== 'H');
      h += `<table class="otab"><thead><tr><th>${t('rs.atom')}</th><th>${t('rs.ve')}</th><th>${t('rs.lone')}</th><th>${t('rs.bonds')}</th><th>${t('rs.fc')}</th></tr></thead><tbody>${atoms.slice(0, 12).map(i => `<tr><th><button type="button" class="link" data-act="stAtom" data-v="${i}">${m.atoms[i].el}${i + 1}</button></th><td>${MOL.VE[m.atoms[i].el]}</td><td>${c[i].lone}</td><td>${c[i].bonds}</td><td><b>${cur.q[i] > 0 ? '+' : ''}${cur.q[i]}</b></td></tr>`).join('')}</tbody></table>`;
      h += `<p class="sub">${t('rs.rule')}</p>`;
      h += `<p class="sub">${t('rs.count', { n: r.list.length })}</p><div class="resos">`;
      r.list.forEach((s, i) => {
        const lc = MOL.lewisCounts(m, A, s);
        const pic = {
          atoms: d.atoms.map(a => ({ ...a, q: s.q[a.src] })),
          bonds: d.bonds.map(b => ({ ...b, o: s.order[b.src], w: 0 })),
        };
        const pairs = new Map(d.atoms.map((a, k) => [k, Math.floor(lc[a.src].lone / 2)]).filter(x => x[1]));
        h += (i ? '<span class="arrow" aria-hidden="true">↔</span>' : '') + `<figure class="reso${i === r.start ? ' on' : ''}">${svg2d(pic, { scale: 30, box, pairs, aria: esc(t('rs.structure', { n: i + 1 })) })}<figcaption><span class="tag ${s.rank === 'major' ? 'ok' : s.rank === 'minor' ? '' : 'no'}">${t('rs.' + s.rank)}</span>${i === r.start ? ` <span class="sub">${t('rs.now')}</span>` : ''}</figcaption></figure>`;
      });
      h += `</div><p class="sub">${t('rs.hybrid')}</p>`;
    }
    h += `<p class="sub">${t('rs.examples')}</p><div class="orow">${MOL.RESONANCE_EXAMPLES.map(([n], i) => `<button type="button" class="chipb" data-act="rsEx" data-v="${i}">${n}</button>`).join('')}</div>`;
    h += `<p class="sub dim">${t('rs.note')}</p>`;
    return h;
  }
  const bounds = d => { const xs = d.atoms.map(a => a.x), ys = d.atoms.map(a => a.y); return { x0: Math.min(...xs) - 0.9, x1: Math.max(...xs) + 0.9, y0: Math.min(...ys) - 0.9, y1: Math.max(...ys) + 0.9 }; };
  return {
    id: 'reso', body,
    acts: { rsEx: b => { const [name, s] = MOL.RESONANCE_EXAMPLES[+b.dataset.v]; loadMol(MOL.fromSmiles(s)); status(() => t('rs.loaded', { name })); } },
  };
}
