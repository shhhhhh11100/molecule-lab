/* app/organic.js — 분석 칸 아래의 접이식 카드(입체화학 등). 카드를 펼쳤을 때만 계산한다.
   section = { id, show(an) → 보일지, body() → HTML, acts: { 이름: f(버튼) } }  글자는 i18n 표에서 */
import { t } from '../i18n/index.js';
import { stereoSection } from './stereo-ui.js';
import { conformSection } from './conform-ui.js';
import { symSection } from './sym-ui.js';
import { resoSection } from './reso-ui.js';

export function createOrganic(ctx) {
  const sections = [stereoSection(ctx), ...conformSection(ctx), symSection(ctx), resoSection(ctx)];
  const open = new Set();
  const byId = id => sections.find(s => s.id === id);
  const card = s => {
    const on = open.has(s.id);
    return `<details class="card org" data-org="${s.id}"${on ? ' open' : ''}><summary><h3>${t('org.' + s.id)}</h3></summary><div class="org-body">${on ? s.body() : ''}</div></details>`;
  };
  ctx.$('#p-ana').addEventListener('toggle', e => {
    const d = e.target.closest('details[data-org]'); if (!d) return;
    const id = d.dataset.org;
    if (d.open === open.has(id)) return;
    if (d.open) { open.add(id); d.querySelector('.org-body').innerHTML = byId(id).body(); }
    else { open.delete(id); const s = byId(id); if (s.close) s.close(); }
  }, true);
  return {
    html: () => (ctx.S.an ? sections.filter(s => !s.show || s.show(ctx.S.an)).map(card).join('') : ''),
    // 회전 막대로 돌리는 동안 펼친 카드의 그림을 따라 바꾼다
    live(k) { for (const s of sections) if (s.live && open.has(s.id)) s.live(k); },
    act(name, b) { for (const s of sections) if (s.acts && s.acts[name]) { s.acts[name](b); return true; } return false; },
  };
}
