/* app/conform-ui.js — 형태 카드: Newman 투영도·톱질 모형, 의자형의 축/적도·고리 뒤집기·1,3-이축 상호작용 */
import { t } from '../i18n/index.js';

const rad = d => d * Math.PI / 180;
const at = (cx, cy, deg, r) => [cx + r * Math.sin(rad(deg)), cy - r * Math.cos(rad(deg))];
const n1 = v => v.toFixed(1);
const line = (a, b, cls) => `<line x1="${n1(a[0])}" y1="${n1(a[1])}" x2="${n1(b[0])}" y2="${n1(b[1])}" class="${cls || 'ln'}"/>`;
const text = (p, s, cls) => `<text x="${n1(p[0])}" y="${n1(p[1])}" class="${cls || 'lb'}" text-anchor="middle" dominant-baseline="central">${s}</text>`;

export function newmanSvg(nw, esc, aria) {
  const C = 100, R = 36;
  let h = `<svg class="proj" viewBox="0 0 200 200" role="img" aria-label="${esc(aria)}">`;
  // 겹침 형태에서는 뒤 결합을 조금 돌려 보이게 그린다
  const shift = nw.staggered ? 0 : 8;
  for (const s of nw.back) h += line(at(C, C, s.deg + shift, R), at(C, C, s.deg + shift, 68), 'ln back') + text(at(C, C, s.deg + shift + (shift ? 6 : 0), 82), esc(s.label), 'lb back');
  h += `<circle cx="${C}" cy="${C}" r="${R}" class="ring"/>`;
  for (const s of nw.front) h += line([C, C], at(C, C, s.deg, 62)) + text(at(C, C, s.deg - (shift ? 6 : 0), 75), esc(s.label));
  return h + `<circle cx="${C}" cy="${C}" r="3.5" class="dot0"/></svg>`;
}
export function sawhorseSvg(nw, esc, aria) {
  const F = [72, 138], B = [138, 72];
  let h = `<svg class="proj" viewBox="0 0 210 210" role="img" aria-label="${esc(aria)}">` + line(F, B);
  for (const [o, list, cls] of [[B, nw.back, ' back'], [F, nw.front, '']]) for (const s of list) h += line(o, at(o[0], o[1], s.deg, 40), 'ln' + cls) + text(at(o[0], o[1], s.deg, 53), esc(s.label), 'lb' + cls);
  return h + '</svg>';
}

export function conformSection(ctx) {
  const { S, MOL, esc, modify, renderSide, status, syncViewer } = ctx;
  let bond = -1, swap = false;
  const eligible = () => MOL.newmanBonds(S.m);
  const pick = () => { const list = eligible(); if (list.includes(S.selBond)) return S.selBond; if (list.includes(bond)) return bond;
    // 처음에는 돌릴 수 있고 양쪽에 탄소 같은 큰 치환기가 있는 결합(뷰테인의 가운데)
    const heavy = i => S.m.bonds.filter(b => (b.a === i && S.m.atoms[b.b].el !== 'H') || (b.b === i && S.m.atoms[b.a].el !== 'H')).length;
    const score = k => (MOL.canRotate(S.m, k).ok ? 100 : 0) + heavy(S.m.bonds[k].a) * heavy(S.m.bonds[k].b);
    return list.slice().sort((x, y) => score(y) - score(x))[0] ?? -1; };
  const atom = i => `${S.m.atoms[i].el}${i + 1}`;
  function figure(k) {
    const nw = MOL.newman(S.m, k, swap);
    const cap = `${t('nw.' + nw.conf)} · ${t('nw.dihedral', { d: Math.round(Math.abs(nw.dihedral)), x: esc(nw.front[0].label), y: esc(nw.back[0].label) })}`;
    return `<div class="projs"><figure>${newmanSvg(nw, esc, t('nw.title'))}<figcaption>${t('nw.title')}</figcaption></figure><figure>${sawhorseSvg(nw, esc, t('nw.saw'))}<figcaption>${t('nw.saw')}</figcaption></figure></div><p class="sub">${cap}</p>`;
  }
  function newmanBody() {
    const list = eligible();
    if (!list.length) return `<p class="sub">${t('nw.none')}</p>`;
    const k = bond = pick();
    const b = S.m.bonds[k], rot = MOL.canRotate(S.m, k).ok;
    let h = `<label class="fld"><span>${t('nw.bond')}</span><select id="nwBond">${list.map(i => `<option value="${i}"${i === k ? ' selected' : ''}>${atom(S.m.bonds[i].a)}–${atom(S.m.bonds[i].b)}</option>`).join('')}</select></label>`;
    h += `<p class="sub">${t('nw.look', { a: atom(swap ? b.b : b.a), b: atom(swap ? b.a : b.b) })}</p><div id="nwFig">${figure(k)}</div>`;
    h += `<div class="orow"><button type="button" class="btn sm" data-act="nwSwap">${t('nw.swap')}</button>`;
    if (rot) h += `<button type="button" class="btn sm" data-act="nwRot" data-v="-60">${t('nw.rot', { d: '−60' })}</button><button type="button" class="btn sm" data-act="nwRot" data-v="60">${t('nw.rot', { d: '+60' })}</button>`;
    h += `</div>`;
    if (!rot) h += `<p class="sub">${t('nw.ringBond')}</p>`;
    return h;
  }
  // 회전 막대를 움직이는 동안 그림만 다시
  function live(k) {
    const box = document.getElementById('nwFig');
    if (box && k === bond) box.innerHTML = figure(k);
  }
  document.getElementById('p-ana').addEventListener('change', e => { if (e.target.id !== 'nwBond') return; bond = +e.target.value; S.selBond = bond; S.sel = -1; renderSide(); syncViewer(); });

  const chairRings = () => (S.an ? S.an.rings.filter(r => r.shape && r.shape.key === 'chair') : []);
  function chairBody() {
    const rs = chairRings();
    let h = '';
    rs.forEach((ring, ri) => {
      const sites = MOL.chairSites(S.m, ring.atoms), flipped = MOL.ringFlip(S.m, ring.atoms);
      const cell = (s, ax) => s.subs.filter(x => x.axial === ax).map(x => `<span class="${x.label === 'H' ? 'sub dim' : 'tag'}">${esc(x.label)} ${x.up ? '↑' : '↓'}</span>`).join(' ');
      h += `<table class="otab"><thead><tr><th>${t('ch.atom')}</th><th>${t('ch.axial')}</th><th>${t('ch.equatorial')}</th></tr></thead><tbody>${sites.map(s => `<tr><th><button type="button" class="link" data-act="stAtom" data-v="${s.i}">${atom(s.i)}</button></th><td>${cell(s, true)}</td><td>${cell(s, false)}</td></tr>`).join('')}</tbody></table>`;
      // 1,3-이축: 축 치환기와 같은 면의 1,3 자리 축 원자
      const pairs = [];
      sites.forEach((s, t0) => s.subs.filter(x => x.axial && x.label !== 'H').forEach(x => {
        const partners = [2, 4].map(d => sites[(t0 + d) % 6]).map(o => { const y = o.subs.find(z => z.axial); return y ? `${esc(y.label)} (${atom(o.i)})` : ''; }).filter(Boolean);
        pairs.push(`<li>${t('ch.diaxialRow', { g: `<b>${esc(x.label)}</b> (${atom(s.i)})`, list: partners.join(', ') })}</li>`);
      }));
      h += `<p class="sub">${t('ch.diaxial')}</p>` + (pairs.length ? `<ul class="olist">${pairs.join('')}</ul>` : `<p class="sub">${t('ch.noAxial')}</p>`);
      if (flipped) {
        const now = MOL.axialStrain(sites), then = MOL.axialStrain(MOL.chairSites(flipped, ring.atoms));
        const unknown = [...new Set([...now.unknown, ...then.unknown])];
        if (unknown.length) h += `<p class="sub">${t('ch.unknownA', { list: unknown.map(esc).join(', ') })}</p>`;
        else {
          const dG = then.sum - now.sum;
          h += `<p class="sub">${t('ch.energy', { now: now.sum.toFixed(2), then: then.sum.toFixed(2), pct: Math.round(100 * MOL.population(dG)) })}</p>`;
        }
        h += `<div class="orow"><button type="button" class="btn sm primary" data-act="chFlip" data-v="${ri}">${t('ch.flip')}</button></div>`;
      } else h += `<p class="sub">${t('ch.fused')}</p>`;
    });
    return h + `<p class="sub dim">${t('ch.note')}</p>`;
  }
  return [
    {
      id: 'newman', body: newmanBody, live, show: () => eligible().length > 0,
      acts: {
        nwSwap: () => { swap = !swap; renderSide(); },
        nwRot: b => { const k = bond; modify(c => ({ ok: MOL.rotateBond(c, k, +b.dataset.v) }), { noClean: true }); S.selBond = k; renderSide(); syncViewer(); },
      },
    },
    {
      id: 'chair', body: chairBody, show: () => chairRings().length > 0,
      acts: {
        chFlip: b => {
          const ring = chairRings()[+b.dataset.v]; if (!ring) return;
          const next = MOL.ringFlip(S.m, ring.atoms); if (!next) return status(() => t('ch.fused'), 'warn');
          modify(c => { c.atoms = next.atoms; return { ok: true }; }, { msg: () => t('ch.flipped') });
        },
      },
    },
  ];
}
