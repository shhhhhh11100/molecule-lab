/* app/draw-ui.js — 2D 구조식 탭(지금 분자의 구조식)과 그리기 칸(창) */
import { t } from '../i18n/index.js';
import { svg2d, bounds } from './svg2d.js';

const TOOLS = ['bond', 'wedge', 'dash', 'plus', 'minus', 'erase'];
const ELS = ['C', 'N', 'O', 'S', 'P', 'F', 'Cl', 'Br', 'I'];
const RINGS = [['benzene', 6, true], ['r6', 6], ['r5', 5], ['r3', 3], ['r4', 4]];
const SCALE = 36;

export function createDraw(ctx) {
  const { S, MOL, esc, loadMol, status, engText } = ctx;
  const dlg = document.getElementById('drawDlg'), pad = document.getElementById('drawPad'), bar = document.getElementById('drawBar'), msg = document.getElementById('drawMsg');
  let d = { atoms: [], bonds: [] }, tool = 'bond', past = [], box = null, down = null;
  const copy = () => JSON.parse(JSON.stringify(d));
  const push = () => { past.push(copy()); if (past.length > 80) past.shift(); };
  const centerBox = () => { const b = bounds(d, 1.5), w = Math.max(16, b.x1 - b.x0), h = Math.max(10, b.y1 - b.y0), cx = d.atoms.length ? (b.x0 + b.x1) / 2 : 0, cy = d.atoms.length ? (b.y0 + b.y1) / 2 : 0; box = { x0: cx - w / 2, x1: cx + w / 2, y0: cy - h / 2, y1: cy + h / 2 }; };
  // 숨긴 H 수를 원자가에서 다시 셈
  function recount() {
    d.atoms.forEach((a, i) => {
      const used = d.bonds.reduce((s, b) => s + (b.a === i || b.b === i ? b.o : 0), 0), v = MOL.valence(a);
      a.h = Math.max(0, v - used); a.bad = used > v;
    });
  }
  function paintBar() {
    const btn = (v, label) => `<button type="button" class="tool" data-d="${v}" aria-pressed="${tool === v}">${label}</button>`;
    bar.innerHTML = `<div class="dgrp">${TOOLS.map(k => btn(k, t('dr.' + k))).join('')}</div><div class="dgrp">${ELS.map(e => btn('el:' + e, e)).join('')}</div><div class="dgrp">${RINGS.map(r => btn('ring:' + r[0], t('dr.' + r[0]))).join('')}</div>`;
  }
  function paint() {
    recount();
    const bad = new Set(d.atoms.map((a, i) => (a.bad ? i : -1)).filter(i => i >= 0));
    pad.innerHTML = svg2d(d, { scale: SCALE, box, hl: bad, aria: t('dr.pad'), cls: 'm2d pad' });
    msg.textContent = bad.size ? t('dr.overValence') : t('dr.tip.' + (tool.startsWith('el:') ? 'el' : tool.startsWith('ring:') ? 'ring' : tool));
  }
  const point = e => { const svg = pad.firstElementChild, r = svg.getBoundingClientRect(), k = (box.x1 - box.x0) / r.width; return { x: box.x0 + (e.clientX - r.left) * k, y: box.y1 - (e.clientY - r.top) * k }; };
  const atomAt = p => { let best = -1, dist = 0.4; d.atoms.forEach((a, i) => { const q = Math.hypot(a.x - p.x, a.y - p.y); if (q < dist) { best = i; dist = q; } }); return best; };
  const bondAt = p => d.bonds.findIndex(b => { const a = d.atoms[b.a], c = d.atoms[b.b], x = c.x - a.x, y = c.y - a.y, s = Math.max(0.15, Math.min(0.85, ((p.x - a.x) * x + (p.y - a.y) * y) / (x * x + y * y || 1))); return Math.hypot(a.x + x * s - p.x, a.y + y * s - p.y) < 0.25; });
  const add = (el, x, y) => d.atoms.push({ el, x, y, q: 0, h: 0 }) - 1;
  const join = (a, b, o) => { if (a !== b && !d.bonds.some(x => (x.a === a && x.b === b) || (x.a === b && x.b === a))) d.bonds.push({ a, b, o: o || 1, w: 0 }); };
  // 원자에서 뻗기 좋은 방향 (30° 눈금, 지그재그)
  function sprout(i) {
    const a = d.atoms[i], used = d.bonds.filter(b => b.a === i || b.b === i).map(b => { const c = d.atoms[b.a === i ? b.b : b.a]; return Math.atan2(c.y - a.y, c.x - a.x); });
    if (!used.length) return -Math.PI / 6;
    const free = g => Math.min(...used.map(u => Math.abs(Math.atan2(Math.sin(g - u), Math.cos(g - u)))));
    if (used.length === 1) {
      const c = [used[0] + 2 * Math.PI / 3, used[0] - 2 * Math.PI / 3];
      return Math.abs(Math.sin(c[0])) < Math.abs(Math.sin(c[1])) || (Math.cos(c[0]) > Math.cos(c[1])) ? c[0] : c[1];
    }
    let best = 0, score = -1;
    for (let k = 0; k < 24; k++) { const g = (k * Math.PI) / 12, m = free(g); if (m > score + 1e-6) { score = m; best = g; } }
    return best;
  }
  const near = (x, y) => d.atoms.findIndex(a => Math.hypot(a.x - x, a.y - y) < 0.3);
  const atomOr = (el, x, y) => { const i = near(x, y); return i >= 0 ? i : add(el, x, y); };
  // 고리: 빈 곳 = 따로, 원자 = 결합 하나로 잇기, 결합 = 그 결합을 함께 쓰는 고리
  function ring(n, arom, p) {
    const i = atomAt(p), k = i < 0 ? bondAt(p) : -1, R = 1 / (2 * Math.sin(Math.PI / n));
    let ids;
    if (k >= 0) {
      const b = d.bonds[k], u = d.atoms[b.a], v = d.atoms[b.b], L = Math.hypot(v.x - u.x, v.y - u.y);
      let nx = -(v.y - u.y) / L, ny = (v.x - u.x) / L;
      // 이웃이 적은 쪽에
      let side = 0; for (const c of d.bonds) for (const [end, other] of [[c.a, c.b], [c.b, c.a]]) if ((end === b.a || end === b.b) && other !== b.a && other !== b.b) side += Math.sign((d.atoms[other].x - u.x) * nx + (d.atoms[other].y - u.y) * ny);
      if (side > 0) { nx = -nx; ny = -ny; }
      const ap = L / 2 / Math.tan(Math.PI / n), C = { x: (u.x + v.x) / 2 + nx * ap, y: (u.y + v.y) / 2 + ny * ap }, rad = L / (2 * Math.sin(Math.PI / n));
      const au = Math.atan2(u.y - C.y, u.x - C.x); let step = Math.atan2(v.y - C.y, v.x - C.x) - au; while (step > Math.PI) step -= 2 * Math.PI; while (step < -Math.PI) step += 2 * Math.PI;
      ids = [b.a, b.b];
      for (let s = 2; s < n; s++) ids.push(atomOr('C', C.x + rad * Math.cos(au + s * step), C.y + rad * Math.sin(au + s * step)));
    } else {
      const g = i >= 0 ? sprout(i) : Math.PI / 2;
      const first = i >= 0 ? { x: d.atoms[i].x + Math.cos(g), y: d.atoms[i].y + Math.sin(g) } : { x: p.x, y: p.y + R };
      const C = i >= 0 ? { x: first.x + R * Math.cos(g), y: first.y + R * Math.sin(g) } : p;
      const a0 = Math.atan2(first.y - C.y, first.x - C.x);
      ids = [];
      for (let s = 0; s < n; s++) ids.push(add('C', C.x + R * Math.cos(a0 + (2 * Math.PI * s) / n), C.y + R * Math.sin(a0 + (2 * Math.PI * s) / n)));
      if (i >= 0) join(i, ids[0]);
    }
    for (let s = 0; s < n; s++) join(ids[s], ids[(s + 1) % n]);
    if (arom) for (let s = 0; s < n; s++) {
      const a = ids[s], b = ids[(s + 1) % n], bd = d.bonds.find(x => (x.a === a && x.b === b) || (x.a === b && x.b === a));
      const free = z => !d.bonds.some(x => x.o === 2 && (x.a === z || x.b === z));
      if (free(a) && free(b)) bd.o = 2;
    }
  }
  function click(p) {
    const i = atomAt(p), k = i < 0 ? bondAt(p) : -1;
    if (tool.startsWith('ring:')) { const r = RINGS.find(x => x[0] === tool.slice(5)); push(); ring(r[1], r[2], p); return; }
    if (tool.startsWith('el:')) { const el = tool.slice(3); push(); if (i >= 0) d.atoms[i].el = el; else add(el, p.x, p.y); return; }
    if (tool === 'bond') {
      push();
      if (i >= 0) { const a = d.atoms[i], g = sprout(i); join(i, atomOr('C', a.x + Math.cos(g), a.y + Math.sin(g))); }
      else if (k >= 0) { const b = d.bonds[k]; b.o = (b.o % 3) + 1; b.w = 0; }
      else add('C', p.x, p.y);
      return;
    }
    if (tool === 'wedge' || tool === 'dash') {
      if (k < 0) return;
      push();
      const b = d.bonds[k], w = tool === 'wedge' ? 1 : -1;
      // 뾰족한 끝(a)은 결합이 많은 쪽. 같은 것을 다시 누르면 끝을 바꾸고, 한 번 더 누르면 없앤다
      const deg = z => d.bonds.filter(x => x.a === z || x.b === z).length;
      const flip = () => { const a = b.a; b.a = b.b; b.b = a; };
      if (b.w !== w) { b.w = w; b.o = 1; b.tries = 0; if (deg(b.b) > deg(b.a)) flip(); }
      else if (!b.tries) { b.tries = 1; flip(); }
      else b.w = 0;
      return;
    }
    if (tool === 'plus' || tool === 'minus') { if (i < 0) return; push(); const a = d.atoms[i], q = a.q + (tool === 'plus' ? 1 : -1); if (Math.abs(q) <= 1) a.q = q; return; }
    if (tool === 'erase') {
      if (i >= 0) { push(); d.atoms.splice(i, 1); d.bonds = d.bonds.filter(b => b.a !== i && b.b !== i).map(b => ({ ...b, a: b.a - (b.a > i), b: b.b - (b.b > i) })); }
      else if (k >= 0) { push(); d.bonds.splice(k, 1); }
    }
  }
  pad.addEventListener('pointerdown', e => { if (e.button) return; const p = point(e); down = { p, i: atomAt(p) }; });
  pad.addEventListener('pointerup', e => {
    if (!down) return;
    const p = point(e), from = down.i, moved = Math.hypot(p.x - down.p.x, p.y - down.p.y) > 0.35; const start = down.p; down = null;
    if (moved && from >= 0 && (tool === 'bond' || tool.startsWith('el:'))) {
      // 끌어서 결합: 원자 위에 놓으면 잇고, 빈 곳이면 30° 눈금 방향의 새 원자
      push();
      let j = atomAt(p);
      if (j < 0) { const a = d.atoms[from], g = Math.round(Math.atan2(p.y - a.y, p.x - a.x) / (Math.PI / 6)) * (Math.PI / 6); j = atomOr(tool === 'bond' ? 'C' : tool.slice(3), a.x + Math.cos(g), a.y + Math.sin(g)); }
      join(from, j);
    } else click(moved ? start : p);
    paint();
  });
  bar.addEventListener('click', e => { const b = e.target.closest('[data-d]'); if (!b) return; tool = b.dataset.d; paintBar(); paint(); });
  document.getElementById('drawUndo').addEventListener('click', () => { if (past.length) { d = past.pop(); paint(); } });
  document.getElementById('drawClear').addEventListener('click', () => { if (d.atoms.length) { push(); d = { atoms: [], bonds: [] }; centerBox(); paint(); } });
  document.getElementById('draw3d').addEventListener('click', () => {
    try {
      const m = MOL.from2D(d);
      dlg.close(); loadMol(m); status(() => t('dr.made'), 'good');
    } catch (e) { msg.textContent = engText(e); }
  });
  function open(fromCurrent) {
    d = fromCurrent && S.m.atoms.length ? MOL.depict(S.m) : { atoms: [], bonds: [] };
    past = []; tool = 'bond'; centerBox(); paintBar(); paint(); dlg.showModal();
  }
  function render() {
    const el = document.getElementById('p-d2');
    let h = `<div class="card memo"><h3>${t('dr.title')}</h3><p>${t('dr.intro')}</p><div class="orow"><button type="button" class="btn sm primary" data-act="drawNew">${t('dr.new')}</button><button type="button" class="btn sm" data-act="drawEdit"${S.m.atoms.length ? '' : ' disabled'}>${t('dr.editCur')}</button></div></div>`;
    if (S.m.atoms.length) {
      if (S.m.atoms.length > 150) h += `<p class="sub">${t('dr.tooBig')}</p>`;
      else h += `<div class="card"><h3>${t('dr.current')}</h3><div class="m2dbox">${svg2d(MOL.depict(S.m), { aria: esc(t('dr.current')) })}</div><p class="sub">${t('dr.wedgeNote')}</p></div>`;
    }
    el.innerHTML = h;
  }
  return { render, acts: { drawNew: () => open(false), drawEdit: () => open(true) } };
}
