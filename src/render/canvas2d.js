/* render/canvas2d.js — Canvas 3D 분자 보기: 공-막대·막대·공간 채움·선, p 오비탈, 측정, 고르기 */
import * as MOL from '../engine/index.js';
const { add, sub, mul, dot, cross, norm, len } = MOL;
const mm = (A, B) => A.map(r => [0, 1, 2].map(j => r[0] * B[0][j] + r[1] * B[1][j] + r[2] * B[2][j]));
const mv = (A, v) => [A[0][0] * v[0] + A[0][1] * v[1] + A[0][2] * v[2], A[1][0] * v[0] + A[1][1] * v[1] + A[1][2] * v[2], A[2][0] * v[0] + A[2][1] * v[1] + A[2][2] * v[2]];
const rx = a => { const c = Math.cos(a), s = Math.sin(a); return [[1, 0, 0], [0, c, -s], [0, s, c]]; };
const ry = a => { const c = Math.cos(a), s = Math.sin(a); return [[c, 0, s], [0, 1, 0], [-s, 0, c]]; };
const ortho = A => { const r0 = norm(A[0]); const r1 = norm(sub(A[1], mul(r0, dot(r0, A[1])))); return [r0, r1, cross(r0, r1)]; };
const defaultView = () => mm(rx(0.35), ry(-0.45));

const COL = { H: '#eef1f5', C: '#5d6470', N: '#3b5bdb', O: '#e03b3b', F: '#7cc045', Cl: '#2fb24c', Br: '#a8482c', I: '#7c3cb8', S: '#e6b422', P: '#f08c2b' };
const BALL = { H: 0.24, C: 0.36, N: 0.35, O: 0.35, F: 0.33, Cl: 0.44, Br: 0.48, I: 0.54, S: 0.44, P: 0.44 };
const hex2rgb = h => { const n = parseInt(h.slice(1), 16); return [n >> 16 & 255, n >> 8 & 255, n & 255]; };
const mix = (c, t, k) => c.map((x, i) => Math.round(x + (t[i] - x) * k));
const rgb = a => `rgb(${a[0]},${a[1]},${a[2]})`;
const SH = new Map();
function shades(h) {
  if (!SH.has(h)) { const c = hex2rgb(h); SH.set(h, { hi: rgb(mix(c, [255, 255, 255], 0.6)), base: h, lo: rgb(mix(c, [0, 0, 0], 0.45)), edge: rgb(mix(c, [0, 0, 0], 0.55)) }); }
  return SH.get(h);
}
let TH = { ink: '#141a2b', muted: '#5b6478', bg: '#ffffff', acc: '#d4246c', co: '#1e3fd0', dark: false };
function refreshTheme() {
  const p = document.getElementById('probe'); if (!p) return;
  const get = v => { p.style.color = `var(${v})`; return getComputedStyle(p).color; };
  TH = { ink: get('--ink'), muted: get('--muted'), bg: get('--bg'), acc: get('--acc'), co: get('--co') };
  const m = TH.bg.match(/\d+/g) || [255, 255, 255];
  TH.dark = (+m[0] + +m[1] + +m[2]) / 3 < 110;
}

// p 오비탈 방향 (π 결합에 참여하는 sp²·sp 원자)
function pOrbitals(m) {
  const A = MOL.adj(m), out = new Map();
  const piAtom = i => A[i].some(n => n.o > 1);
  m.atoms.forEach((a, i) => {
    if (!piAtom(i)) return;
    const h = MOL.hyb(m, A, i), P = a.p, E = A[i].map(n => norm(sub(m.atoms[n.j].p, P)));
    if (h === 'sp2') {
      let n = null;
      if (E.length >= 3) n = cross(sub(E[1], E[0]), sub(E[2], E[0]));
      else if (E.length === 2) n = cross(E[0], E[1]);
      if (n && len(n) > 1e-3) out.set(i, [norm(n)]);
    } else if (h === 'sp') {
      const ax = E[0] || [1, 0, 0], p1 = norm(cross(ax, Math.abs(ax[0]) < 0.9 ? [1, 0, 0] : [0, 1, 0]));
      out.set(i, [p1, norm(cross(ax, p1))]);
    }
  });
  // 끝 원자(C=O의 O 등): 짝 원자의 방향을 빌린다
  m.atoms.forEach((a, i) => {
    if (out.has(i) || !piAtom(i)) return;
    const n = A[i].find(x => x.o > 1 && out.has(x.j)); if (n) out.set(i, out.get(n.j).map(v => v.slice()));
  });
  // 이웃끼리 같은 쪽을 보도록 부호 맞추기
  const seen = new Set();
  for (const s of out.keys()) {
    if (seen.has(s)) continue; seen.add(s); const st = [s];
    while (st.length) {
      const u = st.pop();
      for (const n of A[u]) {
        if (!out.has(n.j) || seen.has(n.j) || n.o === 1 && !A[n.j].some(x => x.o > 1)) continue;
        const pu = out.get(u), pv = out.get(n.j);
        if (pu.length === 1 && pv.length === 1 && dot(pu[0], pv[0]) < 0) pv[0] = mul(pv[0], -1);
        if (pu.length === 2 && pv.length === 2) {
          const ax = norm(sub(m.atoms[n.j].p, m.atoms[u].p));
          pv[0] = pu[0].slice(); pv[1] = pu[1].slice(); void ax;
        }
        seen.add(n.j); st.push(n.j);
      }
    }
  }
  return out;
}

const ALL = new Set();
class Viewer {
  constructor(cv, opt) {
    this.cv = cv; this.ctx = cv.getContext('2d'); this.opt = opt || {};
    this.R = defaultView(); this.zoom = 1; this.pan = [0, 0]; this.center = [0, 0, 0]; this.ext = 4;
    this.m = null; this.style = 'ball'; this.showH = true; this.labels = 'none'; this.porb = false;
    this.sel = new Set(); this.hover = null; this.hl = new Set(); this.measure = []; this.selBond = -1; this.chainNo = null;
    this.W = 0; this.H = 0; this.porbCache = null;
    this.ro = new ResizeObserver(() => this.resize()); this.ro.observe(cv);
    this.bind(); ALL.add(this);
  }
  resize() {
    const r = this.cv.getBoundingClientRect(), dpr = Math.min(window.devicePixelRatio || 1, 2);
    if (!r.width || !r.height) return;
    this.W = r.width; this.H = r.height; this.dpr = dpr;
    this.cv.width = Math.round(r.width * dpr); this.cv.height = Math.round(r.height * dpr);
    this.ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    this.draw();
  }
  setMol(m, fit) {
    this.m = m; this.porbCache = null;
    if (fit) this.fit();
    this.draw();
  }
  fit() {
    const m = this.m; if (!m || !m.atoms.length) { this.center = [0, 0, 0]; this.ext = 4; return; }
    let c = [0, 0, 0]; m.atoms.forEach(a => { c = add(c, a.p); }); c = mul(c, 1 / m.atoms.length);
    let r = 0; m.atoms.forEach(a => { r = Math.max(r, len(sub(a.p, c))); });
    this.center = c; this.ext = Math.max(2.4, r + 1.4); this.zoom = 1; this.pan = [0, 0];
  }
  resetView() { this.R = defaultView(); this.fit(); this.draw(); }
  get s() { return Math.min(this.W, this.H) / (2 * this.ext) * this.zoom; }
  proj(p) { const q = mv(this.R, sub(p, this.center)), k = 30 / (30 - q[2]); return [this.W / 2 + this.pan[0] + q[0] * this.s * k, this.H / 2 + this.pan[1] - q[1] * this.s * k, q[2], k]; }
  visible(i) { return this.showH || this.m.atoms[i].el !== 'H'; }
  radius(el) {
    if (this.style === 'space') return MOL.EL[el] ? MOL.EL[el].rv * 0.92 : 1.6;
    if (this.style === 'stick') return 0.16;
    if (this.style === 'wire') return 0.07;
    return BALL[el] || 0.4;
  }
  /* 그리기 */
  draw() {
    const ctx = this.ctx, W = this.W, H = this.H; if (!W) return;
    ctx.clearRect(0, 0, W, H);
    const m = this.m; if (!m || !m.atoms.length) { this.drawEmpty(); return; }
    const P = m.atoms.map(a => this.proj(a.p));
    const items = [];
    const style = this.style, s = this.s;
    // 결합
    if (style !== 'space') {
      const A = MOL.adj(m);
      m.bonds.forEach((b, k) => {
        if (!this.visible(b.a) || !this.visible(b.b)) return;
        const pa = m.atoms[b.a].p, pb = m.atoms[b.b].p, ax = norm(sub(pb, pa));
        let offs = [[0, 0, 0]], thin = false, dash = -1;
        if (b.o >= 2 || b.o === 1.5) {
          // 다중 결합: 치환기 평면 안쪽으로 나란히
          const ref = A[b.a].find(n => n.j !== b.b) || A[b.b].find(n => n.j !== b.a);
          let pd = null;
          if (ref) { const v = sub(m.atoms[ref.j].p, m.atoms[ref.j === undefined ? b.a : (A[b.a].includes(ref) ? b.a : b.b)].p); pd = sub(v, mul(ax, dot(v, ax))); }
          if (b.o === 1.5) { // 고리 안쪽으로
            const rs = this.ringCenter(b.a, b.b); if (rs) { const v = sub(rs, pa); pd = sub(v, mul(ax, dot(v, ax))); }
          }
          if (!pd || len(pd) < 1e-3) { const vz = mv(this.tr(), [0, 0, 1]); pd = cross(ax, vz); }
          if (b.o === 3) { const vz = mv(this.tr(), [0, 0, 1]); pd = cross(ax, vz); if (len(pd) < 1e-3) pd = cross(ax, [1, 0, 0]); }
          pd = norm(pd);
          const d = style === 'wire' ? 0.1 : style === 'stick' ? 0.2 : 0.15;
          if (b.o === 2) offs = [mul(pd, d), mul(pd, -d)];
          else if (b.o === 3) offs = [[0, 0, 0], mul(pd, d * 1.5), mul(pd, -d * 1.5)];
          else { offs = [[0, 0, 0], mul(pd, d * 1.6)]; dash = 1; }
          thin = true;
        }
        const pickW = [];
        offs.forEach((o, t) => {
          const a1 = add(pa, o), b1 = add(pb, o), mid = mul(add(a1, b1), 0.5);
          const shrink = b.o === 1.5 && t === 1 ? 0.22 : 0;
          const a2 = add(a1, mul(ax, shrink)), b2 = sub(b1, mul(ax, shrink));
          [[a2, mid, b.a], [mid, b2, b.b]].forEach(([u, v, at]) => {
            const pu = this.proj(u), pv = this.proj(v);
            items.push({ z: (pu[2] + pv[2]) / 2 - 0.05, t: 'bond', pu, pv, col: COL[m.atoms[at].el] || '#888', w: (style === 'ball' ? (thin ? 0.075 : 0.12) : style === 'stick' ? (thin ? 0.08 : 0.16) : 0.03) * s * (pu[3] + pv[3]) / 2 * 2, dash: t === dash, k, sel: this.selBond === k });
          });
          pickW.push(1);
        });
      });
    }
    // 원자
    m.atoms.forEach((a, i) => {
      if (!this.visible(i)) return;
      const p = P[i], r = this.radius(a.el) * s * p[3];
      items.push({ z: p[2], t: 'atom', i, p, r, el: a.el });
    });
    // p 오비탈
    if (this.porb && style !== 'space') {
      if (!this.porbCache) this.porbCache = pOrbitals(m);
      for (const [i, list] of this.porbCache) list.forEach(n => {
        for (const sg of [1, -1]) {
          const c = add(m.atoms[i].p, mul(n, 0.72 * sg)), pc = this.proj(c), tip = this.proj(add(m.atoms[i].p, mul(n, 1.4 * sg)));
          const dx = tip[0] - pc[0], dy = tip[1] - pc[1];
          items.push({ z: pc[2], t: 'lobe', pc, rx: Math.max(Math.hypot(dx, dy), 0.32 * s * pc[3]), ry: 0.32 * s * pc[3], ang: Math.atan2(dy, dx), sg });
        }
      });
    }
    items.sort((x, y) => x.z - y.z);
    for (const it of items) {
      if (it.t === 'bond') this.drawBond(it);
      else if (it.t === 'atom') this.drawAtom(it);
      else this.drawLobe(it);
    }
    this.drawOverlay(P);
  }
  tr() { const R = this.R; return [[R[0][0], R[1][0], R[2][0]], [R[0][1], R[1][1], R[2][1]], [R[0][2], R[1][2], R[2][2]]]; }
  ringCenter(a, b) {
    if (!this._rings || this._ringsFor !== this.m) { this._rings = MOL.rings(this.m); this._ringsFor = this.m; }
    const r = this._rings.find(x => x.includes(a) && x.includes(b)); if (!r) return null;
    let c = [0, 0, 0]; r.forEach(i => { c = add(c, this.m.atoms[i].p); }); return mul(c, 1 / r.length);
  }
  drawBond(it) {
    const ctx = this.ctx, sh = shades(it.col), w = Math.max(1.2, it.w);
    ctx.save();
    ctx.lineCap = this.style === 'stick' || this.style === 'wire' ? 'round' : 'butt';
    if (it.dash) ctx.setLineDash([w * 1.6, w * 1.4]);
    const line = (c, lw, off) => { ctx.strokeStyle = c; ctx.lineWidth = lw; ctx.beginPath(); ctx.moveTo(it.pu[0] + off[0], it.pu[1] + off[1]); ctx.lineTo(it.pv[0] + off[0], it.pv[1] + off[1]); ctx.stroke(); };
    if (it.sel) line(TH.acc, w + 6, [0, 0]);
    if (this.style === 'wire') line(sh.base, Math.max(1.5, w), [0, 0]);
    else {
      const dx = it.pv[0] - it.pu[0], dy = it.pv[1] - it.pu[1], l = Math.hypot(dx, dy) || 1, nx = -dy / l, ny = dx / l;
      const o = ny < 0 ? 1 : -1;      // 위쪽 가장자리를 밝게
      line(sh.edge, w + 1.2, [0, 0]);
      line(sh.base, w, [0, 0]);
      line(sh.hi, w * 0.32, [nx * o * w * 0.2, ny * o * w * 0.2]);
    }
    ctx.restore();
  }
  drawAtom(it) {
    const ctx = this.ctx, { p, r, el, i } = it, sh = shades(COL[el] || '#999');
    if (this.style === 'wire') {
      if (this.labels === 'none') { ctx.fillStyle = sh.base; ctx.beginPath(); ctx.arc(p[0], p[1], Math.max(2, r), 0, 7); ctx.fill(); }
    } else {
      const g = ctx.createRadialGradient(p[0] - r * 0.35, p[1] - r * 0.38, r * 0.08, p[0], p[1], r);
      g.addColorStop(0, sh.hi); g.addColorStop(0.55, sh.base); g.addColorStop(1, sh.lo);
      ctx.fillStyle = g; ctx.beginPath(); ctx.arc(p[0], p[1], r, 0, 7); ctx.fill();
      if (el === 'H') { ctx.strokeStyle = TH.dark ? 'rgba(0,0,0,.35)' : 'rgba(80,90,110,.45)'; ctx.lineWidth = 0.8; ctx.stroke(); }
    }
    const ring = (c, w, extra) => { ctx.save(); ctx.strokeStyle = c; ctx.lineWidth = w; ctx.beginPath(); ctx.arc(p[0], p[1], Math.max(r, 6) + extra, 0, 7); ctx.stroke(); ctx.restore(); };
    if (this.hl.has(i)) { ctx.save(); ctx.fillStyle = 'rgba(255, 196, 0, .30)'; ctx.beginPath(); ctx.arc(p[0], p[1], Math.max(r, 7) + 6, 0, 7); ctx.fill(); ctx.restore(); ring('rgba(230,160,0,.95)', 2.2, 5); }
    if (this.sel.has(i)) ring(TH.acc, 3, 3);
    if (this.hover && this.hover.type === 'atom' && this.hover.i === i) ring(TH.co, 2.4, 4);
  }
  drawLobe(it) {
    const ctx = this.ctx;
    ctx.save();
    ctx.globalAlpha = 0.5;
    ctx.fillStyle = it.sg > 0 ? 'hsl(214 85% 58%)' : 'hsl(24 92% 58%)';
    ctx.beginPath(); ctx.ellipse(it.pc[0], it.pc[1], it.rx, Math.min(it.ry, it.rx), it.ang, 0, 7); ctx.fill();
    ctx.globalAlpha = 0.8; ctx.strokeStyle = it.sg > 0 ? 'hsl(214 70% 42%)' : 'hsl(24 80% 42%)'; ctx.lineWidth = 1; ctx.stroke();
    ctx.restore();
  }
  drawOverlay(P) {
    const ctx = this.ctx, m = this.m;
    ctx.save();
    ctx.textAlign = 'center'; ctx.textBaseline = 'middle';
    // 라벨
    if (this.labels !== 'none') {
      const A = MOL.adj(m);
      m.atoms.forEach((a, i) => {
        if (!this.visible(i)) return;
        let t = '';
        if (this.labels === 'el') t = a.el + (a.q ? (a.q > 0 ? '+' : '−') : '');
        else if (this.labels === 'hyb') { const h = MOL.hyb(m, A, i); t = h ? h.replace('sp3', 'sp³').replace('sp2', 'sp²') : ''; }
        else if (this.labels === 'chain') { t = this.chainNo && this.chainNo.has(i) ? String(this.chainNo.get(i)) : ''; }
        if (!t) return;
        const p = P[i], fs = a.el === 'H' && this.labels === 'el' ? 11 : 13;
        ctx.font = `700 ${fs}px "IBM Plex Sans KR", "Malgun Gothic", sans-serif`;
        const w = ctx.measureText(t).width + 8;
        const onBall = this.labels === 'el' && this.style !== 'wire';
        if (onBall) { ctx.fillStyle = a.el === 'H' || a.el === 'S' ? '#1b2235' : '#fff'; ctx.fillText(t, p[0], p[1] + 0.5); }
        else {
          const y = this.labels === 'el' ? p[1] : p[1] - this.radius(a.el) * this.s * p[3] - 9;
          ctx.fillStyle = this.labels === 'chain' ? TH.acc : TH.dark ? 'rgba(20,26,43,.85)' : 'rgba(255,255,255,.9)';
          ctx.beginPath(); ctx.roundRect ? ctx.roundRect(p[0] - w / 2, y - 9, w, 18, 6) : ctx.rect(p[0] - w / 2, y - 9, w, 18); ctx.fill();
          ctx.fillStyle = this.labels === 'chain' ? '#fff' : TH.ink; ctx.fillText(t, p[0], y + 0.5);
        }
      });
    }
    // 측정
    const ms = this.measure;
    if (ms.length) {
      ctx.setLineDash([5, 4]); ctx.strokeStyle = TH.acc; ctx.lineWidth = 1.8;
      ctx.beginPath(); ms.forEach((i, t) => { const p = P[i]; if (t) ctx.lineTo(p[0], p[1]); else ctx.moveTo(p[0], p[1]); }); ctx.stroke();
      ctx.setLineDash([]);
      ms.forEach((i, t) => {
        const p = P[i];
        ctx.fillStyle = TH.acc; ctx.beginPath(); ctx.arc(p[0] + 12, p[1] - 12, 9, 0, 7); ctx.fill();
        ctx.fillStyle = '#fff'; ctx.font = '700 12px "IBM Plex Sans KR", sans-serif'; ctx.fillText(String(t + 1), p[0] + 12, p[1] - 11.5);
      });
    }
    if (this.hover && this.hover.type === 'bond' && this.m.bonds[this.hover.k]) {
      const b = this.m.bonds[this.hover.k], a = P[b.a], c = P[b.b];
      ctx.strokeStyle = TH.co; ctx.globalAlpha = 0.5; ctx.lineWidth = 10; ctx.lineCap = 'round';
      ctx.beginPath(); ctx.moveTo(a[0], a[1]); ctx.lineTo(c[0], c[1]); ctx.stroke(); ctx.globalAlpha = 1;
    }
    ctx.restore();
  }
  drawEmpty() {
    const ctx = this.ctx; ctx.save();
    ctx.fillStyle = TH.muted; ctx.textAlign = 'center'; ctx.font = '600 15px "IBM Plex Sans KR", "Malgun Gothic", sans-serif';
    ctx.fillText('비어 있어요. 왼쪽에서 원소나 고리를 고른 뒤 여기를 누르세요.', this.W / 2, this.H / 2);
    ctx.restore();
  }
  /* 고르기 */
  pick(x, y, want) {
    const m = this.m; if (!m) return null;
    let best = null, bz = -1e9;
    if (want !== 'bond') m.atoms.forEach((a, i) => {
      if (!this.visible(i)) return;
      const p = this.proj(a.p), r = Math.max(9, this.radius(a.el) * this.s * p[3] + 3);
      if (Math.hypot(p[0] - x, p[1] - y) < r && p[2] > bz) { bz = p[2]; best = { type: 'atom', i }; }
    });
    if (best && want !== 'bond') return best;
    if (want === 'atom') return null;
    let bd = 1e9;
    m.bonds.forEach((b, k) => {
      if (!this.visible(b.a) || !this.visible(b.b)) return;
      const p = this.proj(m.atoms[b.a].p), q = this.proj(m.atoms[b.b].p);
      const dx = q[0] - p[0], dy = q[1] - p[1], l2 = dx * dx + dy * dy || 1;
      let t = ((x - p[0]) * dx + (y - p[1]) * dy) / l2; t = Math.max(0, Math.min(1, t));
      const d = Math.hypot(p[0] + t * dx - x, p[1] + t * dy - y);
      if (d < 9 && d < bd) { bd = d; best = { type: 'bond', k }; }
    });
    return best;
  }
  rotate(dx, dy) { this.R = ortho(mm(mm(ry(dx), rx(dy)), this.R)); this.draw(); }
  bind() {
    const cv = this.cv, pts = new Map();
    let start = null, moved = false, pinch = 0, panMode = false;
    cv.addEventListener('pointerdown', e => {
      cv.setPointerCapture(e.pointerId); pts.set(e.pointerId, [e.clientX, e.clientY]);
      start = [e.clientX, e.clientY]; moved = false; panMode = e.button === 2 || e.shiftKey;
      if (pts.size === 2) { const [a, b] = [...pts.values()]; pinch = Math.hypot(a[0] - b[0], a[1] - b[1]); }
    });
    cv.addEventListener('pointermove', e => {
      const r = cv.getBoundingClientRect(), x = e.clientX - r.left, y = e.clientY - r.top;
      if (!pts.has(e.pointerId)) {
        const h = this.opt.hoverWant ? this.pick(x, y, this.opt.hoverWant()) : null;
        if (JSON.stringify(h) !== JSON.stringify(this.hover)) { this.hover = h; this.draw(); }
        return;
      }
      const prev = pts.get(e.pointerId); pts.set(e.pointerId, [e.clientX, e.clientY]);
      if (Math.hypot(e.clientX - start[0], e.clientY - start[1]) > 5) moved = true;
      if (!moved) return;
      cv.classList.add('turning');
      if (pts.size === 2) {
        const [a, b] = [...pts.values()], d = Math.hypot(a[0] - b[0], a[1] - b[1]);
        if (pinch) { this.zoom = Math.max(0.3, Math.min(6, this.zoom * d / pinch)); this.draw(); } pinch = d; return;
      }
      const dx = e.clientX - prev[0], dy = e.clientY - prev[1];
      if (panMode) { this.pan = [this.pan[0] + dx, this.pan[1] + dy]; this.draw(); }
      else this.rotate(dx * 0.01, dy * 0.01);
    });
    const end = e => {
      if (!pts.has(e.pointerId)) return;
      pts.delete(e.pointerId); cv.classList.remove('turning');
      if (!moved && pts.size === 0 && e.type === 'pointerup' && e.button !== 2) {
        const r = cv.getBoundingClientRect(), x = e.clientX - r.left, y = e.clientY - r.top;
        if (this.opt.onClick) this.opt.onClick(this.pick(x, y, this.opt.clickWant ? this.opt.clickWant() : null), e);
      }
      if (pts.size < 2) pinch = 0;
    };
    cv.addEventListener('pointerup', end); cv.addEventListener('pointercancel', end);
    cv.addEventListener('pointerleave', () => { if (this.hover) { this.hover = null; this.draw(); } });
    cv.addEventListener('contextmenu', e => e.preventDefault());
    cv.addEventListener('wheel', e => { e.preventDefault(); this.zoom = Math.max(0.3, Math.min(6, this.zoom * Math.exp(-e.deltaY * 0.0015))); this.draw(); }, { passive: false });
    cv.addEventListener('keydown', e => {
      const k = { ArrowLeft: [-0.12, 0], ArrowRight: [0.12, 0], ArrowUp: [0, -0.12], ArrowDown: [0, 0.12] }[e.key];
      if (k) { e.preventDefault(); this.rotate(k[0], k[1]); }
      else if (e.key === '+' || e.key === '=') { this.zoom = Math.min(6, this.zoom * 1.15); this.draw(); }
      else if (e.key === '-') { this.zoom = Math.max(0.3, this.zoom / 1.15); this.draw(); }
    });
  }
  toPNG(cb) {
    const c = document.createElement('canvas'), dpr = this.dpr || 1;
    c.width = this.cv.width; c.height = this.cv.height;
    const g = c.getContext('2d'); g.fillStyle = TH.bg; g.fillRect(0, 0, c.width, c.height); g.drawImage(this.cv, 0, 0);
    void dpr; c.toBlob(cb, 'image/png');
  }
}
function redrawAll() { refreshTheme(); ALL.forEach(v => v.draw()); }
export { Viewer, refreshTheme, redrawAll, COL, pOrbitals };
