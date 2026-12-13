/* app/svg2d.js — 2D 그림(engine/layout2d.js 모양)을 SVG 글자로. o: { scale, pairs(Map 원자→비공유 전자쌍 수), charges, numbers, hl(Set), aria, cls, box } */
const n1 = v => (Math.round(v * 10) / 10).toString();
const SUB = n => String(n).split('').map(c => '₀₁₂₃₄₅₆₇₈₉'[+c]).join('');

export function bounds(d, pad) {
  if (!d.atoms.length) return { x0: -4, y0: -3, x1: 4, y1: 3 };
  const xs = d.atoms.map(a => a.x), ys = d.atoms.map(a => a.y), p = pad == null ? 0.8 : pad;
  return { x0: Math.min(...xs) - p, x1: Math.max(...xs) + p, y0: Math.min(...ys) - p, y1: Math.max(...ys) + p };
}
// 탄소는 선의 꼭짓점으로만 (홀로 있거나 전하·표시가 있으면 글자로)
function labelOf(d, i, o) {
  const a = d.atoms[i], bonded = d.bonds.some(b => b.a === i || b.b === i);
  if (a.el === 'C' && bonded && !a.q && !(o.pairs && o.pairs.get(i))) return '';
  const left = d.bonds.filter(b => b.a === i || b.b === i).map(b => d.atoms[b.a === i ? b.b : b.a].x - a.x);
  const h = a.h ? 'H' + (a.h > 1 ? SUB(a.h) : '') : '';
  return left.length && left.every(x => x > 0.2) ? h + a.el : a.el + h;
}
export function svg2d(d, o) {
  o = o || {};
  const S = o.scale || 34, box = o.box || bounds(d), W = (box.x1 - box.x0) * S, H = (box.y1 - box.y0) * S;
  const X = x => (x - box.x0) * S, Y = y => (box.y1 - y) * S;
  const labels = d.atoms.map((a, i) => labelOf(d, i, o));
  let h = `<svg class="${o.cls || 'm2d'}" viewBox="0 0 ${n1(W)} ${n1(H)}" width="${n1(W)}" role="img" aria-label="${o.aria || ''}">`;
  if (o.hl) for (const i of o.hl) { const a = d.atoms[i]; if (a) h += `<circle class="hl" cx="${n1(X(a.x))}" cy="${n1(Y(a.y))}" r="${n1(S * 0.32)}"/>`; }
  const ln = (p, q, cls) => `<line class="${cls || 'ln'}" x1="${n1(p[0])}" y1="${n1(p[1])}" x2="${n1(q[0])}" y2="${n1(q[1])}"/>`;
  for (const b of d.bonds) {
    const A = d.atoms[b.a], B = d.atoms[b.b];
    let p = [X(A.x), Y(A.y)], q = [X(B.x), Y(B.y)];
    const L = Math.hypot(q[0] - p[0], q[1] - p[1]) || 1, u = [(q[0] - p[0]) / L, (q[1] - p[1]) / L], v = [-u[1], u[0]];
    const cut = (pt, i, s) => (labels[i] ? [pt[0] + u[0] * s * S * 0.27, pt[1] + u[1] * s * S * 0.27] : pt);
    p = cut(p, b.a, 1); q = cut(q, b.b, -1);
    const off = (pt, k) => [pt[0] + v[0] * k, pt[1] + v[1] * k];
    if (b.w === 1) h += `<polygon class="wedge" points="${[p, off(q, S * 0.11), off(q, -S * 0.11)].map(x => n1(x[0]) + ',' + n1(x[1])).join(' ')}"/>`;
    else if (b.w === -1) for (let t = 1; t <= 6; t++) { const s = t / 6, c = [p[0] + (q[0] - p[0]) * s, p[1] + (q[1] - p[1]) * s]; h += ln(off(c, S * 0.11 * s), off(c, -S * 0.11 * s), 'ln thin'); }
    else if (b.o === 2) {
      // 이웃이 많은 쪽으로 치우친 두 선 (끝 원자면 가운데를 기준으로)
      let side = 0;
      for (const c of d.bonds) {
        if (c === b) continue;
        for (const [end, other] of [[c.a, c.b], [c.b, c.a]]) if (end === b.a || end === b.b) side += Math.sign((X(d.atoms[other].x) - p[0]) * v[0] + (Y(d.atoms[other].y) - p[1]) * v[1]);
      }
      const terminal = d.bonds.filter(c => c.a === b.a || c.b === b.a).length === 1 || d.bonds.filter(c => c.a === b.b || c.b === b.b).length === 1;
      if (terminal || !side) h += ln(off(p, S * 0.07), off(q, S * 0.07)) + ln(off(p, -S * 0.07), off(q, -S * 0.07));
      else { const k = Math.sign(side) * S * 0.15, in1 = [off(p, k), off(q, k)]; h += ln(p, q) + ln([in1[0][0] + u[0] * S * 0.12, in1[0][1] + u[1] * S * 0.12], [in1[1][0] - u[0] * S * 0.12, in1[1][1] - u[1] * S * 0.12]); }
    } else {
      h += ln(p, q);
      if (b.o === 3) h += ln(off(p, S * 0.12), off(q, S * 0.12)) + ln(off(p, -S * 0.12), off(q, -S * 0.12));
    }
  }
  d.atoms.forEach((a, i) => {
    const x = X(a.x), y = Y(a.y), t = labels[i];
    if (t) {
      // 글자의 원소 기호가 원자 자리에 오게
      const lead = t.startsWith(a.el);
      h += `<text class="el" x="${n1(x + (t.length > a.el.length ? (lead ? -S * 0.13 : S * 0.13) : 0))}" y="${n1(y)}" text-anchor="${t.length > a.el.length ? (lead ? 'start' : 'end') : 'middle'}" dominant-baseline="central">${t}</text>`;
    }
    if (a.q) h += `<text class="chg" x="${n1(x + S * 0.3)}" y="${n1(y - S * 0.33)}" text-anchor="middle">${(Math.abs(a.q) > 1 ? Math.abs(a.q) : '') + (a.q > 0 ? '⊕' : '⊖')}</text>`;
    const n = o.pairs ? o.pairs.get(i) || 0 : 0;
    if (n) {
      // 비공유 전자쌍: 결합이 없는 방향부터
      const used = d.bonds.filter(b => b.a === i || b.b === i).map(b => { const c = d.atoms[b.a === i ? b.b : b.a]; return Math.atan2(c.y - a.y, c.x - a.x); });
      for (let k = 0; k < n; k++) {
        let best = 0, score = -1;
        for (let s = 0; s < 16; s++) { const g = (s * Math.PI) / 8, m = used.length ? Math.min(...used.map(u => Math.abs(Math.atan2(Math.sin(g - u), Math.cos(g - u))))) : 9 - s / 100; if (m > score) { score = m; best = g; } }
        used.push(best);
        const c = [x + Math.cos(best) * S * 0.36, y - Math.sin(best) * S * 0.36], w = [Math.sin(best) * S * 0.08, Math.cos(best) * S * 0.08];
        h += `<circle class="lp" cx="${n1(c[0] + w[0])}" cy="${n1(c[1] + w[1])}" r="${n1(S * 0.04)}"/><circle class="lp" cx="${n1(c[0] - w[0])}" cy="${n1(c[1] - w[1])}" r="${n1(S * 0.04)}"/>`;
      }
    }
  });
  return h + '</svg>';
}
