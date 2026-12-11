/* canon.js — 이성질체 비교 키(WL), 이중 결합 입체, 6원 고리 모양 */
import { dihedral } from './vec.js';
import { adj, isH } from './mol.js';
import { rings } from './rings.js';

export function wl(m, A) {
  A = A || adj(m);
  let lab = m.atoms.map(a => a.el + (a.q ? (a.q > 0 ? '+' + a.q : a.q) : ''));
  let nClass = new Set(lab).size, strs = lab;
  for (let it = 0; it < m.atoms.length + 1; it++) {
    strs = lab.map((l, i) => l + '(' + A[i].map(n => (n.o === 1.5 ? ':' : n.o) + lab[n.j]).sort().join(',') + ')');
    const uniq = [...new Set(strs)].sort(), idx = new Map(uniq.map((s, k) => [s, k]));
    const next = strs.map(s => String(idx.get(s)));
    const nc = uniq.length;
    lab = next;
    if (nc === nClass) break;
    nClass = nc;
  }
  return { rank: lab.map(Number), label: strs };
}
export function doubleStereo(m, A, W) {
  A = A || adj(m); W = W || wl(m, A);
  const rs = rings(m, A), out = [];
  m.bonds.forEach((b, k) => {
    if (b.o !== 2 || m.atoms[b.a].el !== 'C' || m.atoms[b.b].el !== 'C') return;
    const inRing = rs.some(r => r.includes(b.a) && r.includes(b.b));
    const sa = A[b.a].filter(n => n.j !== b.b).map(n => n.j), sb = A[b.b].filter(n => n.j !== b.a).map(n => n.j);
    const info = { k, a: b.a, b: b.b, ring: inRing, possible: false };
    if (sa.length === 2 && sb.length === 2 && W.label[sa[0]] !== W.label[sa[1]] && W.label[sb[0]] !== W.label[sb[1]] && !inRing) {
      info.possible = true;
      const pickRef = s => { const heavy = s.filter(j => !isH(m, j)); if (heavy.length === 1) return { j: heavy[0], clear: true }; return { j: W.label[s[0]] > W.label[s[1]] ? s[0] : s[1], clear: false }; };
      const ra = pickRef(sa), rb = pickRef(sb);
      const d = dihedral(m.atoms[ra.j].p, m.atoms[b.a].p, m.atoms[b.b].p, m.atoms[rb.j].p);
      info.cis = Math.abs(d) < 90; info.clear = ra.clear && rb.clear; info.x = ra.j; info.y = rb.j;
      info.desc = [W.label[b.a], W.label[b.b]].sort().join('=') + (info.cis ? 'Z' : 'E');
    }
    out.push(info);
  });
  return out;
}
export function canonKey(m) {
  const A = adj(m), W = wl(m, A);
  const st = doubleStereo(m, A, W).filter(s => s.possible).map(s => s.desc).sort();
  return W.label.slice().sort().join('|') + '#' + st.join(';');
}
export function ringShape(m, r) {
  if (r.length !== 6) return null;
  const d = r.map((x, t) => dihedral(m.atoms[r[t]].p, m.atoms[r[(t + 1) % 6]].p, m.atoms[r[(t + 2) % 6]].p, m.atoms[r[(t + 3) % 6]].p));
  const mx = Math.max(...d.map(Math.abs)), mn = Math.min(...d.map(Math.abs));
  if (mx < 12) return { key: 'flat', ko: '평면', d };
  const alt = d.every((x, t) => Math.sign(x) !== Math.sign(d[(t + 1) % 6]));
  if (alt && mn > 30) return { key: 'chair', ko: '의자형', d };
  if (mn < 15) return { key: 'boat', ko: '보트형', d };
  return { key: 'twist', ko: '꼬인 보트형', d };
}
