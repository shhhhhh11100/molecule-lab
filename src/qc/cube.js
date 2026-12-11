/* qc/cube.js — Gaussian cube 격자 파일(.cube, .cub) 읽기 (Gaussian cubegen, PySCF cubegen, ORCA orca_plot, Multiwfn 등)
   줄 1–2: 설명. 줄 3: 원자 수(음수면 MO 번호 줄이 더 있다), 원점. 줄 4–6: 축마다 점 수와 한 칸 벡터(점 수가 음수면 Å).
   그다음 원자(원자 번호, 전하, x, y, z), 그다음 값(z가 가장 빨리 바뀐다). 한 파일에 MO가 여럿이면 점마다 MO 수만큼 값이 이어진다.
   종류는 설명 줄로 짐작한다: potential/ESP → 'potential', density → 'density', MO·orbital → 'orbital', 그 밖 'field' */
import { lines, nums, num, newResult, atomsOf, fail, BOHR } from './util.js';

export function cubeKind(title) {
  const s = String(title);
  if (/potential|\besp\b|\bmep\b/i.test(s)) return 'potential';
  if (/density|rho\b/i.test(s)) return 'density';
  if (/orbital|\bmo\b|homo|lumo/i.test(s)) return 'orbital';
  return 'field';
}

export function parseCube(text, file) {
  const L = lines(text), r = newResult('cube', file);
  const bad = line => fail(`cube 파일 형식이 맞지 않아요 (${line}번째 줄)`, 'qcBadCube', { line });
  const h = nums(L[2]);
  if (h.length < 4 || !Number.isInteger(h[0])) throw bad(3);
  const nat = Math.abs(h[0]), withMO = h[0] < 0, nval = h.length >= 5 && h[4] > 1 ? Math.round(h[4]) : 1;
  const ax = [3, 4, 5].map(k => { const t = nums(L[k]); if (t.length < 4 || !Number.isInteger(t[0]) || t[0] === 0) throw bad(k + 1); return t; });
  const ang = ax[0][0] < 0;
  const u = ang ? 1 / BOHR : 1;
  const spec = { origin: h.slice(1, 4).map(v => v * u), axes: ax.map(t => t.slice(1, 4).map(v => v * u)), n: ax.map(t => Math.abs(t[0])) };
  const Z = [], P = [], q = [];
  for (let a = 0; a < nat; a++) {
    const t = nums(L[6 + a]);
    if (t.length < 5) throw bad(7 + a);
    Z.push(Math.round(t[0])); q.push(t[1]); P.push([t[2] * u * BOHR, t[3] * u * BOHR, t[4] * u * BOHR]);
  }
  let k = 6 + nat, mos = [];
  if (withMO) { const t = nums(L[k]); mos = t.slice(1, 1 + Math.round(t[0])); k++; }
  const nset = withMO ? Math.max(1, mos.length) : nval;
  const npts = spec.n[0] * spec.n[1] * spec.n[2], want = npts * nset;
  // 값: 남은 글자를 한꺼번에 나눠 읽는다
  const rest = L.slice(k).join(' ').trim(), tok = rest ? rest.split(/\s+/) : [];
  if (tok.length < want) throw fail(`cube 파일의 격자 값 수가 모자라요 (${tok.length}/${want})`, 'qcCubeSize', { got: tok.length, want });
  const vals = Array.from({ length: nset }, () => new Float32Array(npts));
  for (let p = 0, t = 0; p < npts; p++) for (let s = 0; s < nset; s++) vals[s][p] = num(tok[t++]);
  const title = (L[0] + ' ' + L[1]).trim(), kind = withMO ? 'orbital' : cubeKind(title);
  r.title = L[0].trim() || null;
  r.program = /PySCF/i.test(L[1]) ? 'PySCF' : null;
  r.atoms = atomsOf(Z.filter(z => z > 0), P.filter((p, i) => Z[i] > 0));
  r.zeff = q;
  r.frames = [{ p: r.atoms.map(a => a.p.slice()), e: null, conv: null }];
  r.grids = vals.map((v, s) => ({ kind, label: (file || 'cube') + (nset > 1 ? ` #${withMO ? mos[s] : s + 1}` : ''), title, origin: spec.origin, axes: spec.axes, n: spec.n, values: v, mo: withMO ? mos[s] : null }));
  r.normal = null;
  return r;
}
