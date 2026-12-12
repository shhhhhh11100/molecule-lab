// 등치면과 계산 작업자(M1): surface nets(닫힌 면·바깥 법선·넓이·부피), 기울어진 격자, 삼선형 보간, 격자 고르기,
// 빌드된 작업자 번들에서 'qc.props'·'qc.surface'(MO ± 로브, 격자 다시 쓰기, 밀도 + ESP, cube끼리 ESP, 취소)
// 예제 파일의 출처와 라이선스: test/data/README.md
import { readFileSync } from 'node:fs';
import { fileURLToPath } from 'node:url';
import { dirname, join } from 'node:path';
import { Worker } from 'node:worker_threads';
import * as Q from '../src/qc/index.js';
import * as B from '../src/qc/basis.js';
import * as I from '../src/qc/ints.js';
import { surfaceNets, sampler, gridFor, meshStats, dropCavities, QUALITY } from '../src/qc/surface.js';
import { Compute, inlineWorker } from '../src/worker/client.js';
import { buildWorker } from '../build.js';

const root = join(dirname(fileURLToPath(import.meta.url)), 'data');
const read = p => readFileSync(join(root, p), 'utf8');
const parse = p => Q.parseResult(p.split('/').pop(), read(p));
const SHIM = "const { parentPort } = require('node:worker_threads'); globalThis.self = { postMessage: m => parentPort.postMessage(m), set onmessage(f) { parentPort.on('message', d => f({ data: d })); } };\n";
const wrap = w => ({ postMessage: m => w.postMessage(m), terminate: () => w.terminate(), set onmessage(f) { w.on('message', d => f({ data: d })); }, set onerror(f) { w.on('error', e => f(e)); } });

function closedCount(m) {
  const e = new Map();
  for (let t = 0; t < m.idx.length; t += 3) for (let k = 0; k < 3; k++) { const a = m.idx[t + k], b = m.idx[t + (k + 1) % 3], key = a < b ? a * 1e7 + b : b * 1e7 + a; e.set(key, (e.get(key) || 0) + 1); }
  return [...e.values()].filter(x => x !== 2).length;
}

export default async function ({ ok }) {
  // ---- 공 모양 값: 바른·기울어진(왼손) 격자 모두 닫힌 면, 바깥 법선, 넓이·부피 ----
  for (const [name, axes] of [['orthogonal', [[0.2, 0, 0], [0, 0.2, 0], [0, 0, 0.2]]], ['skewed left-handed', [[0.2, 0, 0], [0.06, 0.19, 0], [0, 0.05, -0.21]]]]) {
    const n = [44, 46, 48], o = axes[2][2] > 0 ? [-4.3, -4.6, -4.9] : [-4.3, -4.6, 4.9], c = [0.13, -0.2, 0.1], F = new Float32Array(n[0] * n[1] * n[2]);
    for (let i = 0; i < n[0]; i++) for (let j = 0; j < n[1]; j++) for (let k = 0; k < n[2]; k++) {
      const p = [0, 1, 2].map(d => o[d] + i * axes[0][d] + j * axes[1][d] + k * axes[2][d]);
      F[(i * n[1] + j) * n[2] + k] = -Math.exp(-((p[0] - c[0]) ** 2 + (p[1] - c[1]) ** 2 + (p[2] - c[2]) ** 2) / 2);
    }
    const R = Math.sqrt(-2 * Math.log(0.1)), m = await surfaceNets(F, { origin: o, axes, n }, 0.1, -1), st = meshStats(m);
    let out = 0, er = 0;
    for (let v = 0; v < m.pos.length; v += 3) {
      const d = [m.pos[v] - c[0], m.pos[v + 1] - c[1], m.pos[v + 2] - c[2]], r = Math.hypot(...d);
      er = Math.max(er, Math.abs(r - R)); if ((d[0] * m.nrm[v] + d[1] * m.nrm[v + 1] + d[2] * m.nrm[v + 2]) / r > 0.95) out++;
    }
    ok(m.idx.length > 3000 && closedCount(m) === 0, name + ' grid: closed surface ' + m.idx.length / 3 + ' triangles');
    ok(out === m.pos.length / 3 && er < 0.02, name + ' grid: vertices on the sphere, normals point outward');
    ok(Math.abs(st.area / (4 * Math.PI * R * R) - 1) < 0.01 && Math.abs(st.vol / (4 / 3 * Math.PI * R ** 3) - 1) < 0.015, name + ` grid: area ${st.area.toFixed(2)} and volume ${st.vol.toFixed(2)} (triangles face outward)`);
  }
  // ---- 빈 구멍 빼기: 공 안에 값이 낮은 작은 공(ECP 원자핵 둘레의 밀도처럼)이 있으면 안쪽 면만 뺀다 ----
  {
    const n = [48, 48, 48], h = 0.18, o = [-4.23, -4.23, -4.23], c = [0.31, -0.22, 0.17], F = new Float32Array(n[0] * n[1] * n[2]);
    for (let i = 0; i < n[0]; i++) for (let j = 0; j < n[1]; j++) for (let k = 0; k < n[2]; k++) {
      const x = o[0] + i * h, y = o[1] + j * h, z = o[2] + k * h, r2 = x * x + y * y + z * z, q2 = (x - c[0]) ** 2 + (y - c[1]) ** 2 + (z - c[2]) ** 2;
      F[(i * n[1] + j) * n[2] + k] = Math.exp(-r2 / 4) - 1.5 * Math.exp(-q2 / 0.25);
    }
    const m = await surfaceNets(F, { origin: o, axes: [[h, 0, 0], [0, h, 0], [0, 0, h]], n }, 0.1, 1), d = dropCavities(m), st = meshStats(d), R = Math.sqrt(-4 * Math.log(0.1));
    const inner = [...Array(d.pos.length / 3).keys()].filter(v => Math.hypot(d.pos[3 * v] - c[0], d.pos[3 * v + 1] - c[1], d.pos[3 * v + 2] - c[2]) < 1).length;
    ok(meshStats(m).vol < st.vol && d.dropped === 1 && inner === 0 && closedCount(d) === 0, `cavity inside a density-like blob is removed (${m.pos.length / 3} → ${d.pos.length / 3} vertices)`);
    ok(Math.abs(st.vol / (4 / 3 * Math.PI * R ** 3) - 1) < 0.02, 'the outer surface is kept whole · volume ' + st.vol.toFixed(2));
    const G = new Float32Array(F.length);
    for (let i = 0; i < n[0]; i++) for (let j = 0; j < n[1]; j++) for (let k = 0; k < n[2]; k++) { const x = o[0] + i * h, y = o[1] + j * h, z = o[2] + k * h; G[(i * n[1] + j) * n[2] + k] = Math.exp(-(x * x + y * y + z * z) / 4) + Math.exp(-((x - 2.2) ** 2 + y * y + z * z) / 0.5); }
    const tri = [...Array(m.idx.length / 3).keys()].find(t => Math.hypot(m.pos[3 * m.idx[3 * t]] - c[0], m.pos[3 * m.idx[3 * t] + 1] - c[1], m.pos[3 * m.idx[3 * t] + 2] - c[2]) < 1);
    const opened = { pos: m.pos, nrm: m.nrm, idx: m.idx.filter((_, i) => Math.floor(i / 3) !== tri) };
    ok(dropCavities(opened).dropped === 0, 'an open (clipped) piece is never removed: its signed volume means nothing');
    const solid = await surfaceNets(G, { origin: o, axes: [[h, 0, 0], [0, h, 0], [0, 0, h]], n }, 0.1, 1), ds = dropCavities(solid);
    ok(solid.idx.length > 3000 && ds.dropped === 0 && ds.idx.length === solid.idx.length, 'nothing is removed from a surface without cavities');
  }
  // ---- 삼선형 보간: 일차 함수는 기울어진 격자에서도 그대로 ----
  {
    const spec = { origin: [1, -2, 0.5], axes: [[0.3, 0.1, 0], [0, 0.25, 0.05], [0.02, 0, -0.2]], n: [8, 9, 10] }, f = (x, y, z) => 2 * x - 3 * y + 0.5 * z + 1;
    const values = new Float32Array(720);
    for (let i = 0; i < 8; i++) for (let j = 0; j < 9; j++) for (let k = 0; k < 10; k++) { const p = B.gridPoint(spec, i, j, k); values[(i * 9 + j) * 10 + k] = f(...p); }
    const s = sampler({ ...spec, values }), p = B.gridPoint(spec, 3.3, 4.71, 6.2);
    ok(Math.abs(s(...p) - f(...p)) < 1e-4, 'trilinear sampling on a skewed grid');
  }
  // ---- 격자 고르기: 여백·점 수 상한 ----
  {
    const pts = [[0, 0, 0], [4, 1, -2], [-1, 3, 2]], g = gridFor(pts, 'mid', 5), N = g.n[0] * g.n[1] * g.n[2];
    const hi = [0, 1, 2].map(d => g.origin[d] + (g.n[d] - 1) * g.axes[d][d]);
    ok(N <= QUALITY.mid * 1.1 && pts.every(p => p.every((x, d) => x - 5 >= g.origin[d] - 1e-9 && x + 5 <= hi[d] + 1e-9)), `grid covers atoms + margin within the point budget (${g.n.join('×')})`);
  }

  // ---- 빌드된 작업자에서 ----
  const bundle = await buildWorker();
  const C = new Compute({ make: () => wrap(new Worker(SHIM + bundle.js, { eval: true })), inline: inlineWorker, hardMs: 3000 });
  const r = parse('pyscf/h2co_cart.molden'), ref = JSON.parse(read('pyscf/h2co_ref.json')), nbf = r.basis.nbf;
  const nuclei = r.atoms.map(a => ({ z: a.z, c: a.p.map(x => x / Q.BOHR) }));
  {
    const p = await C.run('qc.props', { basis: r.basis, sets: [r.mo.alpha], density: null, nuclei }).done;
    ok(p.ok && p.cartNorm === 'each' && Math.abs(p.ne - 16) < 1e-8 && p.mulliken.every((q, i) => Math.abs(q - ref.mulliken[i]) < 1e-7) && Math.abs(p.dipole[2] - ref.dipole_au[2]) < 1e-7, 'worker qc.props: orthonormal, 16 electrons, Mulliken and dipole = PySCF');
  }
  {
    // HOMO 격자를 cube와 같은 칸으로: 작업자 등치면 = cube 값으로 바로 만든 등치면
    const cube = parse('pyscf/h2co_homo.cube').grids[0], coef = r.mo.alpha.C.slice((ref.homo - 1) * nbf, ref.homo * nbf);
    const notes = [];
    const s1 = await C.run('qc.surface', { key: 'homo', src: { kind: 'mo', basis: r.basis, cartNorm: 'each', coef }, spec: cube, iso: 0.05, both: true, esp: null, toWorld: null }, { onProgress: (v, n) => notes.push(n) }).done;
    const d1 = await surfaceNets(cube.values, cube, 0.05, 1), d2 = await surfaceNets(cube.values, cube, 0.05, -1);
    const a = s1.meshes.map(m => meshStats({ pos: m.pos.map(x => x / Q.BOHR), idx: m.idx }).area), b = [meshStats(d1).area, meshStats(d2).area];
    ok(s1.meshes.length === 2 && s1.meshes[0].sign === 1 && s1.meshes[1].sign === -1 && a.every((x, i) => Math.abs(x / b[i] - 1) < 0.01), `worker HOMO ± lobes match the PySCF cube (areas ${a.map(x => x.toFixed(2))} vs ${b.map(x => x.toFixed(2))} bohr²)`);
    ok(notes.includes('grid') && Math.abs(s1.max - Math.max(...cube.values.map(Math.abs))) < 1e-4, 'worker computes the grid with progress');
    const notes2 = [];
    const s2 = await C.run('qc.surface', { key: 'homo', src: { kind: 'mo', basis: r.basis, cartNorm: 'each', coef }, spec: cube, iso: 0.1, both: true, esp: null, toWorld: null }, { onProgress: (v, n) => notes2.push(n) }).done;
    ok(!notes2.includes('grid') && s2.meshes[0].idx.length < s1.meshes[0].idx.length, 'changing the isovalue reuses the cached grid');
  }
  {
    // 밀도 표면 + ESP (기저 함수로): 꼭짓점 몇 개를 직접 계산과 비교, O 쪽이 음수
    const spec = gridFor(nuclei.map(x => x.c), 'low', 6);
    const s = await C.run('qc.surface', { key: 'dens', src: { kind: 'density', basis: r.basis, cartNorm: 'each', sets: [r.mo.alpha] }, spec, iso: 0.002, both: false, esp: { kind: 'basis', basis: r.basis, cartNorm: 'each', sets: [r.mo.alpha], density: null, nuclei }, toWorld: null }).done;
    const m = s.meshes[0], setup = I.espSetup(B.prepBasis(r.basis), I.densityMatrix([r.mo.alpha], nbf));
    let e = 0;
    for (const v of [0, 7, Math.floor(m.esp.length / 2), m.esp.length - 1]) { const p = [m.pos[3 * v], m.pos[3 * v + 1], m.pos[3 * v + 2]].map(x => x / Q.BOHR); e = Math.max(e, Math.abs(I.espAt(setup, nuclei, ...p) - m.esp[v])); }
    let iMin = 0; for (let v = 1; v < m.esp.length; v++) if (m.esp[v] < m.esp[iMin]) iMin = v;
    const pMin = [m.pos[3 * iMin], m.pos[3 * iMin + 1], m.pos[3 * iMin + 2]], dO = Math.hypot(...pMin.map((x, d) => x - r.atoms[1].p[d])), dC = Math.hypot(...pMin.map((x, d) => x - r.atoms[0].p[d]));
    ok(e < 1e-5 && s.espRange[0] < -0.02 && s.espRange[1] > 0.02, `worker ESP on the density surface = direct (range ${s.espRange.map(x => x.toFixed(3))} Eh/e)`);
    ok(dO < dC, 'most negative ESP is next to oxygen');
  }
  {
    // cube끼리: 밀도 cube 표면에 퍼텐셜 cube 값을 입힌다
    const d = parse('pyscf/h2co_density.cube').grids[0], p = parse('pyscf/h2co_esp.cube').grids[0];
    const s = await C.run('qc.surface', { key: null, src: { kind: 'grid', values: d.values, spec: d }, iso: 0.002, both: false, esp: { kind: 'grid', values: p.values, spec: p }, toWorld: null }).done;
    ok(s.meshes[0].esp.length === s.meshes[0].pos.length / 3 && s.espRange[0] < 0 && s.espRange[1] > 0, 'cube density surface colored by the potential cube');
  }
  {
    // 오래 걸리는 격자는 취소된다
    const spec = gridFor(nuclei.map(x => x.c), 'high', 8);
    let job; const first = new Promise(res => { job = C.run('qc.surface', { key: 'big', src: { kind: 'density', basis: r.basis, cartNorm: 'each', sets: [r.mo.alpha] }, spec, iso: 0.002, both: false, esp: null, toWorld: null }, { onProgress: () => res() }); });
    await first; const w0 = C.w, t0 = Date.now(); job.cancel();
    const e = await job.done.catch(x => x);
    const dt = Date.now() - t0;
    // 같은 작업자가 살아 있으면 협조식으로 멈춘 것(hardMs 안에 안 멈추면 작업자를 끝내고 C.w가 바뀐다)
    ok(e && e.code === 'cancelled' && C.w === w0 && dt < 1500, 'surface job stops cooperatively when cancelled (no worker restart) · ' + dt + ' ms');
  }
  C.terminate();
}
