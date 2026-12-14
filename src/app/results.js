/* app/results.js — 오른쪽 '계산 결과' 칸: 결과 파일 열기·합치기, 요약, 최적화 단계, 진동·IR, 오비탈·표면·ESP, 전하·쌍극자
   · 파일 형식은 내용으로 알아본다(qc/index.js detect). 여러 파일을 한꺼번에 열면 같은 분자끼리 합친다.
   · 결과의 대표 구조(마지막 구조)를 v1 분자로 바꿔 3D에 올린다(S.resMol). 분석·이름·측정·저장은 v1 그대로.
   · 결과 위에 그리는 것(최적화 단계, 진동, 표면, 전하, 쌍극자)은 지금 3D 분자가 S.resMol일 때만 보인다(decorate).
     사용자가 분자를 고치면 S.m이 새 객체가 되어 저절로 꺼지고, 되돌리기로 돌아오면 다시 보인다.
   · 단계 보기·진동은 S.resMol의 좌표만 바꾼다(결합은 그대로). 고치기·저장·되돌리기 전에 main.js가 settle()을 불러
     진동을 멈추고 지금 단계의 좌표로 돌려놓는다(움직이던 중간 좌표가 기록·파일에 들어가지 않게).
   · 무거운 계산(MO 계수 검사·전하·쌍극자, 격자·등치면·ESP)은 계산 작업자(worker/qc.js)에서. 진행률과 취소 단추를 보인다.
   화면 글자는 i18n 표에서(test/i18n.test.js가 이 폴더의 한국어 문자열을 막는다). */
import * as Q from '../qc/index.js';
import { gridFor } from '../qc/surface.js';
import { rotate } from '../qc/align.js';
import { LOBE } from '../render/colors.js';
import { PT } from '../engine/ptable.js';
import { t } from '../i18n/index.js';

const MINUS = '−';
const sgn = (v, d) => (v < 0 && Math.abs(v) >= 0.5 * 10 ** -d ? MINUS : '') + Math.abs(v).toFixed(d);
const pm = (v, d) => (Math.abs(v) < 0.5 * 10 ** -d ? (0).toFixed(d) : (v > 0 ? '+' : MINUS) + Math.abs(v).toFixed(d));
const signed = v => (v > 0 ? '+' : v < 0 ? MINUS : '') + Math.abs(v);
const clamp = (v, a, b) => Math.max(a, Math.min(b, v));
// 지금 결과에 더하기만 하는 형식
const ADDON = new Set(['cube', 'vibspectrum', 'g98']);
const FF_TERMS = ['bond', 'angle', 'stbn', 'oop', 'tor', 'vdw', 'ele'];
const VIB_COLOR = '#f08c00', DIP_COLOR = '#d6336c';
const SERIES = ['#1c7ed6', '#e8590c', '#2f9e44', '#ae3ec9', '#f59f00'];
// IR 스케일 인자: NIST CCCBDB Release 22 (2022년 5월), https://cccbdb.nist.gov/vsfx.asp
export const SCALES = [
  ['none', 1], ['HF/6-31G*', 0.899], ['MP2/6-31G*', 0.943], ['B3LYP/6-31G*', 0.960], ['B3LYP/cc-pVDZ', 0.970], ['B3LYP/cc-pVTZ', 0.967],
  ['PBE0/6-31G*', 0.950], ['M06-2X/6-31G*', 0.947], ['ωB97X-D/6-31G*', 0.949], ['custom', null],
];
const normMB = s => String(s || '').toUpperCase().replace(/\(D\)/g, '*').replace(/\(D,P\)/g, '**').replace(/\s+/g, '');
// ESP 색: 음수(전자가 많은 쪽) 빨강 → 주황 → 초록 → 하늘 → 파랑 양수
const ESP_STOPS = [[-1, [0.84, 0.12, 0.12]], [-0.5, [0.98, 0.62, 0.14]], [0, [0.36, 0.78, 0.32]], [0.5, [0.2, 0.62, 0.9]], [1, [0.16, 0.26, 0.84]]];
function espRGB(x) {
  x = clamp(x, -1, 1);
  for (let i = 1; i < ESP_STOPS.length; i++) if (x <= ESP_STOPS[i][0]) { const [a, ca] = ESP_STOPS[i - 1], [b, cb] = ESP_STOPS[i], u = (x - a) / (b - a); return ca.map((c, k) => c + (cb[k] - c) * u); }
  return ESP_STOPS[ESP_STOPS.length - 1][1];
}
const SYM_GREEK = { SG: 'Σ', PI: 'Π', DLT: 'Δ', PHI: 'Φ' };
export function symLabel(s) {
  const m = String(s || '').trim().match(/^(SG|PI|DLT|PHI|[ABET])(\d*)([GU]?)(['"]*)([+-]?)$/i);
  if (!m) return String(s || '').replace(/[&<>"]/g, '');
  const head = SYM_GREEK[m[1].toUpperCase()] || m[1].toUpperCase(), sub = m[2] + m[3].toLowerCase();
  return head + (sub ? `<sub>${sub}</sub>` : '') + m[4].replace(/'/g, '′').replace(/"/g, '″') + (m[5] ? `<sup>${m[5] === '-' ? MINUS : '+'}</sup>` : '');
}
const css = c => `rgb(${c.map(v => Math.round(v * 255)).join(',')})`;
const ESP_GRAD = `linear-gradient(to right, ${ESP_STOPS.map(([x, c]) => `${css(c)} ${(x + 1) * 50}%`).join(', ')})`;
// 전하 색: 음수 빨강 · 0 흰색 · 양수 파랑
const qRGB = x => { x = clamp(x, -1, 1); const w = [0.96, 0.96, 0.96], c = x < 0 ? [0.86, 0.17, 0.17] : [0.16, 0.36, 0.9], u = Math.abs(x); return w.map((v, k) => v + (c[k] - v) * u); };
// 눈금: 1·2·5 × 10^k
function ticks(lo, hi, n) {
  const raw = (hi - lo) / Math.max(1, n), p = 10 ** Math.floor(Math.log10(raw)), m = raw / p, step = (m < 1.5 ? 1 : m < 3.5 ? 2 : m < 7.5 ? 5 : 10) * p, out = [];
  for (let v = Math.ceil(lo / step) * step; v <= hi + step * 1e-9; v += step) out.push(Math.abs(v) < step * 1e-9 ? 0 : v);
  return { list: out, step };
}
const tickText = (v, step) => { const d = Math.max(0, -Math.floor(Math.log10(step) + 1e-9)); return sgn(v, d); };
const powText = v => { const x = 10 ** v; return Math.abs(v) <= 3 ? (x >= 1 ? String(Math.round(x)) : String(+x.toPrecision(1))) : '1e' + (v < 0 ? MINUS : '') + Math.abs(v); };

export function createResults(ctx) {
  const { S, V, $, esc, status, engText, loadMol, renderSide, readV1, compute } = ctx;
  const live = () => !!(S.res && S.resMol && S.m === S.resMol);
  let seq = 0, raf = 0, playT = 0, vibT0 = 0;
  const fresh = () => ({
    id: ++seq, sub: 'sum', frame: -1, mode: -1, vibOn: false, amp: 1, arrows: true,
    scale: 'none', custom: 1, fwhm: 16, irT: false,
    sel: null, iso: 0.03, densIso: 0.002, esp: true, espAbs: 0, qual: 'mid', win: 5,
    meshes: null, job: null, prog: 0, busy: null, surfErr: null,
    qset: null, qShow: false, qColor: false, dipShow: false, dipConv: 'chem',
    calc: null, ecp: false, pending: null,
  });
  let V3 = fresh();

  /* ---------- 결과에서 꺼내기 ---------- */
  const frames = R => R.frames.filter(f => f.p);
  const chartFrames = R => R.frames.filter(f => f.e != null || f.gnorm != null || (f.conv && f.conv.length));
  const lastFrame = () => frames(S.res).length - 1;
  const curFrame = () => (V3.frame < 0 ? lastFrame() : Math.min(V3.frame, lastFrame()));
  const atFinal = () => curFrame() === lastFrame();
  const setsOf = R => (R.mo.beta ? [R.mo.alpha, R.mo.beta] : [R.mo.alpha]);
  const canBasis = R => !!(R && R.mo && R.mo.alpha && R.mo.alpha.C && R.basis && R.moFrame && (!R.mo.beta || R.mo.beta.C));
  const calcOK = () => !!(V3.calc && V3.calc !== 'busy' && V3.calc.ok);
  const nucleiB = R => R.moFrame.atoms.map((p, i) => ({ z: R.zeff ? R.zeff[i] : R.atoms[i].z, c: p.map(x => x / Q.BOHR) }));
  function scaleNow() {
    if (V3.scale === 'custom') return V3.custom;
    const s = SCALES.find(x => x[0] === V3.scale); return s ? s[1] : 1;
  }
  const matchScale = R => { const k = normMB(R.method) + '/' + normMB(R.basisSet); return SCALES.find(x => x[1] && normMB(x[0]) === k); };
  function levels(R, spin) {
    const key = spin === 'b' ? 'beta' : 'alpha';
    if (R.mo && R.mo[key]) return R.mo[key].e.map((e, i) => ({ i, e, occ: R.mo[key].occ[i] }));
    if (R.orbitals && R.orbitals[key]) return R.orbitals[key].map((o, i) => ({ i, e: o.e, occ: o.occ }));
    return null;
  }
  const orbCubes = R => R.grids.map((g, gi) => ({ g, gi })).filter(x => x.g.kind === 'orbital' || x.g.kind === 'density' || x.g.kind === 'field');
  function chargeSets(R) {
    const L = Object.keys(R.charges).filter(k => R.atoms && R.charges[k] && R.charges[k].length === R.atoms.length).map(k => ({ k, q: R.charges[k] }));
    // 반경험 결과의 기저는 그림용(STO-6G)이라 그 위의 Mulliken은 방법의 전하가 아니다 → 넣지 않는다. 비경험 결과는 같은 값이 이미 있다
    if (calcOK() && !V3.ecp && V3.calc.mulliken && R.format !== 'semi' && R.format !== 'ab') L.push({ k: 'calc', q: V3.calc.mulliken });
    return L;
  }
  const curSet = () => { const L = chargeSets(S.res); return L.find(x => x.k === V3.qset) || L[0] || null; };
  function dipoleInfo(R) {
    const file = R.dipole ? { v: R.dipole.v, tot: R.dipole.tot } : null;
    let calc = null;
    if (calcOK() && !V3.ecp && V3.calc.dipole && !((R.format === 'semi' || R.format === 'ab') && R.dipole)) {   // AM1·PM3는 자기 쌍극자가 있다(그림용 기저 위 값은 쓰지 않는다)
      let v = V3.calc.dipole.map(x => x * Q.DEBYE);
      if (R.moFrame && R.moFrame.T) v = rotate(R.moFrame.T.R, v);
      calc = { v, tot: Math.hypot(...v) };
    }
    return { file, calc, use: file || calc };
  }

  /* ---------- 열기 ---------- */
  async function openFiles(list) {
    const files = [...list];
    if (!files.length) return;
    status(() => t('st.reading'));
    const texts = await Promise.all(files.map(f => f.text().then(tx => ({ name: f.name, tx }), e => ({ name: f.name, e }))));
    const rs = [], v1 = [], errs = [];
    for (const it of texts) {
      if (it.e) { errs.push(it); continue; }
      try {
        const r = Q.parseResult(it.name, it.tx, { asResult: files.length > 1 });
        if (r) rs.push(r); else v1.push(it);
      } catch (e) { errs.push({ name: it.name, e }); }
    }
    const errText = () => errs.map(x => t('st.openErrFile', { file: esc(x.name), msg: esc(engText(x.e) || String(x.e)) })).join('<br>');
    // 결과 파일이 없으면 v1처럼 구조 파일 하나를 연다
    if (!rs.length) {
      if (v1.length) {
        const it = v1[0];
        try { const m = readV1(it.name, it.tx); loadMol(m); const n = m.atoms.length; status(() => t('st.opened', { file: esc(it.name), n }) + (errs.length ? '<br>' + errText() : ''), 'good'); }
        catch (e) { status(() => t('st.openErr', { msg: esc(engText(e)) }), 'warn'); }
      } else if (errs.length) status(() => (errs.length === 1 ? t('st.openErr', { msg: esc(engText(errs[0].e) || String(errs[0].e)) }) : errText()), 'warn');
      return;
    }
    // cube·vibspectrum·g98.out만 열었고 지금 결과와 원자가 같으면 지금 결과에 더한다
    const addTo = S.res && rs.every(r => ADDON.has(r.format)) && rs.every(r => !r.atoms || sameAtoms(S.res.atoms, r.atoms));
    if (!addTo) { settle(); dropSurfaces(); V3 = fresh(); }
    const { res, extra } = Q.mergeResults(addTo ? [S.res, ...rs] : rs);
    if (!res.atoms && S.m.atoms.length) Q.withGeometry(res, S.m.atoms);
    const names = res.files.map(esc).join(', ');
    const geo = extra.filter(r => r.why === 'geomDiffers'), other = extra.filter(r => r.why !== 'geomDiffers');
    const skip = (other.length ? '<br>' + t('st.resSkip', { files: other.map(r => esc(r.files.join(', '))).join(', ') }) : '')
      + (geo.length ? '<br>' + t('st.resGeom', { files: geo.map(r => esc(r.files.join(', '))).join(', ') }) : '');
    const fail = errs.length ? '<br>' + errText() : '';
    S.res = res;
    S.tab = 'res';
    if (addTo && res.atoms && S.resMol && S.resMol.atoms.length === res.atoms.length) {
      renderSide(); ctx.syncViewer();
      status(() => t('st.resAdded', { files: esc(rs.map(r => r.files.join(', ')).join(', ')) }) + skip + fail, 'good');
      return;
    }
    startCheck(res);
    if (res.atoms) {
      S.resMol = Q.resultMol(res);
      loadMol(S.resMol);
      const n = res.atoms.length;
      status(() => t('st.resOpened', { files: names, n }) + skip + fail, 'good');
    } else {
      S.resMol = null;
      renderSide(); ctx.syncViewer();
      status(() => t('st.resNoGeom', { files: names }) + skip + fail, 'warn');
    }
  }
  // 앱이 계산한 결과(역장: qc/ff.js, 반경험: qc/semi.js)를 연다. 분자는 계산한 것의 결합을 그대로 쓰고, 고치기 전 분자는 되돌리기 기록에 남는다
  function openComputed(res, sub) {
    settle(); dropSurfaces(); V3 = fresh();
    V3.sub = sub || 'sum';
    S.res = res; S.tab = 'res';
    startCheck(res);   // 반경험 결과(그림용 기저·MO 계수)면 검사하고 표면을 그릴 수 있게
    S.resMol = Q.resultMol(res);
    loadMol(S.resMol);
  }
  const sameAtoms = (a, b) => !a || !b || (a.length === b.length && a.every((x, i) => x.z === b[i].z));

  // MO 계수 검사 + 전하·쌍극자(작업자). ECP를 쓴 Molden(유효 핵전하가 없음)은 전자 수로 짐작해 ESP·계산 전하를 끈다
  function startCheck(R) {
    if (!canBasis(R) || !R.atoms) return;
    if (!R.zeff) {
      const ne = setsOf(R).reduce((s, x) => s + x.occ.reduce((a, b) => a + b, 0), 0), Z = R.atoms.reduce((s, a) => s + a.z, 0);
      if (Z - ne >= 10) { V3.ecp = true; Q.warn(R, 'ecpGuess', { n: Math.round(Z - ne) }); }
    }
    V3.calc = 'busy';
    const mine = V3;
    compute.run('qc.props', { basis: R.basis, sets: setsOf(R), density: R.density || null, nuclei: nucleiB(R) }).done
      .then(c => { mine.calc = c; if (!c.ok) Q.warn(R, 'basisMismatch', { e: c.err.toExponential(1) }); })
      .catch(e => { mine.calc = { ok: false, err: NaN, fail: engText(e) || String(e && e.message || e) }; Q.warn(R, 'basisMismatch', { e: '?' }); })
      .finally(() => {
        if (V3 !== mine || S.res !== R) return;
        const p = mine.pending; mine.pending = null;
        if (p && calcOK()) runSurface(p); else { renderSide(); ctx.syncViewer(); }
      });
  }

  /* ---------- 단계·진동 (S.resMol 좌표만 바꾼다) ---------- */
  function placeFrame(k) {
    const f = frames(S.res)[k];
    if (!f || !S.resMol) return;
    S.resMol.atoms.forEach((a, i) => { a.p = f.p[i].slice(); });
    V.porbCache = null;
  }
  function backToResult() {
    settle();
    S.resMol = Q.resultMol(S.res); V3.frame = -1;
    loadMol(S.resMol);
    S.tab = 'res'; renderSide();
  }
  // 표면·진동은 마지막(계산한) 구조에서만
  function toFinal() { if (!atFinal()) { V3.frame = -1; placeFrame(lastFrame()); ctx.reanalyze(); } }
  function ensureLive() { if (!live() && S.res && S.res.atoms) backToResult(); return live(); }
  function setFrame(k, quiet) {
    if (!ensureLive()) return;
    stopVib(false);
    const n = frames(S.res).length;
    k = clamp(Math.round(k), 0, n - 1);
    V3.frame = k === n - 1 ? -1 : k;
    placeFrame(k);
    if (quiet) { patchOpt(); ctx.syncViewer(); } else { ctx.reanalyze(); renderSide(); ctx.syncViewer(); }
  }
  function stopPlay() { if (playT) { clearInterval(playT); playT = 0; } }
  function play() {
    if (playT) { stopPlay(); ctx.reanalyze(); renderSide(); return; }
    if (!ensureLive()) return;
    const n = frames(S.res).length;
    if (atFinal()) setFrame(0, true);
    playT = setInterval(() => {
      if (!live()) { stopPlay(); renderSide(); return; }
      const k = curFrame() + 1;
      setFrame(k, true);
      if (k >= n - 1) { stopPlay(); ctx.reanalyze(); renderSide(); }
    }, Math.max(120, Math.min(450, 4000 / n)));
    renderSide();
  }
  const vibScale = m => { let mx = 0; for (let i = 0; i < m.length; i += 3) mx = Math.max(mx, Math.hypot(m[i], m[i + 1], m[i + 2])); return mx > 0 ? 0.35 / mx : 0; };
  function startVib() {
    const R = S.res;
    if (!R.vib || !R.vib.modes || V3.mode < 0 || !ensureLive()) return;
    stopPlay(); toFinal();
    V3.vibOn = true; vibT0 = performance.now();
    const m = R.vib.modes[V3.mode], sc = vibScale(m), base = frames(R)[lastFrame()].p;
    const step = now => {
      if (!V3.vibOn || !live()) { stopVib(true); return; }
      const s = Math.sin(2 * Math.PI * (now - vibT0) / 900) * sc * V3.amp;
      S.resMol.atoms.forEach((a, i) => { a.p = [base[i][0] + s * m[3 * i], base[i][1] + s * m[3 * i + 1], base[i][2] + s * m[3 * i + 2]]; });
      V.porbCache = null; V.draw();
      raf = requestAnimationFrame(step);
    };
    raf = requestAnimationFrame(step);
  }
  function stopVib(restore = true) {
    if (raf) { cancelAnimationFrame(raf); raf = 0; }
    const was = V3.vibOn; V3.vibOn = false;
    if (restore && was && live()) placeFrame(curFrame());
  }
  // 고치기·저장·되돌리기 전에: 움직임을 멈추고 지금 단계 좌표로
  function settle() { stopPlay(); stopVib(true); }

  /* ---------- 3D에 얹기 ---------- */
  function arrowsNow() {
    const R = S.res, out = [];
    if (V3.mode >= 0 && V3.arrows && (V3.sub === 'vib' || V3.vibOn) && R.vib && R.vib.modes && atFinal()) {
      // 가장 많이 움직이는 원자의 화살표가 1.3 Å(진폭 1일 때). 원자 공 밖으로 나오게 길게
      const m = R.vib.modes[V3.mode], sc = vibScale(m) * V3.amp * (1.3 / 0.35), base = frames(R)[lastFrame()].p;
      base.forEach((p, i) => { const v = [m[3 * i] * sc, m[3 * i + 1] * sc, m[3 * i + 2] * sc]; if (Math.hypot(...v) > 0.12) out.push({ p, v, color: VIB_COLOR, r: 0.05 }); });
    }
    const d = V3.dipShow && dipoleInfo(R).use;
    if (d && d.tot > 0.05) {
      const P = S.resMol.atoms, ms = P.map(a => (PT[a.el] ? PT[a.el].m : 12)), M = ms.reduce((a, b) => a + b, 0);
      const c = [0, 1, 2].map(k => P.reduce((s, a, i) => s + ms[i] * a.p[k], 0) / M);
      const L = clamp(0.9 * d.tot, 0.9, 4.5), dir = d.v.map(x => x / d.tot * (V3.dipConv === 'chem' ? -1 : 1));
      out.push({ p: c.map((x, k) => x - dir[k] * L / 2), v: dir.map(x => x * L), color: DIP_COLOR, r: 0.07, cross: V3.dipConv === 'chem' });
    }
    return out;
  }
  function decorate() {
    const on = live();
    V.arrows = on ? arrowsNow() : [];
    const s = on && (V3.qShow || V3.qColor) ? curSet() : null;
    if (s && V3.qColor) { const mx = Math.max(0.3, ...s.q.map(Math.abs)); V.atomColors = s.q.map(v => css(qRGB(v / mx))); } else V.atomColors = null;
    V.atomText = s && V3.qShow ? s.q.map(v => pm(v, 2)) : null;
    V.surfOn = on && !!V3.meshes && atFinal() && !V3.vibOn;
  }

  /* ---------- 표면 (작업자) ---------- */
  function dropSurfaces() { if (V3.job) { V3.job.cancel(); V3.job = null; } V3.meshes = null; V3.busy = null; V.setSurfaces(null); }
  const potentialGrid = R => R.grids.find(g => g.kind === 'potential');
  function surfArgs(sel) {
    const R = S.res;
    if (sel.kind === 'cube') {
      const g = R.grids[sel.gi], spec = { origin: g.origin, axes: g.axes, n: g.n }, dens = g.kind === 'density', pot = potentialGrid(R);
      return { key: null, src: { kind: 'grid', values: g.values, spec }, iso: dens ? V3.densIso : V3.iso, both: !dens, esp: dens && V3.esp && pot ? { kind: 'grid', values: pot.values, spec: { origin: pot.origin, axes: pot.axes, n: pot.n } } : null, toWorld: null };
    }
    const atomsB = R.moFrame.atoms.map(p => p.map(x => x / Q.BOHR)), basis = R.basis, cartNorm = V3.calc.cartNorm;
    if (sel.kind === 'mo') {
      const set = R.mo[sel.spin === 'b' ? 'beta' : 'alpha'], n = basis.nbf;
      return { key: `${V3.id}|mo|${sel.spin}|${sel.i}|${V3.qual}`, src: { kind: 'mo', basis, cartNorm, coef: set.C.slice(sel.i * n, (sel.i + 1) * n) }, spec: gridFor(atomsB, V3.qual, 6.5), iso: V3.iso, both: true, esp: null, toWorld: R.moFrame.T };
    }
    const sets = setsOf(R);
    return { key: `${V3.id}|dens|${V3.qual}`, src: { kind: 'density', basis, cartNorm, sets }, spec: gridFor(atomsB, V3.qual, 7), iso: V3.densIso, both: false,
      esp: V3.esp && !V3.ecp ? { kind: 'basis', basis, cartNorm, sets, density: R.density || null, nuclei: nucleiB(R) } : null, toWorld: R.moFrame.T };
  }
  function runSurface(sel) {
    if (V3.job) V3.job.cancel();
    if (!ensureLive()) return;
    stopPlay(); stopVib(true); toFinal();
    let args;
    try { args = surfArgs(sel); } catch (e) { V3.surfErr = String(e && e.message || e); renderSide(); return; }
    V3.busy = sel; V3.prog = 0; V3.surfErr = null;
    const mine = V3, job = compute.run('qc.surface', args, { onProgress: v => { mine.prog = v; paintProg(); } });
    V3.job = job;
    renderSide();
    job.done.then(res => {
      if (mine.job !== job) return;
      mine.job = null; mine.busy = null; mine.meshes = { sel, res, both: args.both, esp: !!args.esp, iso: args.iso, qual: mine.qual };
      showMeshes(); renderSide(); ctx.syncViewer();
    }).catch(e => {
      if (mine.job !== job) return;
      mine.job = null; mine.busy = null;
      if (e.code !== 'cancelled') mine.surfErr = engText(e) || String(e.message || e);
      renderSide();
    });
  }
  // ESP 색 눈금 { c: 가운데, r: 반폭 } (Eh). 중성 분자는 0을 가운데로, 표면 전체가 한 부호인 이온은 표면 값의 가운데로.
  // 끝값은 5%·95% 백분위(튀는 몇 점에 끌려가지 않게). 사용자가 막대로 반폭을 정하면 그것을 쓴다
  function espScale() {
    const M = V3.meshes;
    if (!M || !M.esp) return { c: 0, r: 0.05 };
    const all = []; for (const m of M.res.meshes) for (let i = 0; i < m.esp.length; i += Math.max(1, Math.floor(m.esp.length / 4000))) all.push(m.esp[i]);
    all.sort((a, b) => a - b);
    const q = f => all[Math.min(all.length - 1, Math.floor(all.length * f))] || 0, lo = q(0.05), hi = q(0.95);
    let c = 0, r = Math.max(Math.abs(lo), Math.abs(hi));
    if (lo > 0 || hi < 0) { c = (lo + hi) / 2; r = (hi - lo) / 2; }
    return { c, r: V3.espAbs > 0 ? V3.espAbs : Math.max(0.002, r) };
  }
  function espColors(esp, k) { const c = new Float32Array(esp.length * 3); for (let i = 0; i < esp.length; i++) { const v = espRGB((esp[i] - k.c) / k.r); c[3 * i] = v[0]; c[3 * i + 1] = v[1]; c[3 * i + 2] = v[2]; } return c; }
  function showMeshes() {
    const M = V3.meshes; if (!M) { V.setSurfaces(null); return; }
    const k = espScale(), isDens = !M.both;
    V.setSurfaces(M.res.meshes.map(m => ({ pos: m.pos, nrm: m.nrm, idx: m.idx, color: isDens ? '#9aa8b4' : m.sign > 0 ? LOBE.pos : LOBE.neg, colors: m.esp ? espColors(m.esp, k) : null, opacity: isDens ? (m.esp ? 0.92 : 0.5) : 0.8 })));
  }
  function paintProg() {
    const b = $('#resProgBar'), s = $('#resProgTxt');
    if (b) b.style.width = Math.round(V3.prog * 100) + '%';
    if (s) s.textContent = t('res.computing', { p: Math.round(V3.prog * 100) });
  }

  /* ---------- 칸 그리기 ---------- */
  function subs(R) {
    const L = ['sum'];
    if (frames(R).length > 1 || chartFrames(R).length > 1) L.push('opt');
    if (R.vib && R.vib.freq.length) L.push('vib');
    if (R.orbitals || R.mo || R.grids.length) L.push('orb');
    if (Object.keys(R.charges).length || R.dipole || canBasis(R)) L.push('chg');
    return L;
  }
  function render() {
    const el = $('#p-res');
    const R = S.res;
    if (!R) { el.innerHTML = `<div class="card memo"><h3>${t('res.introTitle')}</h3><p>${t('res.introBody')}</p><p class="sub">${t('res.introNote')}</p></div>`; return; }
    const L = subs(R);
    if (!L.includes(V3.sub)) V3.sub = 'sum';
    let h = '';
    if (R.atoms && !live()) h += `<div class="card memo"><p>${t('res.offNote')}</p><button type="button" class="btn sm" data-act="resback">${t('res.back')}</button></div>`;
    if (L.length > 1) h += `<div class="seg wide rsub" role="group" aria-label="${t('res.subs')}">${L.map(k => `<button type="button" data-act="rsub" data-v="${k}" aria-pressed="${V3.sub === k}">${t('res.sub.' + k)}</button>`).join('')}</div>`;
    if (V3.sub === 'opt') h += optCard(R);
    else if (V3.sub === 'vib') h += vibCards(R);
    else if (V3.sub === 'orb') h += orbCards(R);
    else if (V3.sub === 'chg') h += chgCards(R);
    else h += summaryCard(R);
    el.innerHTML = h;
  }

  function summaryCard(R) {
    const s = Q.summary(R), E = R.energy, rows = [];
    const row = (k, v) => rows.push(`<dt>${k}</dt><dd>${v}</dd>`);
    if (R.program) row(t('res.program'), esc(R.program + (R.version ? ' ' + R.version : '')));
    if (R.method || R.basisSet) row(t('res.method'), esc([R.method, R.basisSet].filter(Boolean).join(' / ')));
    if (R.atoms) row(t('res.atoms'), t('res.atomsV', { n: R.atoms.length }));
    if (R.charge != null) row(t('res.chargeMult'), R.mult != null ? t('res.chargeMultV', { q: signed(R.charge), m: R.mult }) : t('res.chargeV', { q: signed(R.charge) }));
    if (R.ff) {
      row(t('res.ffE'), `${sgn(R.ff.E, 2)} kcal/mol`);
      row(t('res.ffTerms'), FF_TERMS.map(k => `<span class="nw">${t('ff.term.' + k)} ${sgn(R.ff.parts[k], 2)}</span>`).join(' · '));
    } else if (R.semi) {
      const s = R.semi;
      if (s.hof != null) row(t('res.semiHof', { m: esc(s.method) }), `<b>${sgn(s.hof, 3)}</b> kcal/mol`);
      if (s.eTot != null) row(t('res.semiEtot'), `${sgn(s.eTot, 4)} eV <span class="sub">(${sgn(E.total, 6)} E<sub>h</sub>)</span>`);
      if (s.Etot != null) row(t('res.ehtE'), `${sgn(s.Etot, 4)} eV`);
      if (s.iter != null) row(t('res.semiScf'), `<span class="tag ${s.converged ? 'ok' : 'no'}">${t(s.converged ? 'res.semiScfOk' : 'res.semiScfNo', { n: s.iter })}</span>`);
    } else if (R.ab) {
      const a = R.ab;
      row(t('res.abE', { m: esc(R.method) }), `<b>${sgn(a.energy, 8)}</b> E<sub>h</sub>`);
      row(t('res.semiScf'), `<span class="tag ${a.converged ? 'ok' : 'no'}">${t(a.converged ? 'res.semiScfOk' : 'res.semiScfNo', { n: a.iter })}</span>`);
      if (a.uhf && a.s2 != null) row('⟨S²⟩', `${a.s2.toFixed(4)} <span class="sub">${t('res.abS2', { v: ((R.mult - 1) / 2 * ((R.mult + 1) / 2)).toFixed(2) })}</span>`);
      row(t('res.abBasis'), t('res.abBasisV', { b: esc(a.basis), n: a.nbf }) + (a.grid ? ` <span class="sub">${t('res.abGrid', { n: a.grid })}</span>` : ''));
    } else if (E.total != null) row(t('res.energy'), `${sgn(E.total, 6)} E<sub>h</sub>`);
    if (E.mp2 != null && E.scf != null) row(t('res.scf'), `${sgn(E.scf, 6)} E<sub>h</sub>`);
    if (E.zpeCorr != null) row(t('res.zpe'), `${sgn(E.zpeCorr, 6)} E<sub>h</sub> <span class="sub">(${(E.zpeCorr * Q.KCAL).toFixed(2)} kcal/mol)</span>`);
    if (E.h != null) row(t('res.h'), `${sgn(E.h, 6)} E<sub>h</sub>`);
    if (E.g != null) row(t('res.g'), `${sgn(E.g, 6)} E<sub>h</sub>`);
    if (R.ab && R.ab.thermo) row(t('res.abThermo'), t('res.abThermoV', { T: R.ab.thermo.T.toFixed(2), s: R.ab.thermo.sigma, g: esc(R.ab.thermo.group || 'C1') }));
    if (R.opt) {
      const n = R.ff ? R.ff.iter : R.semi && R.semi.optIter != null ? R.semi.optIter : R.ab && R.ab.optIter != null ? R.ab.optIter : R.frames.length, k = R.opt.converged ? 'res.optYes' : R.opt.converged === false ? 'res.optNo' : 'res.optSteps';
      row(t('res.opt'), `<span class="tag ${R.opt.converged ? 'ok' : R.opt.converged === false ? 'no' : ''}">${t(k, { n })}</span>`);
    }
    if (R.stationary != null) row(t('res.stationary'), t(R.stationary ? 'res.stationaryYes' : 'res.stationaryNo'));
    if (R.normal != null) row(t('res.end'), `<span class="tag ${R.normal ? 'ok' : 'no'}">${t(R.normal ? 'res.endOk' : 'res.endBad')}</span>`);
    if (s.homo) row('HOMO', `${sgn(s.homo.e * Q.EV, 2)} eV`);
    if (s.lumo) row('LUMO', `${sgn(s.lumo.e * Q.EV, 2)} eV`);
    if (s.gap != null) row(t('res.gap'), `${s.gap.toFixed(2)} eV`);
    if (s.nImag != null) row(t('res.imagN'), s.nImag ? `<span class="tag warm">${t('res.imagV', { n: s.nImag })}</span>` : t('res.imagZero'));
    if (canBasis(R)) row(t('res.check'), V3.calc === 'busy' || !V3.calc ? t('res.checking') : V3.calc.ok ? `<span class="tag ok">${t('res.checkOk')}</span> <span class="sub">${t('res.checkErr', { e: V3.calc.err.toExponential(1) })}</span>` : `<span class="tag no">${t('res.checkBad')}</span>`);
    let h = `<div class="card"><h3>${t('res.summary')} <span class="tag">${t('fmt.' + R.format)}</span></h3>`;
    if (R.files.length) h += `<p class="sub">${t('res.files', { files: esc(R.files.join(', ')) })}</p>`;
    h += `<dl class="kv res">${rows.join('')}</dl>`;
    if (R.warnings.length) h += `<ul class="warns">${R.warnings.map(w => `<li>${t('res.warn.' + w.code, w.params)}</li>`).join('')}</ul>`;
    if (R.atoms && !R.bonds) h += `<p class="sub">${t('res.bondsNote')}</p>`;
    h += `<div class="row"><button type="button" class="btn sm" data-act="resclose">${t('res.close')}</button></div></div>`;
    return h;
  }

  /* --- 그래프 (SVG): xs는 0..n-1, series [{ ys, color }], 선택 단계 k, 기준선 hline --- */
  function chart(o) {
    const W = 360, H = o.h || 156, L = 52, Rm = 12, T = 10, B = 36, n = o.n;
    const ys = o.series.flatMap(s => s.ys.filter(Number.isFinite));
    if (!ys.length) return '';
    let lo = Math.min(...ys), hi = Math.max(...ys);
    if (o.hline != null) { lo = Math.min(lo, o.hline); hi = Math.max(hi, o.hline); }
    if (hi - lo < 1e-9) { lo -= 1; hi += 1; }
    const pad = (hi - lo) * 0.08; lo -= pad; hi += pad;
    const X = i => L + (n === 1 ? (W - L - Rm) / 2 : i * (W - L - Rm) / (n - 1)), Y = v => T + (hi - v) * (H - T - B) / (hi - lo);
    const yt = ticks(lo, hi, 4), xs = ticks(0, Math.max(1, n - 1), Math.min(6, n - 1 || 1));
    let g = `<line class="ax" x1="${L}" y1="${T}" x2="${L}" y2="${H - B}"/><line class="ax" x1="${L}" y1="${H - B}" x2="${W - Rm}" y2="${H - B}"/>`;
    for (const v of yt.list) g += `<line class="grid" x1="${L}" y1="${Y(v).toFixed(1)}" x2="${W - Rm}" y2="${Y(v).toFixed(1)}"/><text class="tk" x="${L - 5}" y="${(Y(v) + 4).toFixed(1)}" text-anchor="end">${o.log ? powText(v) : tickText(v, yt.step)}</text>`;
    for (const v of xs.list) if (Number.isInteger(v) && v <= n - 1) g += `<text class="tk" x="${X(v).toFixed(1)}" y="${H - B + 14}" text-anchor="middle">${v + 1}</text>`;
    g += `<text class="lab" x="${(L + W - Rm) / 2}" y="${H - 2}" text-anchor="middle">${esc(o.xLabel)}</text>`;
    if (o.hline != null) g += `<line class="thr" x1="${L}" y1="${Y(o.hline).toFixed(1)}" x2="${W - Rm}" y2="${Y(o.hline).toFixed(1)}"/><text class="tk thr-t" x="${W - Rm - 2}" y="${(Y(o.hline) - 4).toFixed(1)}" text-anchor="end">${esc(o.hlineText || '')}</text>`;
    if (o.k != null) g += `<line class="cur" id="${o.id}Line" x1="${X(o.k).toFixed(1)}" y1="${T}" x2="${X(o.k).toFixed(1)}" y2="${H - B}"/>`;
    o.series.forEach(s => {
      const pts = s.ys.map((v, i) => (Number.isFinite(v) ? `${X(i).toFixed(1)},${Y(v).toFixed(1)}` : null)).filter(Boolean);
      if (pts.length > 1) g += `<polyline fill="none" stroke="${s.color}" stroke-width="2" points="${pts.join(' ')}"/>`;
      s.ys.forEach((v, i) => { if (Number.isFinite(v)) g += `<circle cx="${X(i).toFixed(1)}" cy="${Y(v).toFixed(1)}" r="3" fill="${s.color}"/>`; });
    });
    if (o.act) for (let i = 0; i < n; i++) g += `<rect class="hit" data-act="${o.act}" data-v="${i}" x="${(X(i) - 7).toFixed(1)}" y="${T}" width="14" height="${H - T - B}"><title>${i + 1}</title></rect>`;
    return `<svg class="chart" viewBox="0 0 ${W} ${H}" role="img" aria-label="${esc(o.label)}"><desc>${esc(o.label)}</desc>${g}</svg>`;
  }

  /* --- 최적화 --- */
  function stepInfo(F, k) {
    const f = F[k], last = F[F.length - 1], parts = [];
    if (f.e != null && S.res && S.res.ff) parts.push(t('res.stepEff', { e: sgn(f.e * Q.KCAL, 2), d: pm((f.e - last.e) * Q.KCAL, 2) }));
    else if (f.e != null) parts.push(t('res.stepE', { e: sgn(f.e, 6), d: last.e != null ? pm((f.e - last.e) * Q.KCAL, 2) : '?' }));
    if (f.gnorm != null) parts.push(`gnorm ${f.gnorm.toExponential(2)}`);
    if (f.conv && f.conv.length) parts.push(f.conv.map(c => `<span class="nw">${t('res.conv.' + c.key)} ${c.value.toExponential(1)}${c.thr != null ? ` / ${c.thr.toExponential(1)} ${c.ok ? '✓' : '✗'}` : ''}</span>`).join(' · '));
    return parts.join('<br>');
  }
  function optCard(R) {
    const F = frames(R), anim = F.length > 1, D = anim ? F : chartFrames(R), n = D.length, k = anim ? curFrame() : null, act = anim ? 'rframe' : null;
    let h = `<div class="card"><h3>${t('res.optTitle', { n })}</h3>`;
    if (anim) {
      // 기호는 글자 모양으로(U+FE0E: 그림 글자로 바뀌지 않게)
      h += `<div class="ctl">
        <button type="button" class="btn sm ico" data-act="rfirst" aria-label="${t('res.first')}" title="${t('res.first')}">«</button>
        <button type="button" class="btn sm ico" data-act="rprev" aria-label="${t('res.prev')}" title="${t('res.prev')}">‹</button>
        <button type="button" class="btn sm ico${playT ? ' primary' : ''}" data-act="rplay" aria-label="${t(playT ? 'res.pause' : 'res.play')}" title="${t(playT ? 'res.pause' : 'res.play')}">${playT ? '❚❚' : '▶\uFE0E'}</button>
        <button type="button" class="btn sm ico" data-act="rnext" aria-label="${t('res.next')}" title="${t('res.next')}">›</button>
        <button type="button" class="btn sm ico" data-act="rlast" aria-label="${t('res.last')}" title="${t('res.last')}">»</button>
        <span class="v" id="rfrLab">${t('res.step', { k: k + 1, n })}</span></div>`;
      h += `<input type="range" class="wide" id="rfr" min="0" max="${n - 1}" step="1" value="${k}" aria-label="${t('res.stepAria')}">`;
      h += `<p class="sub" id="rfrInfo">${stepInfo(F, k)}</p>`;
    } else h += `<p class="sub">${t('res.optNoGeom')}</p>`;
    const last = D[n - 1].e;
    if (last != null && D.filter(f => f.e != null).length > 1) h += chart({ id: 'rfrE', n, k, act, series: [{ ys: D.map(f => (f.e != null ? (f.e - last) * Q.KCAL : NaN)), color: SERIES[0] }], xLabel: t('res.stepAxis'), label: t('res.chartE') }) + `<p class="cap">${t('res.chartE')}</p>`;
    const keys = [...new Set(D.flatMap(f => (f.conv || []).map(c => c.key)))];
    if (keys.length) {
      const withThr = keys.filter(key => D.some(f => (f.conv || []).some(c => c.key === key && c.thr)));
      const series = keys.map((key, i) => ({ key, color: SERIES[i % SERIES.length], ys: D.map(f => { const c = (f.conv || []).find(x => x.key === key); if (!c || !(c.value > 0)) return NaN; return Math.log10(withThr.includes(key) && c.thr ? c.value / c.thr : c.value); }) }));
      h += chart({ id: 'rfrC', n, k, act, log: true, series, hline: withThr.length ? 0 : null, hlineText: t('res.convLine'), xLabel: t('res.stepAxis'), label: t(withThr.length ? 'res.chartConv' : 'res.chartConvRaw') });
      h += `<p class="cap">${t(withThr.length ? 'res.chartConv' : 'res.chartConvRaw')}</p><div class="legend">${series.map(s => `<span><i style="background:${s.color}"></i>${t('res.conv.' + s.key)}</span>`).join('')}</div>`;
    } else if (D.some(f => f.gnorm != null)) {
      h += chart({ id: 'rfrC', n, k, act, log: true, series: [{ ys: D.map(f => (f.gnorm > 0 ? Math.log10(f.gnorm) : NaN)), color: SERIES[1] }], xLabel: t('res.stepAxis'), label: t('res.chartGnorm') }) + `<p class="cap">${t('res.chartGnorm')}</p>`;
    }
    h += `<p class="sub">${t('res.optNote')}</p></div>`;
    return h;
  }
  // 막대를 끄는 동안에는 칸 전체를 다시 그리지 않고 글자·표시선만 바꾼다(끌던 막대가 사라지지 않게)
  function patchOpt() {
    const F = frames(S.res), n = F.length, k = curFrame();
    const lab = $('#rfrLab'), info = $('#rfrInfo'), sl = $('#rfr');
    if (lab) lab.textContent = t('res.step', { k: k + 1, n });
    if (info) info.innerHTML = stepInfo(F, k);
    if (sl && document.activeElement !== sl) sl.value = k;
    for (const id of ['rfrELine', 'rfrCLine']) {
      const ln = $('#' + id); if (!ln) continue;
      const x = 52 + (n === 1 ? (360 - 52 - 12) / 2 : k * (360 - 52 - 12) / (n - 1));
      ln.setAttribute('x1', x.toFixed(1)); ln.setAttribute('x2', x.toFixed(1));
    }
  }

  /* --- 진동·IR --- */
  function freqText(f, sf) { const v = f * sf; return v < 0 ? `<b class="imag">${Math.abs(v).toFixed(1)}<i>i</i></b>` : v.toFixed(1); }
  function vibCards(R) {
    const vb = R.vib, n = vb.freq.length, sf = scaleNow(), nImag = vb.freq.filter(f => f < 0).length, hasModes = !!vb.modes, match = matchScale(R);
    let h = `<div class="card"><h3>${t('res.vibTitle', { n })}</h3>`;
    h += `<p class="sub">${nImag ? `<span class="tag warm">${t('res.imagV', { n: nImag })}</span> ${t('res.imagSome')}` : t('res.imagNone')}</p>`;
    if (R.ff) h += `<p class="sub">${t('res.ffVibNote')}</p>`;
    else {
    h += `<div class="rrow"><label for="rscale">${t('res.scale')}</label><select id="rscale">${SCALES.map(([k, v]) => `<option value="${esc(k)}"${V3.scale === k ? ' selected' : ''}>${k === 'none' ? t('res.scaleNone') : k === 'custom' ? t('res.scaleCustom') : `${esc(k)} (${v.toFixed(3)})${match && match[0] === k ? ' ✓' : ''}`}</option>`).join('')}</select>`;
    if (V3.scale === 'custom') h += `<input type="number" id="rcustom" min="0.5" max="1.5" step="0.001" value="${V3.custom}" aria-label="${t('res.scaleCustom')}">`;
    h += `</div><p class="sub">${t('res.scaleNote')}${match ? ' ' + t('res.scaleMatch', { m: esc(match[0]), v: match[1].toFixed(3) }) : ''}</p>`;
    }
    h += `<div class="vhead"><span>#</span><span>${t('res.vibFreq')}${sf !== 1 ? ` ×${sf.toFixed(3)}` : ''}</span><span>${t('res.vibIR')}</span><span>${t('res.vibSym')}</span></div><div class="vlist">`;
    for (let k = 0; k < n; k++) {
      h += `<button type="button" class="vrow" aria-pressed="${k === V3.mode}" data-act="rmode" data-v="${k}"${hasModes ? '' : ' disabled'}><span>${k + 1}</span><span>${freqText(vb.freq[k], sf)}</span><span>${vb.ir ? vb.ir[k].toFixed(2) : '–'}</span><span>${vb.sym && vb.sym[k] ? symLabel(vb.sym[k]) : ''}</span></button>`;
    }
    h += `</div>`;
    if (hasModes) {
      h += `<div class="ctl"><button type="button" class="btn sm${V3.vibOn ? ' primary' : ''}" data-act="rvib"${V3.mode < 0 ? ' disabled' : ''}>${t(V3.vibOn ? 'res.vibStop' : 'res.vibPlay')}</button>
        <label class="chk"><input type="checkbox" id="rarrows"${V3.arrows ? ' checked' : ''}> ${t('res.arrows')}</label></div>
        <label class="rrow" for="ramp">${t('res.amp')} <input type="range" id="ramp" min="0.25" max="2.5" step="0.05" value="${V3.amp}"></label>`;
      h += `<p class="sub">${V3.mode >= 0 ? t('res.modeNow', { k: V3.mode + 1, f: freqText(vb.freq[V3.mode], sf) }) : t('res.modePick')}</p>`;
    } else h += `<p class="sub">${t('res.noModes')}</p>`;
    h += `</div>`;
    // IR
    h += `<div class="card"><h3>${t('res.irTitle')}</h3><div id="rIR">${irSVG(R)}</div>`;
    h += `<div class="ctl"><div class="seg" role="group" aria-label="${t('res.irTitle')}"><button type="button" data-act="rirmode" data-v="A" aria-pressed="${!V3.irT}">${t('res.irA')}</button><button type="button" data-act="rirmode" data-v="T" aria-pressed="${V3.irT}">${t('res.irT')}</button></div></div>`;
    h += `<label class="rrow" for="rfwhm"><span id="rfwhmLab">${t('res.fwhm', { w: V3.fwhm })}</span> <input type="range" id="rfwhm" min="2" max="80" step="1" value="${V3.fwhm}"></label>`;
    if (!vb.ir) h += `<p class="sub">${t('res.irNoInt')}</p>`;
    if (nImag) h += `<p class="sub">${t('res.irImag', { n: nImag })}</p>`;
    h += `<p class="sub">${t('res.irNote')}</p></div>`;
    return h;
  }
  function irSVG(R) {
    const vb = R.vib, sf = scaleNow(), fr = vb.freq.map(f => f * sf), I = vb.ir || fr.map(() => 1);
    const pos = fr.map((f, k) => ({ f, I: I[k], k })).filter(x => x.f > 0);
    const W = 360, H = 176, L = 40, Rm = 10, T = 10, B = 36;
    if (!pos.length) return `<p class="sub">${t('res.irNone')}</p>`;
    const xmax = Math.max(4000, Math.ceil(Math.max(...pos.map(x => x.f)) / 500) * 500), xmin = Math.max(0, Math.min(400, Math.floor(Math.min(...pos.map(x => x.f)) / 100) * 100));
    const X = v => L + (xmax - v) / (xmax - xmin) * (W - L - Rm), hh = H - T - B, g2 = (V3.fwhm / 2) ** 2;
    const N = 700, A = new Float64Array(N + 1);
    for (let s = 0; s <= N; s++) { const v = xmin + (xmax - xmin) * s / N; let a = 0; for (const p of pos) a += p.I * g2 / ((v - p.f) ** 2 + g2); A[s] = a; }
    const Imax = Math.max(1e-12, ...pos.map(p => p.I)), Amax = Math.max(1e-12, ...A, Imax);
    const yA = a => (V3.irT ? T + (1 - 10 ** (-a / Amax)) * hh / 0.9 : T + (1 - a / Amax) * hh);
    let g = `<line class="ax" x1="${L}" y1="${T}" x2="${L}" y2="${H - B}"/><line class="ax" x1="${L}" y1="${H - B}" x2="${W - Rm}" y2="${H - B}"/>`;
    for (let v = Math.ceil(xmin / 500) * 500; v <= xmax; v += 500) g += `<line class="grid" x1="${X(v).toFixed(1)}" y1="${T}" x2="${X(v).toFixed(1)}" y2="${H - B}"/>${v % 1000 === 0 ? `<text class="tk" x="${X(v).toFixed(1)}" y="${H - B + 14}" text-anchor="middle">${v}</text>` : ''}`;
    g += `<text class="lab" x="${(L + W - Rm) / 2}" y="${H - 2}" text-anchor="middle">${t('res.irAxis')}</text>`;
    g += `<text class="lab" transform="translate(12 ${(T + H - B) / 2}) rotate(-90)" text-anchor="middle">${t(V3.irT ? 'res.irT' : 'res.irA')}</text>`;
    for (const p of pos) {
      const top = yA(p.I), base = V3.irT ? T : H - B;
      g += `<line class="stick${p.k === V3.mode ? ' on' : ''}" x1="${X(p.f).toFixed(1)}" y1="${base}" x2="${X(p.f).toFixed(1)}" y2="${top.toFixed(1)}"/>`;
    }
    const pts = []; for (let s = 0; s <= N; s++) pts.push(`${X(xmin + (xmax - xmin) * s / N).toFixed(1)},${yA(A[s]).toFixed(1)}`);
    g += `<polyline fill="none" stroke="var(--co)" stroke-width="1.7" points="${pts.join(' ')}"/>`;
    if (vb.modes) for (const p of pos) g += `<rect class="hit" data-act="rmode" data-v="${p.k}" x="${(X(p.f) - 4).toFixed(1)}" y="${T}" width="8" height="${hh}"><title>${p.f.toFixed(1)} cm⁻¹</title></rect>`;
    return `<svg class="chart" viewBox="0 0 ${W} ${H}" role="img" aria-label="${t('res.irTitle')}"><desc>${t('res.irTitle')}</desc>${g}</svg>`;
  }

  /* --- 오비탈 --- */
  function moWindow(R) {
    const A = levels(R, 'a'), Bv = levels(R, 'b');
    const hA = Q.homoIndex(A), hB = Bv ? Q.homoIndex(Bv) : hA;
    const lo = Math.max(0, Math.min(hA, hB) - V3.win + 1), hi = Math.min(A.length - 1, Math.max(hA, hB) + V3.win);
    return { A, Bv, hA, hB, lo, hi };
  }
  function moSVG(R) {
    const { A, Bv, hA, hB, lo, hi } = moWindow(R), open = !!Bv;
    const cols = open ? [{ s: 'a', L: A, h: hA, x0: 70, x1: 190 }, { s: 'b', L: Bv, h: hB, x0: 220, x1: 340 }] : [{ s: 'a', L: A, h: hA, x0: 90, x1: 250 }];
    const es = []; for (const c of cols) for (let i = lo; i <= hi && i < c.L.length; i++) if (Number.isFinite(c.L[i].e)) es.push(c.L[i].e * Q.EV);
    if (!es.length) return '';
    let emin = Math.min(...es), emax = Math.max(...es);
    if (emax - emin < 1) { emin -= 0.5; emax += 0.5; }
    const W = 360, H = 330, T = 16, B = 16, Y = e => T + (emax - e) / (emax - emin) * (H - T - B);
    const tk = ticks(emin, emax, 6);
    let g = `<line class="ax" x1="44" y1="${T}" x2="44" y2="${H - B}"/>`;
    for (const v of tk.list) g += `<line class="grid" x1="44" y1="${Y(v).toFixed(1)}" x2="${W - 6}" y2="${Y(v).toFixed(1)}"/><text class="tk" x="40" y="${(Y(v) + 4).toFixed(1)}" text-anchor="end">${tickText(v, tk.step)}</text>`;
    g += `<text class="lab" transform="translate(11 ${H / 2}) rotate(-90)" text-anchor="middle">${t('res.moAxis')}</text>`;
    if (open) cols.forEach(c => { g += `<text class="tk" x="${(c.x0 + c.x1) / 2}" y="11" text-anchor="middle">${t(c.s === 'a' ? 'res.alpha' : 'res.beta')}</text>`; });
    for (const c of cols) {
      // 겹친(축퇴) 준위는 옆으로 나란히
      const idx = []; for (let i = lo; i <= hi && i < c.L.length; i++) if (Number.isFinite(c.L[i].e)) idx.push(i);
      const groups = []; for (const i of idx) { const gq = groups[groups.length - 1]; if (gq && Math.abs(c.L[i].e - c.L[gq[0]].e) * Q.EV < 0.01) gq.push(i); else groups.push([i]); }
      for (const gq of groups) {
        const w = (c.x1 - c.x0 - (gq.length - 1) * 8) / gq.length;
        gq.forEach((i, j) => {
          const o = c.L[i], x = c.x0 + j * (w + 8), y = Y(o.e * Q.EV), sel = V3.sel && V3.sel.kind === 'mo' && V3.sel.spin === c.s && V3.sel.i === i;
          const occ = o.occ > 0.5;
          g += `<g class="lvl${occ ? ' occ' : ''}${sel ? ' on' : ''}" data-act="rmo" data-v="${c.s}:${i}"><rect class="hit" x="${x.toFixed(1)}" y="${(y - 6).toFixed(1)}" width="${w.toFixed(1)}" height="12"/><line x1="${x.toFixed(1)}" y1="${y.toFixed(1)}" x2="${(x + w).toFixed(1)}" y2="${y.toFixed(1)}"/>`;
          if (occ) g += `<text class="el" x="${(x + w / 2).toFixed(1)}" y="${(y - 2).toFixed(1)}" text-anchor="middle">${open ? (c.s === 'a' ? '↑' : '↓') : o.occ > 1.5 ? '↑↓' : '↑'}</text>`;
          g += `<title>${t('res.moTitle', { n: i + 1, e: sgn(o.e * Q.EV, 2), o: +o.occ.toFixed(2) })}</title></g>`;
        });
        const last = gq[gq.length - 1], tag = last === c.h ? 'HOMO' : gq[0] === c.h + 1 ? 'LUMO' : '';
        if (tag && !open) g += `<text class="tk mo-tag" x="${c.x1 + 6}" y="${(Y(c.L[gq[0]].e * Q.EV) + 4).toFixed(1)}">${tag}</text>`;
        else if (tag && open) g += `<text class="tk mo-tag" x="${c.x0 - 4}" y="${(Y(c.L[gq[0]].e * Q.EV) + 4).toFixed(1)}" text-anchor="end">${tag[0]}</text>`;
      }
    }
    return `<svg class="chart mo" viewBox="0 0 ${W} ${H}" role="img" aria-label="${t('res.orbTitle')}"><desc>${t('res.orbTitle')}</desc>${g}</svg>`;
  }
  const moName = (R, spin, i) => {
    const L = levels(R, spin), h = L ? Q.homoIndex(L) : -1, rel = i - h;
    const tag = rel === 0 ? 'HOMO' : rel === 1 ? 'LUMO' : rel < 0 ? `HOMO${MINUS}${-rel}` : `LUMO+${rel - 1}`;
    return `${tag} <span class="sub">(${t('res.moN', { n: i + 1 })}${R.mo && R.mo.beta ? ', ' + t(spin === 'b' ? 'res.beta' : 'res.alpha') : ''}${L && Number.isFinite(L[i].e) ? `, ${sgn(L[i].e * Q.EV, 2)} eV` : ''})</span>`;
  };
  const isoOf = s => +(0.004 * 50 ** (s / 100)).toPrecision(2), isoPos = v => Math.round(100 * Math.log(v / 0.004) / Math.log(50));
  const dIsoOf = s => +(0.0002 * 50 ** (s / 100)).toPrecision(2), dIsoPos = v => Math.round(100 * Math.log(v / 0.0002) / Math.log(50));
  function surfStatus(R) {
    if (V3.busy) return `<div class="prog"><i id="resProgBar" style="width:${Math.round(V3.prog * 100)}%"></i></div><div class="ctl"><span class="sub" id="resProgTxt">${t('res.computing', { p: Math.round(V3.prog * 100) })}</span><button type="button" class="btn sm" data-act="rcancel">${t('res.cancel')}</button></div>`;
    if (V3.surfErr) return `<p class="sub warnline">${t('res.surfFail', { msg: esc(V3.surfErr) })}</p>`;
    return '';
  }
  function orbCards(R) {
    let h = '';
    const A = levels(R, 'a');
    if (A && A.length) {
      const { hA } = moWindow(R), s = Q.summary(R);
      h += `<div class="card"><h3>${t('res.orbTitle')}${s.gap != null ? ` <span class="tag">${t('res.gapV', { g: s.gap.toFixed(2) })}</span>` : ''}</h3>${moSVG(R)}`;
      h += `<div class="ctl"><button type="button" class="btn sm" data-act="rmo" data-v="a:${hA}">HOMO</button>${hA + 1 < A.length ? `<button type="button" class="btn sm" data-act="rmo" data-v="a:${hA + 1}">LUMO</button>` : ''}<button type="button" class="btn sm" data-act="rmore">${t('res.more')}</button>${V3.win > 5 ? `<button type="button" class="btn sm" data-act="rless">${t('res.less')}</button>` : ''}</div>`;
      h += `<p class="sub">${t('res.orbNote')}</p></div>`;
    }
    // 표면
    const cubes = orbCubes(R), basisOK = canBasis(R);
    h += `<div class="card"><h3>${t('res.surfTitle')}</h3>`;
    if (basisOK) {
      if (V3.calc === 'busy' || !V3.calc) h += `<p class="sub">${t('res.checking')}</p>`;
      else if (!V3.calc.ok) h += `<p class="sub warnline">${V3.calc.fail ? t('res.surfFail', { msg: esc(V3.calc.fail) }) : t('res.badBasis', { e: V3.calc.err.toExponential(1) })}</p>`;
    } else if (!cubes.length) h += `<p class="sub">${t('res.noBasis')}</p>`;
    const M = V3.meshes, sel = V3.sel;
    if (sel && sel.kind === 'mo') h += `<p>${moName(R, sel.spin, sel.i)}</p>`;
    if (basisOK || cubes.some(c => c.g.kind === 'orbital')) {
      h += `<label class="rrow" for="riso"><span id="risoLab">${t('res.iso', { v: V3.iso })}</span> <input type="range" id="riso" min="0" max="100" step="1" value="${isoPos(V3.iso)}"></label>`;
    }
    if (basisOK) h += `<div class="rrow"><label for="rqual">${t('res.quality')}</label><select id="rqual">${['low', 'mid', 'high'].map(q => `<option value="${q}"${V3.qual === q ? ' selected' : ''}>${t('res.q.' + q)}</option>`).join('')}</select></div>`;
    if (cubes.length) h += `<p class="sub">${t('res.cubes')}</p><div class="chips2">${cubes.map(({ g, gi }) => `<button type="button" class="chipb${M && M.sel.kind === 'cube' && M.sel.gi === gi ? ' on' : ''}" data-act="rcube" data-v="${gi}">${esc(g.mo ? t('res.moN', { n: g.mo }) : t('res.cubeKind.' + g.kind))}</button>`).join('')}</div>`;
    h += surfStatus(R);
    if (M && !V3.busy) h += `<div class="ctl"><button type="button" class="btn sm" data-act="rsurfoff">${t('res.hide')}</button>${!atFinal() || V3.vibOn ? `<span class="sub">${t('res.surfStale')}</span>` : ''}</div>`;
    h += `<p class="sub">${t('res.surfNote')}</p></div>`;
    // 밀도·ESP
    const densCube = cubes.find(c => c.g.kind === 'density'), pot = potentialGrid(R);
    if ((basisOK && calcOK()) || densCube) {
      const k = espScale(), on = M && !M.both, kc = v => sgn(v * Q.KCAL, 1);
      h += `<div class="card"><h3>${t('res.densTitle')}</h3><p class="sub">${t('res.densNote')}</p>`;
      h += `<div class="ctl"><button type="button" class="btn sm${on ? ' primary' : ''}" data-act="rdens">${t(on ? 'res.densRedo' : 'res.densShow')}</button>`;
      if ((basisOK && calcOK() && !V3.ecp) || (densCube && pot)) h += `<label class="chk"><input type="checkbox" id="respc"${V3.esp ? ' checked' : ''}> ${t('res.espColor')}</label>`;
      h += `</div><label class="rrow" for="rdiso"><span id="rdisoLab">${t('res.densIso', { v: V3.densIso })}</span> <input type="range" id="rdiso" min="0" max="100" step="1" value="${dIsoPos(V3.densIso)}"></label>`;
      if (on && M.esp) {
        h += `<div class="esp-leg"><i style="background:${ESP_GRAD}"></i><div id="respLeg"><span>${kc(k.c - k.r)}</span><span>${kc(k.c)}</span><span>${kc(k.c + k.r)} kcal/mol</span></div><div class="sub"><span>${t('res.espNeg')}</span><span>${t('res.espPos')}</span></div></div>`;
        h += `<label class="rrow" for="respr"><span id="resprLab">${t('res.espRange', { v: (k.r * Q.KCAL).toFixed(1) })}</span> <input type="range" id="respr" min="1" max="${Math.max(120, Math.ceil(k.r * Q.KCAL * 2))}" step="1" value="${Math.round(k.r * Q.KCAL)}"></label>`;
        h += `<p class="sub">${t('res.espNote', { lo: kc(M.res.espRange[0]), hi: kc(M.res.espRange[1]) })}${k.c ? ' ' + t('res.espIon', { c: kc(k.c) }) : ''}</p>`;
      }
      if (V3.ecp) h += `<p class="sub">${t('res.espEcp')}</p>`;
      h += `</div>`;
    }
    return h;
  }

  /* --- 전하·쌍극자 --- */
  function chgCards(R) {
    let h = '';
    const L = chargeSets(R), cur = curSet();
    h += `<div class="card"><h3>${t('res.chgTitle')}</h3>`;
    if (!L.length) h += `<p class="sub">${V3.calc === 'busy' ? t('res.checking') : t('res.noCharges')}</p>`;
    else {
      h += `<div class="rrow"><label for="rqset">${t('res.qset')}</label><select id="rqset">${L.map(x => `<option value="${x.k}"${cur && cur.k === x.k ? ' selected' : ''}>${t('res.qk.' + x.k)}</option>`).join('')}</select></div>`;
      h += `<div class="ctl"><label class="chk"><input type="checkbox" id="rqshow"${V3.qShow ? ' checked' : ''}> ${t('res.qShow')}</label><label class="chk"><input type="checkbox" id="rqcolor"${V3.qColor ? ' checked' : ''}> ${t('res.qColor')}</label></div>`;
      const sum = cur.q.reduce((a, b) => a + b, 0);
      h += `<div class="qtab" role="table" aria-label="${t('res.chgTitle')}"><div role="row" class="qh"><span role="columnheader">#</span><span role="columnheader">${t('res.qAtom')}</span><span role="columnheader">${t('res.qVal')}</span></div>`;
      cur.q.forEach((q, i) => { h += `<div role="row"><span role="cell">${i + 1}</span><span role="cell">${esc(R.atoms[i].el)}</span><span role="cell" class="${q < 0 ? 'neg' : q > 0 ? 'pos' : ''}">${pm(q, 4)}</span></div>`; });
      h += `</div><p class="sub">${t('res.qSum', { s: pm(sum, 3) })}${cur.k === 'calc' && R.charges.mulliken ? ' · ' + t('res.qCalcCheck', { e: Math.max(...cur.q.map((v, i) => Math.abs(v - R.charges.mulliken[i]))).toExponential(1) }) : ''}</p>`;
      h += `<p class="sub">${t('res.qNote')}</p>`;
    }
    h += `</div>`;
    const D = dipoleInfo(R);
    h += `<div class="card"><h3>${t('res.dipTitle')}</h3>`;
    if (!D.use) h += `<p class="sub">${V3.calc === 'busy' ? t('res.checking') : t('res.noDipole')}</p>`;
    else {
      const row = (lab, d) => `<dt>${lab}</dt><dd><b>${d.tot.toFixed(3)} D</b> <span class="sub">(x ${sgn(d.v[0], 3)}, y ${sgn(d.v[1], 3)}, z ${sgn(d.v[2], 3)})</span></dd>`;
      h += `<dl class="kv res">${D.file ? row(R.format === 'mmff' || R.format === 'semi' || R.format === 'ab' ? t('res.dipApp', { m: esc(R.method) }) : t('res.dipFile'), D.file) : ''}${D.calc ? row(t('res.dipCalc'), D.calc) : ''}</dl>`;
      h += `<div class="ctl"><label class="chk"><input type="checkbox" id="rdipshow"${V3.dipShow ? ' checked' : ''}> ${t('res.dipShow')}</label></div>`;
      h += `<div class="rrow"><label for="rdipconv">${t('res.dipConv')}</label><select id="rdipconv"><option value="chem"${V3.dipConv === 'chem' ? ' selected' : ''}>${t('res.dipChem')}</option><option value="phys"${V3.dipConv === 'phys' ? ' selected' : ''}>${t('res.dipPhys')}</option></select></div>`;
      h += `<p class="sub">${t(V3.dipConv === 'chem' ? 'res.dipNoteChem' : 'res.dipNotePhys')}</p>`;
      if (D.use.tot <= 0.05) h += `<p class="sub">${t('res.dipZero')}</p>`;
      if (R.charge) h += `<p class="sub">${t('res.dipIon')}</p>`;
    }
    h += `</div>`;
    return h;
  }

  /* ---------- 단추·입력 ---------- */
  function act(a, b) {
    const v = b && b.dataset ? b.dataset.v : null, R = S.res;
    switch (a) {
      case 'resback': if (S.res && S.res.atoms) backToResult(); return true;
      case 'resclose': settle(); dropSurfaces(); S.res = null; S.resMol = null; V3 = fresh(); renderSide(); ctx.syncViewer(); return true;
      case 'rsub': V3.sub = v; renderSide(); ctx.syncViewer(); return true;
      case 'rframe': setFrame(+v); return true;
      case 'rfirst': stopPlay(); setFrame(0); return true;
      case 'rprev': stopPlay(); setFrame(curFrame() - 1); return true;
      case 'rnext': stopPlay(); setFrame(curFrame() + 1); return true;
      case 'rlast': stopPlay(); setFrame(lastFrame()); return true;
      case 'rplay': play(); return true;
      case 'rmode': {
        if (!R.vib || !R.vib.modes) return true;
        const k = +v;
        if (V3.mode === k && V3.vibOn) { stopVib(true); renderSide(); ctx.syncViewer(); return true; }
        stopVib(true); V3.mode = k;
        if (ensureLive()) startVib();
        renderSide(); ctx.syncViewer(); return true;
      }
      case 'rvib': if (V3.vibOn) stopVib(true); else startVib(); renderSide(); ctx.syncViewer(); return true;
      case 'rirmode': V3.irT = v === 'T'; renderSide(); return true;
      case 'rmo': {
        const [spin, i] = v.split(':'); V3.sel = { kind: 'mo', spin, i: +i };
        if (canBasis(R) && calcOK()) runSurface(V3.sel);
        else if (canBasis(R) && V3.calc === 'busy') { V3.pending = V3.sel; renderSide(); }
        else {
          const c = R.grids.findIndex(g => g.kind === 'orbital' && g.mo === +i + 1);
          if (c >= 0) runSurface({ kind: 'cube', gi: c }); else renderSide();
        }
        return true;
      }
      case 'rmore': V3.win += 5; renderSide(); return true;
      case 'rless': V3.win = Math.max(5, V3.win - 5); renderSide(); return true;
      case 'rcube': { const gi = +v; V3.sel = { kind: 'cube', gi }; runSurface(V3.sel); return true; }
      case 'rdens': {
        if (canBasis(R) && calcOK()) runSurface({ kind: 'dens' });
        else if (canBasis(R) && V3.calc === 'busy') { V3.pending = { kind: 'dens' }; renderSide(); }
        else { const c = R.grids.findIndex(g => g.kind === 'density'); if (c >= 0) runSurface({ kind: 'cube', gi: c }); }
        return true;
      }
      case 'rcancel': {
        if (!V3.job) return true;
        V3.job.cancel(); V3.job = null; V3.busy = null;
        const M = V3.meshes;   // 막대·고르기를 지금 보이는 표면의 값으로 되돌린다
        if (M) { V3.qual = M.qual; if (M.both) V3.iso = M.iso; else V3.densIso = M.iso; }
        renderSide(); return true;
      }
      case 'rsurfoff': dropSurfaces(); renderSide(); ctx.syncViewer(); return true;
    }
    return false;
  }
  const panel = $('#p-res');
  panel.addEventListener('input', e => {
    const el = e.target, id = el.id;
    if (id === 'rfr') setFrame(+el.value, true);
    else if (id === 'ramp') { V3.amp = +el.value; decorate(); V.draw(); }
    else if (id === 'rfwhm') { V3.fwhm = +el.value; $('#rfwhmLab').textContent = t('res.fwhm', { w: V3.fwhm }); $('#rIR').innerHTML = irSVG(S.res); }
    else if (id === 'riso') { V3.iso = isoOf(+el.value); $('#risoLab').textContent = t('res.iso', { v: V3.iso }); }
    else if (id === 'rdiso') { V3.densIso = dIsoOf(+el.value); $('#rdisoLab').textContent = t('res.densIso', { v: V3.densIso }); }
    else if (id === 'respr') {
      V3.espAbs = +el.value / Q.KCAL; $('#resprLab').textContent = t('res.espRange', { v: (+el.value).toFixed(1) });
      const k = espScale(), kc = v => sgn(v * Q.KCAL, 1), leg = $('#respLeg');
      if (leg) leg.innerHTML = `<span>${kc(k.c - k.r)}</span><span>${kc(k.c)}</span><span>${kc(k.c + k.r)} kcal/mol</span>`;
      V.setSurfaceColors(V3.meshes.res.meshes.map(m => (m.esp ? espColors(m.esp, k) : null)));
    }
  });
  panel.addEventListener('change', e => {
    const el = e.target, id = el.id, M = V3.meshes;
    if (id === 'rfr') { ctx.reanalyze(); renderSide(); }
    else if (id === 'riso') { if (M && M.both) runSurface(M.sel); }
    else if (id === 'rdiso') { if (M && !M.both) runSurface(M.sel); }
    else if (id === 'respr') renderSide();
    else if (id === 'rscale') { V3.scale = el.value; renderSide(); }
    else if (id === 'rcustom') { const x = +el.value; if (x >= 0.5 && x <= 1.5) V3.custom = x; renderSide(); }
    else if (id === 'rqual') { V3.qual = el.value; if (M && M.sel.kind !== 'cube') runSurface(M.sel); }
    else if (id === 'rqset') { V3.qset = el.value; renderSide(); ctx.syncViewer(); }
    else if (id === 'rarrows') { V3.arrows = el.checked; ctx.syncViewer(); }
    else if (id === 'rqshow') { V3.qShow = el.checked; ensureLive(); ctx.syncViewer(); }
    else if (id === 'rqcolor') { V3.qColor = el.checked; ensureLive(); ctx.syncViewer(); }
    else if (id === 'rdipshow') { V3.dipShow = el.checked; ensureLive(); ctx.syncViewer(); }
    else if (id === 'rdipconv') { V3.dipConv = el.value; renderSide(); ctx.syncViewer(); }
    else if (id === 'respc') { V3.esp = el.checked; if (M && !M.both) runSurface(M.sel); else renderSide(); }
  });

  return { openFiles, openComputed, render, act, live, settle, decorate, get view() { return V3; } };
}
