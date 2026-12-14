/* render/viewer.js — three.js 분자 보기
   · WebGL2(three.js): 원자 공, 반씩 원소 색인 결합 원기둥(이중·삼중·방향족 점선), p 오비탈 로브.
     같은 모양은 InstancedMesh 하나로 그려서 원자 수백 개도 부드럽게 돈다.
   · 2D 겹 캔버스(.ov): 라벨, 측정, 고른·가리킨·강조 표시, 빈 화면 안내 — v1(Canvas 2D)과 같은 모양.
   · 투영(proj)·고르기(pick)는 v1과 같은 핀홀 카메라 식을 쓰고 three.js 카메라를 그 식에 맞춘다:
       화면 x = W/2 + pan.x + q.x·f/(D − q.z),  f = D·s,  q = R·(p − center)
   · 앱은 필드(style, showH, labels, porb, sel, hover, hl, measure, selBond, chainNo, zoom, pan, R)를 바꾼 뒤 draw()를 부른다.
   · 계산 결과(M1): arrows [{ p, v, color, r, cross }](진동 변위·쌍극자. cross: 꼬리 가까이 가로 막대 = 화학 관례의 +),
     atomColors(원자마다 색, 전하), atomText(원자 아래 글자, 전하 값), setSurfaces([{ pos, nrm, idx, color | colors, opacity }])
     (등치면: 한 번 만들어 두고 surfOn으로 켜고 끈다. 고르기에는 끼지 않는다)
     draw()는 매번 this.m에서 인스턴스 행렬을 다시 만든다(결합 회전 막대는 좌표를 제자리에서 바꾼다).
   · 휘켈 MO(M4): moLobes [{ atom, n:[x,y,z], c }] — 있으면 p 오비탈 대신 원자마다 계수 c의 크기만큼 로브를 그린다
     (n 쪽 로브의 색이 c의 부호, 반대쪽은 반대 색). 가장 큰 |c|가 보통 로브 크기
   · WebGL2를 쓸 수 없으면 안내 문구를 보여 주고, 같은 API로 아무것도 그리지 않는다(분석·도감·파일은 그대로). ?gl=0 으로 시험 */
import {
  WebGLRenderer, Scene, PerspectiveCamera, Group, InstancedMesh, InstancedBufferAttribute,
  SphereGeometry, CylinderGeometry, LatheGeometry, ConeGeometry, MeshPhongMaterial, MeshBasicMaterial, BufferGeometry, BufferAttribute, Mesh, DoubleSide,
  HemisphereLight, DirectionalLight, Matrix4, Vector3, Vector2, Quaternion, Color, DynamicDrawUsage, NoToneMapping,
} from 'three';
import { add, sub, mul, dot, cross, norm, len, rings, hyb, adj } from '../engine/index.js';
import { colorFor, LOBE } from './colors.js';
import { TH, refreshTheme } from './theme.js';
import { pOrbitals } from './porb.js';
import { buildScene, atomRadius, BOND_R, MULTI_D } from './scene.js';
import { t } from '../i18n/index.js';

/* ---------- 회전 행렬 (v1과 같은 3×3, 행 우선) ---------- */
const mm = (A, B) => A.map(r => [0, 1, 2].map(j => r[0] * B[0][j] + r[1] * B[1][j] + r[2] * B[2][j]));
const mv = (A, v) => [A[0][0] * v[0] + A[0][1] * v[1] + A[0][2] * v[2], A[1][0] * v[0] + A[1][1] * v[1] + A[1][2] * v[2], A[2][0] * v[0] + A[2][1] * v[1] + A[2][2] * v[2]];
const rx = a => { const c = Math.cos(a), s = Math.sin(a); return [[1, 0, 0], [0, c, -s], [0, s, c]]; };
const ry = a => { const c = Math.cos(a), s = Math.sin(a); return [[c, 0, s], [0, 1, 0], [-s, 0, c]]; };
const ortho = A => { const r0 = norm(A[0]); const r1 = norm(sub(A[1], mul(r0, dot(r0, A[1])))); return [r0, r1, cross(r0, r1)]; };
export const defaultView = () => mm(rx(0.35), ry(-0.45));
const FONT = '"IBM Plex Sans KR", "Malgun Gothic", sans-serif';

// WebGL2 사용 가능? (three.js r163부터 WebGL1은 지원하지 않는다)
export function webgl2Available() {
  try { const c = document.createElement('canvas'); return !!(window.WebGL2RenderingContext && c.getContext('webgl2')); } catch (e) { return false; }
}
const glDisabledByUrl = () => { try { return new URLSearchParams(location.search).get('gl') === '0'; } catch (e) { return false; } };

/* ---------- InstancedMesh 묶음: 필요한 만큼 늘리고 count로 그릴 개수를 정한다 ---------- */
class Pool {
  constructor(parent, geo, mat) { this.parent = parent; this.geo = geo; this.mat = mat; this.cap = 0; this.mesh = null; this.ensure(64); }
  ensure(n) {
    if (n <= this.cap) return;
    const cap = Math.max(n, this.cap * 2, 64);
    if (this.mesh) { this.parent.remove(this.mesh); this.mesh.dispose(); }
    const mesh = new InstancedMesh(this.geo, this.mat, cap);
    mesh.instanceMatrix.setUsage(DynamicDrawUsage);
    mesh.instanceColor = new InstancedBufferAttribute(new Float32Array(cap * 3), 3).setUsage(DynamicDrawUsage);
    mesh.frustumCulled = false; mesh.count = 0;
    this.parent.add(mesh); this.mesh = mesh; this.cap = cap;
  }
  setMaterial(mat) { if (this.mat !== mat) { this.mat = mat; this.mesh.material = mat; } }
  begin(n) { this.ensure(n); this.n = n; this.mesh.count = n; }
  end() { this.mesh.instanceMatrix.needsUpdate = true; this.mesh.instanceColor.needsUpdate = true; }
  dispose() { if (this.mesh) { this.parent.remove(this.mesh); this.mesh.dispose(); } }
}

// p 오비탈 로브: 핵(y=0)에서 뾰족하게 시작해 바깥쪽이 둥근 물방울 (v1 타원: 핵에서 0.04–1.40 Å, 반폭 0.32 Å)
function lobeGeometry() {
  const pts = [], L = 1.42, k = 0.76, n = 28;
  for (let i = 0; i <= n; i++) { const u = i / n; pts.push(new Vector2(k * Math.pow(u, 0.8) * Math.pow(1 - u, 0.45), u * L)); }
  return new LatheGeometry(pts, 32);
}

const ALL = new Set();
const _m = new Matrix4(), _q = new Quaternion(), _p = new Vector3(), _s = new Vector3(), _d = new Vector3(), _Y = new Vector3(0, 1, 0), _one = new Vector3(1, 1, 1), _c = new Color();
const colorCache = new Map();
const colorOf = el => { let c = colorCache.get(el); if (!c) { c = new Color(colorFor(el)); colorCache.set(el, c); } return c; };
const cssCache = new Map();
const colorOfCss = s => { let c = cssCache.get(s); if (!c) { c = new Color(s); if (cssCache.size > 512) cssCache.clear(); cssCache.set(s, c); } return c; };

export class Viewer {
  constructor(cv, opt) {
    this.cv = cv; this.opt = opt || {};
    this.R = defaultView(); this.zoom = 1; this.pan = [0, 0]; this.center = [0, 0, 0]; this.ext = 4; this.rCur = 4;
    this.m = null; this.style = 'ball'; this.showH = true; this.labels = 'none'; this.porb = false; this.moLobes = null;
    this.sel = new Set(); this.hover = null; this.hl = new Set(); this.measure = []; this.selBond = -1; this.chainNo = null;
    this.W = 0; this.H = 0; this.dpr = 1; this.porbCache = null; this.dirty = true; this.raf = 0; this.P = null;
    this.arrows = []; this.atomColors = null; this.atomText = null; this.surfOn = true; this.surfs = []; this.surfBound = null;
    // 겹 캔버스(라벨·측정·강조)
    this.ov = document.createElement('canvas'); this.ov.className = 'ov'; this.ov.setAttribute('aria-hidden', 'true');
    cv.insertAdjacentElement('afterend', this.ov); this.octx = this.ov.getContext('2d');
    this.mode = 'none';
    // opt.gl === false 또는 주소의 ?gl=0 → WebGL 없이(안내 문구만) 시험
    if (this.opt.gl !== false && !glDisabledByUrl()) { try { this.initGL(); this.mode = 'webgl'; } catch (e) { this.glError = String(e && e.message || e); } }
    if (this.mode !== 'webgl') this.showNotice('view.noWebGL');
    this.ro = new ResizeObserver(() => this.resize()); this.ro.observe(cv);
    this.bind(); ALL.add(this);
  }
  /* ---------- three.js 준비 ---------- */
  initGL() {
    if (!webgl2Available()) throw new Error('WebGL2 unavailable');
    const gl = this.gl = new WebGLRenderer({ canvas: this.cv, antialias: true, alpha: true, powerPreference: 'high-performance' });
    gl.setClearColor(0x000000, 0); gl.toneMapping = NoToneMapping;
    const scene = this.scene = new Scene();
    this.cam = new PerspectiveCamera(20, 1, 0.1, 100);
    scene.add(new HemisphereLight(0xffffff, 0x3a4250, 1.55));
    const key = new DirectionalLight(0xffffff, 2.3); key.position.set(-3.5, 4.5, 6); scene.add(key);       // 왼쪽 위 앞에서 (v1 하이라이트 방향)
    const fill = new DirectionalLight(0xffffff, 0.45); fill.position.set(4, -2, 3); scene.add(fill);
    this.root = new Group(); this.root.matrixAutoUpdate = false; scene.add(this.root);
    this.matLit = new MeshPhongMaterial({ color: 0xffffff, shininess: 70, specular: 0x3a3a3a });
    this.matFlat = new MeshBasicMaterial({ color: 0xffffff });
    this.matLobe = new MeshPhongMaterial({ color: 0xffffff, shininess: 30, specular: 0x202020, transparent: true, opacity: 0.7, depthWrite: false });
    this.balls = new Pool(this.root, new SphereGeometry(1, 28, 18), this.matLit);
    this.sticks = new Pool(this.root, new CylinderGeometry(1, 1, 1, 18, 1, false), this.matLit);
    this.lobes = new Pool(this.root, lobeGeometry(), this.matLobe);
    this.shafts = new Pool(this.root, new CylinderGeometry(1, 1, 1, 14, 1, false), this.matLit);
    this.heads = new Pool(this.root, new ConeGeometry(1, 1, 22, 1, false), this.matLit);
    this.surfGroup = new Group(); this.root.add(this.surfGroup);
    this.lobeCol = { pos: new Color(LOBE.pos), neg: new Color(LOBE.neg) };
    this.cv.addEventListener('webglcontextlost', e => { e.preventDefault(); this.lost = true; this.showNotice('view.glLost'); });
    this.cv.addEventListener('webglcontextrestored', () => { this.lost = false; this.hideNotice(); this.draw(); });
  }
  showNotice(key) {
    if (!this.notice) { this.notice = document.createElement('div'); this.notice.className = 'glmsg'; this.notice.setAttribute('role', 'alert'); this.cv.parentElement.appendChild(this.notice); }
    this.noticeKey = key; this.notice.hidden = false; this.notice.textContent = t(key);
  }
  hideNotice() { if (this.notice) { this.notice.hidden = true; this.noticeKey = null; } }
  resize() {
    const r = this.cv.getBoundingClientRect(), dpr = Math.min(window.devicePixelRatio || 1, 2);
    if (!r.width || !r.height) return;
    this.W = r.width; this.H = r.height; this.dpr = dpr;
    this.ov.width = Math.round(r.width * dpr); this.ov.height = Math.round(r.height * dpr);
    this.octx.setTransform(dpr, 0, 0, dpr, 0, 0);
    if (this.gl) { this.gl.setPixelRatio(dpr); this.gl.setSize(r.width, r.height, false); }
    this.draw();
  }
  setMol(m, fit) {
    this.m = m; this.porbCache = null; this._rings = null; this.moLobes = null;
    if (fit) this.fit();
    this.draw();
  }
  fit() {
    const m = this.m; if (!m || !m.atoms.length) { this.center = [0, 0, 0]; this.ext = 4; return; }
    let c = [0, 0, 0]; m.atoms.forEach(a => { c = add(c, a.p); }); c = mul(c, 1 / m.atoms.length);
    let r = 0; m.atoms.forEach(a => { r = Math.max(r, len(sub(a.p, c))); });
    // 켜 둔 등치면도 화면 안에(표면은 원자 공보다 바깥까지 간다)
    const sb = this.surfOn && this.surfBound ? len(sub(this.surfBound.c, c)) + this.surfBound.r + 0.4 : 0;
    this.center = c; this.ext = Math.max(2.4, r + 1.4, sb); this.zoom = 1; this.pan = [0, 0];
  }
  resetView() { this.R = defaultView(); this.fit(); this.draw(); }
  get s() { return Math.min(this.W, this.H) / (2 * this.ext) * this.zoom; }
  // 카메라 거리(Å). v1은 30 Å 고정이었다. 큰 분자는 카메라 뒤로 넘어가지 않게 멀리 둔다(가운데 평면의 배율 s는 그대로)
  get D() { return Math.max(30, 4 * this.ext, 2 * this.rCur + 4); }
  // [화면 x, 화면 y, 깊이(클수록 앞), 그 깊이에서 1 Å의 화면 픽셀 수]
  proj(p) { const q = mv(this.R, sub(p, this.center)), D = this.D, k = this.s * D / (D - q[2]); return [this.W / 2 + this.pan[0] + q[0] * k, this.H / 2 + this.pan[1] - q[1] * k, q[2], k]; }
  visible(i) { return this.showH || this.m.atoms[i].el !== 'H'; }
  radius(el) { return atomRadius(this.style, el); }
  ringsOf() { if (!this._rings || this._ringsFor !== this.m) { this._rings = rings(this.m); this._ringsFor = this.m; } return this._rings; }
  /* ---------- 그리기: draw()는 다시 만들기 + 그리기, redraw()는 보기만 바꿔 그리기 ---------- */
  draw() { this.dirty = true; this.schedule(); }
  redraw() { this.schedule(); }
  schedule() { if (!this.raf) this.raf = requestAnimationFrame(() => { this.raf = 0; this.renderNow(); }); }
  renderNow() {
    if (this.raf) { cancelAnimationFrame(this.raf); this.raf = 0; }
    if (!this.W) return;
    const has = this.m && this.m.atoms.length;
    if (this.gl && !this.lost) {
      // 보기 설정이 바뀌었으면 draw()를 부르지 않았어도 다시 만든다
      const key = `${this.style}|${this.showH}|${this.labels !== 'none'}|${this.porb}`;
      if (this.dirty || key !== this.builtKey || (this.viewDep && this.builtR !== this.R)) { this.rebuild(); this.dirty = false; this.builtKey = key; }
      this.updateCamera();
      this.gl.render(this.scene, this.cam);
    } else this.dirty = false;
    this.P = has ? this.m.atoms.map(a => this.proj(a.p)) : null;
    this.drawOverlay();
  }
  rebuild() {
    const m = this.m, style = this.style;
    this.builtR = this.R;
    if (!m || !m.atoms.length) { this.balls.begin(0); this.sticks.begin(0); this.lobes.begin(0); this.shafts.begin(0); this.heads.begin(0); this.viewDep = false; return; }
    const porb = this.porb && style !== 'space';
    if (porb && !this.porbCache) this.porbCache = pOrbitals(m);
    const sc = buildScene(m, { style, showH: this.showH, labels: this.labels, porbList: porb ? this.porbCache : null, viewZ: this.R[2], rings: this.ringsOf() });
    this.viewDep = sc.viewDep;
    let r2 = 0; for (const a of m.atoms) { const d = len(sub(a.p, this.center)); if (d > r2) r2 = d; }
    for (const w of this.arrows) r2 = Math.max(r2, len(sub(add(w.p, w.v), this.center)));
    if (this.surfBound && this.surfOn) r2 = Math.max(r2, len(sub(this.surfBound.c, this.center)) + this.surfBound.r);
    this.rCur = r2 + 2.2;
    const ac = this.atomColors, tint = (i, el) => (ac && i != null && ac[i] ? colorOfCss(ac[i]) : colorOf(el));
    const mat = style === 'wire' ? this.matFlat : this.matLit;
    this.balls.setMaterial(mat); this.sticks.setMaterial(mat);
    // 공
    const B = this.balls; B.begin(sc.spheres.length);
    sc.spheres.forEach((s, i) => { _m.makeScale(s.r, s.r, s.r).setPosition(s.p[0], s.p[1], s.p[2]); B.mesh.setMatrixAt(i, _m); B.mesh.setColorAt(i, tint(s.atom != null ? s.atom : s.of, s.el)); });
    B.end();
    // 원기둥 (Y축 높이 1인 원기둥을 a→b로 늘이고 돌린다)
    const C = this.sticks; C.begin(sc.cyls.length);
    sc.cyls.forEach((c, i) => {
      _d.set(c.b[0] - c.a[0], c.b[1] - c.a[1], c.b[2] - c.a[2]); const L = _d.length() || 1e-6; _d.multiplyScalar(1 / L);
      _q.setFromUnitVectors(_Y, _d); _p.set((c.a[0] + c.b[0]) / 2, (c.a[1] + c.b[1]) / 2, (c.a[2] + c.b[2]) / 2); _s.set(c.r, L, c.r);
      C.mesh.setMatrixAt(i, _m.compose(_p, _q, _s)); C.mesh.setColorAt(i, tint(c.atom, c.el));
    });
    C.end();
    // p 오비탈
    let lobes = sc.lobes;
    if (this.moLobes && style !== 'space') {
      const cmax = Math.max(1e-9, ...this.moLobes.map(l => Math.abs(l.c)));
      lobes = [];
      for (const l of this.moLobes) {
        const k = Math.abs(l.c) / cmax; if (k < 0.04 || !m.atoms[l.atom]) continue;
        for (const sign of [1, -1]) lobes.push({ p: m.atoms[l.atom].p, dir: mul(l.n, sign), sign: sign * Math.sign(l.c), k: 0.25 + 0.95 * k });
      }
    }
    const O = this.lobes; O.begin(lobes.length);
    lobes.forEach((l, i) => {
      _d.set(l.dir[0], l.dir[1], l.dir[2]).normalize(); _q.setFromUnitVectors(_Y, _d); _p.set(l.p[0], l.p[1], l.p[2]);
      if (l.k) _s.set(l.k, l.k, l.k);
      O.mesh.setMatrixAt(i, _m.compose(_p, _q, l.k ? _s : _one)); O.mesh.setColorAt(i, l.sign > 0 ? this.lobeCol.pos : this.lobeCol.neg);
    });
    O.end();
    this.buildArrows();
    this.surfGroup.visible = this.surfOn;
  }
  // 화살표: 원기둥 몸통 + 원뿔 머리. cross면 꼬리 가까이 보는 방향에 수직인 막대(화학 관례의 + 꼬리)
  buildArrows() {
    const list = this.arrows || [], S = this.shafts, H = this.heads, segs = [], heads = [];
    for (const w of list) {
      const L = len(w.v); if (L < 1e-4) continue;
      const d = mul(w.v, 1 / L), r = w.r || 0.05, hl = Math.min(0.42 * L, Math.max(0.2, 3.2 * r)), hr = Math.max(2.3 * r, 0.09);
      const base = add(w.p, mul(d, L - hl));
      segs.push({ a: w.p, b: base, r, color: w.color });
      heads.push({ a: base, b: add(w.p, w.v), r: hr, color: w.color });
      if (w.cross) {
        let pd = cross(d, this.R[2]); if (len(pd) < 1e-3) pd = cross(d, [1, 0, 0]); if (len(pd) < 1e-3) pd = cross(d, [0, 1, 0]);
        pd = mul(norm(pd), Math.max(0.22, 2.6 * hr) / 2); const c = add(w.p, mul(d, Math.min(0.2 * L, 0.6)));
        segs.push({ a: sub(c, pd), b: add(c, pd), r, color: w.color });
        this.viewDep = true;
      }
    }
    const put = (P, items) => {
      P.begin(items.length);
      items.forEach((c, i) => {
        _d.set(c.b[0] - c.a[0], c.b[1] - c.a[1], c.b[2] - c.a[2]); const L = _d.length() || 1e-6; _d.multiplyScalar(1 / L);
        _q.setFromUnitVectors(_Y, _d); _p.set((c.a[0] + c.b[0]) / 2, (c.a[1] + c.b[1]) / 2, (c.a[2] + c.b[2]) / 2); _s.set(c.r, L, c.r);
        P.mesh.setMatrixAt(i, _m.compose(_p, _q, _s)); P.mesh.setColorAt(i, colorOfCss(c.color || '#888'));
      });
      P.end();
    };
    put(S, segs); put(H, heads);
  }
  // 등치면: 목록이 바뀔 때만 새로 만든다. colors(Float32Array rgb)가 있으면 꼭짓점 색
  setSurfaces(list) {
    const prev = this.surfs.length ? this.surfBound : null;   // 이미 보이던 표면(등치값·격자만 바꿔 다시 만들 때)
    for (const s of this.surfs) { this.surfGroup.remove(s); s.geometry.dispose(); s.material.dispose(); }
    this.surfs = []; this.surfBound = null;
    if (this.mode !== 'webgl' || !list || !list.length) { this.draw(); return; }
    let lo = [Infinity, Infinity, Infinity], hi = [-Infinity, -Infinity, -Infinity];
    for (const it of list) {
      if (!it.idx.length) continue;
      const g = new BufferGeometry();
      g.setAttribute('position', new BufferAttribute(it.pos, 3)); g.setAttribute('normal', new BufferAttribute(it.nrm, 3));
      if (it.colors) g.setAttribute('color', new BufferAttribute(it.colors, 3));
      g.setIndex(new BufferAttribute(it.idx, 1));
      const op = it.opacity == null ? 0.8 : it.opacity;
      const mat = new MeshPhongMaterial({ color: it.colors ? 0xffffff : new Color(it.color || '#888'), vertexColors: !!it.colors, transparent: op < 1, opacity: op, depthWrite: op >= 1, side: DoubleSide, shininess: 45, specular: 0x262626 });
      const mesh = new Mesh(g, mat); mesh.frustumCulled = false; mesh.renderOrder = 2;
      this.surfGroup.add(mesh); this.surfs.push(mesh);
      const P = it.pos;
      for (let i = 0; i < P.length; i += 3) for (let d = 0; d < 3; d++) { if (P[i + d] < lo[d]) lo[d] = P[i + d]; if (P[i + d] > hi[d]) hi[d] = P[i + d]; }
    }
    if (this.surfs.length) {
      const c = mul(add(lo, hi), 0.5);
      let r2 = 0;
      for (const it of list) { const P = it.pos; for (let i = 0; i < P.length; i += 3) r2 = Math.max(r2, (P[i] - c[0]) ** 2 + (P[i + 1] - c[1]) ** 2 + (P[i + 2] - c[2]) ** 2); }
      this.surfBound = { c, r: Math.sqrt(r2) };
      // 표면이 화면 밖으로 나가면 가운데는 그대로 두고 그만큼만 물러선다. 보이던 표면을 다시 만들 때는
      // 크게 커졌을 때만(사용자가 당겨 본 확대를 등치값을 바꿀 때마다 되돌리지 않게)
      if (!prev || this.surfBound.r > prev.r * 1.15) {
        const need = len(sub(c, this.center)) + this.surfBound.r + 0.4;
        if (need > this.ext / this.zoom) this.zoom = this.ext / need;
      }
    }
    this.draw();
  }
  // 꼭짓점 색만 바꾸기(ESP 범위): 같은 순서의 colors 목록
  setSurfaceColors(colors) {
    this.surfs.forEach((s, i) => { const c = colors[i]; if (!c) return; const a = s.geometry.getAttribute('color'); if (a && a.array.length === c.length) { a.array.set(c); a.needsUpdate = true; } });
    this.redraw();
  }
  updateCamera() {
    const W = this.W, H = this.H, D = this.D, f = D * this.s, cam = this.cam;
    cam.fov = 2 * Math.atan(H / (2 * f)) * 180 / Math.PI; cam.aspect = W / H;
    cam.near = Math.max(0.01, D - this.rCur - 2); cam.far = D + this.rCur + 2;
    cam.position.set(0, 0, D); cam.setViewOffset(W, H, -this.pan[0], -this.pan[1], W, H); cam.updateProjectionMatrix();
    const R = this.R, c = this.center;
    this.root.matrix.set(R[0][0], R[0][1], R[0][2], 0, R[1][0], R[1][1], R[1][2], 0, R[2][0], R[2][1], R[2][2], 0, 0, 0, 0, 1)
      .multiply(_m.makeTranslation(-c[0], -c[1], -c[2]));
    this.root.matrixWorldNeedsUpdate = true;
  }
  /* ---------- 겹 캔버스: 강조·라벨·측정 (v1 drawAtom의 고리 + drawOverlay) ---------- */
  drawOverlay() {
    const ctx = this.octx, W = this.W, H = this.H, m = this.m, P = this.P;
    ctx.clearRect(0, 0, W, H);
    if (!m || !m.atoms.length) { if (this.mode === 'webgl') this.drawEmpty(); return; }
    if (this.mode !== 'webgl' || this.lost) return;
    ctx.save();
    // 고른 결합 (결합 회전·보기 도구): v1은 결합 아래에 굵은 강조색 선을 깔았다 → 반투명 띠로 덮는다
    const sb = m.bonds[this.selBond];
    if (sb && this.visible(sb.a) && this.visible(sb.b)) {
      const a = P[sb.a], b = P[sb.b], k = (a[3] + b[3]) / 2, multi = sb.o >= 2 || sb.o === 1.5;
      const w = (2 * BOND_R[this.style === 'space' ? 'ball' : this.style][multi ? 1 : 0] + (multi ? 2 * MULTI_D[this.style === 'space' ? 'ball' : this.style] * (sb.o === 3 ? 1.5 : sb.o === 1.5 ? 0.8 : 1) : 0)) * k + 6;
      ctx.globalAlpha = 0.45; ctx.strokeStyle = TH.acc; ctx.lineWidth = w; ctx.lineCap = 'round';
      ctx.beginPath(); ctx.moveTo(a[0], a[1]); ctx.lineTo(b[0], b[1]); ctx.stroke(); ctx.globalAlpha = 1;
    }
    // 원자 고리: 강조(노랑), 고름(강조색), 가리킴(청록)
    const ring = (p, r, c, w, extra) => { ctx.strokeStyle = c; ctx.lineWidth = w; ctx.beginPath(); ctx.arc(p[0], p[1], Math.max(r, 6) + extra, 0, 7); ctx.stroke(); };
    const hov = this.hover && this.hover.type === 'atom' ? this.hover.i : -1;
    const marks = new Set([...this.hl, ...this.sel]); if (hov >= 0) marks.add(hov);
    for (const i of marks) {
      if (!m.atoms[i] || !this.visible(i)) continue;
      const p = P[i], r = this.radius(m.atoms[i].el) * p[3];
      if (this.hl.has(i)) { ctx.fillStyle = 'rgba(255, 196, 0, .30)'; ctx.beginPath(); ctx.arc(p[0], p[1], Math.max(r, 7) + 6, 0, 7); ctx.fill(); ring(p, r, 'rgba(230,160,0,.95)', 2.2, 5); }
      if (this.sel.has(i)) ring(p, r, TH.acc, 3, 3);
      if (hov === i) ring(p, r, TH.co, 2.4, 4);
    }
    ctx.textAlign = 'center'; ctx.textBaseline = 'middle';
    // 라벨
    if (this.labels !== 'none') {
      const A = this.labels === 'hyb' ? adj(m) : null;
      m.atoms.forEach((a, i) => {
        if (!this.visible(i)) return;
        let tx = '';
        if (this.labels === 'el') tx = a.el + (a.q ? (a.q > 0 ? '+' : '−') : '');
        else if (this.labels === 'hyb') { const h = hyb(m, A, i); tx = h ? h.replace('sp3', 'sp³').replace('sp2', 'sp²') : ''; }
        else if (this.labels === 'chain') tx = this.chainNo && this.chainNo.has(i) ? String(this.chainNo.get(i)) : '';
        if (!tx) return;
        const p = P[i], fs = a.el === 'H' && this.labels === 'el' ? 11 : 13;
        ctx.font = `700 ${fs}px ${FONT}`;
        const w = ctx.measureText(tx).width + 8;
        if (this.labels === 'el' && this.style !== 'wire') { ctx.fillStyle = a.el === 'H' || a.el === 'S' ? '#1b2235' : '#fff'; ctx.fillText(tx, p[0], p[1] + 0.5); return; }
        const y = this.labels === 'el' ? p[1] : p[1] - this.radius(a.el) * p[3] - 9;
        ctx.fillStyle = this.labels === 'chain' ? TH.acc : TH.dark ? 'rgba(20,26,43,.85)' : 'rgba(255,255,255,.9)';
        ctx.beginPath(); if (ctx.roundRect) ctx.roundRect(p[0] - w / 2, y - 9, w, 18, 6); else ctx.rect(p[0] - w / 2, y - 9, w, 18); ctx.fill();
        ctx.fillStyle = this.labels === 'chain' ? '#fff' : TH.ink; ctx.fillText(tx, p[0], y + 0.5);
      });
    }
    // 원자 아래 글자(전하 값)
    if (this.atomText) {
      ctx.font = `700 12px ${FONT}`;
      m.atoms.forEach((a, i) => {
        const tx = this.atomText[i]; if (!tx || !this.visible(i)) return;
        const p = P[i], w = ctx.measureText(tx).width + 8, y = p[1] + this.radius(a.el) * p[3] + 10;
        ctx.fillStyle = TH.dark ? 'rgba(20,26,43,.88)' : 'rgba(255,255,255,.92)';
        ctx.beginPath(); if (ctx.roundRect) ctx.roundRect(p[0] - w / 2, y - 8.5, w, 17, 6); else ctx.rect(p[0] - w / 2, y - 8.5, w, 17); ctx.fill();
        ctx.fillStyle = TH.ink; ctx.fillText(tx, p[0], y + 0.5);
      });
    }
    // 측정
    const ms = this.measure.filter(i => m.atoms[i]);
    if (ms.length) {
      ctx.setLineDash([5, 4]); ctx.strokeStyle = TH.acc; ctx.lineWidth = 1.8;
      ctx.beginPath(); ms.forEach((i, k) => { const p = P[i]; if (k) ctx.lineTo(p[0], p[1]); else ctx.moveTo(p[0], p[1]); }); ctx.stroke();
      ctx.setLineDash([]);
      ms.forEach((i, k) => {
        const p = P[i];
        ctx.fillStyle = TH.acc; ctx.beginPath(); ctx.arc(p[0] + 12, p[1] - 12, 9, 0, 7); ctx.fill();
        ctx.fillStyle = '#fff'; ctx.font = `700 12px ${FONT}`; ctx.fillText(String(k + 1), p[0] + 12, p[1] - 11.5);
      });
    }
    // 가리킨 결합
    if (this.hover && this.hover.type === 'bond' && m.bonds[this.hover.k]) {
      const b = m.bonds[this.hover.k], a = P[b.a], c = P[b.b];
      ctx.strokeStyle = TH.co; ctx.globalAlpha = 0.5; ctx.lineWidth = 10; ctx.lineCap = 'round';
      ctx.beginPath(); ctx.moveTo(a[0], a[1]); ctx.lineTo(c[0], c[1]); ctx.stroke(); ctx.globalAlpha = 1;
    }
    if (this.symEl && this.symEl.mol === m) this.drawSymmetry(ctx);
    ctx.restore();
  }
  // 대칭 요소: 축은 점선, 거울면은 반투명 원판, 대칭 중심은 점
  drawSymmetry(ctx) {
    const { center: c, list } = this.symEl, R = Math.max(2, this.ext - 0.6);
    ctx.font = `700 13px ${FONT}`; ctx.textAlign = 'center'; ctx.textBaseline = 'middle';
    const label = (p, s) => { ctx.fillStyle = TH.acc; ctx.fillText(s, p[0], p[1]); };
    for (const e of list) {
      if (e.type === 'axis' || e.type === 'saxis') {
        const a = this.proj(add(c, mul(e.dir, R))), b = this.proj(sub(c, mul(e.dir, R)));
        ctx.strokeStyle = TH.acc; ctx.lineWidth = 2; ctx.setLineDash(e.type === 'saxis' ? [2, 4] : [7, 5]); ctx.beginPath(); ctx.moveTo(a[0], a[1]); ctx.lineTo(b[0], b[1]); ctx.stroke(); ctx.setLineDash([]);
        label(this.proj(add(c, mul(e.dir, R + 0.35))), e.label);
      } else if (e.type === 'plane') {
        const n = e.normal, u = norm(cross(n, Math.abs(n[0]) < 0.9 ? [1, 0, 0] : [0, 1, 0])), v = cross(n, u);
        ctx.beginPath();
        for (let k = 0; k <= 48; k++) { const g = (k / 48) * 2 * Math.PI, p = this.proj(add(c, add(mul(u, R * 0.9 * Math.cos(g)), mul(v, R * 0.9 * Math.sin(g))))); if (k) ctx.lineTo(p[0], p[1]); else ctx.moveTo(p[0], p[1]); }
        ctx.globalAlpha = 0.12; ctx.fillStyle = TH.co; ctx.fill(); ctx.globalAlpha = 0.6; ctx.strokeStyle = TH.co; ctx.lineWidth = 1.2; ctx.stroke(); ctx.globalAlpha = 1;
        label(this.proj(add(c, mul(u, R * 0.9 + 0.3))), e.label);
      } else { const p = this.proj(c); ctx.fillStyle = TH.acc; ctx.beginPath(); ctx.arc(p[0], p[1], 6, 0, 7); ctx.fill(); label([p[0] + 14, p[1] - 12], e.label); }
    }
  }
  drawEmpty() {
    const ctx = this.octx; ctx.save();
    ctx.fillStyle = TH.muted; ctx.textAlign = 'center'; ctx.font = `600 15px ${FONT}`;
    // 폭이 모자라면 낱말 단위로 줄을 나눈다 (영어 문장이 더 길어 좁은 화면에서 잘리지 않게). 넓으면 v1처럼 한 줄
    const lines = [], max = Math.max(120, this.W - 32);
    for (const w of t('view.empty').split(' ')) {
      const s = lines.length ? lines[lines.length - 1] + ' ' + w : w;
      if (lines.length && ctx.measureText(s).width <= max) lines[lines.length - 1] = s; else lines.push(w);
    }
    lines.forEach((l, i) => ctx.fillText(l, this.W / 2, this.H / 2 + (i - (lines.length - 1) / 2) * 21));
    ctx.restore();
  }
  /* ---------- 고르기 (v1과 같음: 화면에서 가장 앞에 있는 원자, 최소 9 px, 결합은 9 px 안) ---------- */
  pick(x, y, want) {
    const m = this.m; if (!m || this.mode !== 'webgl') return null;
    let best = null, bz = -1e9;
    if (want !== 'bond') m.atoms.forEach((a, i) => {
      if (!this.visible(i)) return;
      const p = this.proj(a.p), r = Math.max(9, this.radius(a.el) * p[3] + 3);
      if (Math.hypot(p[0] - x, p[1] - y) < r && p[2] > bz) { bz = p[2]; best = { type: 'atom', i }; }
    });
    if (best && want !== 'bond') return best;
    if (want === 'atom') return null;
    let bd = 1e9;
    m.bonds.forEach((b, k) => {
      if (!this.visible(b.a) || !this.visible(b.b)) return;
      const p = this.proj(m.atoms[b.a].p), q = this.proj(m.atoms[b.b].p);
      const dx = q[0] - p[0], dy = q[1] - p[1], l2 = dx * dx + dy * dy || 1;
      let u = ((x - p[0]) * dx + (y - p[1]) * dy) / l2; u = Math.max(0, Math.min(1, u));
      const d = Math.hypot(p[0] + u * dx - x, p[1] + u * dy - y);
      if (d < 9 && d < bd) { bd = d; best = { type: 'bond', k }; }
    });
    return best;
  }
  rotate(dx, dy) { this.R = ortho(mm(mm(ry(dx), rx(dy)), this.R)); this.redraw(); }
  setZoom(z) { this.zoom = Math.max(0.3, Math.min(6, z)); this.redraw(); }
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
        if (JSON.stringify(h) !== JSON.stringify(this.hover)) { this.hover = h; this.redraw(); }
        return;
      }
      const prev = pts.get(e.pointerId); pts.set(e.pointerId, [e.clientX, e.clientY]);
      if (Math.hypot(e.clientX - start[0], e.clientY - start[1]) > 5) moved = true;
      if (!moved) return;
      cv.classList.add('turning');
      if (pts.size === 2) {
        const [a, b] = [...pts.values()], d = Math.hypot(a[0] - b[0], a[1] - b[1]);
        if (pinch) this.setZoom(this.zoom * d / pinch); pinch = d; return;
      }
      const dx = e.clientX - prev[0], dy = e.clientY - prev[1];
      if (panMode) { this.pan = [this.pan[0] + dx, this.pan[1] + dy]; this.redraw(); }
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
    cv.addEventListener('pointerleave', () => { if (this.hover) { this.hover = null; this.redraw(); } });
    cv.addEventListener('contextmenu', e => e.preventDefault());
    cv.addEventListener('wheel', e => { e.preventDefault(); this.setZoom(this.zoom * Math.exp(-e.deltaY * 0.0015)); }, { passive: false });
    cv.addEventListener('keydown', e => {
      const k = { ArrowLeft: [-0.12, 0], ArrowRight: [0.12, 0], ArrowUp: [0, -0.12], ArrowDown: [0, 0.12] }[e.key];
      if (k) { e.preventDefault(); this.rotate(k[0], k[1]); }
      else if (e.key === '+' || e.key === '=') this.setZoom(this.zoom * 1.15);
      else if (e.key === '-') this.setZoom(this.zoom / 1.15);
    });
  }
  // PNG: 테마 바탕 + 3D + 겹 캔버스. WebGL 버퍼는 그린 직후 같은 작업 안에서 복사한다(preserveDrawingBuffer 없이)
  toPNG(cb) {
    if (this.mode !== 'webgl' || this.lost || !this.W) { cb(null); return; }
    const c = document.createElement('canvas');
    c.width = this.ov.width; c.height = this.ov.height;
    const g = c.getContext('2d'); g.fillStyle = TH.bg; g.fillRect(0, 0, c.width, c.height);
    this.renderNow();
    g.drawImage(this.cv, 0, 0, c.width, c.height); g.drawImage(this.ov, 0, 0);
    c.toBlob(cb, 'image/png');
  }
  // 언어가 바뀌면 캔버스 안 글자(빈 화면 안내, WebGL 안내)를 다시 쓴다
  relabel() { if (this.notice && this.noticeKey) this.notice.textContent = t(this.noticeKey); this.redraw(); }
}

export function redrawAll() { refreshTheme(); ALL.forEach(v => v.draw()); }
export function relabelAll() { ALL.forEach(v => v.relabel()); }
