/* ff/params.js — MMFF94 매개변수 표 찾기 (RDKit ForceField/MMFF/Params.h의 찾는 순서를 그대로 따른다)
   표는 ff/mmff-data.js(자동 생성). 처음 쓸 때 한 번 풀어 Map으로 만든다.
   단계 내림(step-down): 각·면 밖 굽힘·비틀림은 MMFFDEF의 동등 단계(eq[0..3])로 형식을 바꿔 가며 찾는다. */
import * as D from './mmff-data.js';

const parse = s => s.split(';').map(r => r.split(' ').map(Number));
const key = (...a) => a.reduce((k, x) => k * 128 + x, 0);
let P = null;

function load() {
  if (P) return P;
  const byKey = (rows, nk, f) => { const m = new Map(); for (const r of rows) m.set(key(...r.slice(0, nk)), f(r)); return m; };
  P = {
    def: byKey(parse(D.def), 1, r => r.slice(1, 5)),
    prop: byKey(parse(D.prop), 1, r => ({ z: r[1], crd: r[2], val: r[3], pilp: r[4], mltb: r[5], arom: r[6], linh: r[7], sbmb: r[8] })),
    pbci: byKey(parse(D.pbci), 1, r => ({ pbci: r[1], fcadj: r[2] })),
    chg: byKey(parse(D.chg), 3, r => r[3]),
    bond: byKey(parse(D.bond), 3, r => ({ kb: r[3], r0: r[4] })),
    bndk: byKey(parse(D.bndk), 2, r => ({ r0: r[2], kb: r[3] })),
    hl: byKey(parse(D.hl), 2, r => ({ a: r[2], d: r[3], dp: r[4] })),
    covrad: byKey(parse(D.covrad), 1, r => ({ r0: r[1], chi: r[2] })),
    angle: byKey(parse(D.angle), 4, r => ({ ka: r[4], theta0: r[5] })),
    stbn: byKey(parse(D.stbn), 4, r => ({ kIJK: r[4], kKJI: r[5] })),
    dfsb: byKey(parse(D.dfsb), 3, r => ({ kIJK: r[3], kKJI: r[4] })),
    oop: byKey(parse(D.oop), 4, r => r[4]),
    tor: byKey(parse(D.tor), 5, r => ({ V1: r[5], V2: r[6], V3: r[7] })),
    vdwHead: { power: D.vdwHead[0], B: D.vdwHead[1], Beta: D.vdwHead[2], DARAD: D.vdwHead[3], DAEPS: D.vdwHead[4] },
    vdw: byKey(parse(D.vdw), 1, r => ({ alpha: r[1], N: r[2], A: r[3], G: r[4], DA: r[5], Rstar: r[3] * Math.pow(r[1], D.vdwHead[0]) })),
  };
  return P;
}

export const AROM_TYPES = new Set([37, 38, 39, 44, 58, 59, 63, 64, 65, 66, 69, 76, 78, 79, 80, 81, 82]);
export const prop = t => load().prop.get(t) || null;
export const pbci = t => load().pbci.get(t) || null;
export const vdwOf = t => load().vdw.get(t) || null;
export const vdwHead = () => load().vdwHead;
export const covrad = z => load().covrad.get(z) || null;
export const bndk = (z1, z2) => load().bndk.get(z1 < z2 ? key(z1, z2) : key(z2, z1)) || null;
export const hl = (r1, r2) => load().hl.get(r1 < r2 ? key(r1, r2) : key(r2, r1)) || null;
const eq = (t, lvl) => { const d = load().def.get(t); return d ? d[lvl] : 0; };

// 결합 전하 증분: [부호, bci]. 표에 없으면 [부호, null]
export function chgParams(bt, ti, tj) {
  let sign = -1, a = ti, b = tj;
  if (ti > tj) { a = tj; b = ti; sign = 1; }
  const v = load().chg.get(key(bt, a, b));
  return [sign, v === undefined ? null : v];
}
export function bondParams(bt, ti, tj) {
  const a = Math.min(ti, tj), b = Math.max(ti, tj);
  return load().bond.get(key(bt, a, b)) || null;
}
export function angleParams(at, ti, tj, tk) {
  for (let it = 0; it < 4; it++) {
    let a = eq(ti, it), c = eq(tk, it);
    if (a > c) [a, c] = [c, a];
    const v = load().angle.get(key(at, a, tj, c));
    if (v) return v;
  }
  return null;
}
// [뒤집기, 값]: 뒤집으면 kIJK와 kKJI를 바꿔 쓴다
export function stbnParams(sbt, bt1, bt2, ti, tj, tk) {
  let swap = false, a = ti, c = tk;
  if (ti > tk) { a = tk; c = ti; swap = true; } else if (ti === tk) swap = bt1 < bt2;
  return [swap, load().stbn.get(key(sbt, a, tj, c)) || null];
}
export function dfsbParams(r1, r2, r3) {
  let swap = false, a = r1, c = r3;
  if (r1 > r3) { a = r3; c = r1; swap = true; }
  return [swap, load().dfsb.get(key(a, r2, c)) || null];
}
export function oopParams(ti, tj, tk, tl) {
  for (let it = 0; it < 4; it++) {
    const s = [eq(ti, it), eq(tk, it), eq(tl, it)].sort((x, y) => x - y);
    const v = load().oop.get(key(s[0], tj, s[1], s[2]));
    if (v !== undefined) return v;
  }
  return null;
}
// 비틀림: RDKit getMMFFTorParams의 순서. 먼저 torType.first로 단계 0–3(와일드카드 i·l 섞기), 없으면 second로 다시.
// 돌려주는 값: [쓴 비틀림 형식, 값|null]
export function torParams(tt1, tt2, ti, tj, tk, tl) {
  const T = load().tor, WC = [[0, 0], [1, 3], [3, 1], [3, 3]];
  const look = (tt, it) => {
    let a = eq(ti, WC[it][0]), b = tj, c = tk, d = eq(tl, WC[it][1]);
    if (b > c) { [b, c] = [c, b]; [a, d] = [d, a]; } else if (b === c && a > d) [a, d] = [d, a];
    return T.get(key(tt, a, b, c, d)) || null;
  };
  let found = null, at = -1;
  for (let it = 0; it < 4; it++) { found = look(tt1, it); if (found) { at = it; break; } }
  // 찾았으면 끝. 다만 마지막 단계(3)에서 찾았고 형식이 5(CR이 낀 5원 고리)이며 두 번째 형식이 있으면 RDKit은 두 번째 형식으로 다시 찾는다
  if (found && !(at === 3 && tt1 === 5 && tt2)) return [tt1, found];
  // 못 찾았으면 두 번째 형식(고리가 아니면 0: 일반 비틀림)으로 단계 0–3
  for (let it = 0; it < 4; it++) { const v = look(tt2, it); if (v) return [tt2, v]; }
  return [tt2, found];
}
