/* ab/xc.js — 교환·상관 범함수 (스핀 분극 꼴): 점마다 (ρα, ρβ, σαα, σαβ, σββ) → 에너지 밀도 e(부피당)와 편미분
   B3LYP = 0.08 Slater + 0.72 B88(LDA 교환 포함) + 0.19 VWN(RPA 매개변수) + 0.81 LYP, 정확(HF) 교환 0.20.
   libxc의 HYB_GGA_XC_B3LYP(번호 402)와 같다(PySCF 'B3LYP', Gaussian B3LYP). 값은 test/ab-dft.test.js가 PySCF eval_xc와 견준다.
     Slater: Dirac, Proc. Cambridge Phil. Soc. 26, 376 (1930)
     B88:    Becke, Phys. Rev. A 38, 3098 (1988), β = 0.0042
     VWN:    Vosko, Wilk, Nusair, Can. J. Phys. 58, 1200 (1980) — RPA 매개변수(식 4.4의 '3'), 스핀 보간은 f(ζ)
     LYP:    Lee, Yang, Parr, Phys. Rev. B 37, 785 (1988); Miehlich, Savin, Stoll, Preuss, Chem. Phys. Lett. 157, 200 (1989)의 꼴
   out = [e, vra, vrb, vsaa, vsab, vsbb] (vs는 ∂e/∂σ) */

const CX = 0.75 * Math.cbrt(6 / Math.PI), CX43 = Math.cbrt(6 / Math.PI);   // e_x = −CX Σ ρσ^{4/3}
const RHO_MIN = 1e-14;

function slater(ra, rb, k, out) {
  if (ra > RHO_MIN) { const c = Math.cbrt(ra); out[0] -= k * CX * ra * c; out[1] -= k * CX43 * c; }
  if (rb > RHO_MIN) { const c = Math.cbrt(rb); out[0] -= k * CX * rb * c; out[2] -= k * CX43 * c; }
}

const BETA = 0.0042;
// B88 기울기 보정(LDA 부분 빼고): e = −β ρσ^{4/3} x²/(1 + 6βx asinh x), x = √σσσ / ρσ^{4/3}
function b88nl(r, s, k, out, iv, is) {
  if (r <= RHO_MIN) return;
  const r13 = Math.cbrt(r), r43 = r * r13, sq = Math.sqrt(Math.max(s, 0)), x = sq / r43;
  const ash = Math.asinh(x), D = 1 + 6 * BETA * x * ash, Dp = 6 * BETA * (ash + x / Math.sqrt(1 + x * x));
  const g = x * x / D, gpx = (2 * D - x * Dp) / (D * D);   // g'(x)/x
  out[0] -= k * BETA * r43 * g;
  out[iv] -= k * BETA * (4 / 3) * r13 * (g - x * x * gpx);
  out[is] -= k * BETA * gpx / (2 * r43);
}

// VWN f_aux와 x로의 미분 (x = √rs)
function vwnF(A, b, c, x0, x) {
  const X = x * x + b * x + c, X0 = x0 * x0 + b * x0 + c, Q = Math.sqrt(4 * c - b * b), tx = 2 * x + b;
  const at = Math.atan(Q / tx), den = tx * tx + Q * Q;
  const F = A * (Math.log(x * x / X) + 2 * b / Q * at - b * x0 / X0 * (Math.log((x - x0) * (x - x0) / X) + 2 * (b + 2 * x0) / Q * at));
  const dF = A * (2 / x - tx / X - 4 * b / den - b * x0 / X0 * (2 / (x - x0) - tx / X - 4 * (b + 2 * x0) / den));
  return [F, dF];
}
const VWN_P = [0.0310907, 13.0720, 42.7198, -0.409286], VWN_F = [0.01554535, 20.1231, 101.578, -0.743294];
const FZ0 = 2 ** (4 / 3) - 2;
function vwnRPA(ra, rb, k, out) {
  const rho = ra + rb;
  if (rho <= RHO_MIN) return;
  const rs = Math.cbrt(3 / (4 * Math.PI * rho)), x = Math.sqrt(rs);
  const [eP, dP] = vwnF(...VWN_P, x);
  let e = eP, dedx = dP, dedz = 0, z = 0;
  if (Math.abs(ra - rb) > 1e-14 * rho) {
    z = Math.min(1, Math.max(-1, (ra - rb) / rho));
    const [eF, dFx] = vwnF(...VWN_F, x);
    const opz = 1 + z, omz = 1 - z, o13 = Math.cbrt(opz), m13 = Math.cbrt(omz);
    const fz = (opz * o13 + omz * m13 - 2) / FZ0, dfz = (4 / 3) * (o13 - m13) / FZ0;
    e = eP + (eF - eP) * fz;
    dedx = dP + (dFx - dP) * fz;
    dedz = (eF - eP) * dfz;
  }
  const dedrho = dedx / (2 * x) * (-rs / (3 * rho));   // ∂ε/∂rs · ∂rs/∂ρ
  out[0] += k * rho * e;
  const common = e + rho * dedrho;
  out[1] += k * (common + dedz * (1 - z));
  out[2] += k * (common - dedz * (1 + z));
}

const LA = 0.04918, LB = 0.132, LC = 0.2533, LD = 0.349, CF = 0.3 * (3 * Math.PI * Math.PI) ** (2 / 3), C1 = 2 ** (11 / 3) * CF;
function lyp(ra, rb, saa, sab, sbb, k, out) {
  const rho = ra + rb;
  if (rho <= RHO_MIN) return;
  if (ra <= RHO_MIN) { ra = 0; saa = 0; sab = 0; }
  if (rb <= RHO_MIN) { rb = 0; sbb = 0; sab = 0; }
  const t = 1 / Math.cbrt(rho), den = 1 + LD * t, dt = -t / (3 * rho);
  const om = Math.exp(-LC * t) / den * rho ** (-11 / 3), omp = om / (3 * rho) * (t * (LC + LD / den) - 11);
  const dl = LC * t + LD * t / den, dlp = (LC + LD / (den * den)) * dt;
  const sig = saa + 2 * sab + sbb;
  // 첫 항
  const e1 = -4 * LA * ra * rb / (rho * den);
  const de1a = -4 * LA * (rb / (rho * den) - ra * rb / (rho * rho * den) - ra * rb * LD * dt / (rho * den * den));
  const de1b = -4 * LA * (ra / (rho * den) - ra * rb / (rho * rho * den) - ra * rb * LD * dt / (rho * den * den));
  // 둘째 항 −ab ω W
  const ra83 = ra > 0 ? ra ** (8 / 3) : 0, rb83 = rb > 0 ? rb ** (8 / 3) : 0;
  const k1 = 47 / 18 - 7 * dl / 18, k2 = 2.5 - dl / 18, k3 = (dl - 11) / 9;
  const inner = C1 * (ra83 + rb83) + k1 * sig - k2 * (saa + sbb) - k3 * (ra / rho * saa + rb / rho * sbb);
  const rest = -(2 / 3) * rho * rho * sig + ((2 / 3) * rho * rho - ra * ra) * sbb + ((2 / 3) * rho * rho - rb * rb) * saa;
  const W = ra * rb * inner + rest;
  const dk = -(7 / 18) * dlp * sig + (1 / 18) * dlp * (saa + sbb) - (dlp / 9) * (ra / rho * saa + rb / rho * sbb);
  const dIa = C1 * (8 / 3) * (ra > 0 ? ra ** (5 / 3) : 0) + dk - k3 * (saa * (1 / rho - ra / (rho * rho)) - sbb * rb / (rho * rho));
  const dIb = C1 * (8 / 3) * (rb > 0 ? rb ** (5 / 3) : 0) + dk - k3 * (-saa * ra / (rho * rho) + sbb * (1 / rho - rb / (rho * rho)));
  const dRa = -(4 / 3) * rho * sig + ((4 / 3) * rho - 2 * ra) * sbb + (4 / 3) * rho * saa;
  const dRb = -(4 / 3) * rho * sig + (4 / 3) * rho * sbb + ((4 / 3) * rho - 2 * rb) * saa;
  const dWa = rb * inner + ra * rb * dIa + dRa, dWb = ra * inner + ra * rb * dIb + dRb;
  const ab = LA * LB;
  out[0] += k * (e1 - ab * om * W);
  out[1] += k * (de1a - ab * (omp * W + om * dWa));
  out[2] += k * (de1b - ab * (omp * W + om * dWb));
  out[3] += k * (-ab * om * (ra * rb * (k1 - k2 - k3 * ra / rho) - rb * rb));
  out[4] += k * (-ab * om * (2 * ra * rb * k1 - (4 / 3) * rho * rho));
  out[5] += k * (-ab * om * (ra * rb * (k1 - k2 - k3 * rb / rho) - ra * ra));
}

/* 범함수 목록. gga: 밀도 기울기가 필요한지, hyb: 정확 교환 비율 */
export const FUNCTIONALS = {
  B3LYP: {
    gga: true, hyb: 0.2,
    eval(ra, rb, saa, sab, sbb, out) {
      out.fill(0);
      slater(ra, rb, 0.08 + 0.72, out);
      b88nl(ra, saa, 0.72, out, 1, 3);
      b88nl(rb, sbb, 0.72, out, 2, 5);
      vwnRPA(ra, rb, 0.19, out);
      lyp(ra, rb, saa, sab, sbb, 0.81, out);
      return out;
    },
  },
  // 검사용 부품
  SLATER: { gga: false, hyb: 0, eval(ra, rb, saa, sab, sbb, out) { out.fill(0); slater(ra, rb, 1, out); return out; } },
  B88: { gga: true, hyb: 0, eval(ra, rb, saa, sab, sbb, out) { out.fill(0); slater(ra, rb, 1, out); b88nl(ra, saa, 1, out, 1, 3); b88nl(rb, sbb, 1, out, 2, 5); return out; } },
  VWN_RPA: { gga: false, hyb: 0, eval(ra, rb, saa, sab, sbb, out) { out.fill(0); vwnRPA(ra, rb, 1, out); return out; } },
  LYP: { gga: true, hyb: 0, eval(ra, rb, saa, sab, sbb, out) { out.fill(0); lyp(ra, rb, saa, sab, sbb, 1, out); return out; } },
};
