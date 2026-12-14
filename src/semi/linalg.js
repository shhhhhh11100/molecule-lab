/* semi/linalg.js — 반경험 계산용 작은 선형대수 (행 우선 Float64Array n·n)
   symEig(A, n) → { d(오름차순), V(열이 고유 벡터) }  (ff/vib.js의 Householder + QL)
   genEig(H, S, n) → HC = SCε 의 { e(오름차순), C(열이 계수) }  — 촐레스키 S = LLᵀ
   powSym(S, n, p) → S^p (대칭 양의 정부호, 예: p = −½ 뢰브딘)  */
import { symEig } from '../ff/vib.js';
export { symEig };

export function cholesky(S, n) {
  const L = new Float64Array(n * n);
  for (let i = 0; i < n; i++) for (let j = 0; j <= i; j++) {
    let s = S[i * n + j];
    for (let k = 0; k < j; k++) s -= L[i * n + k] * L[j * n + k];
    if (i === j) { if (!(s > 1e-14)) throw new Error('overlap matrix is not positive definite'); L[i * n + i] = Math.sqrt(s); }
    else L[i * n + j] = s / L[j * n + j];
  }
  return L;
}

export function genEig(H, S, n) {
  const L = cholesky(S, n);
  // X = L⁻¹ H L⁻ᵀ : 앞으로 풀기 두 번
  const T = new Float64Array(n * n);   // T = L⁻¹ H
  for (let c = 0; c < n; c++) for (let i = 0; i < n; i++) {
    let s = H[i * n + c];
    for (let k = 0; k < i; k++) s -= L[i * n + k] * T[k * n + c];
    T[i * n + c] = s / L[i * n + i];
  }
  const X = new Float64Array(n * n);   // X = T L⁻ᵀ = (L⁻¹ Tᵀ)ᵀ
  for (let r = 0; r < n; r++) for (let i = 0; i < n; i++) {
    let s = T[r * n + i];
    for (let k = 0; k < i; k++) s -= L[i * n + k] * X[r * n + k];
    X[r * n + i] = s / L[i * n + i];
  }
  for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) { const v = 0.5 * (X[i * n + j] + X[j * n + i]); X[i * n + j] = X[j * n + i] = v; }
  const { d, V } = symEig(X, n);
  // C = L⁻ᵀ V : 뒤로 풀기
  const C = new Float64Array(n * n);
  for (let c = 0; c < n; c++) for (let i = n - 1; i >= 0; i--) {
    let s = V[i * n + c];
    for (let k = i + 1; k < n; k++) s -= L[k * n + i] * C[k * n + c];
    C[i * n + c] = s / L[i * n + i];
  }
  return { e: d, C };
}

export function powSym(S, n, p) {
  const { d, V } = symEig(S, n), R = new Float64Array(n * n);
  for (let k = 0; k < n; k++) {
    const f = Math.pow(d[k], p);
    for (let i = 0; i < n; i++) { const vi = V[i * n + k] * f; if (!vi) continue; for (let j = 0; j < n; j++) R[i * n + j] += vi * V[j * n + k]; }
  }
  return R;
}
