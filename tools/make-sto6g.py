# tools/make-sto6g.py — Slater 오비탈(ζ = 1)을 가우스 함수 6개로 근사한 계수표(STO-6G 꼴)를 만든다 → src/semi/sto6g.js
#   python tools/make-sto6g.py        (numpy, scipy 필요)
# 반경험 계산(EHT·AM1·PM3)의 MO와 밀도를 M1의 가우스 기저 격자 코드로 그리려고 쓴다. ζ가 다른 원자는 지수에 ζ²를 곱한다.
# ns: 1s형(각 운동량 0) 가우스, np: 2p형(x·e^(−αr²)) 가우스로 펼친다(Stewart, J. Chem. Phys. 52, 431 (1970)과 같은 방식).
# 맞춤 기준: 정규화한 두 함수의 겹침을 최대로(지수는 log로 최적화, 계수는 그때마다 최소 제곱). 겹침이 0.9999 이상이어야 한다.
import json, math, os
import numpy as np
from scipy.optimize import minimize
from scipy.integrate import quad

here = os.path.dirname(os.path.abspath(__file__))
K = 6

def sto_norm(n):            # ∫ (r^(n−1) e^(−r))² r² dr = (2n)! / 2^(2n+1)
    return 1 / math.sqrt(math.factorial(2 * n) / 2 ** (2 * n + 1))
def g_norm(a, l):           # ∫ (r^l e^(−a r²))² r² dr = (2l+1)!! √π / (2^(l+2) (2a)^(l+3/2))
    df = 1 if l == 0 else 3
    return 1 / math.sqrt(df * math.sqrt(math.pi) / (2 ** (l + 2) * (2 * a) ** (l + 1.5)))

def overlaps(n, l, alphas):
    # STO 지름 함수 r^(n−1) e^(−r) (p는 r^(n−2)·x 꼴이므로 지름 함수는 같다), 가우스 지름 함수 r^l e^(−a r²)
    ns = sto_norm(n)
    b = np.array([quad(lambda r: ns * r ** (n - 1) * math.exp(-r) * g_norm(a, l) * r ** l * math.exp(-a * r * r) * r * r, 0, np.inf, limit=200)[0] for a in alphas])
    S = np.array([[g_norm(a, l) * g_norm(c, l) * (1 if l == 0 else 3) * math.sqrt(math.pi) / (2 ** (l + 2) * (a + c) ** (l + 1.5)) for c in alphas] for a in alphas])
    return b, S

def fit(n, l):
    best = None
    for start in ([-3.5, -2.2, -1.0, 0.2, 1.4, 2.8], [-4.0, -2.5, -1.2, 0.0, 1.3, 2.7], [-3.0, -1.9, -0.8, 0.3, 1.5, 3.0]):
        def f(x):
            a = np.exp(x); b, S = overlaps(n, l, a)
            try: c = np.linalg.solve(S, b)
            except np.linalg.LinAlgError: return 1.0
            return 1 - math.sqrt(max(b @ c, 0))
        r = minimize(f, np.array(start) - 0.4 * (n - 1), method='Nelder-Mead', options={'xatol': 1e-10, 'fatol': 1e-14, 'maxiter': 40000, 'maxfev': 40000})
        r = minimize(f, r.x, method='BFGS', options={'gtol': 1e-12})
        if best is None or r.fun < best.fun: best = r
    a = np.exp(best.x); b, S = overlaps(n, l, a); c = np.linalg.solve(S, b); c /= math.sqrt(c @ S @ c)
    order = np.argsort(-a)
    return [float(x) for x in a[order]], [float(x) for x in c[order]], float(b @ c)

out = {}
for n in range(1, 6):
    for l in (0, 1):
        if l > n - 1: continue
        a, c, s = fit(n, l)
        assert s > 0.9999, (n, l, s)
        out[f'{n}{"sp"[l]}'] = {'a': [round(x, 10) for x in a], 'c': [round(x, 10) for x in c], 'overlap': round(s, 8)}
        print(n, 'sp'[l], s)
lines = [
    '/* semi/sto6g.js — ζ = 1인 Slater 오비탈을 정규화한 가우스 함수 6개로 근사한 표 (자동 생성: python tools/make-sto6g.py, 고치지 마세요)',
    '   key: 주양자수 + s|p. a: 지수(ζ = 1 기준, 원자의 ζ에서는 a·ζ²), c: 정규화한 원시 함수 기준 계수, overlap: 원래 STO와의 겹침 */',
    'export const STO6G = ' + json.dumps(out) + ';',
    '',
]
open(os.path.join(here, '..', 'src', 'semi', 'sto6g.js'), 'w', encoding='utf-8', newline='\n').write('\n'.join(lines))
