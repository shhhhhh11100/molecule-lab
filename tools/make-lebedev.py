# tools/make-lebedev.py — DFT 수치 적분의 Lebedev 각도 격자를 만든다 → src/ab/lebedev.js
#   python tools/make-lebedev.py        (PySCF 2.15.1 필요)
# PySCF가 기본 격자(level 3, NWChem 가지치기)에서 쓰는 점 수만: 50, 86, 266, 302, 350, 434.
# 점은 정팔면체 대칭으로 묶어 대표 점(|x| ≥ |y| ≥ |z| ≥ 0으로 정렬한 절댓값)과 무게만 적는다.
# 앱(src/ab/dft.js)이 부호와 순서를 바꿔 모든 점을 다시 펼친다(점 순서는 PySCF와 달라도 합은 같다).
# Lebedev 격자 값은 V.I. Lebedev, D.N. Laikov, Doklady Mathematics 59, 477 (1999)의 수학적 상수다.
import json, os
import numpy as np
import pyscf
from pyscf.dft.LebedevGrid import MakeAngularGrid

here = os.path.dirname(os.path.abspath(__file__))
out = os.path.join(here, '..', 'src', 'ab', 'lebedev.js')
SIZES = [50, 86, 266, 302, 350, 434]

tab = {}
for n in SIZES:
    g = MakeAngularGrid(n)
    assert g.shape == (n, 4)
    reps = {}
    for x, y, z, w in g:
        key = tuple(sorted((abs(x), abs(y), abs(z)), reverse=True))
        k2 = tuple(round(v, 12) for v in key)
        if k2 in reps:
            assert abs(reps[k2][3] - w) < 1e-15 * 10
            reps[k2][4] += 1
        else:
            reps[k2] = [key[0], key[1], key[2], w, 1]
    rows = sorted(reps.values(), key=lambda r: (-r[0], -r[1]))
    # 펼친 점 수가 n과 같은지
    def count(a, b, c):
        vals = {}
        import itertools
        for perm in itertools.permutations((a, b, c)):
            for s in itertools.product((1, -1), repeat=3):
                p = tuple(round(v * t, 12) for v, t in zip(perm, s))
                vals[p] = 1
        return len(vals)
    assert sum(count(r[0], r[1], r[2]) for r in rows) == n, n
    assert all(count(r[0], r[1], r[2]) == r[4] for r in rows)
    tab[n] = [[float(r[0]), float(r[1]), float(r[2]), float(r[3])] for r in rows]

with open(out, 'w', encoding='utf-8', newline='\n') as f:
    f.write('/* ab/lebedev.js — Lebedev 각도 격자 (자동 생성: python tools/make-lebedev.py, 고치지 마세요)\n')
    f.write('   값: PySCF %s의 LebedevGrid.MakeAngularGrid (Lebedev & Laikov, Doklady Mathematics 59, 477 (1999)).\n' % pyscf.__version__)
    f.write('   점 수 → 대표 점 [|x|, |y|, |z|, 무게] (정팔면체 대칭으로 펼친다. 무게의 합은 1, 4π를 곱해 쓴다) */\n')
    f.write('export const LEBEDEV = {\n')
    for n in SIZES:
        f.write('  %d: %s,\n' % (n, json.dumps(tab[n], separators=(',', ':'))))
    f.write('};\n')
print('wrote', out, {n: len(tab[n]) for n in SIZES})
