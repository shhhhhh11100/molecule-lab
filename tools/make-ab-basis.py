# tools/make-ab-basis.py — 비경험 계산(M5)의 기저 함수 표를 만든다 → src/ab/basis-data.js
#   python tools/make-ab-basis.py        (PySCF 2.15.1 필요: pip install pyscf==2.15.1)
# PySCF가 들고 있는 기저 파일(EMSL Basis Set Exchange에서 옮긴 것)의 지수와 묶음 계수를 그대로 옮긴다.
# 기준값(test/data/pyscf-ab/)도 같은 PySCF로 만들므로 숫자가 글자까지 같다.
# 껍질: [l, [지수…], [계수…]] — 계수는 정규화한 원시 함수 기준(PySCF·Molden과 같음). SP 껍질은 PySCF가 이미 s와 p로 나눠 둔다.
# 한 껍질에 계수 열이 여럿인 일반 묶음은 열마다 따로 껍질로 나눈다.
import json, os, sys
import pyscf
from pyscf.gto import basis

here = os.path.dirname(os.path.abspath(__file__))
out = os.path.join(here, '..', 'src', 'ab', 'basis-data.js')

BASES = [('STO-3G', 'sto-3g'), ('3-21G', '3-21g'), ('6-31G(d)', '6-31g*')]
ELEMENTS = ['H', 'He', 'Li', 'Be', 'B', 'C', 'N', 'O', 'F', 'Ne', 'Na', 'Mg', 'Al', 'Si', 'P', 'S', 'Cl', 'Ar', 'Br', 'I']

data = {}
for name, key in BASES:
    tab = {}
    for el in ELEMENTS:
        try:
            raw = basis.load(key, el)
        except Exception:
            continue                      # 이 기저에 없는 원소(6-31G(d)의 I)
        shells = []
        for sh in raw:
            l = sh[0]
            rows = sh[1:]
            if not isinstance(rows[0][0], (int, float)):
                raise SystemExit('unexpected basis format for %s %s' % (key, el))
            ncol = len(rows[0]) - 1
            for c in range(ncol):
                exps = [r[0] for r in rows if r[1 + c] != 0]
                coefs = [r[1 + c] for r in rows if r[1 + c] != 0]
                shells.append([l, exps, coefs])
        tab[el] = shells
    data[name] = tab

if pyscf.__version__ != '2.15.1':
    print('warning: PySCF', pyscf.__version__, '(made with 2.15.1)', file=sys.stderr)

os.makedirs(os.path.dirname(out), exist_ok=True)
with open(out, 'w', encoding='utf-8', newline='\n') as f:
    f.write('/* ab/basis-data.js — 비경험 계산 기저 함수 (자동 생성: python tools/make-ab-basis.py, 고치지 마세요)\n')
    f.write('   출처: PySCF %s (Apache-2.0)의 pyscf/gto/basis/ 기저 파일. 그 파일은 EMSL Basis Set Exchange에서 옮긴 것이다.\n' % pyscf.__version__)
    f.write('     STO-3G: Hehre, Stewart, Pople, J. Chem. Phys. 51, 2657 (1969); Hehre, Ditchfield, Stewart, Pople, J. Chem. Phys. 52, 2769 (1970);\n')
    f.write('             Pietro, Levy, Hehre, Stewart, J. Am. Chem. Soc. 102, 2225 (1980) 등\n')
    f.write('     3-21G:  Binkley, Pople, Hehre, J. Am. Chem. Soc. 102, 939 (1980); Gordon, Binkley, Pople, Pietro, Hehre, J. Am. Chem. Soc. 104, 2797 (1982) 등\n')
    f.write('     6-31G(d): Hehre, Ditchfield, Pople, J. Chem. Phys. 56, 2257 (1972); Hariharan, Pople, Theor. Chim. Acta 28, 213 (1973);\n')
    f.write('             Francl et al., J. Chem. Phys. 77, 3654 (1982); Rassolov et al., J. Comput. Chem. 22, 976 (2001) 등\n')
    f.write('   기저 이름 → 원소 → 껍질 [l, 지수[], 계수[]] (계수는 정규화한 원시 함수 기준) */\n')
    f.write('export const AB_BASIS = {\n')
    for name, _ in BASES:
        f.write('  %s: {\n' % json.dumps(name))
        for el, shells in data[name].items():
            f.write('    %s: %s,\n' % (el, json.dumps(shells, separators=(',', ':'))))
        f.write('  },\n')
    f.write('};\n')
print('wrote', out, {k: len(v) for k, v in data.items()})
