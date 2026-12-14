# test/data/mopac/make_ref.py — AM1·PM3 기준값: MOPAC으로 계산해 ref.json에 적는다
#   python test/data/mopac/make_ref.py        (MOPAC 필요: pip install mopactools — 0.1.4, 안에 MOPAC v23.2.5 공유 라이브러리)
# 분자: ../mmff/mols.json (앱 엔진이 만든 구조, MOL 블록) 전부 + 아래 OPEN의 열린 껍질 분자(UHF).
# 키워드: <방법> 1SCF PRECISE GEO-OK GRADIENTS NOMM LARGE SCFCRT=1.D-10 AUX(PRECISION=9) CHARGE=n [UHF DOUBLET|TRIPLET]
#   1SCF: 주어진 좌표 그대로 한 번 계산(최적화 안 함; 좌표 플래그는 1이어야 GRADIENTS가 나온다), NOMM: 아마이드(CONH) 분자 역학 보정을 끈다(앱에 없는 보정).
#   LARGE: .aux에 오비탈 에너지를 모두 적는다(없으면 HOMO 아래 10개 ~ LUMO 위 10개만). SCFCRT: SCF를 PRECISE보다 더 조여
#   전하·기울기가 수렴 오차에 묻히지 않게 한다(생성열은 변분 값이라 덜 민감).
#   열린 껍질은 MOPAC 기본값(반전자 RHF)이 아니라 UHF로 계산한다(앱과 같게).
# 적는 값(.aux에서): 생성열(kcal/mol), 원자 전하, 쌍극자 벡터(D), 기울기(kcal/mol/Å), 오비탈 에너지(eV)
#   (원자 20개 이하는 전부, 넘으면 HOMO 아래 8개 ~ LUMO 위 4개와 그 시작 번호).
import json, os, re, subprocess, sys, tempfile

# MOPAC v23.2.5 공유 라이브러리의 run_mopac_from_input은 넘긴 경로가 아니라 프로그램의 명령줄 인수 1번을 입력 파일로 읽는다.
# 그래서 계산마다 이 스크립트를 'python make_ref.py 파일.mop'으로 다시 띄워 인수 1번이 입력 파일이 되게 한다.
if len(sys.argv) > 1 and sys.argv[1].endswith('.mop'):
    from mopactools import api
    sys.exit(1 if api.from_file(sys.argv[1]) else 0)
from mopactools import api

here = os.path.dirname(os.path.abspath(__file__))
mols = json.load(open(os.path.join(here, '..', 'mmff', 'mols.json'), encoding='utf-8'))

def from_molblock(text):
    L = text.split('\n')
    n = int(L[3][:3])
    atoms = []
    for i in range(n):
        t = L[4 + i]
        atoms.append((t[31:34].strip(), float(t[0:10]), float(t[10:20]), float(t[20:30])))
    charge = 0
    for l in L:
        if l.startswith('M  CHG'):
            v = l.split()[3:]
            charge += sum(int(v[k + 1]) for k in range(0, len(v), 2))
    return atoms, charge

# 열린 껍질(UHF) 검사용: 메틸 라디칼, 알릴 라디칼, 삼중항 산소, NO₂, 하이드록실, 삼중항 메틸렌
OPEN = [
    ('[CH3]', 2, [('C', 0, 0, 0), ('H', 1.08, 0, 0), ('H', -0.54, 0.935, 0), ('H', -0.54, -0.935, 0.02)]),
    ('C=C[CH2]', 2, [('C', 0, 0, 0), ('C', 1.39, 0, 0), ('C', 2.08, 1.2, 0), ('H', -0.54, -0.94, 0), ('H', -0.55, 0.93, 0.01), ('H', 1.93, -0.95, 0), ('H', 1.54, 2.14, 0), ('H', 3.16, 1.22, -0.02)]),
    ('O=O', 3, [('O', 0, 0, 0), ('O', 1.21, 0, 0)]),
    ('O=[N]=O', 2, [('N', 0, 0, 0), ('O', 1.19, 0, 0), ('O', -0.5, 1.08, 0)]),
    ('[OH]', 2, [('O', 0, 0, 0), ('H', 0.97, 0, 0)]),
    ('[CH2]', 3, [('C', 0, 0, 0), ('H', 1.08, 0, 0), ('H', -0.4, 1.0, 0)]),
]

def parse_aux(path):
    text = open(path, encoding='utf-8', errors='replace').read()
    def block(key):
        m = re.search(r'^\s*' + re.escape(key) + r'(?:\[\d+\])?=(.*?)(?=^\s*[A-Z_.:]+(?:\[\d+\])?=|\Z)', text, re.M | re.S)
        if not m: return None
        return [float(x.replace('D', 'E')) for x in m.group(1).split() if re.match(r'^[-+]?\d', x)]
    hof = block('HEAT_OF_FORMATION:KCAL/MOL')
    return {
        'hof': hof[0] if hof else None,
        'q': block('ATOM_CHARGES'),
        'dip': block('DIP_VEC:DEBYE'),
        'g': block('GRADIENTS:KCAL/MOL/ANGSTROM'),
        'e': block('EIGENVALUES'),
        'eA': block('ALPHA_EIGENVALUES'),
        'eB': block('BETA_EIGENVALUES'),
    }

def run(name, atoms, charge, method, mult, work):
    kw = f'{method} 1SCF PRECISE GEO-OK GRADIENTS NOMM LARGE SCFCRT=1.D-10 AUX(PRECISION=9) CHARGE={charge}'
    if mult > 1: kw += ' UHF ' + {2: 'DOUBLET', 3: 'TRIPLET'}[mult]
    p = os.path.join(work, 'job.mop')
    with open(p, 'w') as f:
        f.write(kw + '\n' + name + '\n\n')
        for el, x, y, z in atoms: f.write(f'{el:2s} {x:12.6f} 1 {y:12.6f} 1 {z:12.6f} 1\n')
        f.write('\n')
    for ext in ('.aux', '.out', '.arc'):
        q = os.path.join(work, 'job' + ext)
        if os.path.exists(q): os.remove(q)
    err = subprocess.run([sys.executable, os.path.abspath(__file__), p], capture_output=True).returncode
    aux = os.path.join(work, 'job.aux')
    if err or not os.path.exists(aux): return {'error': 'mopac'}
    r = parse_aux(aux)
    if r['hof'] is None: return {'error': 'no-hof'}
    return r

def r6(v, d=6): return None if v is None else [round(x, d) for x in v]

out = {'mopac': api.VERSION, 'keywords': '1SCF PRECISE GEO-OK GRADIENTS NOMM LARGE SCFCRT=1.D-10', 'mols': []}
work = tempfile.mkdtemp(prefix='mopac_ref_')
jobs = [(i, rec['s'], *from_molblock(rec['mol']), 1) for i, rec in enumerate(mols)]
jobs += [(-1 - k, s, atoms, 0, mult) for k, (s, mult, atoms) in enumerate(OPEN)]
for idx, s, atoms, charge, mult in jobs:
    rec = {'i': idx, 's': s, 'charge': charge, 'mult': mult}
    if idx < 0: rec['atoms'] = [list(a) for a in atoms]
    n = len(atoms)
    for method in ('AM1', 'PM3'):
        r = run(s, atoms, charge, method, mult, work)
        if 'error' in r:
            rec[method] = r; print('error', method, s); continue
        d = {'hof': round(r['hof'], 6), 'q': r6(r['q']), 'dip': r6(r['dip']), 'g': r6(r['g'], 4)}
        if mult == 1:
            e = r['e']; nocc = (sum({'H': 1, 'C': 4, 'N': 5, 'O': 6, 'F': 7, 'P': 5, 'S': 6, 'Cl': 7, 'Br': 7, 'I': 7}[a[0]] for a in atoms) - charge) // 2
            if n <= 20: d['e'] = r6(e, 5); d['e0'] = 0
            else: lo = max(0, nocc - 8); d['e'] = r6(e[lo:nocc + 4], 5); d['e0'] = lo
        else:
            d['eA'] = r6(r['eA'], 5); d['eB'] = r6(r['eB'], 5)
        rec[method] = d
    out['mols'].append(rec)
json.dump(out, open(os.path.join(here, 'ref.json'), 'w', encoding='utf-8'), separators=(',', ':'))
print(len(out['mols']), 'molecules, MOPAC', api.VERSION)
