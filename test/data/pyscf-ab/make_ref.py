"""make_ref.py — 비경험 계산(M5) 기준값: mols.json의 분자를 PySCF로 계산해 ref.json에 적는다.

    node test/data/pyscf-ab/export.js       (분자 목록 mols.json)
    python test/data/pyscf-ab/make_ref.py   (PySCF 2.15.1)

설정 (앱 src/ab/과 같게 맞춘 것)
  · 좌표: mols.json의 Å 값을 앱의 상수 0.529177210903으로 bohr로 바꿔 unit='B'로 넣는다(PySCF의 BOHR 값이 끼어들지 않게).
  · 기저: STO-3G, 3-21G, 6-31G(d) = PySCF 'sto-3g', '3-21g', '6-31g*'. 모두 Cartesian(cart=True, 6-31G(d)는 6D).
  · symmetry=False. SCF conv_tol 1e-12, conv_tol_grad 1e-8. 다중도가 1이 아니면 UHF/UKS.
  · B3LYP: PySCF 'b3lyp'(libxc 402, VWN_RPA). 격자 기본값(level 3), small_rho_cutoff = 0.
  · 기울기: PySCF 기본값(DFT 격자 무게 미분 없음).
  · 진동수: 해석적 헤세 + harmonic_analysis(병진·회전 투영). 열화학: thermo(298.15 K, 101325 Pa).
    질량은 PySCF 평균 원자량(isotope_avg=True), 회전 대칭수는 PySCF가 점군에서 정한 값을 같이 적는다.
  · IR 세기: 쌍극자를 직교 좌표로 중심 차분(0.001 bohr)해 정상 모드로 옮긴다(km/mol = 974.8801 × |dμ/dQ|², e·bohr/√amu → (e/√amu)).
만든 ref.json은 이 저장소와 같은 MIT 라이선스(PySCF는 값을 만드는 데만 썼다).
"""
import json, os, sys, time
os.environ.setdefault('OMP_NUM_THREADS', '1')
import numpy as np
import pyscf
from pyscf import gto, scf, dft
from pyscf.hessian import thermo

HERE = os.path.dirname(os.path.abspath(__file__))
BOHR = 0.529177210903
BASES = [('STO-3G', 'sto-3g'), ('3-21G', '3-21g'), ('6-31G(d)', '6-31g*')]
FREQ = [  # (분자 SMILES, 기저, 방법)
    ('O', 'STO-3G', 'HF'), ('O', '6-31G(d)', 'HF'), ('O', '6-31G(d)', 'B3LYP'), ('N', '3-21G', 'HF'), ('C=O', '6-31G(d)', 'HF'),
    ('O=C=O', 'STO-3G', 'HF'), ('C', '3-21G', 'B3LYP'), ('[OH]', '6-31G(d)', 'HF'), ('CF', 'STO-3G', 'B3LYP'),
]

mols = json.load(open(os.path.join(HERE, 'mols.json'), encoding='utf-8'))

def build(m, basis):
    return gto.M(atom=[(a[0], [x / BOHR for x in a[1:]]) for a in m['atoms']], unit='B', basis=basis, cart=True,
                 symmetry=False, charge=m['charge'], spin=m['mult'] - 1, verbose=0)

def run(mol, method):
    uhf = mol.spin != 0
    if method == 'HF':
        mf = scf.UHF(mol) if uhf else scf.RHF(mol)
    else:
        mf = dft.UKS(mol) if uhf else dft.RKS(mol)
        mf.xc = 'b3lyp'
        mf.small_rho_cutoff = 0
    mf.conv_tol = 1e-12
    mf.conv_tol_grad = 1e-8
    mf.max_cycle = 200
    mf.kernel()
    if not mf.converged:
        mf = mf.newton(); mf.kernel()
    return mf

out = {'pyscf': pyscf.__version__, 'bohr': BOHR, 'calc': []}
t0 = time.time()
for k, m in enumerate(mols):
    for bname, bkey in BASES:
        try:
            mol = build(m, bkey)
        except Exception:
            continue                                  # 기저가 없는 원소(6-31G(d)의 I)
        for method in ('HF', 'B3LYP'):
            mf = run(mol, method)
            uhf = mol.spin != 0
            moe = mf.mo_energy
            rec = {'k': k, 's': m['s'], 'basis': bname, 'method': method, 'nbf': mol.nao, 'e': float(mf.e_tot), 'conv': bool(mf.converged)}
            if uhf:
                rec['moA'] = moe[0].tolist(); rec['moB'] = moe[1].tolist(); rec['s2'] = float(mf.spin_square()[0])
            else:
                rec['moA'] = moe.tolist()
            pop = mf.mulliken_pop(verbose=0)
            rec['mulliken'] = np.asarray(pop[1]).tolist()
            rec['dipole'] = (np.asarray(mf.dip_moment(unit='AU', verbose=0))).tolist()
            rec['grad'] = np.asarray(mf.nuc_grad_method().kernel()).ravel().tolist()
            out['calc'].append(rec)
    print(k, m['s'], '%.0fs' % (time.time() - t0), flush=True)

# 진동수·열화학
out['freq'] = []
for s, bname, method in FREQ:
    k = next(i for i, m in enumerate(mols) if m['s'] == s)
    m = mols[k]
    mol = build(m, dict(BASES)[bname])
    mf = run(mol, method)
    h = mf.Hessian().kernel()
    ha = thermo.harmonic_analysis(mol, h)
    th = thermo.thermo(mf, ha['freq_au'], 298.15, 101325)
    # IR: 직교 좌표 쌍극자 미분(중심 차분) → 정상 모드
    coords = mol.atom_coords().copy(); d = 1e-3; N = mol.natm
    dmu = np.zeros((3 * N, 3))
    for i in range(3 * N):
        mus = []
        for sgn in (1, -1):
            c = coords.copy(); c[i // 3, i % 3] += sgn * d
            mm = mol.copy(); mm.set_geom_(c, unit='B')
            f2 = run(mm, method)
            mus.append(np.asarray(f2.dip_moment(unit='AU', verbose=0)))
        dmu[i] = (mus[0] - mus[1]) / (2 * d)
    modes = np.asarray(ha['norm_mode']).reshape(len(ha['freq_wavenumber']), 3 * N)   # 질량 가중을 푼 모드 (bohr/√amu 단위 변위)
    dq = modes @ dmu                                                                    # e·bohr / (bohr √amu) = e/√amu
    ir = (974.8801 * (dq ** 2).sum(1)).tolist()
    fw = ha['freq_wavenumber']
    freq = [float(x.real) if abs(x.imag) < 1e-9 else -float(abs(x.imag)) for x in np.asarray(fw, dtype=complex)]
    keys = ['ZPE', 'E_tot', 'H_tot', 'G_tot', 'S_tot', 'Cv_tot', 'E0']
    out['freq'].append({'k': k, 's': s, 'basis': bname, 'method': method, 'freq': freq, 'ir': ir,
                        'thermo': {kk: float(th[kk][0]) for kk in keys}, 'sym_number': float(th['sym_number'][0]),
                        'masses': mol.atom_mass_list(isotope_avg=True).tolist()})
    print('freq', s, bname, method, '%.0fs' % (time.time() - t0), flush=True)

with open(os.path.join(HERE, 'ref.json'), 'w', encoding='utf-8', newline='\n') as f:
    json.dump(out, f, separators=(',', ':'))
print('wrote ref.json', len(out['calc']), 'calcs', len(out['freq']), 'freq')
