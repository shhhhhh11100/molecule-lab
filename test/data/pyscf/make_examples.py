"""make_examples.py — PySCF로 분자 실험실(M1) 검사용 예제 파일과 기준값을 만든다.

    python make_examples.py              이 폴더에 작은 예제(.molden, .cube)와 기준값(*.json)을 쓴다
    python make_examples.py --demo DIR   앱에서 눈으로 볼 큰 격자 cube를 DIR에 쓴다 (저장소에는 넣지 않는다)

필요한 것: PySCF 2.15.1 (pip install pyscf==2.15.1), numpy, scipy. 만든 파일은 저장소와 같은 MIT 라이선스.
모든 계산은 대칭을 끄고(symmetry=False) 적어 둔 좌표 그대로 한다(PySCF가 분자를 돌리지 않게).
Windows에서 Hessian이 큰 메모리를 한꺼번에 잡다 멈추는 일이 있어 OpenMP 스레드를 1개로 둔다(결과는 같다).

만드는 것
  h2co_cart.molden      폼알데하이드 RHF/6-31G*, Cartesian d (6D). 모든 MO
  h2co_homo.cube        같은 계산의 HOMO (16×16×16)
  h2co_density.cube     전자 밀도 (16×16×16)
  h2co_esp.cube         정전기 퍼텐셜 (16×16×16)
  h2co_ref.json         에너지, MO 에너지, Mulliken 전하, 쌍극자
  basis_cart.molden     물 분자 + 일부러 만든 기저(O: s,p 축약 + d,f,g / H: s 축약 + p,d), Cartesian (6D 10F 15G)
  basis_sph.molden      같은 기저, 구면 조화 (5D 7F 9G)
  basis_ref.json        두 파일의 기저 함수 값(무작위 점 20개)과 겹침 행렬 S (Molden 순서·정규화)
  oh_uhf.molden         OH 라디칼 UHF/6-31G* (구면), 알파·베타 MO
  oh_uhf_ref.json       에너지, 알파·베타 전자 수
  nh3_planar_freq.molden  평면 NH3 (D3h, 전이 상태) RHF/6-31G* 진동수: 허수 진동 1개.
                        Molden [FREQ] [FR-COORD] [FR-NORM-COORD] [INT] 형식은 이 스크립트가 직접 쓴다.
                        IR 세기는 쌍극자를 유한 차분으로 미분해 구한다 (km/mol = 974.8801 × (dμ/dq)², dμ/dq는 e/√amu).
  nh3_planar_ref.json   진동수(cm⁻¹, 허수는 음수)와 IR 세기
"""
import json
import os
import sys

os.environ.setdefault('OMP_NUM_THREADS', '1')   # numpy·PySCF를 불러오기 전에

import numpy as np
import scipy.linalg
import pyscf
from pyscf import gto, scf, lib
from pyscf.data import nist
from pyscf.hessian import thermo
from pyscf.tools import cubegen, molden

HERE = os.path.dirname(os.path.abspath(__file__))
VERSION = pyscf.__version__
BOHR = lib.param.BOHR  # 1 bohr = 0.529177... Å


def r(x, n=10):
    """JSON에 넣을 실수: 유효 숫자 n자리"""
    return float('%.*g' % (n, x))


def dump(path, obj):
    with open(path, 'w', encoding='utf-8', newline='\n') as f:
        json.dump(obj, f, ensure_ascii=False, indent=1)
        f.write('\n')


def mep_cube(mol, outfile, dm, n):
    """cubegen.mep와 같은 계산. PySCF 2.15.1의 cubegen.mep는 Cartesian 기저에서 멈추므로(점전하 fakemol이 구면이라)
    fakemol도 Cartesian으로 맞춰 같은 식(핵 퍼텐셜 − 전자 퍼텐셜)으로 구한다."""
    from pyscf import df
    cc = cubegen.Cube(mol, n, n, n)
    coords = cc.get_coords()
    vnuc = 0
    for i in range(mol.natm):
        rp = mol.atom_coord(i) - coords
        vnuc = vnuc + mol.atom_charge(i) / np.einsum('xi,xi->x', rp, rp) ** .5
    vele = np.empty_like(vnuc)
    for p0, p1 in lib.prange(0, vele.size, 600):
        fake = gto.fakemol_for_charges(coords[p0:p1])
        fake.cart = mol.cart
        ints = df.incore.aux_e2(mol, fake)
        vele[p0:p1] = np.einsum('ijp,ij->p', ints, dm)
    cc.write((vnuc - vele).reshape(cc.nx, cc.ny, cc.nz), outfile, 'Molecular electrostatic potential in real space')


def write_molden(path, mol, coeffs, title=None):
    """coeffs: [(spin, C, energies, occupations)]. PySCF의 Molden 쓰기를 그대로 쓴다(MO는 고른 것만)."""
    with open(path, 'w', newline='\n') as f:
        molden.header(mol, f)
        for spin, c, e, o in coeffs:
            molden.orbital_coeff(mol, f, c, spin=spin, ene=e, occ=o)


# ---------------------------------------------------------------- 폼알데하이드
H2CO = '''
C   0.000000   0.000000   0.000000
O   0.000000   0.000000   1.205000
H   0.000000   0.942900  -0.587700
H   0.000000  -0.942900  -0.587700
'''


def h2co(out, n=16, demo=False):
    mol = gto.M(atom=H2CO, basis='6-31g*', cart=True, symmetry=False, verbose=0)
    mf = scf.RHF(mol)
    mf.conv_tol = 1e-11
    mf.kernel()
    assert mf.converged
    homo = int(np.where(mf.mo_occ > 0)[0][-1])
    dm = mf.make_rdm1()
    tag = '' if not demo else '_demo'
    if not demo:
        write_molden(os.path.join(out, 'h2co_cart.molden'), mol, [('Alpha', mf.mo_coeff, mf.mo_energy, mf.mo_occ)])
    cubegen.orbital(mol, os.path.join(out, f'h2co_homo{tag}.cube'), mf.mo_coeff[:, homo], nx=n, ny=n, nz=n)
    cubegen.density(mol, os.path.join(out, f'h2co_density{tag}.cube'), dm, nx=n, ny=n, nz=n)
    mep_cube(mol, os.path.join(out, f'h2co_esp{tag}.cube'), dm, n)
    if demo:
        cubegen.orbital(mol, os.path.join(out, 'h2co_lumo_demo.cube'), mf.mo_coeff[:, homo + 1], nx=n, ny=n, nz=n)
        write_molden(os.path.join(out, 'h2co_cart.molden'), mol, [('Alpha', mf.mo_coeff, mf.mo_energy, mf.mo_occ)])
        return
    pop, chg = mf.mulliken_pop(verbose=0)
    dip_au = mf.dip_moment(unit='AU', verbose=0)
    dip_d = mf.dip_moment(unit='Debye', verbose=0)
    dump(os.path.join(out, 'h2co_ref.json'), {
        'program': f'PySCF {VERSION}', 'method': 'RHF', 'basis': '6-31G*', 'cartesian': True,
        'e_tot': r(mf.e_tot, 14), 'nelec': int(mol.nelectron), 'homo': homo + 1, 'nao': int(mol.nao),
        'mo_energy': [r(x) for x in mf.mo_energy], 'mo_occ': [r(x) for x in mf.mo_occ],
        'mulliken': [r(x) for x in chg], 'dipole_au': [r(x) for x in dip_au], 'dipole_debye': [r(x) for x in dip_d],
        'cubes': {'grid': [n, n, n], 'margin_bohr': 3.0},
    })


# ---------------------------------------------------------------- 기저 함수 약속 검사용
WATER = '''
O   0.000000   0.000000   0.117300
H   0.000000   0.757200  -0.469200
H   0.000000  -0.757200  -0.469200
'''
TEST_BASIS = {
    'O': [[0, (5.2, 0.35), (1.1, 0.72)], [1, (3.0, 0.45), (0.8, 0.66)],
          [2, (0.82, 1.0)], [3, (0.71, 1.0)], [4, (0.63, 1.0)]],
    'H': [[0, (3.1, 0.31), (0.52, 0.79)], [1, (0.75, 1.0)], [2, (1.05, 1.0)]],
}


def basis_case(out, cart, pts):
    mol = gto.M(atom=WATER, basis=TEST_BASIS, cart=cart, symmetry=False, verbose=0)
    s = mol.intor('int1e_ovlp')
    nao = mol.nao
    idx = molden.order_ao_index(mol)
    norm = np.sqrt(np.diag(s)) if cart else np.ones(nao)          # Molden은 Cartesian 함수를 하나씩 정규화한다
    ao = mol.eval_gto('GTOval_cart' if cart else 'GTOval_sph', pts)   # (점, AO) PySCF 순서
    ao_m = (ao / norm)[:, idx]
    s_m = (s / np.outer(norm, norm))[np.ix_(idx, idx)]
    # MO 대신: 무작위 대칭 행렬 H의 S-직교 고유벡터 6개 (Cᵀ S C = I). PySCF 정규화로 만든 뒤 쓰기 함수가 바꾼다
    rng = np.random.default_rng(7 if cart else 8)
    h = rng.standard_normal((nao, nao))
    h = h + h.T
    e, c = scipy.linalg.eigh(h, s)
    c = c[:, :6]
    e = e[:6]
    occ = np.array([2, 2, 2, 2, 2, 0], float)
    name = 'basis_cart.molden' if cart else 'basis_sph.molden'
    write_molden(os.path.join(out, name), mol, [('Alpha', c, e, occ)])
    tri = [r(s_m[i, j]) for i in range(nao) for j in range(i, nao)]
    return {'file': name, 'nao': int(nao), 'ao': [[r(v) for v in row] for row in ao_m], 'S_upper': tri}


def basis(out):
    rng = np.random.default_rng(2026)
    pts = rng.uniform(-2.6, 2.6, size=(20, 3))   # bohr, 분자 둘레
    dump(os.path.join(out, 'basis_ref.json'), {
        'program': f'PySCF {VERSION}', 'note': 'ao: Molden 순서·정규화의 기저 함수 값 (점 × 함수). S_upper: 겹침 행렬 위 삼각형 (행 우선)',
        'points_bohr': [[r(v) for v in p] for p in pts],
        'cart': basis_case(out, True, pts), 'sph': basis_case(out, False, pts),
    })


# ---------------------------------------------------------------- OH 라디칼 (UHF)
def oh(out):
    mol = gto.M(atom='O 0 0 0; H 0 0 0.971', basis='6-31g*', spin=1, cart=False, symmetry=False, verbose=0)
    mf = scf.UHF(mol)
    mf.conv_tol = 1e-11
    mf.kernel()
    assert mf.converged
    write_molden(os.path.join(out, 'oh_uhf.molden'), mol, [
        ('Alpha', mf.mo_coeff[0], mf.mo_energy[0], mf.mo_occ[0]),
        ('Beta', mf.mo_coeff[1], mf.mo_energy[1], mf.mo_occ[1])])
    dump(os.path.join(out, 'oh_uhf_ref.json'), {
        'program': f'PySCF {VERSION}', 'method': 'UHF', 'basis': '6-31G*', 'cartesian': False,
        'e_tot': r(mf.e_tot, 14), 'nalpha': int(mol.nelec[0]), 'nbeta': int(mol.nelec[1]), 'nao': int(mol.nao),
        'mo_energy_alpha': [r(x) for x in mf.mo_energy[0]], 'mo_energy_beta': [r(x) for x in mf.mo_energy[1]],
    })


# ---------------------------------------------------------------- 평면 NH3 진동 (허수 진동수)
NH3_PLANAR = '''
N   0.000000   0.000000   0.000000
H   1.000000   0.000000   0.000000
H  -0.500000   0.866025   0.000000
H  -0.500000  -0.866025   0.000000
'''


def nh3(out):
    mol = gto.M(atom=NH3_PLANAR, basis='6-31g*', cart=False, symmetry=False, verbose=0, max_memory=400)
    mf = scf.RHF(mol)
    mf.conv_tol = 1e-11
    mf.kernel()
    hess = mf.Hessian().kernel()
    res = thermo.harmonic_analysis(mol, hess, imaginary_freq=False)
    freq = np.asarray(res['freq_wavenumber']).real              # 허수는 음수로
    modes = np.asarray(res['norm_mode'])                         # (모드, 원자, 3) 질량 가중을 푼 데카르트 변위
    mass = mol.atom_mass_list(isotope_avg=True)
    # 쌍극자 미분: 원자마다 ±h bohr 옮겨 SCF → dμ/dx (au)
    h = 1e-3
    coords = mol.atom_coords()
    dmu = np.zeros((mol.natm, 3, 3))
    for a in range(mol.natm):
        for x in range(3):
            mu = []
            for sgn in (1, -1):
                c = coords.copy()
                c[a, x] += sgn * h
                m2 = mol.set_geom_(c, unit='Bohr', inplace=False)
                f2 = scf.RHF(m2)
                f2.conv_tol = 1e-11
                f2.kernel(dm0=mf.make_rdm1())
                mu.append(f2.dip_moment(unit='AU', verbose=0))
            dmu[a, x] = (mu[0] - mu[1]) / (2 * h)
    # 정규 좌표 q(질량 가중, 정규화)에 대한 미분: norm_mode = c/√m 이므로 dμ/dq = Σ dμ/dx · norm_mode / |√m · norm_mode|
    inten = []
    for k in range(len(freq)):
        L = modes[k]                                             # (원자, 3)
        cvec = L * np.sqrt(mass)[:, None]
        scale = np.linalg.norm(cvec)
        dq = np.einsum('ax,axm->m', L / scale, dmu)
        inten.append(974.8801 * float(dq @ dq))
    lines = ['[Molden Format]', '[Title]', f'NH3 planar (D3h saddle point) RHF/6-31G* frequencies, PySCF {VERSION}',
             '[Atoms] Angs']
    for a in range(mol.natm):
        p = coords[a] * BOHR
        lines.append(f'{mol.atom_pure_symbol(a):2s} {a + 1:3d} {int(mol.atom_charge(a)):3d} {p[0]:14.8f} {p[1]:14.8f} {p[2]:14.8f}')
    lines.append('[FREQ]')
    lines += [f'{v:12.4f}' for v in freq]
    lines.append('[FR-COORD]')
    for a in range(mol.natm):
        p = coords[a]
        lines.append(f'{mol.atom_pure_symbol(a):2s} {p[0]:14.8f} {p[1]:14.8f} {p[2]:14.8f}')
    lines.append('[FR-NORM-COORD]')
    for k in range(len(freq)):
        lines.append(f'vibration {k + 1:5d}')
        L = modes[k] / np.abs(modes[k]).max()
        lines += [f'{v[0]:12.6f} {v[1]:12.6f} {v[2]:12.6f}' for v in L]
    lines.append('[INT]')
    lines += [f'{v:12.4f}' for v in inten]
    with open(os.path.join(out, 'nh3_planar_freq.molden'), 'w', newline='\n') as f:
        f.write('\n'.join(lines) + '\n')
    dump(os.path.join(out, 'nh3_planar_ref.json'), {
        'program': f'PySCF {VERSION}', 'method': 'RHF', 'basis': '6-31G*', 'e_tot': r(mf.e_tot, 14),
        'freq_cm': [r(v, 8) for v in freq], 'ir_km_mol': [r(v, 6) for v in inten],
    })


if __name__ == '__main__':
    if len(sys.argv) > 2 and sys.argv[1] == '--demo':
        d = sys.argv[2]
        os.makedirs(d, exist_ok=True)
        h2co(d, n=64, demo=True)
        print('demo cubes →', d)
    else:
        h2co(HERE)
        basis(HERE)
        oh(HERE)
        nh3(HERE)
        print('PySCF', VERSION, '→', HERE)
