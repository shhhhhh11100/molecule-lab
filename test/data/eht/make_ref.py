# test/data/eht/make_ref.py — 확장 휘켈(EHT) 기준값: RDKit rdEHTTools(YAeHMOP)로 계산해 ref.json에 적는다
#   python test/data/eht/make_ref.py        (RDKit 필요: pip install rdkit — 2026.09.3, 안에 YAeHMOP 2025.03.2)
# 분자: ../mmff/mols.json (앱 엔진이 만든 구조, MOL 블록) 중 원자 26개 이하. 설정은 YAeHMOP 기본값(가중 Hij, K = 1.75).
# 적는 값: 분자 번호 i(mols.json 순서), 오비탈 에너지(eV) 전부, Mulliken 원자 전하, 전체 에너지, 작은 분자 몇 개는 겹침 행렬(위 삼각).
# YAeHMOP은 '!!! Warning !!! Distance ... is suspicious' 를 화면에 찍는다(흔든 구조라서). 값에는 영향이 없다.
import json, os
from rdkit import Chem, rdBase
rdBase.DisableLog('rdApp.*')
from rdkit.Chem import rdEHTTools

here = os.path.dirname(os.path.abspath(__file__))
mols = json.load(open(os.path.join(here, '..', 'mmff', 'mols.json'), encoding='utf-8'))
WITH_S = {'C=O', 'CBr', 'ICI', 'CS(=O)(=O)C', 'OP(=O)(O)O', 'c1ccccc1'}
out = {'rdkit': rdBase.rdkitVersion, 'mols': []}
for idx, rec in enumerate(mols):
    mol = Chem.MolFromMolBlock(rec['mol'], removeHs=False)
    if mol is None or mol.GetNumAtoms() > 26:
        continue
    ok, res = rdEHTTools.RunMol(mol, keepOverlapAndHamiltonianMatrices=True)
    if not ok:
        out['mols'].append({'i': idx, 's': rec['s'], 'error': 'eht'}); continue
    r = {'i': idx, 's': rec['s'], 'n': mol.GetNumAtoms(), 'nel': res.numElectrons,
         'e': [round(float(x), 7) for x in res.GetOrbitalEnergies()],
         'q': [round(float(x), 7) for x in res.GetAtomicCharges()],
         'E': round(float(res.totalEnergy), 6)}
    if rec['s'] in WITH_S:
        S = res.GetOverlapMatrix()
        n = res.numOrbitals
        r['S'] = [round(float(S[i][j]), 9) for i in range(n) for j in range(i, n)]   # 위 삼각(RDKit은 위 삼각만 채운다)
    out['mols'].append(r)
json.dump(out, open(os.path.join(here, 'ref.json'), 'w', encoding='utf-8'), separators=(',', ':'))
print(len(out['mols']), 'molecules')
