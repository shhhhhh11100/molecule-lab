# test/data/mmff/make_ref.py — mols.json의 분자마다 RDKit MMFF94 기준값을 ref.json으로 적는다
#   python test/data/mmff/make_ref.py        (RDKit 필요: pip install rdkit)
# 적는 값: MMFF 원자 형식, 부분 전하, 항별 에너지(kcal/mol, 주어진 좌표 그대로), 전체 기울기, 그리고
#          RDKit으로 최적화한 뒤의 에너지(최적화 검사용, 수렴 판정은 RDKit 기본값).
# 설정: MMFF94(s 아님), 유전 상수 1(거리 비례 아님), 조각끼리의 비결합 상호작용 무시(RDKit 기본값, 앱과 같음).
import json, os, sys
from rdkit import Chem, rdBase
from rdkit.Chem import AllChem
from rdkit.Chem import rdForceFieldHelpers as FH

here = os.path.dirname(os.path.abspath(__file__))
mols = json.load(open(os.path.join(here, 'mols.json'), encoding='utf-8'))
TERMS = [('bond', 'SetMMFFBondTerm'), ('angle', 'SetMMFFAngleTerm'), ('stbn', 'SetMMFFStretchBendTerm'), ('oop', 'SetMMFFOopTerm'),
         ('tor', 'SetMMFFTorsionTerm'), ('vdw', 'SetMMFFVdWTerm'), ('ele', 'SetMMFFEleTerm')]

def props(mol):
    mp = FH.MMFFGetMoleculeProperties(mol, mmffVariant='MMFF94')
    return mp

out = []
for rec in mols:
    mol = Chem.MolFromMolBlock(rec['mol'], removeHs=False)
    if mol is None:
        out.append({'s': rec['s'], 'error': 'rdkit-read'}); continue
    mp = props(mol)
    if mp is None:
        out.append({'s': rec['s'], 'error': 'no-mmff'}); continue
    n = mol.GetNumAtoms()
    r = {'s': rec['s'], 'types': [mp.GetMMFFAtomType(i) for i in range(n)], 'charges': [round(mp.GetMMFFPartialCharge(i), 6) for i in range(n)]}
    parts = {}
    for key, setter in TERMS:
        m2 = props(mol)
        for k2, s2 in TERMS: getattr(m2, s2)(k2 == key)
        ff = FH.MMFFGetMoleculeForceField(mol, m2, ignoreInterfragInteractions=True)
        parts[key] = round(ff.CalcEnergy(), 6)
    ff = FH.MMFFGetMoleculeForceField(mol, mp, ignoreInterfragInteractions=True)
    r['parts'] = parts
    r['total'] = round(ff.CalcEnergy(), 6)
    r['grad'] = [round(v, 6) for v in ff.CalcGrad()]
    m3 = Chem.Mol(mol)
    ff3 = FH.MMFFGetMoleculeForceField(m3, props(m3), ignoreInterfragInteractions=True)
    ff3.Minimize(maxIts=5000)
    r['eopt'] = round(ff3.CalcEnergy(), 5)
    out.append(r)

with open(os.path.join(here, 'ref.json'), 'w', encoding='utf-8') as f:
    f.write('[\n' + ',\n'.join(json.dumps(r, separators=(',', ':')) for r in out) + '\n]\n')
print('wrote ref.json', len(out), 'molecules; RDKit', rdBase.rdkitVersion, '; errors', sum(1 for r in out if 'error' in r))
