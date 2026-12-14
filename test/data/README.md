# 검사용 계산 결과 예제 (M1)

`test/qc-*.test.js`가 파서·기저 함수·격자 계산을 검사할 때 쓰는 파일들입니다.
Gaussian 라이선스 없이 모을 수 있는 파일만 넣었습니다: **라이선스를 확인한 공개 예제(cclib)** 와
**무료 프로그램 PySCF로 이 저장소에서 직접 만든 파일**. 라이선스가 불분명한 파일은 넣지 않았습니다.
파일은 받은 그대로이며 고치지 않았습니다(줄 끝은 git이 LF로 저장).

## 1. cclib 회귀 데이터 — `cclib/`

- 출처: cclib 프로젝트 <https://github.com/cclib/cclib> 의 `data/` 폴더,
  커밋 `4d5af517ccf0eb263d76ca9b87e3c0394f9d1d98` 에 고정해서 받았습니다.
- 라이선스: **BSD-3-Clause**, "Copyright (c) 2024, the cclib development team".
  원문은 같은 폴더의 [`cclib/LICENSE`](cclib/LICENSE) 에 그대로 두었습니다(BSD-3-Clause는 재배포할 때 고지문을 함께 두라고 합니다).
- 받은 주소: `https://raw.githubusercontent.com/cclib/cclib/4d5af517ccf0eb263d76ca9b87e3c0394f9d1d98/data/<아래 경로>`

| 이 폴더의 파일 | cclib `data/` 안의 경로 | 무엇을 검사하나 |
|---|---|---|
| `Gaussian16/dvb_gopt.out` | `Gaussian/basicGaussian16/dvb_gopt.out` | Gaussian 16 출력: 구조 최적화 단계(좌표·에너지·수렴 4항목), Mulliken 전하, 쌍극자, 오비탈 에너지 |
| `Gaussian16/dvb_ir.out` | `Gaussian/basicGaussian16/dvb_ir.out` | 진동수 계산(`freq=hpmodes`: 같은 진동이 두 번 찍힘), IR 세기, 열화학 |
| `Gaussian16/water_mp2.log` | `Gaussian/basicGaussian16/water_mp2.log` | MP2 에너지(`D` 지수), 0이 아닌 쌍극자(방향 검사) |
| `FChk16/dvb_sp.fchk` | `FChk/basicGaussian16/dvb_sp.fchk` | 서식 체크포인트: SP 껍질, MO 계수, 밀도 행렬 → 겹침 적분·직교성 검사 |
| `FChk16/dvb_ir.fchk` | `FChk/basicGaussian16/dvb_ir.fchk` | `Vib-E2`·`Vib-Modes`(진동수·IR 세기·진동 모드) |
| `FChk16/C_bigbasis.fchk` | `FChk/basicGaussian16/C_bigbasis.fchk` | aug-cc-pVQZ: 순수 d·f·g 함수(5D·7F·9G) 정규화 |
| `FChk16/Mo4OCl4-sp.fchk` | `FChk/basicGaussian16/Mo4OCl4-sp.fchk` | 유기 원소 밖의 원소(Mo), 유효 핵전하(ECP), 쌍극자 |
| `ORCA6.0/dvb_gopt.out` | `ORCA/basicORCA6.0/dvb_gopt.out` | ORCA 6.0 구조 최적화, Mulliken·Löwdin 전하 |
| `ORCA6.0/dvb_ir.out` | `ORCA/basicORCA6.0/dvb_ir.out` | ORCA 진동(0인 모드 6개 건너뛰기), IR 표 |
| `XTB6.6.1/dvb_opt/dvb_opt.out` | `XTB/basicXTB6.6.1/dvb_opt/dvb_opt.out` | xtb 6.6.1 화면 출력: 최적화 에너지, GFN2 부분 전하, 쌍극자, 오비탈 |
| `XTB6.6.1/dvb_opt/xtbopt.log` | `XTB/basicXTB6.6.1/dvb_opt/xtbopt.log` | xtb 최적화 단계 좌표(여러 구조 XYZ, 주석 줄에 에너지) |
| `XTB6.6.1/dvb_ir/dvb_ir.out` | `XTB/basicXTB6.6.1/dvb_ir/dvb_ir.out` | xtb 진동수 계산 화면 출력 |
| `XTB6.6.1/dvb_ir/g98.out` | `XTB/basicXTB6.6.1/dvb_ir/g98.out` | xtb가 쓰는 Gaussian 98 모양 진동 파일(진동 모드) |
| `XTB6.6.1/dvb_ir/vibspectrum` | `XTB/basicXTB6.6.1/dvb_ir/vibspectrum` | 확장자 없는 Turbomole 모양 진동 스펙트럼 |
| `XTB6.6.1/dvb_sp/dvb_sp.out` | `XTB/basicXTB6.6.1/dvb_sp/dvb_sp.out` | xtb 한 점 계산 |

`dvb`는 다이바이닐벤젠(C₁₀H₁₀, 원자 20개, B3LYP/STO-3G 또는 GFN2-xTB)입니다.

## 2. PySCF로 만든 파일 — `pyscf/`

- 만든 방법: [`pyscf/make_examples.py`](pyscf/make_examples.py) 를 PySCF **2.15.1** (Windows wheel, Python 3.12, numpy 2.5.5, scipy 1.18.1)로 돌렸습니다.
  같은 버전이면 `python make_examples.py` 로 다시 만들 수 있습니다(마지막 자리 숫자는 계산 환경에 따라 조금 다를 수 있습니다).
- 라이선스: 이 저장소와 같은 **MIT**. PySCF(Apache-2.0)는 파일을 만드는 데만 썼고 PySCF 코드는 들어 있지 않습니다.

| 파일 | 내용 | 무엇을 검사하나 |
|---|---|---|
| `h2co_cart.molden` | 폼알데하이드 RHF/6-31G*, Cartesian d(6D) | Molden 읽기, MO → 격자, 직교성, Mulliken 전하·쌍극자(직접 계산) |
| `h2co_homo.cube` | 같은 계산의 HOMO 값 (16³ 격자) | 앱이 계산한 MO 격자와 같은지 |
| `h2co_density.cube` | 같은 계산의 전자 밀도 (16³) | 밀도 격자 |
| `h2co_esp.cube` | 같은 계산의 정전기 퍼텐셜(ESP) (16³) | 앱의 ESP(핵 인력 적분)와 같은지 |
| `h2co_ref.json` | 에너지, 쌍극자(Debye), Mulliken 전하, HOMO 번호 | 기준값 |
| `basis_cart.molden`, `basis_sph.molden` | 물 분자에 s·p·d·f·g가 다 있는 시험용 기저(Cartesian / 순수) | 함수 순서·부호·정규화 |
| `basis_ref.json` | 위 기저의 함수 값(임의의 점 20개), 겹침 행렬 | 기저 함수 계산과 겹침 적분 |
| `oh_uhf.molden`, `oh_uhf_ref.json` | OH 라디칼 UHF/6-31G*(순수 d), α·β 오비탈 | 열린 껍질(α·β 따로) 읽기 |
| `nh3_planar_freq.molden`, `nh3_planar_ref.json` | 평면 NH₃(전이 상태) RHF/6-31G* 진동 | 허수 진동수(음수로 저장) 표시, IR 세기 |

## 3. MMFF94 역장 기준값 — `mmff/` (M3)

`test/mmff.test.js`가 앱의 MMFF94 역장(`src/ff/`)을 견주는 기준값입니다.

- 만든 방법: [`mmff/export.js`](mmff/export.js)가 앱 엔진으로 분자 218개(도감 전체, 이성질체 찾기 답, 원자 형식을 고루 덮는 분자)의 3D 구조를
  만들어 좌표를 조금 흔든 뒤 MOL(케쿨레, 수소 포함)로 `mols.json`에 적습니다. [`mmff/make_ref.py`](mmff/make_ref.py)가 그 MOL을
  **RDKit 2026.09.3**(pip wheel, Python 3.12)으로 읽어 MMFF94 원자 형식, 부분 전하, 항별 에너지, 기울기, 최적화한 에너지를 `ref.json`에 적습니다.
  설정은 MMFF94(MMFF94s 아님), 유전 상수 1, 조각끼리의 비결합 상호작용 무시(RDKit 기본값)입니다.
- 라이선스: 두 JSON 파일은 이 저장소와 같은 **MIT**. RDKit(BSD-3-Clause)은 값을 만드는 데만 썼습니다.
- 매개변수 표 `src/ff/mmff-data.js`는 [`tools/make-mmff-params.js`](../../tools/make-mmff-params.js)가 RDKit 저장소
  커밋 `057d181669e921cd431cba56c067293264145bcb`의 `Code/ForceField/MMFF/Params.cpp`에서 만듭니다.
  표 원본은 Merck가 공개한 MMFF94 매개변수 파일이며("Copyright (c) Merck and Co., Inc., 1994, 1995, 1996"), RDKit이 배포하는 것과 같은 값입니다.

## 이 폴더 밖에서 만든 것(저장소에 넣지 않음)

- 앱에서 눈으로 보기 위한 64³ 격자 cube(`make_examples.py --demo DIR`)는 크기(각 약 3.8 MB) 때문에 넣지 않았습니다.
- xtb 실행 파일로 `--molden` 출력과 허수 진동 예제를 직접 만들려 했으나 이 작업 환경에서 실행이 허용되지 않아 만들지 않았습니다.
  xtb 예제는 위 cclib 파일만 씁니다.

## 4. 확장 휘켈(EHT) 기준값 — `eht/` (M4)

`test/eht.test.js`가 앱의 확장 휘켈(`src/semi/eht.js`)과 STO 겹침 적분(`src/semi/sto.js`)을 견주는 기준값입니다.

- 만든 방법: [`eht/make_ref.py`](eht/make_ref.py)가 `mmff/mols.json`의 분자 중 원자 26개 이하(205개)를 **RDKit 2026.09.3**의
  `rdEHTTools`(안에 YAeHMOP 2025.03.2, BSD-2-Clause)로 계산해 오비탈 에너지, Mulliken 전하, 전체 에너지, 작은 분자 6개의 겹침 행렬을 `ref.json`에 적습니다.
  설정은 YAeHMOP 기본값(가중 Wolfsberg–Helmholz, K = 1.75)입니다. YAeHMOP은 겹침 적분에서 1 bohr = 0.5292 Å를 씁니다.
- 라이선스: `ref.json`은 이 저장소와 같은 **MIT**. RDKit·YAeHMOP은 값을 만드는 데만 썼습니다.

## 5. AM1·PM3 기준값 — `mopac/` (M4)

`test/nddo.test.js`가 앱의 AM1·PM3(`src/semi/nddo.js`)을 견주는 기준값입니다.

- 만든 방법: [`mopac/make_ref.py`](mopac/make_ref.py)가 `mmff/mols.json`의 분자 218개 전부(이온 포함)와 열린 껍질 6개
  (메틸·알릴·하이드록실 라디칼, 삼중항 O₂·CH₂, NO₂)를 **MOPAC v23.2.5**(Apache-2.0, `pip install mopactools` 0.1.4 안의 공유 라이브러리)로
  주어진 좌표 그대로 계산합니다. 키워드: `1SCF PRECISE GEO-OK GRADIENTS NOMM LARGE SCFCRT=1.D-10 AUX(PRECISION=9) CHARGE=n`
  (열린 껍질은 `UHF DOUBLET|TRIPLET`). `.aux`에서 생성열, 원자 전하, 쌍극자 벡터, 기울기, 오비탈 에너지를 `ref.json`에 적습니다
  (원자 20개 이하는 오비탈 에너지 전부, 넘으면 HOMO 아래 8개 ~ LUMO 위 4개). 다시 만드는 데 10분쯤 걸립니다.
- 라이선스: `ref.json`은 이 저장소와 같은 **MIT**. MOPAC은 값을 만드는 데만 썼습니다(매개변수는 `src/semi/nddo-data.js`, 고지는 저장소 README).

## 6. 비경험 계산(HF·B3LYP) 기준값 — `pyscf-ab/` (M5)

`test/ab.test.js`가 앱의 비경험 계산(`src/ab/`)을 견주는 기준값입니다.

- 분자: [`pyscf-ab/export.js`](pyscf-ab/export.js)가 앱의 SMILES 읽기로 분자 42개(닫힌 껍질 36개 — 이온 [OH⁻]·[NH₄⁺], 3주기 원소, CBr·CI 포함 —
  와 열린 껍질 6개: 메틸·하이드록실·아미노·비닐 라디칼, 삼중항 O₂·CH₂)를 만들고, 좌표를 정해진 씨앗으로 ±0.03 Å 흔들어 `mols.json`에 적습니다
  (대칭이 우연히 맞아떨어지지 않게).
- 만든 방법: [`pyscf-ab/make_ref.py`](pyscf-ab/make_ref.py)를 **PySCF 2.15.1**(libxc 7.1.2, Python 3.12.10, numpy 2.5.5, scipy 1.18.1)로 돌립니다.
  분자 × 기저(STO-3G·3-21G·6-31G(d), Cartesian) × 방법(HF, B3LYP) 250개의 에너지, 오비탈 에너지, ⟨S²⟩, Mulliken 전하, 쌍극자, 기울기와,
  9개 경우의 진동수(해석적 헤세), IR 세기(쌍극자의 중심 차분), 열화학(298.15 K)을 `ref.json`에 적습니다. 좌표는 앱의 bohr 상수로 바꿔 넣고,
  SCF는 `conv_tol 1e-12`, B3LYP 격자는 기본값(level 3)에 `small_rho_cutoff = 0`입니다. 다시 만드는 데 13분쯤 걸립니다.
- 라이선스: `mols.json`, `ref.json`은 이 저장소와 같은 **MIT**. PySCF는 값을 만드는 데만 썼습니다(기저 값과 Lebedev 격자의 고지는 저장소 README).
