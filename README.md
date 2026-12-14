# 분자 실험실

유기 분자를 3D로 조립하고 **혼성, 결합각, σ·π 결합, 작용기, 시스·트랜스 이성질체, IUPAC 이름**을 바로 확인하는 브라우저 분자 모형 도구입니다. 일반화학 22장(유기 분자: 알케인, 알켄·알카인, 방향족, 탄화수소 유도체)을 공부하려고 만들었습니다. XYZ·MOL·Gaussian 입력(.gjf) 파일을 읽고 쓰고, Gaussian·ORCA·xtb·Molden 계산 결과 파일을 열어 **최적화 과정, 진동과 IR 스펙트럼, 분자 오비탈 표면, 정전기 퍼텐셜(ESP), 원자 전하와 쌍극자**를 볼 수 있어서 계산화학 입문용 뷰어로도 쓸 수 있습니다. 설치 없이 `index.html` 하나만 열면 오프라인에서도 동작합니다.

**바로 써 보기:** https://shhhhhh11100.github.io/molecule-lab/

화면은 한국어와 영어로 볼 수 있습니다(머리띠 오른쪽 버튼).

> **English:** Molecule Lab is a browser molecular model kit for General Chemistry (chapter 22, organic molecules). Build molecules in 3D and check hybridization, bond angles, σ/π bonds, functional groups, cis/trans isomers, IUPAC names, R/S and E/Z, Newman projections, chair conformers, point groups, resonance structures, diatomic MO diagrams and 2D drawing; read and write XYZ, MOL and Gaussian input (.gjf) files. It also opens calculation results from Gaussian (.log, .fchk, .cube), ORCA, xtb and Molden files: optimization steps, vibrations with an IR spectrum, molecular orbital surfaces, ESP maps, atomic charges and the dipole moment. Switch the interface to English with the button at the top right. The library descriptions are still in Korean only.

## 기능

| 영역 | 하는 일 |
|---|---|
| **조립** | 수소(흰 공)를 눌러 원소(C N O F Cl Br I S)로 바꾸기, 고리(C₃–C₆, 벤젠)와 작용기(−OH, −CHO, −COOH, −COOCH₃, −NH₂, −NO₂ …) 붙이기, 결합 차수 바꾸기(단일 → 이중 → 삼중), 지우기, SMILES로 만들기. 수소는 원자가에 맞춰 자동으로 채워집니다. |
| **3D 보기** | three.js(WebGL 2)로 그립니다. 공·막대, 막대, 공간 채움, 선 모형. 끌어서 회전, 휠 확대, Shift+끌기 이동. 원소·혼성·이름 번호 라벨. **p 오비탈** 보기로 π 결합과 벤젠의 비편재화를 확인합니다. WebGL 2를 쓸 수 없는 브라우저에서는 안내문을 보이고, 3D 밖의 기능은 그대로 씁니다. |
| **구조 정리** | 결합 길이, 혼성에 맞는 결합각(109.5°·120°·180°), 이중 결합의 평면, 원자 겹침을 맞추는 간단한 역장(force field)으로 모양을 다듬습니다. |
| **측정** | 원자 2·3·4개를 눌러 거리, 결합각, 이면각을 잽니다. |
| **결합 회전** | 단일 결합을 막대로 돌려 봅니다. 이중 결합은 π 결합 때문에 돌지 않고, π 결합을 끊고 뒤집는 버튼으로 시스 ↔ 트랜스를 바꿉니다. |
| **분석** | 분자식, 몰질량, 탄화수소 분류와 일반식(CₙH₂ₙ₊₂ 등) 확인, σ·π 결합 수, 탄소 혼성 개수, 작용기와 1°·2°·3° 분류, 시스·트랜스 판정, 고리의 결합각과 의자형·보트형 판정. |
| **이름 짓기** | 줌달 22장 규칙(가장 긴 사슬, 다중 결합·주 작용기 우선, 낮은 위치 번호, 알파벳 순, 다이·트라이)으로 한국어·영어 IUPAC 이름과 관용명을 만듭니다. 사슬, 고리 하나, 벤젠 치환체(o·m·p), 알코올, 알데하이드, 케톤, 카복실산, 에스터, 에테르, 아민을 다룹니다. |
| **도감** | 22장 교재 예제와 반응에 나오는 분자에 더해 L형 아미노산 20종, D형 당, 대표 약물, 반응 메커니즘(SN2·SN1·E2·E1·첨가·카보닐) 구조를 불러와 설명과 함께 봅니다. |
| **입체화학** | CIP 순위로 R/S·E/Z를 붙이고, 카이랄·메소·입체 이성질체 수를 셉니다. 거울상을 만들거나 중심을 뒤집고, 두 분자가 같은지·거울상·부분입체·구조 이성질체인지 비교합니다. 라벨에서 R/S·E/Z를 3D에 표시할 수 있습니다. |
| **형태** | 결합 하나를 골라 Newman 투영도와 톱질 모형을 보고 60°씩 돌립니다. 의자형 고리는 축·적도 표, 1,3-이축 상호작용, A값 추정, 고리 뒤집기를 봅니다. |
| **2D 구조식** | 지금 분자의 뼈대 구조식(쐐기·점선 포함)을 보고, 그리기 칸에서 그려 3D로 만듭니다. |
| **점군·대칭** | 지금 모양의 점군을 판정하고 Cₙ 축, 거울면, 대칭 중심을 3D에 표시합니다. VSEPR 모양 예제가 있습니다. |
| **MO 도표** | 1·2주기 이원자 분자의 분자 궤도 채우기, 결합 차수, 자기성, s–p 혼합. |
| **형식 전하·공명** | 형식 전하 계산표와 공명 구조(비공유 전자쌍, 기여 순위)를 봅니다. |
| **이성질체 찾기** | C₄H₁₀, C₅H₁₂, C₆H₁₄, C₄H₈(시스·트랜스 포함), C₃H₈O, C₄H₉Cl, C₈H₁₀(o·m·p) 등의 이성질체를 직접 조립해 모두 찾습니다. 돌리거나 뒤집은 같은 분자는 중복으로 알려 줍니다. |
| **언어** | 한국어·영어 화면. 머리띠 오른쪽 버튼으로 바꾸고, 고른 언어는 브라우저에 기억합니다(저장소를 쓸 수 없는 곳에서도 바뀝니다). 도감의 설명문은 아직 한국어만 있습니다. |
| **파일** | XYZ·MOL(V2000)·Gaussian 입력(.gjf/.com, 직교 좌표) 열기, XYZ·MOL·.gjf 저장(계산 줄, 전하, 스핀 다중도 지정), PNG 그림 저장. 파일을 무대에 끌어다 놓아도 열립니다. |
| **계산 결과** | Gaussian(.log·.out, .fchk, .cube), ORCA(.out), xtb(화면 출력, xtbopt.log, g98.out, vibspectrum), Molden 파일을 열어 오른쪽 **계산 결과** 칸에서 봅니다. 최적화 단계 재생과 에너지·수렴 그래프, 진동 모드 움직임과 변위 화살표, IR 스펙트럼(선폭, 스케일 인자, 허수 진동수 표시), MO 에너지 준위도와 HOMO·LUMO 등치면(± 위상 색, 등치값 조절), 전자 밀도 면에 칠한 ESP, 원자 전하(Mulliken·Löwdin 등)와 쌍극자 화살표, 계산 요약. 불러온 구조로 분석·이름·측정·저장을 그대로 씁니다. |
| **역장 계산** | 오른쪽 **역장 계산** 탭에서 지금 분자를 MMFF94 역장으로 **구조 최적화**(단계 재생), **진동수·IR**(진동 움직임·변위 화살표·스펙트럼), **형태 이성질체 찾기**(에너지 차이와 25 °C 비율), **이면각 스캔**(뷰테인 회전, 사이클로헥세인 고리 뒤집기 경로의 에너지 곡선)을 합니다. 계산은 백그라운드 작업자에서 돌고, 결과는 '역장 값(근사)'으로 표시합니다. |
| **반경험 계산** | 오른쪽 **반경험 계산** 탭에서 **휘켈 π MO**(α + xβ 준위도, 누른 오비탈의 계수 크기만큼 그린 p 로브, π 전자 에너지·비편재화 에너지·4n+2 판정, π 전하·결합 차수), **확장 휘켈(EHT)**, **AM1·PM3**(생성열, 원자 전하, 쌍극자, 오비탈, 밀도 위 ESP, 원하면 구조 최적화, 열린 껍질은 UHF)을 계산합니다. EHT·AM1·PM3 결과는 **계산 결과** 칸에 열려 오비탈 등치면과 ESP를 그대로 봅니다(그림은 STO-6G 최소 기저로 다시 그림). 원소는 H·C·N·O·F·P·S·Cl·Br·I, 원자 60개까지이고 '교육용 근사'로 표시합니다. |
| **비경험 계산** | 오른쪽 **비경험 계산** 탭에서 **하트리–폭(RHF·UHF)**과 **B3LYP(RKS·UKS)**를 STO-3G·3-21G·6-31G(d) 기저로 계산합니다. 한 점(에너지, 오비탈, Mulliken 전하, 쌍극자, ⟨S²⟩), 해석적 기울기로 **구조 최적화**, 기울기의 수치 미분으로 **진동수·IR 세기·열화학**(영점 에너지, 엔탈피, 자유 에너지, 298.15 K)을 구합니다. 결과는 **계산 결과** 칸에 열려 실제 기저로 오비탈 등치면·밀도·ESP를 그립니다. PySCF 2.15.1과 같은 식·같은 DFT 격자로 맞춰 에너지 차이 10⁻⁶ E<sub>h</sub> 안을 검사합니다. 원소는 H–Ar·Br·I(6-31G(d)는 I 없음), 원자 40개까지이고 '교육용 계산'으로 표시합니다. |

> 이 앱이 직접 하는 계산은 역장(MMFF94), 반경험 양자 계산(휘켈, 확장 휘켈, AM1·PM3), 작은 분자용 비경험 계산(HF, B3LYP; 작은 기저만)입니다. 큰 기저·상관 방법(MP2, CCSD 등)·용매 모형은 하지 않습니다. `.gjf` 파일은 Gaussian 같은 계산 프로그램에서 계산하도록 만드는 입력 파일이고, 계산 결과는 그 프로그램이 만든 파일을 읽어 보여 줍니다. Gaussian은 Gaussian, Inc.의 상표이며 이 프로젝트와 관계가 없습니다.

## 계산 결과 보기

1. 머리띠의 **열기**로 파일을 고르거나 3D 화면에 끌어다 놓습니다. 같은 계산에서 나온 파일 여러 개(예: 최적화 출력과 진동수 출력, Molden과 `.cube`)를 한꺼번에 열면 합쳐서 보여 줍니다. 형식은 확장자가 아니라 파일 내용으로 알아냅니다.
2. 오른쪽 **계산 결과** 칸의 탭(요약, 최적화, 진동·IR, 오비탈, 전하·쌍극자)에서 살펴봅니다. 그 결과에 없는 내용의 탭은 보이지 않습니다.
3. 오비탈 모양과 밀도·ESP 표면은 기저 함수와 MO 계수가 든 파일이 있어야 앱이 직접 계산합니다. Gaussian은 `formchk`로 만든 `.fchk`, ORCA는 `orca_2mkl 이름 -molden`으로 만든 Molden 파일, PySCF는 `pyscf.tools.molden`으로 쓴 Molden 파일을 여세요. 계산 프로그램이 만든 `.cube` 격자(오비탈·밀도·ESP)도 그대로 열 수 있습니다.

- 격자와 등치면은 계산 작업자(Web Worker)가 계산하므로 화면이 멈추지 않고, 진행률을 보며 취소할 수 있습니다.
- 앱이 다시 계산하는 값(MO 격자, 전자 밀도, ESP, Mulliken 전하, 쌍극자)은 먼저 MO 계수가 기저 함수와 맞는지(CᵀSC = I) 확인하고, 맞지 않으면 그리지 않고 알려 줍니다.
- 결과 구조를 고치면 결과 표시(화살표, 전하 색, 표면)가 사라지고, **계산한 구조 다시 보기**로 돌아갈 수 있습니다.
- 예제 파일은 [`test/data/`](test/data/)에 있습니다(cclib 회귀 데이터와 PySCF로 만든 파일, 출처와 라이선스는 [`test/data/README.md`](test/data/README.md)).

## 개발

Node.js 22 이상이 필요합니다.

```
npm ci                  # 처음 한 번: esbuild(묶기)와 three.js(3D) 설치
npm test                # 검사: 화학 계산(test.js) + 3D 그릴 목록·계산 작업자·언어 표·계산 결과 읽기와 표면(test/)
AB_FULL=1 node test/run.js   # 비경험 계산 기준값(PySCF) 전부(15분쯤). 기본은 일부만
node build.js           # src/를 묶어 index.html 한 파일로 만들기 (오프라인 동작)
node build.js --check   # 올려 둔 index.html이 지금 소스로 빌드한 결과와 같은지 검사
```

| 위치 | 내용 |
|---|---|
| `src/engine/` | 분자 자료 구조, SMILES 읽기(@ 배열 포함), 3D 좌표 생성, 구조 정리, 조립 연산, 분석, 이름 짓기, 파일 입출력, 입체화학·형태·2D 배치·점군·MO·공명 (브라우저·node 공용). 실패에는 언어와 상관없는 `code`를 붙입니다. |
| `src/render/` | three.js 3D 보기(인스턴싱), 라벨·측정을 그리는 2D 겹 그림, p 오비탈, 원자·결합 고르기 |
| `src/app/` | 화면과 조작 |
| `src/i18n/` | 한국어·영어 문자열 표(`ko.js`, `en.js`)와 언어 바꾸기 |
| `src/qc/` | 계산 결과 읽기(Gaussian·fchk·cube·ORCA·xtb·Molden), 기저 함수와 적분(겹침·쌍극자·ESP), 격자와 등치면(surface nets), 좌표계 맞추기 (브라우저·node 공용) |
| `src/ff/` | MMFF94 역장: 원자 형식·부분 전하(`typing.js`), 에너지와 해석적 기울기(`mmff.js`), 매개변수 표(`mmff-data.js`, 자동 생성), L-BFGS 최적화(`opt.js`), 수치 진동수·IR(`vib.js`), 형태 찾기·이면각 스캔(`conf.js`) (브라우저·node 공용) |
| `src/semi/` | 반경험 양자 계산: 휘켈(`huckel.js`), Slater 오비탈 겹침 적분(`sto.js`), 확장 휘켈(`eht.js`), AM1·PM3 NDDO SCF와 기울기(`nddo.js`, 매개변수 `nddo-data.js` 자동 생성), 그림용 STO-6G 표(`sto6g.js`, 자동 생성), 선형대수(`linalg.js`) (브라우저·node 공용) |
| `src/ab/` | 비경험 계산: 기저(`basis.js`, 값 `basis-data.js` 자동 생성), McMurchie–Davidson 적분과 J·K(`ints.js`), RHF·UHF·RKS·UKS SCF(`scf.js`, SAD 초기 밀도·DIIS), 해석적 기울기(`grad.js`), B3LYP 범함수(`xc.js`), DFT 격자와 교환·상관 행렬(`dft.js`, Lebedev 표 `lebedev.js` 자동 생성), 진동수·열화학(`freq.js`), 중복 내부 좌표 BFGS 구조 최적화(`opt.js`), 한 점·최적화·진동수 작업(`run.js`) (브라우저·node 공용) |
| `src/worker/` | 계산용 Web Worker(요청·응답, 진행률, 취소)와 계산 작업(MO 검사·전하·쌍극자, 오비탈·밀도 격자와 등치면·ESP, 역장 최적화·진동수·형태 찾기·스캔, 휘켈·EHT·AM1·PM3, HF·B3LYP). HTML 안에 묶여 Blob으로 뜹니다. |
| `src/data/` | 도감과 이성질체 찾기 문제 |
| `src/style.css`, `src/shell.html` | 스타일과 페이지 뼈대 |
| `build.js` | esbuild로 묶어 `index.html` 생성 |
| `tools/make-mmff-params.js` | RDKit `Params.cpp`에서 `src/ff/mmff-data.js`를 만듭니다 |
| `tools/make-semi-params.js` | MOPAC 소스(`src/models/parameters_*.F90`)에서 `src/semi/nddo-data.js`를 만듭니다 |
| `tools/make-sto6g.py` | STO-nG 최소제곱 맞춤으로 `src/semi/sto6g.js`를 만듭니다(numpy·scipy 필요) |
| `tools/make-ab-basis.py`, `tools/make-lebedev.py` | PySCF 2.15.1의 기저 파일과 Lebedev 격자에서 `src/ab/basis-data.js`, `src/ab/lebedev.js`를 만듭니다(PySCF 필요) |
| `test.js`, `test/` | 검사. `test/data/`는 파서 검사용 예제 파일(출처와 라이선스: `test/data/README.md`) |

`index.html`은 빌드 결과물이므로 직접 고치지 말고 `src/`를 고친 뒤 다시 빌드해 함께 커밋하세요. GitHub Actions가 push·PR마다 `npm ci` → `npm test` → `node build.js --check`를 돌립니다. GitHub Pages는 main 브랜치의 `index.html`을 그대로 내보냅니다.

화면 글자를 더하거나 고칠 때는 `src/i18n/ko.js`와 `en.js`에 같은 키로 함께 넣습니다. `src/app`·`src/render`·`src/worker`에 한국어 문자열을 직접 쓰면 검사가 실패합니다.

## 앞으로

비경험 계산(M5)까지 마쳤습니다. 다음 단계(M6)는 실험 보조(시약 표, 수율, 실험 IR·NMR 겹쳐 보기)입니다. 자세한 계획은 [ROADMAP.md](ROADMAP.md)에 있습니다.

## 라이선스

MIT. [LICENSE](LICENSE)를 보세요.

`index.html`에는 [three.js](https://threejs.org/)(MIT, Copyright © 2010-2026 three.js authors)가 함께 묶여 있고, 그 라이선스 전문은 `index.html` 맨 위 주석에 있습니다.

MMFF94 매개변수 표(`src/ff/mmff-data.js`)는 [RDKit](https://github.com/rdkit/rdkit)(BSD-3-Clause)의 `Params.cpp`에서 옮겼고, 표 원본은 Merck의 MMFF94 매개변수 파일(Copyright © Merck and Co., Inc., 1994, 1995, 1996)입니다. 역장 계산 코드도 RDKit 구현을 따랐습니다. RDKit 라이선스 원문은 `src/ff/LICENSE-RDKit.txt`와 `index.html` 맨 위 주석에 있습니다.

AM1·PM3 매개변수(`src/semi/nddo-data.js`)는 [MOPAC](https://github.com/openmopac/mopac)(Apache-2.0, Copyright 2021 Virginia Polytechnic Institute and State University) v23.2.5 소스에서 옮겼고, 반경험 계산 코드(`src/semi/nddo.js`)도 MOPAC 구현을 따랐습니다. 확장 휘켈 매개변수는 [YAeHMOP](https://github.com/greglandrum/yaehmop)(BSD-2-Clause, Copyright © 1995 Greg Landrum)의 기본값입니다. 두 라이선스 원문은 `src/semi/LICENSE-MOPAC.txt`, `src/semi/LICENSE-YAeHMOP.txt`와 `index.html` 맨 위 주석에 있습니다. AM1·PM3 기준값은 MOPAC으로, EHT 기준값은 RDKit(YAeHMOP)으로 만들었습니다(`test/data/README.md`).

비경험 계산의 기저 함수 값(`src/ab/basis-data.js`: STO-3G, 3-21G, 6-31G(d); 원래 EMSL Basis Set Exchange)과 Lebedev 각도 격자(`src/ab/lebedev.js`)는 [PySCF](https://github.com/pyscf/pyscf)(Apache-2.0, Copyright 2014-2024 The PySCF Developers) 2.15.1에서 옮겼고, B3LYP 정의와 DFT 격자(Treutler 반지름 격자, NWChem 가지치기, Becke 나누기)도 PySCF를 따랐습니다. 라이선스 원문과 NOTICE는 `src/ab/LICENSE-PySCF.txt`, `src/ab/NOTICE-PySCF.txt`와 `index.html` 맨 위 주석에 있습니다. 비경험 계산 기준값은 PySCF로 만들었습니다(`test/data/README.md`).

`test/data/cclib/`의 예제 파일은 [cclib](https://github.com/cclib/cclib) 프로젝트의 회귀 데이터로 BSD-3-Clause입니다(고지문: `test/data/cclib/LICENSE`). 앱(`index.html`)에는 들어가지 않습니다.
