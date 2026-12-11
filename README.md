# 분자 실험실

유기 분자를 3D로 조립하고 **혼성, 결합각, σ·π 결합, 작용기, 시스·트랜스 이성질체, IUPAC 이름**을 바로 확인하는 브라우저 분자 모형 도구입니다. 일반화학 22장(유기 분자: 알케인, 알켄·알카인, 방향족, 탄화수소 유도체)을 공부하려고 만들었고, XYZ·MOL·Gaussian 입력(.gjf) 파일을 읽고 쓸 수 있어서 계산화학 입문용 분자 뷰어로도 쓸 수 있습니다. 설치 없이 `index.html` 하나만 열면 오프라인에서도 동작합니다.

**바로 써 보기:** https://shhhhhh11100.github.io/molecule-lab/

화면은 한국어와 영어로 볼 수 있습니다(머리띠 오른쪽 버튼).

> **English:** Molecule Lab is a browser molecular model kit for General Chemistry (chapter 22, organic molecules). Build molecules in 3D and check hybridization, bond angles, σ/π bonds, functional groups, cis/trans isomers and IUPAC names; read and write XYZ, MOL and Gaussian input (.gjf) files. Switch the interface to English with the button at the top right. The library descriptions are still in Korean only.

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
| **22장 도감** | 교재 예제와 반응(치환, 첨가, 나이트로화 등)에 나오는 분자 86개를 단원별로 불러와 설명과 함께 봅니다. |
| **이성질체 찾기** | C₄H₁₀, C₅H₁₂, C₆H₁₄, C₄H₈(시스·트랜스 포함), C₃H₈O, C₄H₉Cl, C₈H₁₀(o·m·p) 등의 이성질체를 직접 조립해 모두 찾습니다. 돌리거나 뒤집은 같은 분자는 중복으로 알려 줍니다. |
| **언어** | 한국어·영어 화면. 머리띠 오른쪽 버튼으로 바꾸고, 고른 언어는 브라우저에 기억합니다(저장소를 쓸 수 없는 곳에서도 바뀝니다). 22장 도감의 설명문은 아직 한국어만 있습니다. |
| **파일** | XYZ·MOL(V2000)·Gaussian 입력(.gjf/.com, 직교 좌표) 열기, XYZ·MOL·.gjf 저장(계산 줄, 전하, 스핀 다중도 지정), PNG 그림 저장. 파일을 무대에 끌어다 놓아도 열립니다. |

> 이 앱은 양자화학 계산을 하지 않습니다. `.gjf` 파일은 Gaussian 같은 계산 프로그램에서 계산하도록 만드는 입력 파일입니다. Gaussian은 Gaussian, Inc.의 상표이며 이 프로젝트와 관계가 없습니다.

## 개발

Node.js 22 이상이 필요합니다.

```
npm ci                  # 처음 한 번: esbuild(묶기)와 three.js(3D) 설치
npm test                # 검사: 화학 계산(test.js) + 3D 그릴 목록·계산 작업자·언어 표(test/)
node build.js           # src/를 묶어 index.html 한 파일로 만들기 (오프라인 동작)
node build.js --check   # 올려 둔 index.html이 지금 소스로 빌드한 결과와 같은지 검사
```

| 위치 | 내용 |
|---|---|
| `src/engine/` | 분자 자료 구조, SMILES 읽기, 3D 좌표 생성, 구조 정리, 조립 연산, 분석, 이름 짓기, 파일 입출력 (브라우저·node 공용). 실패에는 언어와 상관없는 `code`를 붙입니다. |
| `src/render/` | three.js 3D 보기(인스턴싱), 라벨·측정을 그리는 2D 겹 그림, p 오비탈, 원자·결합 고르기 |
| `src/app/` | 화면과 조작 |
| `src/i18n/` | 한국어·영어 문자열 표(`ko.js`, `en.js`)와 언어 바꾸기 |
| `src/worker/` | 계산용 Web Worker 뼈대(요청·응답, 진행률, 취소). HTML 안에 묶여 Blob으로 뜹니다. |
| `src/data/` | 22장 도감과 이성질체 찾기 문제 |
| `src/style.css`, `src/shell.html` | 스타일과 페이지 뼈대 |
| `build.js` | esbuild로 묶어 `index.html` 생성 |
| `test.js`, `test/` | 검사 |

`index.html`은 빌드 결과물이므로 직접 고치지 말고 `src/`를 고친 뒤 다시 빌드해 함께 커밋하세요. GitHub Actions가 push·PR마다 `npm ci` → `npm test` → `node build.js --check`를 돌립니다. GitHub Pages는 main 브랜치의 `index.html`을 그대로 내보냅니다.

화면 글자를 더하거나 고칠 때는 `src/i18n/ko.js`와 `en.js`에 같은 키로 함께 넣습니다. `src/app`·`src/render`·`src/worker`에 한국어 문자열을 직접 쓰면 검사가 실패합니다.

## 앞으로

다음 단계에서는 계산 결과(.log·.fchk·.cube) 읽기, 진동 애니메이션과 IR 스펙트럼, 분자 오비탈 표면, 작은 분자용 자체 계산 엔진을 붙일 계획입니다. 자세한 계획은 [ROADMAP.md](ROADMAP.md)에 있습니다.

## 라이선스

MIT. [LICENSE](LICENSE)를 보세요.

`index.html`에는 [three.js](https://threejs.org/)(MIT, Copyright © 2010-2026 three.js authors)가 함께 묶여 있고, 그 라이선스 전문은 `index.html` 맨 위 주석에 있습니다.
