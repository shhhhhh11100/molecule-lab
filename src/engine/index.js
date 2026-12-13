/* engine/index.js — 화학 엔진 모음 (브라우저·Worker·node 공용, DOM 없음)
   · 분자: { atoms: [{ el, p: [x, y, z], q }], bonds: [{ a, b, o }] }   o = 1, 2, 3, 1.5(방향족)
   · SMILES 읽기 → 3D 좌표 만들기 → 구조 정리(간단한 역장)
   · 조립: 수소 바꾸기, 원소 바꾸기, 결합 차수, 조각 붙이기, 지우기, 결합 회전
   · 분석: 분자식, 혼성, σ/π, 고리, 작용기, 시스·트랜스, 이성질체 비교 키, 22장 규칙의 이름
   쓰는 법: import * as MOL from './engine/index.js'  →  MOL.fromSmiles('CCO') */
export * from './vec.js';
export * from './errors.js';
export * from './elements.js';
export * from './mol.js';
export * from './rings.js';
export * from './geom.js';
export * from './clean.js';
export * from './smiles.js';
export * from './embed.js';
export * from './canon.js';
export * from './chiral.js';
export * from './stereo.js';
export * from './conform.js';
export * from './edit.js';
export * from './name.js';
export * from './analyze.js';
export * from './io.js';
export * from './ptable.js';
export * from './layout2d.js';
export * from './symmetry.js';
export * from './mo.js';
export * from './resonance.js';
