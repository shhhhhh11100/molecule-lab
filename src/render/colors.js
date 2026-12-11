/* render/colors.js — 원소 색(CPK 비슷하게)과 공·막대 모형의 공 반지름(Å) */
export const COL = { H: '#eef1f5', C: '#5d6470', N: '#3b5bdb', O: '#e03b3b', F: '#7cc045', Cl: '#2fb24c', Br: '#a8482c', I: '#7c3cb8', S: '#e6b422', P: '#f08c2b' };
export const BALL = { H: 0.24, C: 0.36, N: 0.35, O: 0.35, F: 0.33, Cl: 0.44, Br: 0.48, I: 0.54, S: 0.44, P: 0.44 };
// 그 밖의 원소(계산 결과 파일에서 읽은 금속 등): Jmol 색에 가깝게. 표에 없으면 연보라
const MORE = {
  He: '#d9ffff', Li: '#cc80ff', Be: '#c2ff00', B: '#ffb5b5', Ne: '#b3e3f5', Na: '#ab5cf2', Mg: '#8aff00', Al: '#bfa6a6', Si: '#f0c8a0',
  Ar: '#80d1e3', K: '#8f40d4', Ca: '#3dff00', Sc: '#e6e6e6', Ti: '#bfc2c7', V: '#a6a6ab', Cr: '#8a99c7', Mn: '#9c7ac7', Fe: '#e06633',
  Co: '#f090a0', Ni: '#50d050', Cu: '#c88033', Zn: '#7d80b0', Ga: '#c28f8f', Ge: '#668f8f', As: '#bd80e3', Se: '#ffa100', Kr: '#5cb8d1',
  Rb: '#702eb0', Sr: '#00ff00', Y: '#94ffff', Zr: '#94e0e0', Nb: '#73c2c9', Mo: '#54b5b5', Tc: '#3b9e9e', Ru: '#248f8f', Rh: '#0a7d8c',
  Pd: '#006985', Ag: '#c0c0c0', Cd: '#ffd98f', In: '#a67573', Sn: '#668080', Sb: '#9e63b5', Te: '#d47a00', Xe: '#429eb0', Cs: '#57178f',
  Ba: '#00c900', La: '#70d4ff', Hf: '#4dc2ff', Ta: '#4da6ff', W: '#2194d6', Re: '#267dab', Os: '#266696', Ir: '#175487', Pt: '#d0d0e0',
  Au: '#ffd123', Hg: '#b8b8d0', Tl: '#a6544d', Pb: '#575961', Bi: '#9e4fb5', U: '#008fff',
};
export const colorFor = el => COL[el] || MORE[el] || '#c3a6d9';
// p 오비탈 로브: 위상 +는 파랑, −는 주황
export const LOBE = { pos: 'hsl(214, 85%, 58%)', neg: 'hsl(24, 92%, 58%)' };
