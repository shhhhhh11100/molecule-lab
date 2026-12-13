/* mo.js — 1·2주기 이원자 분자의 MO 채우기 (원자가 전자, 교과서의 정성적 도표)
   s–p 혼합: B₂·C₂·N₂처럼 가벼운 쪽은 π₂p가 σ₂p보다 낮고, O₂·F₂·Ne₂는 σ₂p가 낮다.
   이핵 분자는 원자가 전자가 10개 이하면 혼합이 있는 순서를 쓴다 (CO, CN⁻, NO⁺). NO(11개)는 두 순서 모두 결합 차수·홑전자가 같다. */
export const MO_ELEMENTS = ['H', 'He', 'Li', 'Be', 'B', 'C', 'N', 'O', 'F', 'Ne'];
const VALENCE = { H: 1, He: 2, Li: 1, Be: 2, B: 3, C: 4, N: 5, O: 6, F: 7, Ne: 8 };
const period = el => (el === 'H' || el === 'He' ? 1 : 2);
const L = (id, label, deg, bonding, y) => ({ id, label, deg, bonding, y });

export function diatomic(a, b, charge) {
  charge = charge || 0;
  if (!VALENCE[a] || !VALENCE[b] || period(a) !== period(b)) return null;   // 1주기와 2주기를 섞으면 이 도표로 그릴 수 없다
  const electrons = VALENCE[a] + VALENCE[b] - charge;
  if (electrons < 0) return null;
  let levels, mixing = null;
  if (period(a) === 1) levels = [L('s1', 'σ1s', 1, 1, 0), L('s1a', 'σ*1s', 1, -1, 2)];
  else {
    mixing = a === b ? !['O', 'F', 'Ne'].includes(a) : electrons <= 11;
    const s2p = L('sp', 'σ2p', 1, 1, mixing ? 4.2 : 3.4), p2p = L('pp', 'π2p', 2, 1, mixing ? 3.4 : 4.2);
    levels = [L('s2', 'σ2s', 1, 1, 0), L('s2a', 'σ*2s', 1, -1, 1.6), ...(mixing ? [p2p, s2p] : [s2p, p2p]), L('ppa', 'π*2p', 2, -1, 5.8), L('spa', 'σ*2p', 1, -1, 7)];
  }
  const capacity = levels.reduce((s, l) => s + 2 * l.deg, 0);
  if (electrons > capacity) return null;
  let left = electrons;
  for (const l of levels) {
    l.n = Math.min(left, 2 * l.deg); left -= l.n;
    // 훈트 규칙: 겹친 궤도에는 하나씩 먼저
    l.orbitals = Array.from({ length: l.deg }, (_, i) => (l.n > l.deg + i ? 2 : l.n > i ? 1 : 0));
  }
  const bonding = levels.reduce((s, l) => s + (l.bonding > 0 ? l.n : 0), 0), anti = electrons - bonding;
  const unpaired = levels.reduce((s, l) => s + l.orbitals.filter(x => x === 1).length, 0);
  return { a, b, charge, electrons, levels, mixing, bonding, anti, order: (bonding - anti) / 2, unpaired, paramagnetic: unpaired > 0, valence: [VALENCE[a], VALENCE[b]] };
}
// 결합 길이(pm)와 결합 에너지(kJ/mol) 참고값 (줌달·CRC의 반올림 값)
export const DIATOMIC_DATA = {
  'H2': [74, 432], 'H2+': [106, 256], 'Li2': [267, 105], 'B2': [159, 290], 'C2': [124, 602], 'N2': [110, 942], 'N2+': [112, 841],
  'O2': [121, 495], 'O2+': [112, 643], 'O2-': [134, 395], 'O2^2-': [149, null], 'F2': [142, 154], 'CO': [113, 1072], 'NO': [115, 630], 'NO+': [106, null], 'CN-': [117, null],
};
