import * as M from '../src/engine/index.js';

const mol = s => M.fromSmiles(s);

export default async function ({ ok }) {
  // Newman: 뷰테인의 가운데 결합
  {
    const m = mol('CCCC'), k = M.newmanBonds(m).find(i => { const b = m.bonds[i]; return [b.a, b.b].sort().join() === '1,2'; });
    ok(k != null, 'butane central bond');
    const seen = [];
    for (let t = 0; t < 6; t++) { seen.push(M.newman(m, k).conf); M.rotateBond(m, k, 60); }
    ok(seen.filter(c => c === 'anti').length === 1 && seen.filter(c => c === 'gauche').length === 2 && seen.filter(c => c === 'syn').length === 1 && seen.filter(c => c === 'eclipsed').length === 2, 'butane conformers ' + seen);
    const n = M.newman(m, k);
    ok(n.front[0].label === 'CH₃' && n.back[0].label === 'CH₃' && n.front.length === 3, 'CH₃ on both ends');
  }
  // 치환기 이름
  {
    const lab = s => { const m = mol(s), A = M.adj(m); return M.groupLabel(m, A, 1, 0); };
    for (const [s, want] of [['CCC', 'C₂H₅'], ['CC(C)C', 'CH(CH₃)₂'], ['CC(C)(C)C', 'C(CH₃)₃'], ['CC(=O)O', 'COOH'], ['CC=O', 'CHO'], ['COC', 'OCH₃'], ['Cc1ccccc1', 'C₆H₅'], ['CO', 'OH'], ['CC(=O)OC', 'COOCH₃']]) ok(lab(s) === want, `${s}: ${lab(s)} ≠ ${want}`);
  }
  // 의자형: 축 6 + 적도 6, 뒤집으면 모두 바뀌고 R/S는 그대로
  for (const s of ['C1CCCCC1', 'CC1CCCCC1', 'C[C@H]1CCCC[C@H]1O', 'C[C@@H]1CC[C@H](Cl)CC1', 'CC(C)(C)C1CCCCC1']) {
    const m = mol(s), r = M.analyze(m).rings[0];
    ok(r.shape && r.shape.key === 'chair', s + ' chair');
    const a = M.chairSites(m, r.atoms), f = M.ringFlip(m, r.atoms);
    ok(a.every(x => x.subs.filter(y => y.axial).length === 1 && x.subs.length === 2), s + ': 자리마다 축 1개');
    const before = M.stereoLabels(m).centers.map(c => c.rs).join('');
    M.clean(f);
    const b = M.chairSites(f, r.atoms);
    ok(M.ringShape(f, r.atoms).key === 'chair', s + ': 뒤집어도 의자형');
    const swapped = a.every((x, i) => x.subs.every(y => { const z = b[i].subs.find(q => q.j === y.j); return z && z.axial !== y.axial && z.up === y.up; }));
    ok(swapped, s + ': 축↔적도, 위/아래 유지');
    ok(M.stereoLabels(f).centers.map(c => c.rs).join('') === before, s + ': R/S 유지');
    ok(M.relation(m, f) === 'same', s + ': 같은 분자');
  }
  {
    const m = mol('CC1CCCCC1'), r = M.analyze(m).rings[0];
    const e = [M.axialStrain(M.chairSites(m, r.atoms)).sum, M.axialStrain(M.chairSites(M.ringFlip(m, r.atoms), r.atoms)).sum].sort();
    ok(e[0] === 0 && e[1] === 1.74, 'methylcyclohexane A value ' + e);
    ok(Math.abs(M.population(1.74) - 0.95) < 0.01, '95% equatorial');
  }
}
