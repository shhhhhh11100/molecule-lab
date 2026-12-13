import * as M from '../src/engine/index.js';
import { LIB } from '../src/data/library.js';

const sec = c => LIB.find(g => g.sec === c).items;
const by = (c, en) => sec(c).find(i => i.en.startsWith(en));
const load = it => { const m = M.fromSmiles(it.s); return it.chair ? M.relaxedChair(m) : m; };
const rs = m => M.stereoLabels(m).centers.map(c => c.rs).sort().join('');

export default async function ({ ok }) {
  for (const g of LIB.filter(g => /^[A-Z]/.test(g.sec))) for (const it of g.items) {
    const m = load(it);
    const A = M.adj(m);
    ok(m.atoms.every((a, i) => M.usedValence(m, A, i) === M.valence(a) || m.atoms[i].el === 'S'), `${it.en}: 원자가`);
    ok(m.atoms.every(a => a.p.every(Number.isFinite)), `${it.en}: 좌표`);
    // SMILES에 적은 배열이 3D에 그대로
    const { chiral } = M.parseSmiles(it.s);
    ok(chiral.every(c => Math.sign(M.parity(m, c.c, c.nb)) === c.s), `${it.en}: @ 배열 유지`);
  }
  for (const it of sec('AA')) {
    if (it.en.startsWith('glycine')) { ok(rs(load(it)) === '', 'Gly'); continue; }
    const want = /cysteine/.test(it.en) ? 'R' : /isoleucine/.test(it.en) ? 'SS' : /threonine/.test(it.en) ? 'RS' : 'S';
    ok(rs(load(it)) === want, `${it.en}: ${rs(load(it))} ≠ ${want}`);
  }
  for (const [en, want] of [['D-glyceraldehyde', 'R'], ['D-ribose', 'RRR'], ['2-deoxy', 'RS'], ['D-glucose', 'RRRS'], ['D-mannose', 'RRSS'], ['D-galactose', 'RRSS'], ['D-fructose', 'RRS'], ['β-D', 'RRRSS'], ['α-D', 'RRSSS']])
    ok(rs(load(by('CHO', en))) === want, `${en}: ${rs(load(by('CHO', en)))} ≠ ${want}`);
  // β-글루코스는 큰 치환기가 모두 적도
  {
    const m = load(by('CHO', 'β-D')), r = M.rings(m).find(x => x.length === 6);
    ok(M.chairSites(m, r).every(s => s.subs.every(x => !x.axial || x.label === 'H')), 'β-glucose all equatorial');
  }
  ok(rs(load(by('Rx', 'penicillin'))) === 'RRS', 'penicillin G (2S,5R,6R): ' + rs(load(by('Rx', 'penicillin'))));
  ok(rs(load(by('Rx', 'vitamin'))) === 'RS', 'ascorbic acid: ' + rs(load(by('Rx', 'vitamin'))));
  ok(rs(load(by('SN', 'SN2 step 1'))) === 'S' && rs(load(by('SN', 'SN2 step 2'))) === 'R', 'SN2 inversion');
  ok(M.relation(load(by('Add', 'Br₂ addition 2')), M.fromSmiles('Br[C@H]1CCCC[C@@H]1Br')) === 'enantiomer', 'trans dibromide is chiral');
  // 도감 전체: 2D 구조식으로 갔다 와도 같은 분자, 점군·공명 카드가 터지지 않음
  const bad = [];
  for (const g of LIB) for (const it of g.items) {
    const m = load(it);
    try {
      const r = M.relation(m, M.from2D(M.depict(m)));
      if (r !== 'same') bad.push(`${it.en}: ${r}`);
      M.pointGroup(m); M.resonance(m); M.stereoSummary(m); M.analyze(m);
    } catch (e) { bad.push(`${it.en}: ${e.message}`); }
  }
  ok(!bad.length, '2D 왕복 · ' + bad.join(' | '));
  // 중심마다의 값 (SMILES에 적힌 원자 순서. 라벨을 정렬하면 부분입체를 가리지 못한다)
  for (const [c, en, want] of [['Rx', 'penicillin', { 4: 'R', 5: 'R', 19: 'S' }], ['Rx', 'vitamin', { 2: 'S', 4: 'R' }], ['AA', 'L-threonine', { 1: 'R', 2: 'S' }],
    ['AA', 'L-isoleucine', { 2: 'S', 4: 'S' }], ['CHO', 'D-glucose (', { 2: 'R', 4: 'S', 6: 'R', 8: 'R' }]]) {
    const got = Object.fromEntries(M.stereoLabels(load(by(c, en))).centers.map(x => [x.i, x.rs]));
    ok(JSON.stringify(got) === JSON.stringify(want), `${en}: ${JSON.stringify(got)}`);
  }
}
