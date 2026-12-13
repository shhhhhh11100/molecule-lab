import * as M from '../src/engine/index.js';

export default async function ({ ok }) {
  const cases = [['H', 'H', 0, 1, 0], ['He', 'He', 0, 0, 0], ['Li', 'Li', 0, 1, 0], ['B', 'B', 0, 1, 2], ['C', 'C', 0, 2, 0], ['N', 'N', 0, 3, 0], ['O', 'O', 0, 2, 2], ['O', 'O', -1, 1.5, 1],
    ['O', 'O', 1, 2.5, 1], ['F', 'F', 0, 1, 0], ['Ne', 'Ne', 0, 0, 0], ['N', 'O', 0, 2.5, 1], ['C', 'O', 0, 3, 0], ['C', 'N', -1, 3, 0], ['N', 'O', 1, 3, 0]];
  for (const [a, b, q, order, unpaired] of cases) {
    const r = M.diatomic(a, b, q);
    ok(r && r.order === order && r.unpaired === unpaired, `${a}${b}${q}: ${r && r.order}/${r && r.unpaired}`);
  }
  ok(M.diatomic('H', 'F', 0) === null, 'rows 1 and 2 not mixed');
  ok(M.diatomic('B', 'B', 0).mixing && !M.diatomic('O', 'O', 0).mixing, 's-p mixing');
}
