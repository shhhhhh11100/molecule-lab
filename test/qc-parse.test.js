// 계산 결과 파일 읽기(M1): 내용으로 형식 알아보기, 형식별 값(cclib 회귀 데이터·PySCF로 만든 파일), 여러 파일 합치기,
// 줄 끝(CRLF)·확장자 없는 이름, 실패 코드와 영어 문장, 읽은 분자로 v1 기능(분석·이름·저장) 쓰기
// 예제 파일의 출처와 라이선스: test/data/README.md
import { readFileSync } from 'node:fs';
import { fileURLToPath } from 'node:url';
import { dirname, join } from 'node:path';
import * as Q from '../src/qc/index.js';
import { parseCube } from '../src/qc/cube.js';
import { parseMolden } from '../src/qc/molden.js';
import { parseFchk } from '../src/qc/fchk.js';
import { kabsch, rmsdOf } from '../src/qc/align.js';
import * as M from '../src/engine/index.js';
import { en } from '../src/i18n/en.js';
import { fill } from '../src/i18n/index.js';

const root = join(dirname(fileURLToPath(import.meta.url)), 'data');
const read = p => readFileSync(join(root, p), 'utf8');
const near = (a, b, tol) => a != null && b != null && Math.abs(a - b) <= (tol == null ? 1e-6 : tol);
const HANGUL = /[ㄱ-힝]/;
const parse = (p, opt) => Q.parseResult(p.split('/').pop(), read(p), opt);

export default async function ({ ok }) {
  // ---- 형식 알아보기: 확장자가 아니라 내용으로 ----
  const kinds = {
    'cclib/Gaussian16/dvb_gopt.out': 'gaussian', 'cclib/Gaussian16/water_mp2.log': 'gaussian', 'cclib/FChk16/dvb_sp.fchk': 'fchk',
    'cclib/ORCA6.0/dvb_gopt.out': 'orca', 'cclib/XTB6.6.1/dvb_opt/dvb_opt.out': 'xtb', 'cclib/XTB6.6.1/dvb_opt/xtbopt.log': 'xyz',
    'cclib/XTB6.6.1/dvb_ir/g98.out': 'gaussian', 'cclib/XTB6.6.1/dvb_ir/vibspectrum': 'vibspectrum', 'pyscf/h2co_cart.molden': 'molden',
    'pyscf/h2co_esp.cube': 'cube', 'pyscf/nh3_planar_freq.molden': 'molden',
  };
  for (const [p, k] of Object.entries(kinds)) {
    ok(Q.detect(p, read(p)) === k, `detect ${p} → ${Q.detect(p, read(p))}`);
    ok(Q.detect('noname', read(p)) === k, `detect without extension ${p}`);
  }
  ok(Q.detect('a.xyz', '3\nwater\nO 0 0 0\nH 0 0.96 0\nH 0.93 -0.24 0\n') === 'xyz' && Q.parseResult('a.xyz', '3\nwater\nO 0 0 0\nH 0 0.96 0\nH 0.93 -0.24 0\n') === null, 'one-structure XYZ stays a v1 file');
  ok(Q.detect('a.gjf', '%chk=a\n# opt b3lyp/6-31g(d)\n\nt\n\n0 1\nC 0 0 0\n') === 'gjf', 'gjf');

  // ---- Gaussian ----
  {
    const r = parse('cclib/Gaussian16/dvb_gopt.out');
    ok(r.program === 'Gaussian 16' && r.method === 'B3LYP' && r.basisSet === 'STO-3G' && r.charge === 0 && r.mult === 1, 'gaussian opt header ' + [r.program, r.method, r.basisSet]);
    ok(r.route === '#p b3lyp/sto-3g opt' && r.normal === true, 'gaussian route, normal termination');
    ok(r.atoms.length === 20 && r.frames.length === 5 && r.frames.every(f => f.p && f.p.length === 20), 'gaussian 5 optimization steps');
    ok(near(r.frames[0].e, -382.294279, 1e-5) && near(r.energy.total, -382.308266602, 1e-8), 'gaussian step energies');
    ok(r.opt && r.opt.done && r.opt.converged, 'gaussian optimization converged');
    const last = r.frames[4].conv, first = r.frames[0].conv;
    ok(last.length === 4 && last.every(c => c.ok) && first.some(c => !c.ok) && last.every(c => c.thr > 0), 'gaussian convergence table');
    ok(near(r.charges.mulliken[0], -0.004504) && r.charges.mulliken.length === 20, 'gaussian Mulliken charges');
    ok(r.orbitals.alpha.length === 60 && Q.summary(r).homo.n === 35 && near(Q.summary(r).homo.e, -0.15308), 'gaussian orbital energies, HOMO 35');
  }
  {
    const r = parse('cclib/Gaussian16/dvb_ir.out');
    ok(r.opt === null && r.stationary === true, 'gaussian freq job is not an optimization (stationary point check)');
    ok(r.vib.freq.length === 54 && near(r.vib.freq[0], 53.1981) && near(r.vib.ir[0], 0.0342) && near(r.vib.redMass[0], 3.2266), 'gaussian 54 modes, first 53.1981 cm-1');
    ok(r.vib.modes.length === 54 && r.vib.modes[0].length === 60 && near(r.vib.modes[0][2], -0.08074, 1e-5), 'gaussian HP normal modes');
    ok(r.vib.sym[0] === 'AU' && near(r.energy.zpeCorr, 0.177132) && near(r.energy.g, -382.164915), 'gaussian symmetry labels and thermochemistry');
    ok(r.charges.apt && near(r.charges.apt[0], 0.02151), 'gaussian APT charges');
  }
  {
    // opt 다음 freq를 한 파일에 이어 쓴 Link1 작업(--Link1--): 같은 구조는 한 단계, 최적화는 그대로, 정상 종료 두 번
    const r = Q.parseResult('dvb_opt_freq.log', read('cclib/Gaussian16/dvb_gopt.out') + read('cclib/Gaussian16/dvb_ir.out'));
    ok(r.frames.length === 5 && r.opt && r.opt.converged && r.stationary == null, 'gaussian Link1 opt+freq: 5 steps, optimization kept');
    ok(r.vib && r.vib.freq.length === 54 && r.vib.modes.length === 54 && r.normal === true && !r.warnings.length, 'gaussian Link1 opt+freq: 54 modes, normal termination');
    ok(r.route === '#p b3lyp/sto-3g opt' && r.method === 'B3LYP' && r.basisSet === 'STO-3G', 'gaussian Link1: route of the first job');
  }
  {
    const r = parse('cclib/Gaussian16/water_mp2.log');
    ok(r.method === 'MP2' && near(r.energy.scf, -74.9643287914, 1e-9) && near(r.energy.mp2, -75.002282127454, 1e-11) && r.energy.total === r.energy.mp2, 'gaussian MP2 energy');
    ok(near(r.dipole.v[2], -1.5994) && near(r.dipole.tot, 1.5994), 'gaussian dipole (Debye)');
    ok(r.atoms[0].el === 'O' && near(r.atoms[0].p[2], 0.119159), 'gaussian standard orientation');
  }
  // ---- fchk ----
  {
    const r = parse('cclib/FChk16/dvb_sp.fchk');
    ok(r.basis.nbf === 60 && r.basis.shells.length === 40 && r.mo.alpha.C.length === 3600, 'fchk STO-3G basis (SP shells split) and MO coefficients');
    ok(near(r.energy.total, -382.3082666020143, 1e-10) && r.orbitals.alpha.filter(o => o.occ > 0).length === 35, 'fchk energy and occupations');
    ok(r.frames.length === 5 && near(r.frames[0].e, -382.294279, 1e-5), 'fchk optimization history');
    ok(r.density && r.density.length === 60 * 61 / 2, 'fchk total density (lower triangle)');
  }
  {
    const r = parse('cclib/FChk16/dvb_ir.fchk');
    ok(r.vib.freq.length === 54 && near(r.vib.freq[0], 53.1980918, 1e-6) && near(r.vib.ir[2], 0.372723193, 1e-8), 'fchk frequencies and IR');
    ok(r.vib.modes[0].length === 60 && near(r.vib.modes[0][2], -0.0807382603, 1e-9), 'fchk normal modes');
  }
  {
    const r = parse('cclib/FChk16/C_bigbasis.fchk');
    const ls = r.basis.shells.map(s => s.l), pure = r.basis.shells.filter(s => s.pure).length;
    ok(r.basis.nbf === 80 && Math.max(...ls) === 4 && pure === r.basis.shells.filter(s => s.l >= 2).length, 'fchk aug-cc-pVQZ: pure d, f, g shells, 80 functions');
  }
  {
    const r = parse('cclib/FChk16/Mo4OCl4-sp.fchk');
    ok(r.atoms[0].el === 'Mo' && r.charge === -2 && r.basis.nbf === 43, 'fchk with Mo and ECP');
    ok(r.zeff && r.zeff[0] < 42, 'fchk effective nuclear charge (ECP) ' + (r.zeff && r.zeff[0]));
    ok(near(r.dipole.v[1], 0.420006 * Q.DEBYE, 1e-5), 'fchk dipole (a.u. → Debye)');
  }
  // ---- ORCA ----
  {
    const r = parse('cclib/ORCA6.0/dvb_gopt.out');
    ok(r.program === 'ORCA' && r.version === '6.0.0' && r.method === 'B3LYP' && r.basisSet === 'STO-3G', 'orca header ' + [r.version, r.method, r.basisSet]);
    ok(r.frames.length === 4 && near(r.energy.total, -382.055133399486, 1e-10) && r.opt.converged && r.normal, 'orca optimization');
    ok(near(r.charges.mulliken[0], -0.004435) && near(r.charges.loewdin[0], 0.003715), 'orca Mulliken and Löwdin charges');
    ok(r.frames[1].conv.some(c => c.key === 'dE') && r.frames[2].conv.filter(c => c.key !== 'dE').every(c => c.ok) && !r.frames[2].conv.find(c => c.key === 'dE').ok, 'orca convergence table (converged by gradient and step; energy change not met)');
    ok(Q.summary(r).homo.n === 35 && r.orbitals.alpha.length === 46, 'orca orbitals (only 10 virtual printed)');
  }
  {
    const r = parse('cclib/ORCA6.0/dvb_ir.out');
    ok(r.vib.freq.length === 54 && near(r.vib.freq[0], 43.87) && near(r.vib.ir[0], 0.03) && r.vib.modes.length === 54, 'orca frequencies, IR, normal modes');
    ok(r.vib.sym[0] === 'Au' && near(r.energy.zpeCorr, 0.17701463, 1e-8), 'orca irreps and ZPE');
  }
  // ---- xtb ----
  {
    const r = parse('cclib/XTB6.6.1/dvb_opt/dvb_opt.out');
    ok(r.program === 'xtb' && r.version === '6.6.1' && r.method === 'GFN2-xTB', 'xtb header');
    ok(r.frames.length === 6 && near(r.frames[0].gnorm, 0.088051, 1e-6) && near(r.energy.total, -26.438242468348, 1e-10), 'xtb optimization cycles');
    ok(r.atoms.length === 20 && r.atoms[0].el === 'C' && r.atoms[0].z === 6, 'xtb final structure');
    ok(near(r.charges.gfn[0], 0.013) && Q.summary(r).homo.n === 25 && near(r.gapEV, 3.018288, 1e-5), 'xtb charges, HOMO, gap');
  }
  {
    // xtb 화면 출력 + xtbopt.log: 단계 좌표는 log에서, 기울기·전하·오비탈은 화면 출력에서
    const { res, extra } = Q.mergeResults([parse('cclib/XTB6.6.1/dvb_opt/dvb_opt.out'), parse('cclib/XTB6.6.1/dvb_opt/xtbopt.log')]);
    ok(!extra.length && res.frames.length === 6 && res.frames.every(f => f.p) && near(res.frames[0].gnorm, 0.088051, 1e-6), 'merge xtb output + xtbopt.log');
    ok(res.files.length === 2 && res.charges.gfn && res.orbitals && res.opt.converged, 'merge keeps charges, orbitals, convergence');
  }
  {
    const { res } = Q.mergeResults([parse('cclib/XTB6.6.1/dvb_ir/dvb_ir.out'), parse('cclib/XTB6.6.1/dvb_ir/g98.out'), parse('cclib/XTB6.6.1/dvb_ir/vibspectrum')]);
    ok(res.format === 'xtb' && res.atoms.length === 20 && res.vib.freq.length === 54 && res.vib.modes && res.vib.modes.length === 54, 'merge xtb hessian output + g98.out + vibspectrum');
    ok(!res.warnings.some(w => w.code === 'needGeometry') && near(res.energy.g, -26.31099964, 1e-7), 'merged result has geometry and free energy');
  }
  {
    const r = parse('cclib/XTB6.6.1/dvb_ir/vibspectrum');
    ok(r.vib.freq.length === 54 && near(r.vib.ir[r.vib.freq.indexOf(3131.42)], 102.62223, 1e-5) && r.warnings.some(w => w.code === 'needGeometry'), 'xtb vibspectrum alone asks for geometry');
  }
  // ---- Molden ----
  {
    const r = parse('pyscf/h2co_cart.molden'), ref = JSON.parse(read('pyscf/h2co_ref.json'));
    ok(r.program === 'PySCF' && r.version === '2.15.1' && r.atoms.map(a => a.el).join('') === 'COHH', 'molden atoms and program');
    ok(r.basis.nbf === ref.nao && r.basis.shells.every(s => !s.pure), 'molden Cartesian basis (6D 10F) ' + r.basis.nbf);
    ok(Q.summary(r).homo.n === ref.homo && near(r.orbitals.alpha[0].e, ref.mo_energy[0], 1e-6), 'molden MO energies, HOMO');
  }
  {
    const r = parse('pyscf/basis_sph.molden'), c = parse('pyscf/basis_cart.molden');
    ok(r.basis.nbf === 43 && r.basis.shells.some(s => s.l === 4 && s.pure) && c.basis.nbf === 55, 'molden spherical (5D 7F 9G) and Cartesian (6D 10F 15G) flags');
  }
  {
    const r = parse('pyscf/oh_uhf.molden'), ref = JSON.parse(read('pyscf/oh_uhf_ref.json'));
    ok(r.mo.beta && r.orbitals.beta.length === 16 && r.orbitals.alpha.filter(o => o.occ > 0.5).length === ref.nalpha && r.orbitals.beta.filter(o => o.occ > 0.5).length === ref.nbeta, 'molden UHF alpha and beta');
  }
  {
    const r = parse('pyscf/nh3_planar_freq.molden'), ref = JSON.parse(read('pyscf/nh3_planar_ref.json'));
    ok(r.vib.freq.length === 6 && near(r.vib.freq[0], ref.freq_cm[0], 1e-3) && r.vib.freq[0] < 0 && near(r.vib.ir[0], ref.ir_km_mol[0], 1e-3), 'molden frequencies with an imaginary mode');
    ok(r.vib.modes.length === 6 && r.vib.modes[0].length === 12 && Q.summary(r).nImag === 1, 'molden normal modes');
  }
  // ---- cube ----
  {
    const r = parse('pyscf/h2co_esp.cube'), d = parse('pyscf/h2co_density.cube'), h = parse('pyscf/h2co_homo.cube');
    ok(r.grids.length === 1 && r.grids[0].kind === 'potential' && d.grids[0].kind === 'density' && h.grids[0].kind === 'orbital', 'cube kinds from the comment line');
    ok(r.grids[0].n.join() === '16,16,16' && r.grids[0].values.length === 4096 && r.atoms.length === 4, 'cube size and atoms');
    const g = d.grids[0];
    let s = 0; for (const v of g.values) s += v;
    const vol = g.axes[0][0] * g.axes[1][1] * g.axes[2][2];
    ok(s * vol > 10 && s * vol < 17, 'density cube integrates to about 16 electrons on a coarse grid · ' + (s * vol).toFixed(2));
    // Å로 적힌 cube(점 수가 음수)와 MO 여러 개
    const txt = 'title\nMO\n -1  0.0 0.0 0.0\n-2 0.5 0 0\n-2 0 0.5 0\n-2 0 0 0.5\n 1 1.0 0 0 0\n 2 7 8\n' + Array.from({ length: 16 }, (_, i) => (i % 2 ? -1 : 1) * (i + 1) * 1e-3).join(' ') + '\n';
    const m = parseCube(txt, 'x.cube');
    ok(m.grids.length === 2 && m.grids[0].mo === 7 && m.grids[1].mo === 8 && near(m.grids[0].values[1], 0.003) && near(m.grids[0].axes[0][0], 0.5 / Q.BOHR), 'cube in Å with two MOs');
  }
  // ---- 좌표계: 앞 단계는 마지막 구조에 겹쳐 두고, 다른 방향으로 적힌 덧붙임 파일은 돌려서 합친다 ----
  {
    const r = parse('cclib/Gaussian16/dvb_gopt.out'), last = r.frames[r.frames.length - 1].p;
    ok(r.frames.slice(0, -1).every(f => Math.abs(kabsch(f.p, last).rmsd - rmsdOf(f.p, last)) < 1e-6), 'optimization steps are superposed on the final structure');
    ok(r.atoms.every((a, i) => a.p.every((x, d) => x === last[i][d])), 'final structure is never moved');
    // cube를 일부러 돌리고 옮긴 뒤 Molden과 합치면 격자가 Molden 좌표계로 돌아온다
    const T0 = { R: [[0.36, 0.48, -0.8], [-0.8, 0.6, 0], [0.48, 0.64, 0.6]], cp: [0, 0, 0], cq: [1.5, -0.7, 2.2] };
    const cube = parse('pyscf/h2co_homo.cube'), g0 = cube.grids[0], moved = Q.moveResult(parse('pyscf/h2co_homo.cube'), T0);
    ok(Math.abs(moved.grids[0].origin[0] - g0.origin[0]) > 0.1, 'test cube was really moved');
    const { res, extra } = Q.mergeResults([parse('pyscf/h2co_cart.molden'), moved]);
    const back = res.grids[0];
    ok(!extra.length && back.origin.every((x, d) => near(x, g0.origin[d], 1e-6)) && back.axes.every((a, k) => a.every((x, d) => near(x, g0.axes[k][d], 1e-9))), 'rotated cube is moved back onto the Molden frame');
    // 구조가 다른 cube는 합치지 않는다
    const bent = parse('pyscf/h2co_homo.cube'); bent.atoms[2].p[1] += 0.15;
    const m2 = Q.mergeResults([parse('pyscf/h2co_cart.molden'), bent]);
    ok(m2.extra.length === 1 && m2.extra[0].why === 'geomDiffers' && !m2.res.grids.length, 'cube from another geometry is not merged');
    // 원자 수를 아는 결과(전하)에 원자 수가 다른 파일은 합치지 않는다
    const xb = parse('cclib/XTB6.6.1/dvb_opt/dvb_opt.out'); xb.atoms = null; xb.frames.forEach(f => { f.p = null; });
    const m3 = Q.mergeResults([xb, parse('pyscf/h2co_homo.cube')]);
    ok(Q.atomCount(xb) === 20 && m3.extra.length === 1 && !m3.res.atoms, 'file with another atom count is not merged into a result without coordinates');
  }
  // ---- 줄 끝 CRLF ----
  {
    const crlf = p => read(p).replace(/\r?\n/g, '\r\n');
    const a = Q.parseResult('x', crlf('cclib/Gaussian16/water_mp2.log')), b = Q.parseResult('x', crlf('pyscf/h2co_cart.molden')), c = Q.parseResult('x', crlf('cclib/FChk16/Mo4OCl4-sp.fchk'));
    ok(near(a.dipole.v[2], -1.5994) && b.basis.nbf === 34 && c.basis.nbf === 43, 'CRLF files read the same');
  }
  // ---- 실패: 코드가 있고, 영어 문장이 깨끗하다 ----
  {
    const bad = [], seen = new Set();
    const expect = (f, code, what) => {
      try { f(); bad.push(what + ': did not throw'); } catch (e) {
        if (e.code !== code) { bad.push(`${what}: ${e.code} ≠ ${code} (${e.message})`); return; }
        seen.add(code);
        const v = en['eng.' + code], s = v == null ? '' : typeof v === 'function' ? v(e.params || {}, 'en') : fill(v, e.params);
        if (!s || s.includes('{') || HANGUL.test(s)) bad.push(`${what}: English "${s}"`);
        if (!HANGUL.test(e.message)) bad.push(what + ': Korean message missing');
      }
    };
    expect(() => Q.parseResult('a.txt', '   \n'), 'qcEmpty', 'empty');
    expect(() => Q.parseResult('a.txt', 'hello world\nthis is text\n'), 'qcUnknown', 'unknown');
    expect(() => Q.parseResult('a.log', ' Entering Gaussian System, Link 0=g16\n Gaussian 16:  ES64L-G16RevA.03\n'), 'qcNoAtoms', 'gaussian without coordinates');
    expect(() => Q.parseResult('a.out', '                                 * O   R   C   A *\n Program Version 6.0.0\n'), 'qcNoAtoms', 'orca without coordinates');
    expect(() => Q.parseResult('a.out', '      |                           x T B                          |\n'), 'qcBadFile', 'xtb without content');
    expect(() => Q.parseResult('vibspectrum', '$vibrational spectrum\n#  mode   symmetry  wave number  IR intensity  selection rules\n$end\n'), 'qcNoFreq', 'vibspectrum without modes');
    expect(() => Q.parseResult('a.molden', '[Molden Format]\n[Title]\n\n'), 'qcNoAtoms', 'molden without atoms');
    expect(() => parseMolden('[Atoms] AU\nC 1 6 0 0 0\n', 'a.molden'), 'qcNotMolden', 'not molden');
    expect(() => Q.parseResult('a.molden', '[Molden Format]\n[Atoms] AU\nC 1 6 0 0 0\n[GTO]\n1 0\n h 1 1.00\n 1.0 1.0\n\n'), 'qcShell', 'h shell');
    expect(() => Q.parseResult('a.molden', '[Molden Format]\n[Atoms] AU\nC 1 6 0 0 0\n[GTO]\n s 1 1.00\n 1.0 1.0\n\n'), 'qcBadMolden', 'GTO without atom line');
    const fch = read('cclib/FChk16/Mo4OCl4-sp.fchk');
    expect(() => parseFchk(fch.slice(0, fch.indexOf('Alpha MO coefficients') + 300), 'a.fchk'), 'qcBadFchk', 'fchk cut in the middle');
    expect(() => parseFchk(fch.replace(/Number of basis functions\s+I\s+43/, 'Number of basis functions                  I               44'), 'a.fchk'), 'qcBasisCount', 'fchk basis count');
    expect(() => parseCube('t\nt\n 1 0 0\n', 'a.cube'), 'qcBadCube', 'cube header');
    expect(() => parseCube(read('pyscf/h2co_esp.cube').slice(0, 2000), 'a.cube'), 'qcCubeSize', 'cube values cut');
    expect(() => Q.parseResult('t.xyz', '2\na\nC 0 0 0\nO 0 0 1.2\n2\nb\nC 0 0 0\n'), 'qcTraj', 'trajectory cut');
    expect(() => Q.parseResult('t.xyz', '2\na\nC 0 0 0\nO 0 0 1.2\n2\nb\nC 0 0 0\nN 0 0 1.2\n'), 'qcTrajMix', 'trajectory atoms differ');
    ok(!bad.length, `qc failures carry codes with clean English (${seen.size}) · ` + bad.join(' | '));
  }
  // ---- 읽은 분자로 v1 기능: 분석, 이름, 저장, 금속 원소 ----
  {
    const r = parse('cclib/Gaussian16/dvb_gopt.out'), m = Q.resultMol(r), an = M.analyze(m);
    ok(m.atoms.length === 20 && m.bonds.length === 20 && an.formula.hill === 'C10H10', 'result → v1 molecule (divinylbenzene) ' + an.formula.hill + ' ' + m.bonds.length);
    ok(an.groups.some(g => g.key === 'benzene') && an.name && (an.name.ok || an.name.code), 'v1 analysis and name (or a coded reason) on a loaded result · ' + (an.name && (an.name.ko || an.name.code)));
    ok(M.fromXYZ(M.toXYZ(m, 't')).atoms.length === 20 && /C\s/.test(M.toMOL(m, 't')) && /^#/m.test(M.toGJF(m, {})), 'v1 save formats work on a loaded result');
  }
  {
    const r = parse('cclib/FChk16/Mo4OCl4-sp.fchk'), m = Q.resultMol(r), an = M.analyze(m);
    ok(m.atoms[0].el === 'Mo' && an.formula.hill === 'Cl4MoO' && Math.abs(an.formula.mass - 253.75) < 0.01, 'metal from the periodic table: formula and mass ' + an.formula.hill + ' ' + an.formula.mass.toFixed(2));
    ok(m.bonds.filter(b => b.a === 0 || b.b === 0).length === 5, 'Mo bonds from covalent radii');
    ok(M.electrons(m) === 42 + 8 + 4 * 17 && /Mo\s/.test(M.toXYZ(m, 't')), 'electron count and XYZ with Mo');
    ok(M.fromXYZ('1\nt\nCa 0 0 0\n').atoms[0].el === 'Ca' && M.fromXYZ('1\nt\nCL 0 0 0\n').atoms[0].el === 'Cl', 'XYZ reads any element symbol');
  }
}
