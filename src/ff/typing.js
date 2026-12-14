/* ff/typing.js — MMFF94 원자 형식과 부분 전하
   RDKit(GraphMol/ForceFieldHelpers/MMFF/AtomTyper.cpp, GraphMol/Aromaticity.cpp setMMFFAromaticity, BSD-3-Clause)의
   규칙을 앱이 만들 수 있는 원소(H C N O F P S Cl Br I)에 맞춰 옮겼다. 순서와 조건은 RDKit과 같게 두었다(검사: test/mmff.test.js).
   입력은 앱 분자 { atoms: [{ el, q }], bonds: [{ a, b, o }] } (수소가 모두 원자로 있어야 한다).
   방향족 결합(1.5)은 MOL 저장과 같은 케쿨레 구조(engine/io.js kekule)로 바꾼 뒤 MMFF 방향족 규칙으로 다시 판정한다.
   perceive(m) → { n, el, z, q, nb, bo, arom, aromBond, rings, types, fchg, pchg, bondType(i,j), ... } */
import { kekule } from '../engine/io.js';
import { adj } from '../engine/mol.js';
import { rings as sssr } from '../engine/rings.js';
import { engineError } from '../engine/errors.js';
import { prop, pbci, chgParams, AROM_TYPES } from './params.js';

const ZOF = { H: 1, C: 6, N: 7, O: 8, F: 9, P: 15, S: 16, Cl: 17, Br: 35, I: 53 };
const AROM = 4;   // 방향족 결합 표시(케쿨레 1·2·3 밖)

export function perceive(m0) {
  const n = m0.atoms.length;
  for (const a of m0.atoms) if (!ZOF[a.el]) throw engineError(`${a.el}은(는) MMFF94 역장에서 다룰 수 없는 원소예요`, 'ffElement', { el: a.el });
  const m = kekule(m0);
  if (m.bonds.some(b => b.o === 1.5)) throw engineError('방향족 고리의 이중 결합 위치를 정할 수 없어요', 'ffKekule');
  const A = adj(m), el = m.atoms.map(a => a.el), z = el.map(e => ZOF[e]), q = m.atoms.map(a => a.q || 0);
  const nb = A.map(L => L.map(x => x.j));
  const bmap = new Map();
  m.bonds.forEach((b, k) => { bmap.set(b.a * n + b.b, k); bmap.set(b.b * n + b.a, k); });
  const bo = m.bonds.map(b => b.o);   // 케쿨레 차수, 방향족 판정 뒤 방향족 고리 결합은 AROM
  const bk = (i, j) => { const k = bmap.get(i * n + j); return k === undefined ? -1 : k; };
  const bt = (i, j) => { const k = bk(i, j); return k < 0 ? 0 : bo[k]; };
  const deg = i => nb[i].length;
  // 원자가(결합 차수 합, 케쿨레) — RDKit의 explicit valence + implicit H (수소가 모두 원자로 있으므로 같다)
  const kval = m.bonds.reduce((v, b) => { v[b.a] += b.o; v[b.b] += b.o; return v; }, new Array(n).fill(0));

  // 고리(SSSR): 고리마다 원자 순서가 이어져 있다
  const R = sssr(m, A);
  const nRings = new Array(n).fill(0);
  for (const r of R) for (const i of r) nRings[i]++;
  const inRing = i => nRings[i] > 0;
  const inRingOfSize = (i, s) => R.some(r => r.length === s && r.includes(i));

  // RDKit 혼성(방향족 판정에서 고리의 C·N만 쓴다): 다중 결합이나 비공유 전자쌍의 짝지음으로 sp2
  const hasMulti = i => nb[i].some(j => bt(i, j) >= 2);
  function isSP2(i) {
    let d = 0, t = 0;
    for (const j of nb[i]) { const o = bt(i, j); if (o === 2) d++; else if (o === 3) t++; }
    if (t || d >= 2) return false;               // sp
    if (d === 1) return true;
    if (z[i] === 6) {
      if (q[i] > 0 && deg(i) === 3) return true;   // 탄소 양이온
      if (q[i] < 0 && deg(i) === 3) return nb[i].some(hasMulti);   // 짝진 탄소 음이온
      return false;
    }
    if (z[i] === 7) {
      const lp = (5 - q[i] - kval[i]) / 2;
      return lp >= 1 && deg(i) + lp === 4 && nb[i].some(hasMulti);   // 피롤형 N: 이웃의 다중 결합과 짝짓는다
    }
    return false;
  }

  /* ---- MMFF 방향족 (setMMFFAromaticity) ---- */
  const arom = new Array(n).fill(false), seen = new Array(n).fill(false), ringArom = new Array(R.length).fill(false);
  {
    let allSet = false, nSet = 0, oldSet = -1;
    while (!allSet && R.length && nSet > oldSet) {
      for (let r = 0; r < R.length; r++) {
        const ring = R[r];
        let pi = 0, next = false, nos = false, exo = false;
        for (let j = 0; !next && j < ring.length; j++) {
          const a = ring[j], nx = ring[(j + 1) % ring.length];
          if (z[a] === 7 || z[a] === 8 || (z[a] === 16 && deg(a) === 2)) nos = true;
          if (bt(a, nx) === 2) { pi += 2; continue; }
          if (z[a] !== 6 && !(z[a] === 7 && kval[a] === 4)) continue;
          for (const b of nb[a]) {
            if (ring.includes(b)) continue;
            if (bt(a, b) === 1) continue;
            if (inRing(b) && !seen[b]) { next = true; break; }
            if (bt(a, b) === 2) { if (arom[b]) pi++; else exo = true; }
          }
        }
        if (next) continue;
        let can = true;
        for (const a of ring) { seen[a] = true; if ((z[a] === 6 || z[a] === 7) && !isSP2(a)) can = false; }
        if (!can) continue;
        if (nos && !exo && ring.length % 2) pi += 2;
        if (pi > 2 && (pi - 2) % 4 === 0) { ringArom[r] = true; for (const a of ring) arom[a] = true; }
      }
      oldSet = nSet; nSet = 0; allSet = true;
      for (const ring of R) for (const a of ring) { if (seen[a]) nSet++; else allSet = false; }
    }
  }
  const aromBond = new Array(m.bonds.length).fill(false);
  R.forEach((ring, r) => { if (ringArom[r]) ring.forEach((a, j) => { const k = bk(a, ring[(j + 1) % ring.length]); bo[k] = AROM; aromBond[k] = true; }); });

  /* ---- 고리 소속 (RingMembershipSize): 고리 방향족 = 이어진 원자 사이 결합이 모두 방향족(닫는 결합은 보지 않음) ---- */
  const ringIsArom = R.map(ring => { for (let j = 0; j + 1 < ring.length; j++) if (bt(ring[j], ring[j + 1]) !== AROM) return false; return true; });
  const inAromRingOfSize = (i, s) => R.some((r, k) => r.length === s && ringIsArom[k] && r.includes(i));
  const sameRingOfSize = (s, ...ids) => R.some(r => r.length === s && ids.every(i => r.includes(i)));
  const isNOxide = i => z[i] === 7 && deg(i) >= 3 && nb[i].some(j => z[j] === 8 && deg(j) === 1);

  /* ---- 무거운 원자 형식 (setMMFFHeavyAtomType) ---- */
  const types = new Array(n).fill(0);
  function heavyType(i) {
    const Z = z[i];
    if (arom[i]) {
      if (inAromRingOfSize(i, 5)) {
        const alpha = [], beta = [];
        let sameRing = false;
        if (Z === 6 || Z === 7) {
          const het = x => z[x] === 8 || z[x] === 16 || (z[x] === 7 && deg(x) === 3 && !isNOxide(x));
          for (const a of nb[i]) {
            if (!inAromRingOfSize(a, 5)) continue;
            if (sameRingOfSize(5, i, a) && het(a)) alpha.push(a);
            for (const b of nb[a]) {
              if (b === i || !inAromRingOfSize(b, 5)) continue;
              if (sameRingOfSize(5, i, b) && het(b)) beta.push(b);
            }
          }
          if (alpha.length && beta.length) for (const a of alpha) for (const b of beta) if (sameRingOfSize(5, a, b)) sameRing = true;
        }
        const isOS = x => z[x] === 8 || z[x] === 16;
        const alphaOS = alpha.some(isOS), betaOS = beta.some(isOS);
        if (Z === 6) {
          if (!beta.length) {
            let nN = 0, nF = 0, n5 = 0, n6 = 0;
            for (const a of nb[i]) if (z[a] === 7 && deg(a) === 3) {
              nN++; if (q[a] > 0 && !isNOxide(a)) nF++;
              if (inAromRingOfSize(a, 5)) n5++;
              if (inAromRingOfSize(a, 6)) n6++;
            }
            if ((((nN === 2) && n5) || ((nN === 3) && n5 === 2)) && nF && !n6) return 80;   // CIM+
          }
          if (alpha.length === beta.length) {
            let benz = true, allArom = true;
            for (const a of nb[i]) {
              if (z[a] !== 6 || !inRingOfSize(a, 6)) benz = false;
              if (sameRingOfSize(5, i, a) && !arom[a]) allArom = false;
            }
            if ((!alpha.length && !beta.length && !benz && allArom) || (alpha.length && beta.length && (!sameRing || (!alphaOS && !betaOS)))) return 78;   // C5
          }
          if (alpha.length && (!beta.length || alphaOS)) return 63;   // C5A
          if (beta.length && (!alpha.length || betaOS)) return 64;    // C5B
        } else if (Z === 7) {
          if (isNOxide(i)) return 82;
          if (!alpha.length && !beta.length) return deg(i) === 3 ? 39 : 76;   // NPYL, N5M
          if (deg(i) === 3 && alpha.length !== beta.length) return 81;      // NIM+ 등
          if (alpha.length && (!beta.length || alphaOS)) return 65;          // N5A
          if (beta.length && (!alpha.length || betaOS)) return 66;           // N5B
          if (alpha.length && beta.length) return 79;                        // N5
        } else if (Z === 8) return 59;     // OFUR
        else if (Z === 16) return 44;      // STHI
      }
      if (inAromRingOfSize(i, 6)) {
        if (Z === 6) return 37;
        if (Z === 7) return isNOxide(i) ? 69 : deg(i) === 3 ? 58 : 38;
      }
    }
    switch (Z) {
      case 6: return carbon(i);
      case 7: return nitrogen(i);
      case 8: return oxygen(i);
      case 9: return deg(i) === 1 ? 11 : deg(i) === 0 ? 89 : 0;
      case 15: return deg(i) === 4 ? 25 : deg(i) === 3 ? 26 : deg(i) === 2 ? 75 : 0;
      case 16: return sulfur(i);
      case 17: {
        if (deg(i) === 4 && nb[i].filter(j => z[j] === 8).length === 4) return 77;
        return deg(i) === 1 ? 12 : deg(i) === 0 ? 90 : 0;
      }
      case 35: return deg(i) === 1 ? 13 : deg(i) === 0 ? 91 : 0;
      case 53: return deg(i) === 1 ? 14 : 0;
    }
    return 0;
  }
  function carbon(i) {
    if (deg(i) === 4) return inRingOfSize(i, 3) ? 22 : inRingOfSize(i, 4) ? 20 : 1;
    if (deg(i) === 3) {
      let nN2 = 0, nN3 = 0, nO = 0, nS = 0, dbl = 0;
      for (const a of nb[i]) {
        if (bt(a, i) === 2) dbl = z[a];
        if (deg(a) === 1) { if (z[a] === 8) nO++; else if (z[a] === 16) nS++; }
        else if (z[a] === 7) {
          if (deg(a) === 3) nN3++;
          else if (deg(a) === 2 && bt(a, i) === 2) nN2++;
        }
      }
      if (nN3 >= 2 && !nN2 && dbl === 7) return 57;   // CNN+, CGD+
      if (nO === 2 || nS === 2) return 41;           // CO2M, CS2M
      if (inRingOfSize(i, 4) && dbl === 6) return 30;   // CR4E
      if (dbl === 7 || dbl === 8 || dbl === 15 || dbl === 16) return 3;
      return 2;
    }
    if (deg(i) === 2) return 4;
    if (deg(i) === 1) return 60;
    return 0;
  }
  function nitrogen(i) {
    let nTermO = 0, nso = false;   // isNSO2orNSO3orNCN
    for (const a of nb[i]) {
      if (z[a] === 8 && deg(a) === 1) nTermO++;
      if (kval[i] >= 3 && (z[a] === 15 || z[a] === 16)) {
        const nOsp = nb[a].filter(b => z[b] === 8 && deg(b) === 1).length;
        if (!nso) nso = nOsp >= 2;
      }
    }
    if (deg(i) === 4) return isNOxide(i) ? 68 : 34;
    if (deg(i) === 3) {
      if (kval[i] >= 4) {
        let dCN = false;
        for (const a of nb[i]) if (bt(a, i) === 2) {
          dCN = z[a] === 7 || z[a] === 6;
          if (z[a] === 6) for (const b of nb[a]) { if (!dCN) break; if (b === i) continue; dCN = !(z[b] === 7 && deg(b) === 3); }
        }
        if (nTermO === 1) return 67;
        if (nTermO >= 2) return 45;
        if (dCN) return 54;
      }
      if (kval[i] >= 3) {
        let NCO = false, NCN = false, NGD = false, NNN = false, nbrC = false, nbrBenz = false;
        let dblC = 0, tplC = 0, nN2 = 0, nN3 = 0, nOc = 0, nSc = 0;
        for (const a of nb[i]) {
          if (z[a] === 6) {
            nbrC = true;
            if (arom[a] && inRingOfSize(a, 6)) nbrBenz = true;
            nN2 = 0; nN3 = 0; nOc = 0; nSc = 0;
            let nF = 0, n6 = 0;
            for (const b of nb[a]) {
              const o = bt(a, b);
              if (o === 2 && (z[b] === 8 || z[b] === 16)) NCO = true;
              if (o === 2 || (o === AROM && (z[b] === 6 || (z[b] === 7 && nRings[b] === 1)))) dblC = z[b];
              if (o === 3) tplC = z[b];
              if (z[b] === 7 && deg(b) === 3) {
                if (q[b] === 1) nF++;
                if (inAromRingOfSize(a, 6)) n6++;
                if (nb[b].filter(c => z[c] === 8).length < 2) nN3++;
              }
              if (z[b] === 7 && deg(b) === 2 && (o === 2 || o === AROM)) nN2++;
              if (arom[b]) { if (z[b] === 8) nOc++; if (z[b] === 16) nSc++; }
            }
            if (dblC === 7) {
              if (nN3 === 2 && !nN2 && nF && !n6 && deg(a) < 4) NCN = true;
              if (nN3 === 3) NGD = true;
            }
          }
          if (z[a] === 7) {
            let nNn = 0, nOn = 0, nSn = 0;
            for (const b of nb[a]) {
              if (bt(a, b) !== 2) continue;
              if (z[b] === 6) {
                for (const c of nb[b]) {
                  if (c === a) continue;
                  if (z[c] === 7) nNn++; else if (z[c] === 8) nOn++; else if (z[c] === 16) nSn++;
                }
                if (!nOn && !nSn && !nNn && !nbrBenz) NNN = true;
              }
              if (z[b] === 7 && !nbrBenz) NNN = true;
            }
          }
        }
        if (nbrC) {
          if (tplC === 7) nso = true;
          if (NCN) return 55;
          if (NGD) return 56;
          if (!NCO && !nso && ((!nOc && !nSc && nbrBenz) || dblC === 6 || dblC === 7 || dblC === 15 || tplC === 6)) return 40;
        }
        if (!nso && (NCO || NNN)) return 10;
      }
    }
    if (deg(i) === 2) {
      if (kval[i] === 4) return nb[i].some(a => bt(i, a) === 3) ? 61 : 53;
      if (kval[i] === 3) {
        let nitroso = false, imine = false;
        for (const a of nb[i]) if (bt(i, a) === 2) { nitroso = z[a] === 8 && nTermO === 1; imine = z[a] === 6 || z[a] === 7; }
        if (nitroso && !imine) return 46;
        if (imine) return 9;
      }
      if (kval[i] >= 2) {
        let NSO = false;
        for (const a of nb[i]) { if (NSO) break; if (z[a] === 16) NSO = nb[a].filter(b => z[b] === 8 && deg(b) === 1).length === 1; }
        if (NSO) return 48;
        if (!nso) return 62;
      }
    }
    if (nso) return 43;
    if (deg(i) === 1) {
      let NSP = false, NAZT = false;
      for (const a of nb[i]) {
        if (NSP || NAZT) break;
        NSP = bt(i, a) === 3;
        if (z[a] === 7 && deg(a) === 2) for (const b of nb[a]) { if (NAZT) break; NAZT = (z[b] === 7 && deg(b) === 2) || (z[b] === 6 && deg(b) === 3); }
      }
      if (NSP) return 42;
      if (NAZT) return 47;
    }
    return 8;
  }
  function oxygen(i) {
    if (deg(i) === 3) return 49;
    if (deg(i) === 2) {
      if (kval[i] === 3) return 51;
      return nb[i].filter(a => z[a] === 1).length === 2 ? 70 : 6;
    }
    if (deg(i) <= 1) {
      let nN = 0, nO = 0, nS = 0;
      let oxH = false, carboxylate = false, carbonyl = false, oxC = false, nitroso = false, oxN = false, nox = false, nitro = false,
        thio = false, sulfate = false, sulfoxide = false, phos = false;
      for (const a of nb[i]) {
        if (oxC || oxN || oxH || carboxylate || nitro || nox || thio || sulfate || phos || carbonyl || nitroso || sulfoxide) break;
        const o = bt(i, a);
        if (z[a] === 6 || z[a] === 7 || z[a] === 16) for (const b of nb[a]) {
          if (z[b] === 7 && deg(b) === 2) nN++;
          if (z[b] === 8 && deg(b) === 1) nO++;
          if (z[b] === 16 && deg(b) === 1) nS++;
        }
        oxH = z[a] === 1;
        if (z[a] === 6) { carboxylate = nO === 2; carbonyl = o === 2; oxC = o === 1 && nO === 1; }
        if (z[a] === 7) {
          nitroso = o === 2;
          if (o === 1 && nO === 1) { oxN = deg(a) === 2 || kval[a] === 3; nox = kval[a] === 4; }
          nitro = nO >= 2;
        }
        if (z[a] === 16) {
          thio = nS === 1;
          sulfate = o === 1 || (o === 2 && nO + nN > 1);
          sulfoxide = o === 2 && nO + nN === 1;
        }
        phos = z[a] === 15 || z[a] === 17;
      }
      if (oxC || oxN || oxH) return 35;
      if (carboxylate || nitro || nox || thio || sulfate || phos) return 32;
      if (carbonyl || nitroso || sulfoxide) return 7;
    }
    return 0;
  }
  function sulfur(i) {
    if (deg(i) === 3 || deg(i) === 4) {
      let nON = 0, nSS = 0, cdS = false;
      for (const a of nb[i]) {
        if (z[a] === 6 && bt(i, a) === 2) cdS = true;
        if ((deg(a) === 1 && z[a] === 8) || (deg(a) === 2 && z[a] === 7)) nON++;
        if (deg(a) === 1 && z[a] === 16) nSS++;
      }
      if ((deg(i) === 3 && nON === 2 && cdS) || deg(i) === 4) return 18;
      if ((nON && nSS) || (nON === 2 && !cdS)) return 73;
      return 17;
    }
    if (deg(i) === 2) return nb[i].some(a => z[a] === 8 && bt(i, a) === 2) ? 74 : 15;
    if (deg(i) === 1) {
      let nT = 0, cdS = false;
      for (const a of nb[i]) {
        for (const b of nb[a]) if (z[b] === 16 && deg(b) === 1) nT++;
        if (z[a] === 6 && bt(i, a) === 2) cdS = true;
      }
      return cdS && nT !== 2 ? 16 : 72;
    }
    return 0;
  }
  function hydrogenType(i) {
    let t = 0;
    for (const a of nb[i]) {
      switch (z[a]) {
        case 6: t = 5; break;
        case 7: {
          const ta = types[a];
          t = [8, 39, 62, 67, 68].includes(ta) ? 23 : [34, 54, 55, 56, 58, 81].includes(ta) ? 36 : ta === 9 ? 27 : 28;
          break;
        }
        case 8: {
          const ta = types[a];
          if (ta === 49) { t = 50; break; }
          if (ta === 51) { t = 52; break; }
          if (ta === 70) { t = 31; break; }
          if (ta === 6) {
            let HOCC = false, HOCO = false, HOP = false, HOS = false;
            for (const b of nb[a]) {
              if (z[b] === 6) for (const c of nb[b]) {
                if (c === a) continue;
                const o = bt(b, c);
                if ((z[c] === 6 || z[c] === 7) && (o === 2 || o === AROM)) HOCC = true;
                if (z[c] === 8 && o === 2) HOCO = true;
              }
              if (z[b] === 15) HOP = true;
              if (z[b] === 16) HOS = true;
            }
            if (HOCO || HOP) { t = 24; break; }
            if (HOCC) { t = 29; break; }
            if (HOS) { t = 33; break; }
          }
          t = 21; break;
        }
        case 15: case 16: t = 71; break;
      }
    }
    return t;
  }

  for (let i = 0; i < n; i++) if (z[i] !== 1) types[i] = heavyType(i);
  for (let i = 0; i < n; i++) if (z[i] === 1) types[i] = hydrogenType(i);
  const bad = types.findIndex(t => !t);
  if (bad >= 0) throw engineError(`${bad + 1}번 원자(${el[bad]})의 MMFF94 원자 형식을 정할 수 없어요`, 'ffNoType', { n: bad + 1, el: el[bad] });

  // MMFF 결합 형식: 단일 결합이면서 양 끝이 sbmb(둘 다) 또는 arom(둘 다)이면 1
  const bondType = (i, j) => {
    if (bt(i, j) !== 1) return 0;
    const p = prop(types[i]), r = prop(types[j]);
    return (p.sbmb && r.sbmb) || (p.arom && r.arom) ? 1 : 0;
  };

  /* ---- 부분 전하 (computeMMFFCharges) ---- */
  const fchg = new Array(n).fill(0);
  for (let i = 0; i < n; i++) {
    const t = types[i];
    let f = 0;
    if (t === 32 || t === 72) {
      for (const a of nb[i]) {
        const ta = types[a];
        let nSecN = 0, nTerm = 0;
        for (const b of nb[a]) {
          if (z[b] === 7 && deg(b) === 2 && !arom[b]) nSecN++;
          if ((z[b] === 8 || z[b] === 16) && deg(b) === 1) nTerm++;
        }
        if (z[a] === 16 && nTerm === 2 && nSecN === 1) nSecN = 0;
        if (z[a] === 6 && nTerm) { f = nTerm === 1 ? -1 : -(nTerm - 1) / nTerm; break; }
        if (ta === 45 && nTerm === 3) { f = -1 / 3; break; }
        if (ta === 25 && nTerm) { f = nTerm === 1 ? 0 : -(nTerm - 1) / nTerm; break; }
        if (ta === 18 && nTerm) { f = nSecN + nTerm === 2 ? 0 : -(nSecN + nTerm - 2) / nTerm; break; }
        if (ta === 73 && nTerm) { f = nTerm === 1 ? 0 : -(nTerm - 1) / nTerm; break; }
        if (ta === 77 && nTerm) { f = -1 / nTerm; break; }
      }
    } else if (t === 76) {
      const ring = R.find(r => r.includes(i));
      if (ring) { const k = ring.filter(a => types[a] === 76).length; if (k) f = -1 / k; }
    } else if (t === 55 || t === 56 || t === 81) {
      f = q[i];
      let nConj = 1, old = 0;
      const conj = new Array(n).fill(false); conj[i] = true;
      while (nConj > old) {
        old = nConj;
        for (let s = 0; s < n; s++) {
          if (!conj[s]) continue;
          for (const a of nb[s]) {
            if (types[a] !== 57 && types[a] !== 80) continue;
            for (const b of nb[a]) {
              if (![55, 56, 81].includes(types[b])) continue;
              if (!conj[b]) { conj[b] = true; f += q[b]; nConj++; }
            }
          }
        }
      }
      if (nConj) f /= nConj;
    } else if (t === 61) {
      if (nb[i].some(a => types[a] === 42)) f = 1;
    } else if ([34, 49, 51, 54, 58, 92, 93, 94, 97].includes(t)) f = 1;
    else if ([87, 95, 96, 98, 99].includes(t)) f = 2;
    else if (t === 88) f = 3;
    else if ([35, 62, 89, 90, 91].includes(t)) f = -1;
    fchg[i] = f;
  }
  const pchg = new Array(n).fill(0);
  for (let i = 0; i < n; i++) {
    const t = types[i], M = prop(t).crd, v = pbci(t).fcadj;
    let q0 = fchg[i], sumF = 0, sumP = 0;
    if (Math.abs(v) < 1e-10) for (const a of nb[i]) if (fchg[a] < 0) q0 += fchg[a] / (2 * deg(a));
    if (t === 62) for (const a of nb[i]) if (fchg[a] > 0) q0 -= fchg[a] / 2;
    for (const a of nb[i]) {
      const [sign, bci] = chgParams(bondType(i, a), t, types[a]);
      sumP += bci !== null ? sign * bci : pbci(t).pbci - pbci(types[a]).pbci;
      sumF += fchg[a];
    }
    pchg[i] = (1 - M * v) * q0 + v * sumF + sumP;
  }

  return { n, el, z, q, nb, bo, kval, aromBond, arom, rings: R, nRings, types, fchg, pchg, bt, bk, bondType, deg, isAromType: t => AROM_TYPES.has(t), AROM };
}
