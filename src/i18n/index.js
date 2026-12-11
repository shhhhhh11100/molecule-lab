/* i18n/index.js — 화면 문자열 표(한국어·영어)와 언어 바꾸기
   · t(key, params): 지금 언어의 문자열. 표에 없으면 한국어, 그래도 없으면 키 그대로.
     값이 함수면 t는 그 함수(params, 언어)를 부른 결과를 돌려준다(복수형 등).
   · 자리 표시: {name} → params.name.  한국어 조사: {name|을/를} → 받침이 있으면 '을', 없으면 '를'을 붙인다.
     (HTML 태그는 받침을 볼 때 빼고 본다)
   · 고른 언어는 localStorage 'mlab.lang'에 저장한다. 저장이 막힌 곳(파일·미리보기)에서도 동작한다.
   · 화면 모듈은 onLang(f)로 언어가 바뀔 때 다시 그린다. */
import { ko } from './ko.js';
import { en } from './en.js';

export const TABLES = { ko, en };
export const LANGS = ['ko', 'en'];
// 언어 이름은 그 언어로 적는다 (언어 버튼에 쓴다)
export const LANG_NAMES = { ko: '한국어', en: 'English' };
const KEY = 'mlab.lang';
let cur = 'ko';
const subs = new Set();

export const lang = () => cur;

// 받침이 있는가: 한글은 마지막 글자, 숫자·영문은 읽는 소리(1 일, 3 삼, 6 육 … / l·m·n)로 본다
export function hasBatchim(w) {
  const c = String(w).replace(/<[^>]*>/g, '').replace(/[)\s]+$/, '').slice(-1), code = c.charCodeAt(0) - 0xac00;
  return code >= 0 && code <= 11171 ? code % 28 !== 0 : /[0-9lmnLMN]$/.test(c) && !/[2459]$/.test(c);
}
// josa('뷰테인', '이에요', '예요') → '이에요'
export const josa = (w, withB, noB) => (hasBatchim(w) ? withB : noB);

export function fill(s, p) {
  return String(s).replace(/\{(\w+)(?:\|([^}/]*)\/([^}]*))?\}/g, (m, k, a, b) => {
    const v = p && p[k] != null ? String(p[k]) : '';
    return a != null ? v + josa(v, a, b) : v;
  });
}

export function t(key, p) {
  let s = TABLES[cur][key];
  if (s == null) s = TABLES.ko[key];
  if (s == null) return key;
  return typeof s === 'function' ? s(p || {}, cur) : fill(s, p);
}
// 키가 표에 있는가 (엔진 코드 → 문장을 고를 때)
export const has = key => TABLES[cur][key] != null || TABLES.ko[key] != null;

// 저장된 언어 → 없으면 'ko'. 저장소가 막혀도 예외를 내지 않는다
export function initLang() {
  let l = null;
  try { l = localStorage.getItem(KEY); } catch (e) { /* 저장소를 못 쓰면 기본 언어 */ }
  cur = LANGS.includes(l) ? l : 'ko';
  return cur;
}
export function setLang(l) {
  if (!LANGS.includes(l) || l === cur) return false;
  cur = l;
  try { localStorage.setItem(KEY, l); } catch (e) { /* 저장 못 해도 이번 화면에서는 바뀐다 */ }
  subs.forEach(f => f(l));
  return true;
}
export function onLang(f) { subs.add(f); return () => subs.delete(f); }
