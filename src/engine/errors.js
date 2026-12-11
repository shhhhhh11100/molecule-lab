/* errors.js — 엔진이 던지는 오류. message는 한국어 문장, code·params는 화면이 언어에 맞는 문장을 고르는 열쇠
   (i18n 표의 'eng.' + code). 조립 실패는 edit.js의 fail(), 이름 실패는 name.js의 NO()가 같은 방식이다 */
export const engineError = (msg, code, params) => Object.assign(new Error(msg), { code, params });
