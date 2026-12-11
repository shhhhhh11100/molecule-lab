/* render/theme.js — 밝은/어두운 테마 색을 CSS 변수에서 읽는다 (#probe 요소로 계산된 색을 얻음) */
export const TH = { ink: '#141a2b', muted: '#5b6478', bg: '#ffffff', acc: '#d4246c', co: '#1e3fd0', dark: false };

export function refreshTheme() {
  const p = typeof document !== 'undefined' && document.getElementById('probe'); if (!p) return TH;
  const get = v => { p.style.color = `var(${v})`; return getComputedStyle(p).color; };
  Object.assign(TH, { ink: get('--ink'), muted: get('--muted'), bg: get('--bg'), acc: get('--acc'), co: get('--co') });
  const m = TH.bg.match(/\d+/g) || [255, 255, 255];
  TH.dark = (+m[0] + +m[1] + +m[2]) / 3 < 110;
  return TH;
}
