// build.js — shell.html에 style.css와 engine.js·data.js·render.js·app.js를 끼워 넣어 한 파일로 만든다
//   node build.js              → index.html
//   node build.js 경로.html    → 그 경로에 만든다
const fs = require('fs'), path = require('path');
const dir = __dirname;
const out = process.argv[2] || path.join(dir, 'index.html');
const read = f => fs.readFileSync(path.join(dir, f), 'utf8');
const css = read('style.css');
const js = ['engine.js', 'data.js', 'render.js', 'app.js'].map(f => `/* ===== ${f} ===== */\n` + read(f)).join('\n');
if (/<\/script/i.test(js)) throw new Error('JS 안에 </script 가 있어요');
if (/<\/style/i.test(css)) throw new Error('CSS 안에 </style 가 있어요');
let html = read('shell.html');
if (!html.includes('/*@CSS*/') || !html.includes('/*@JS*/')) throw new Error('자리표시가 없어요');
html = html.replace('/*@CSS*/', () => css).replace('/*@JS*/', () => js);
fs.writeFileSync(out, html, 'utf8');
console.log('wrote', out, (Buffer.byteLength(html) / 1024).toFixed(1) + ' KB');
