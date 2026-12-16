// Builds every v12 figure (ui/ss-figures-v12.js) from the committed real data, in both themes,
// and checks that each one is drawn, has no NaN/undefined, and is well-formed XML.
// Usage: node tests/js/figures.js [mock]   (prints one JSON line; exit code 1 on a failure)
const path = require('path'), {SSP, loadPriors} = require('./load.js');
const SSFig = require(path.join(__dirname, '..', '..', 'ui', 'ss-figures-v12.js'));
const mock = process.argv[2] === 'mock';
function loadRes(file) {const fs = require('fs'), f = path.join(__dirname, '..', '..', 'ui', file); if (!fs.existsSync(f)) return null;
  const s = fs.readFileSync(f, 'utf8'); return JSON.parse(s.slice(s.indexOf('=') + 1, s.trimEnd().lastIndexOf(';')))}
const R = loadRes(mock ? 'results_mock.js' : 'results.js'), P = loadPriors(mock ? 'event_priors_mock.js' : 'event_priors.js');
const problems = [], out = {};
function wellFormed(s) {            // minimal tag balance check (no DOM parser in plain Node)
  const st = [], re = /<(\/?)([a-zA-Z][\w:-]*)([^>]*?)(\/?)>/g; let m;
  while ((m = re.exec(s))) {if (m[4]) continue; if (m[1]) {if (st.pop() !== m[2]) return false} else st.push(m[2])}
  return st.length === 0 && !/<(?![a-zA-Z\/!?])/.test(s) && !/&(?!(amp|lt|gt|quot|apos|#\d+);)/.test(s)}
for (const theme of ['dark', 'paper']) for (const f of SSFig.build(theme, R, P, SSP)) {
  const k = theme + ':' + f.id;
  if (!f.svg) {if (!mock) problems.push(k + ' not drawn: ' + f.error); continue}
  if (/NaN|undefined|Infinity/.test(f.svg)) problems.push(k + ' has NaN/undefined in the SVG');
  if (/NaN|undefined/.test(f.caption)) problems.push(k + ' has NaN/undefined in the caption');
  if (!wellFormed(f.svg)) problems.push(k + ' SVG tags do not balance');
  out[k] = f.svg.length;
  if (f.stats) out[k + ':stats'] = f.stats;
}
console.log(JSON.stringify({ok: !problems.length, problems, figures: out}));
process.exit(problems.length ? 1 : 0);
