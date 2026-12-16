// =====================================================================================
//  SOLAR SWARM v12 — figures from the real-data run (no DOM).
//  Used by ui/solar-swarm-v12.html (window.SSFig, "Figures" mode) and by tests/js/figures.js.
//  Every figure is a standalone SVG string drawn only from ui/results.js (window.SS_RESULTS)
//  and ui/event_priors.js (window.SS_PRIORS), the same files the rest of the UI reads.
//  Two themes: "dark" (screen, the mission-control palette) and "paper" (white background,
//  Okabe–Ito colours that stay apart for colour-blind readers and in greyscale print).
// =====================================================================================
(function (root) {
'use strict';

const THEMES = {
  dark: {name: 'dark', bg: '#0A0C1D', ink: '#ECEAF7', dim: '#9396BC', faint: '#62668F', grid: '#232847', axis: '#3A4170',
    c: ['#F7C35C', '#5CEBB0', '#A08CFF', '#5B92FF', '#FF8A4C', '#FF5C7A'], band: .16,
    font: "Saira, 'Segoe UI', system-ui, -apple-system, Helvetica, Arial, sans-serif"},
  paper: {name: 'paper', bg: '#FFFFFF', ink: '#111111', dim: '#444444', faint: '#7A7A7A', grid: '#E6E6E6', axis: '#9A9A9A',
    c: ['#E69F00', '#009E73', '#CC79A7', '#0072B2', '#D55E00', '#000000'], band: .14,
    font: "Helvetica, Arial, 'Segoe UI', sans-serif"}
};

const esc = s => String(s).replace(/[&<>"]/g, c => ({'&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;'})[c]);
const f1 = x => (+x).toFixed(1), f0 = x => Math.round(+x).toLocaleString('en-US');
const fin = Number.isFinite;
// No ☉, ⁻¹ or ₀ in figure text: Arial and Helvetica lack those glyphs, so an exported figure would show boxes,
// and tspan offsets are drawn differently by different SVG renderers. Powers of ten are two separate <text>s.
const V0 = 'v0', KM1 = 'per km', RS = 'solar radii';
const pow10 = (x, y, e, T, anchorEnd = true) => {const ex = String(e).replace('-', '−'), w = ex.length * 5.6;
  return `<text x="${(x - (anchorEnd ? w : 0)).toFixed(1)}" y="${y.toFixed(1)}" text-anchor="end" font-size="11.5" fill="${T.dim}">10</text><text x="${(x - (anchorEnd ? w : 0) + .5).toFixed(1)}" y="${(y - 5).toFixed(1)}" font-size="8.5" fill="${T.dim}">${ex}</text>`};
const q = (a, p) => {a = a.filter(fin).sort((x, y) => x - y); if (!a.length) return NaN; const i = (a.length - 1) * p, lo = Math.floor(i); return a[lo] + (a[Math.min(lo + 1, a.length - 1)] - a[lo]) * (i - lo)};
const mean = a => a.reduce((s, x) => s + x, 0) / a.length;
const mae = a => mean(a.map(Math.abs));

function niceTicks(lo, hi, n = 5) {
  const span = hi - lo, s0 = span / n, mag = 10 ** Math.floor(Math.log10(s0)), e = s0 / mag;
  const st = (e >= 7.5 ? 10 : e >= 3.5 ? 5 : e >= 1.5 ? 2 : 1) * mag, t = [];
  for (let v = Math.ceil(lo / st - 1e-9) * st; v <= hi + 1e-9 * st; v += st) t.push(+v.toPrecision(12));
  return t;
}
const logTicks = (lo, hi, sub = [1, 2, 5]) => {const t = []; for (let e = Math.floor(Math.log10(lo)); e <= Math.ceil(Math.log10(hi)); e++) for (const m of sub) {const v = m * 10 ** e; if (v >= lo * .999 && v <= hi * 1.001) t.push(v)} return t};

function axis(lo, hi, a, b, log) {
  if (log) {const L0 = Math.log10(lo), L1 = Math.log10(hi); return v => a + (Math.log10(v) - L0) / (L1 - L0) * (b - a)}
  return v => a + (v - lo) / (hi - lo) * (b - a);
}

// Plot frame: grid, ticks, tick labels, axis titles. Returns the scales and the SVG.
function frame(T, o) {
  const {W, H} = o, m = Object.assign({l: 64, r: 20, t: 18, b: 50}, o.m || {});
  const x0 = m.l, x1 = W - m.r, y0 = H - m.b, y1 = m.t;
  const X = axis(o.x.lo, o.x.hi, x0, x1, o.x.log), Y = axis(o.y.lo, o.y.hi, y0, y1, o.y.log);
  const xt = o.x.ticks || (o.x.log ? logTicks(o.x.lo, o.x.hi) : niceTicks(o.x.lo, o.x.hi, o.x.n || 6));
  const yt = o.y.ticks || (o.y.log ? logTicks(o.y.lo, o.y.hi) : niceTicks(o.y.lo, o.y.hi, o.y.n || 5));
  const fx = o.x.fmt || (v => String(v)), fy = o.y.fmt || (v => String(v));
  let g = '';
  for (const v of yt) {const y = Y(v).toFixed(1); g += `<line x1="${x0}" x2="${x1}" y1="${y}" y2="${y}" stroke="${T.grid}" stroke-width="1"/>` + (o.y.draw ? o.y.draw(x0 - 8, +y + 4, v) : `<text x="${x0 - 8}" y="${(+y + 4).toFixed(1)}" text-anchor="end" font-size="11.5" fill="${T.dim}">${esc(fy(v))}</text>`)}
  for (const v of xt) {const x = X(v).toFixed(1); g += `<line x1="${x}" x2="${x}" y1="${y1}" y2="${y0}" stroke="${T.grid}" stroke-width="1"/><text x="${x}" y="${y0 + 17}" text-anchor="middle" font-size="11.5" fill="${T.dim}">${esc(fx(v))}</text>`}
  g += `<line x1="${x0}" x2="${x1}" y1="${y0 + .5}" y2="${y0 + .5}" stroke="${T.axis}" stroke-width="1"/><line x1="${x0 - .5}" x2="${x0 - .5}" y1="${y1}" y2="${y0}" stroke="${T.axis}" stroke-width="1"/>`;
  if (o.x.label) g += `<text x="${((x0 + x1) / 2).toFixed(1)}" y="${H - 10}" text-anchor="middle" font-size="12.5" fill="${T.ink}">${o.x.label}</text>`;
  if (o.y.label) g += `<text transform="translate(16 ${((y0 + y1) / 2).toFixed(1)}) rotate(-90)" text-anchor="middle" font-size="12.5" fill="${T.ink}">${o.y.label}</text>`;
  return {X, Y, g, x0, x1, y0, y1};
}

function svg(T, W, H, body, label) {
  return `<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ${W} ${H}" width="${W}" height="${H}" font-family="${esc(T.font)}" role="img" aria-label="${esc(label)}">`
    + `<rect width="${W}" height="${H}" fill="${T.bg}"/>${body}</svg>`;
}

// Legend: rows of [kind, colour, text]; kind = dot | diamond | line | band | dash | bar
function legend(T, x, y, rows, w = 0) {
  let g = '', h = rows.length * 18 + 8;
  if (w) g += `<rect x="${x - 8}" y="${y - 13}" width="${w}" height="${h}" rx="6" fill="${T.bg}" fill-opacity=".86" stroke="${T.grid}"/>`;
  rows.forEach(([k, c, t], i) => {
    const yy = y + i * 18, mid = yy - 4;
    if (k === 'dot') g += `<circle cx="${x + 8}" cy="${mid}" r="4" fill="${c}" fill-opacity=".85" stroke="${T.bg}" stroke-width=".8"/>`;
    else if (k === 'diamond') g += `<path d="M${x + 8} ${mid - 5}l5 5l-5 5l-5 -5z" fill="none" stroke="${c}" stroke-width="1.6"/>`;
    else if (k === 'line') g += `<line x1="${x}" x2="${x + 16}" y1="${mid}" y2="${mid}" stroke="${c}" stroke-width="2.2"/>`;
    else if (k === 'dash') g += `<line x1="${x}" x2="${x + 16}" y1="${mid}" y2="${mid}" stroke="${c}" stroke-width="1.4" stroke-dasharray="4 3"/>`;
    else if (k === 'band') g += `<rect x="${x}" y="${mid - 5}" width="16" height="10" fill="${c}" fill-opacity="${T.band * 1.6}"/>`;
    else if (k === 'bar') g += `<rect x="${x}" y="${mid - 5}" width="16" height="10" rx="2" fill="${c}"/>`;
    g += `<text x="${x + 24}" y="${yy}" font-size="11.5" fill="${T.ink}">${t}</text>`;
  });
  return g;
}

// ---------- shared data ----------
function historicalPairs(PRI, SSP) {
  const g = PRI && PRI.gamma_m1 && PRI.gamma_m1.value;
  return ((PRI && PRI.historical) || []).map(h => {
    const obs = h.transit_h, dbm = g ? SSP.traj(h.v0, h.w_obs, g, h.r_target_km).te / 3600 : NaN;
    const en = h.enlil_arr ? (Date.parse(h.enlil_arr) - Date.parse(h.t21)) / 36e5 : NaN;
    return {id: h.cme_id, v0: h.v0, w: h.w_obs, obs, dbm: fin(dbm) ? dbm : NaN, enlil: fin(en) ? en : NaN, r: h.r_target_km};
  }).filter(p => fin(p.obs));
}

// ---------- the figures ----------
const FIGS = [];

// F1 — arrival-time forecast skill on the test years
FIGS.push({id: 'skill', title: 'Arrival-time forecast error on the test years', need: (R) => R && R.dbm && R.dbm.models,
  draw(T, R) {
    const D = R.dbm, names = {M0: 'M0 · literature γ, w = 400', M0w: 'M0w · + real ambient wind', M1: 'M1 · calibrated γ, real wind', M2: 'M2 · ML per-event γ', ENLIL: 'WSA-Enlil (NASA)'};
    const keys = ['M0', 'M0w', 'M1', 'M2', 'ENLIL'].filter(k => D.models[k] && D.models[k].test && fin(D.models[k].test.mae_h));
    const W = 640, H = 70 + keys.length * 54, top = 34;
    const xmax = Math.ceil(Math.max(...keys.map(k => D.models[k].test.rmse_h || D.models[k].test.mae_h)) * 1.15 / 5) * 5;
    const F = frame(T, {W, H, m: {l: 196, r: 108, t: top, b: 44}, x: {lo: 0, hi: xmax, label: 'error in hours (test years)'}, y: {lo: 0, hi: keys.length, ticks: []}});
    let g = F.g;
    keys.forEach((k, i) => {
      const t = D.models[k].test, yc = F.Y(keys.length - i - .5), best = k === D.best_model, col = k === 'ENLIL' ? T.c[3] : best ? T.c[0] : T.c[0];
      const op = k === 'ENLIL' || best ? 1 : .55;
      g += `<text x="${F.x0 - 12}" y="${(yc - 3).toFixed(1)}" text-anchor="end" font-size="12.5" fill="${T.ink}" font-weight="${best ? 600 : 400}">${esc(names[k] || k)}</text>`;
      g += `<text x="${F.x0 - 12}" y="${(yc + 12).toFixed(1)}" text-anchor="end" font-size="11" fill="${T.dim}">n = ${t.n}${t.coverage_1sigma != null ? ' · inside ±1σ ' + Math.round(t.coverage_1sigma * 100) + ' %' : ''}</text>`;
      g += `<rect x="${F.x0}" y="${(yc - 11).toFixed(1)}" width="${(F.X(t.mae_h) - F.x0).toFixed(1)}" height="22" rx="3" fill="${col}" fill-opacity="${op}"/>`;
      if (fin(t.rmse_h)) g += `<line x1="${F.X(t.mae_h).toFixed(1)}" x2="${F.X(t.rmse_h).toFixed(1)}" y1="${yc.toFixed(1)}" y2="${yc.toFixed(1)}" stroke="${T.ink}" stroke-width="1.2"/><line x1="${F.X(t.rmse_h).toFixed(1)}" x2="${F.X(t.rmse_h).toFixed(1)}" y1="${(yc - 6).toFixed(1)}" y2="${(yc + 6).toFixed(1)}" stroke="${T.ink}" stroke-width="1.2"/>`;
      if (fin(t.median_abs_h)) g += `<circle cx="${F.X(t.median_abs_h).toFixed(1)}" cy="${yc.toFixed(1)}" r="3.6" fill="${T.bg}" stroke="${T.ink}" stroke-width="1.4"/>`;
      g += `<text x="${(F.X(Math.max(t.mae_h, t.rmse_h || 0)) + 8).toFixed(1)}" y="${(yc + 4).toFixed(1)}" font-size="12" fill="${T.ink}">${f1(t.mae_h)} h</text>`;
      if (fin(t.bias_h)) g += `<text x="${W - 12}" y="${(yc + 4).toFixed(1)}" text-anchor="end" font-size="11" fill="${T.dim}">bias ${t.bias_h >= 0 ? '+' : '−'}${f1(Math.abs(t.bias_h))} h</text>`;
    });
    g += legend(T, F.x0 + 4, 16, [['bar', T.c[0], 'mean absolute error (bar)']]) + `<circle cx="${F.x0 + 222}" cy="12" r="3.6" fill="${T.bg}" stroke="${T.ink}" stroke-width="1.4"/><text x="${F.x0 + 232}" y="16" font-size="11.5" fill="${T.ink}">median |error|</text>`
      + `<line x1="${F.x0 + 340}" x2="${F.x0 + 358}" y1="12" y2="12" stroke="${T.ink}" stroke-width="1.2"/><line x1="${F.x0 + 358}" x2="${F.x0 + 358}" y1="6" y2="18" stroke="${T.ink}" stroke-width="1.2"/><text x="${F.x0 + 366}" y="16" font-size="11.5" fill="${T.ink}">RMSE</text>`;
    const cmp = Object.entries(D.comparisons || {}).filter(e => e[1]).map(([k, c]) => `${k.replace('_vs_', ' − ')}: ${c.mae_diff_h > 0 ? '+' : '−'}${f1(Math.abs(c.mae_diff_h))} h MAE (95 % CI ${f1(c.ci95[0])} to ${f1(c.ci95[1])})`).join('; ');
    return {svg: svg(T, W, H, g, this.title),
      caption: `Mean absolute error of the arrival-time forecast on DONKI CME → Earth shock pairs of the test years (${D.test_period ? D.test_period.join(' to ') : '—'}; trained on ${D.train_period.join(' to ')}, n = ${D.n_train}). Bars: mean absolute error; circle: median absolute error; whisker: RMSE. The drag-based models differ by less than their uncertainty: ${cmp || '—'}. A confidence interval that contains 0 means "not shown to be better". Source: ssw/validate_dbm.py.`};
  }});

// F2 — drag model and Enlil against the real arrivals of the 40 replay events
FIGS.push({id: 'pairs', title: 'Predicted vs observed transit time, 40 historical events', need: (R, P) => P && P.historical && P.historical.length && P.gamma_m1,
  draw(T, R, P, SSP) {
    const pts = historicalPairs(P, SSP), all = pts.flatMap(p => [p.obs, p.dbm, p.enlil]).filter(fin);
    const lo = Math.floor(Math.min(...all) / 10) * 10, hi = Math.ceil(Math.max(...all) / 10) * 10, W = 640, H = 470;
    const F = frame(T, {W, H, m: {l: 64, r: 24, t: 22, b: 50}, x: {lo, hi, label: `observed transit, 21.5 ${RS} → L1 (h)`}, y: {lo, hi, label: 'predicted transit (h)'}});
    let g = F.g;
    const band = `M${F.X(lo).toFixed(1)} ${F.Y(lo + 12).toFixed(1)}L${F.X(hi - 12).toFixed(1)} ${F.Y(hi).toFixed(1)}L${F.X(hi).toFixed(1)} ${F.Y(hi).toFixed(1)}L${F.X(hi).toFixed(1)} ${F.Y(hi - 12).toFixed(1)}L${F.X(lo + 12).toFixed(1)} ${F.Y(lo).toFixed(1)}L${F.X(lo).toFixed(1)} ${F.Y(lo).toFixed(1)}Z`;
    g += `<path d="${band}" fill="${T.dim}" fill-opacity="${T.band * .7}"/>`;
    g += `<line x1="${F.X(lo)}" y1="${F.Y(lo)}" x2="${F.X(hi)}" y2="${F.Y(hi)}" stroke="${T.dim}" stroke-width="1.2" stroke-dasharray="5 4"/>`;
    for (const p of pts) if (fin(p.enlil)) g += `<path d="M${F.X(p.obs).toFixed(1)} ${(F.Y(p.enlil) - 5).toFixed(1)}l5 5l-5 5l-5 -5z" fill="none" stroke="${T.c[3]}" stroke-width="1.5"><title>${esc(p.id)} Enlil ${f1(p.enlil)} h, observed ${f1(p.obs)} h</title></path>`;
    for (const p of pts) if (fin(p.dbm)) g += `<circle cx="${F.X(p.obs).toFixed(1)}" cy="${F.Y(p.dbm).toFixed(1)}" r="4.6" fill="${T.c[0]}" fill-opacity=".9" stroke="${T.bg}" stroke-width="1"><title>${esc(p.id)} drag model ${f1(p.dbm)} h, observed ${f1(p.obs)} h</title></circle>`;
    const ed = pts.filter(p => fin(p.dbm)).map(p => p.dbm - p.obs), ee = pts.filter(p => fin(p.enlil)).map(p => p.enlil - p.obs);
    g += legend(T, F.x0 + 16, F.y1 + 20, [['dot', T.c[0], `drag model M1 (calibrated γ, real wind): MAE ${f1(mae(ed))} h, n = ${ed.length}`], ['diamond', T.c[3], `WSA-Enlil (NASA): MAE ${f1(mae(ee))} h, n = ${ee.length}`], ['band', T.dim, '±12 h around a perfect forecast']], 360);
    return {svg: svg(T, W, H, g, this.title), stats: {n: pts.length, maeDbm: mae(ed), maeEnlil: mae(ee)},
      caption: `Predicted against observed transit time (21.5 R☉ to the shock at L1) for the ${pts.length} real DONKI events that the replay offers as "Historical". Circles: the drag model with the calibrated γ of M1 (γ = ${(P.gamma_m1.value).toExponential(2)} km⁻¹, w = the real 24-h ambient wind before launch, the same model as M1 in the previous figure); diamonds: NASA's WSA-Enlil forecast where DONKI has one. These events are chosen among the ${(P.meta && P.meta.historical_note || '').match(/\d+ of \d+/) ? P.meta.historical_note.match(/\d+ of \d+/)[0] : 'subset of'} pairs whose arrival a drag model can reproduce, so they are easier than average; the unbiased test-year comparison is the previous figure.`};
  }});

// F3 — transit time against CME speed with drag-model curves
FIGS.push({id: 'transit', title: 'Transit time against CME speed, with the drag model', need: (R, P) => P && P.historical && P.historical.length && P.dbm_triples,
  draw(T, R, P, SSP) {
    const pts = historicalPairs(P, SSP), tr = P.dbm_triples.train || P.dbm_triples.all, w = tr.w_eff.median, rT = q(pts.map(p => p.r), .5);
    const W = 640, H = 450, xlo = 200, xhi = 3200, ylo = 0, yhi = Math.ceil(Math.max(120, ...pts.map(p => p.obs)) / 20) * 20;
    const F = frame(T, {W, H, m: {l: 64, r: 24, t: 22, b: 50}, x: {lo: xlo, hi: xhi, log: true, ticks: [200, 300, 500, 1000, 2000, 3000], label: `CME speed at 21.5 ${RS}, ${V0} (km/s, DONKI)`}, y: {lo: ylo, hi: yhi, label: `transit 21.5 ${RS} → L1 (h)`}});
    let g = F.g;
    const vs = [], N = 90; for (let i = 0; i <= N; i++) vs.push(xlo * (xhi / xlo) ** (i / N));
    const cur = gm => vs.map(v => [v, SSP.traj(v, w, gm, rT).te / 3600]).filter(p => fin(p[1]) && p[1] <= yhi * 1.2);
    const lo = cur(tr.gamma.p10), hi = cur(tr.gamma.p90), md = cur(tr.gamma.median), clipY = y => Math.max(F.y1, Math.min(F.y0, y));
    const path = a => a.map((p, i) => (i ? 'L' : 'M') + F.X(p[0]).toFixed(1) + ' ' + clipY(F.Y(p[1])).toFixed(1)).join('');
    g += `<path d="${path(lo)}${path(hi.slice().reverse()).replace(/^M/, 'L')}Z" fill="${T.c[2]}" fill-opacity="${T.band}"/>`;
    g += `<path d="${path(md)}" fill="none" stroke="${T.c[2]}" stroke-width="2.2"/>`;
    const cv = vs.map(v => [v, (rT - SSP.R0) / v / 3600]).filter(p => p[1] <= yhi);
    g += `<path d="${path(cv)}" fill="none" stroke="${T.dim}" stroke-width="1.2" stroke-dasharray="5 4"/>`;
    for (const p of pts) g += `<circle cx="${F.X(p.v0).toFixed(1)}" cy="${F.Y(p.obs).toFixed(1)}" r="4.6" fill="${T.c[0]}" fill-opacity=".9" stroke="${T.bg}" stroke-width="1"><title>${esc(p.id)}: v0 ${f0(p.v0)} km/s, ${f1(p.obs)} h</title></circle>`;
    g += legend(T, F.x1 - 300, F.y1 + 20, [['dot', T.c[0], `observed real events (n = ${pts.length})`], ['line', T.c[2], `drag model, median γ, w = ${f0(w)} km/s`], ['band', T.c[2], 'γ 10–90 % of the solved real events'], ['dash', T.dim, `constant speed ${V0} (no drag)`]], 292);
    return {svg: svg(T, W, H, g, this.title),
      caption: `Observed transit time of the ${pts.length} historical events against their DONKI speed. The curve is the closed-form drag-based model (Vršnak et al. 2013) with the median of the (γ, w) pairs solved on ${P.dbm_triples.n_train_solved || '—'} real training-year shocks (γ = ${tr.gamma.median.toExponential(2)} km⁻¹, w = ${f0(w)} km/s); the band spans their γ from the 10th to the 90th percentile (${tr.gamma.p10.toExponential(1)} to ${tr.gamma.p90.toExponential(1)} km⁻¹). Fast CMEs are slowed by the wind and slow ones are pulled up toward it, so transit times bunch together much more than constant speed (dashed) would give.`};
  }});

// F4 — extra warning against the sentinel distance
FIGS.push({id: 'gain', title: 'Extra warning from an upstream sentinel, 240 real shocks', need: R => R && R.lead_time && R.lead_time.offset_sensitivity_min,
  draw(T, R) {
    const L = R.lead_time, o = Object.entries(L.offset_sensitivity_min).filter(e => e[1]).map(([k, v]) => ({d: parseInt(k), ...v})).sort((a, b) => a.d - b.d);
    const W = 640, H = 430, yhi = Math.ceil(Math.max(...o.map(p => p.p90)) * 1.08 / 20) * 20;
    const F = frame(T, {W, H, m: {l: 64, r: 24, t: 22, b: 50}, x: {lo: 0, hi: Math.ceil(o[o.length - 1].d / 500) * 500, fmt: v => v ? f0(v) : '0', label: 'sentinel distance upstream of L1 (thousand km)'}, y: {lo: 0, hi: yhi, label: 'extra warning (minutes)'}});
    let g = F.g;
    const P0 = [{d: 0, median: 0, p10: 0, p90: 0}, ...o];
    g += `<path d="${P0.map((p, i) => (i ? 'L' : 'M') + F.X(p.d).toFixed(1) + ' ' + F.Y(p.p90).toFixed(1)).join('')}${P0.slice().reverse().map(p => 'L' + F.X(p.d).toFixed(1) + ' ' + F.Y(p.p10).toFixed(1)).join('')}Z" fill="${T.c[1]}" fill-opacity="${T.band}"/>`;
    g += `<path d="${P0.map((p, i) => (i ? 'L' : 'M') + F.X(p.d).toFixed(1) + ' ' + F.Y(p.median).toFixed(1)).join('')}" fill="none" stroke="${T.c[1]}" stroke-width="2.2"/>`;
    for (const p of o) g += `<circle cx="${F.X(p.d).toFixed(1)}" cy="${F.Y(p.median).toFixed(1)}" r="4" fill="${T.c[1]}" stroke="${T.bg}" stroke-width="1"><title>${f0(p.d * 1000)} km: median ${f1(p.median)} min, 10–90 % ${f1(p.p10)}–${f1(p.p90)}</title></circle>`;
    const d = o.find(p => p.d === 750) || o[Math.floor(o.length / 2)], xd = F.X(d.d), yd = F.Y(d.median);
    g += `<line x1="${xd.toFixed(1)}" x2="${xd.toFixed(1)}" y1="${F.y0}" y2="${(yd + 7).toFixed(1)}" stroke="${T.c[0]}" stroke-width="1.2" stroke-dasharray="3 3"/><circle cx="${xd.toFixed(1)}" cy="${yd.toFixed(1)}" r="6.5" fill="none" stroke="${T.c[0]}" stroke-width="2"/>`;
    g += `<text x="${(xd + 12).toFixed(1)}" y="${(yd - 14).toFixed(1)}" font-size="12.5" font-weight="600" fill="${T.ink}">SOLAR SWARM S1: +${f1(d.median)} min</text><text x="${(xd + 12).toFixed(1)}" y="${(yd + 2).toFixed(1)}" font-size="11.5" fill="${T.dim}">${f0(d.d * 1000)} km upstream (10–90 %: ${f1(d.p10)}–${f1(d.p90)} min)</text>`;
    g += legend(T, F.x0 + 16, F.y1 + 20, [['line', T.c[1], 'median extra warning'], ['band', T.c[1], '10–90 % of the real shocks']], 210);
    return {svg: svg(T, W, H, g, this.title),
      caption: `Extra warning time a craft upstream of L1 would have given, computed for each of the ${L.n_events} real CME-driven shocks with a clean density jump from its shock speed (mass-flux conservation). An L1 monitor alone gave a median ${f1(L.l1_only_warning_min.median)} min before the shock reached Earth; with S1 ${f0(d.d * 1000)} km further upstream the median is ${f1(L.with_sentinel_warning_min.median)} min. The gain grows linearly with the distance and shrinks for fast shocks. Assumption: ${esc(L.assumption)}. Source: ssw/lead_time.py.`};
  }});

// F5 — structure size in real shock sheaths over the solar cycle
FIGS.push({id: 'lambda', title: 'Structure size λ in real shock sheaths, 2012–2026', need: (R, P) => P && P.lambda_events && P.lambda_events.length > 10,
  draw(T, R, P) {
    const ev = P.lambda_events.map(e => ({t: Date.parse(e.t + (e.t.length <= 16 ? ':00Z' : '')), lam: e.lam / 1000, train: e.train})).filter(e => fin(e.t) && fin(e.lam)).sort((a, b) => a.t - b.t);
    const t0 = Date.UTC(new Date(ev[0].t).getUTCFullYear(), 0, 1), t1 = Date.UTC(new Date(ev[ev.length - 1].t).getUTCFullYear() + 1, 0, 1);
    const yhi = Math.ceil(q(ev.map(e => e.lam), .99) * 1.1 / 20) * 20, W = 640, H = 420, yrs = [];
    for (let y = new Date(t0).getUTCFullYear(); y <= new Date(t1).getUTCFullYear(); y += 2) yrs.push(Date.UTC(y, 0, 1));
    const F = frame(T, {W, H, m: {l: 64, r: 24, t: 22, b: 50}, x: {lo: t0, hi: t1, ticks: yrs, fmt: v => new Date(v).getUTCFullYear()}, y: {lo: 0, hi: yhi, label: 'structure size λ (thousand km)'}});
    let g = F.g;
    const split = ev.find(e => !e.train);
    if (split) g += `<rect x="${F.X(split.t).toFixed(1)}" y="${F.y1}" width="${(F.x1 - F.X(split.t)).toFixed(1)}" height="${F.y0 - F.y1}" fill="${T.c[0]}" fill-opacity="${T.band * .45}"/><text x="${(F.X(split.t) + 6).toFixed(1)}" y="${F.y1 + 14}" font-size="11.5" fill="${T.dim}">test years</text>`;
    for (const e of ev) if (e.lam <= yhi) g += `<circle cx="${F.X(e.t).toFixed(1)}" cy="${F.Y(e.lam).toFixed(1)}" r="2.8" fill="${e.train ? T.c[3] : T.c[0]}" fill-opacity=".75"/>`;
    const k = 20, rm = [];
    for (let i = k - 1; i < ev.length; i++) {const w = ev.slice(i - k + 1, i + 1); rm.push([w[w.length - 1].t, q(w.map(e => e.lam), .5)])}
    g += `<path d="${rm.map((p, i) => (i ? 'L' : 'M') + F.X(p[0]).toFixed(1) + ' ' + F.Y(p[1]).toFixed(1)).join('')}" fill="none" stroke="${T.ink}" stroke-width="2"/>`;
    const nTr = ev.filter(e => e.train).length;
    g += legend(T, F.x0 + 16, F.y1 + 20, [['dot', T.c[3], `training-year sheaths (n = ${nTr})`], ['dot', T.c[0], `test-year sheaths (n = ${ev.length - nTr})`], ['line', T.ink, `median of the last ${k} shocks`]], 250);
    return {svg: svg(T, W, H, g, 'Structure size lambda in real shock sheaths'), stats: {n: ev.length, median: q(ev.map(e => e.lam), .5)},
      caption: `Correlation length λ of the magnetic-field fluctuations in each real CME-driven shock sheath (shock + 5 min to + 3 h, detrended over 30 min; λ = shock speed × the 1/e time of the autocorrelation τ<sub>c</sub>), ${ev.length} sheaths. Median ${f0(q(ev.map(e => e.lam), .5) * 1000)} km (10–90 %: ${f0(q(ev.map(e => e.lam), .1) * 1000)}–${f0(q(ev.map(e => e.lam), .9) * 1000)} km). This sets how far apart the S2–S5 scout pair should fly; its rolling median moves the scout's home separation between storms. Source: ssw/structure_scale.py.`};
  }});

// F6 — drag-model parameters solved on real events
FIGS.push({id: 'triples', title: 'Drag-model parameters solved on real shocks', need: (R, P) => P && P.dbm_triples && P.dbm_triples.events && P.dbm_triples.events.length,
  draw(T, R, P) {
    const ev = P.dbm_triples.events.filter(e => fin(e.v0) && fin(e.g) && fin(e.w)), W = 640, H = 430;
    const F = frame(T, {W, H, m: {l: 70, r: 24, t: 44, b: 50}, x: {lo: 100, hi: 3000, log: true, ticks: [100, 200, 300, 500, 1000, 2000, 3000], label: `CME speed at 21.5 ${RS}, ${V0} (km/s)`},
      y: {lo: 1e-9, hi: 3e-6, log: true, ticks: [1e-9, 1e-8, 1e-7, 1e-6], draw: (x, y, v) => pow10(x, y, Math.round(Math.log10(v)), T), label: `drag parameter γ (${KM1})`}});
    let g = F.g;
    const bins = [[0, 400, T.c[3], 'w &lt; 400 km/s'], [400, 500, T.c[1], '400–500 km/s'], [500, 1e9, T.c[4], 'w ≥ 500 km/s']];
    for (const e of ev) {const b = bins.find(b => e.w >= b[0] && e.w < b[1]); g += `<circle cx="${F.X(Math.min(2990, Math.max(101, e.v0))).toFixed(1)}" cy="${F.Y(Math.min(2.9e-6, Math.max(1.05e-9, e.g))).toFixed(1)}" r="5" fill="${b[2]}" fill-opacity=".85" stroke="${T.bg}" stroke-width="1"><title>v0 ${f0(e.v0)} km/s, γ ${e.g.toExponential(2)} km⁻¹, w ${f0(e.w)} km/s</title></circle>`}
    const gm = (P.dbm_triples.train || P.dbm_triples.all).gamma.median;
    g += `<line x1="${F.x0}" x2="${F.x1}" y1="${F.Y(gm).toFixed(1)}" y2="${F.Y(gm).toFixed(1)}" stroke="${T.ink}" stroke-width="1.2" stroke-dasharray="5 4"/><text x="${F.x1 - 6}" y="${(F.Y(gm) - 6).toFixed(1)}" text-anchor="end" font-size="11.5" fill="${T.ink}">median γ = ${(gm / 10 ** Math.floor(Math.log10(gm))).toFixed(1)} × 10</text><text x="${F.x1 - 5}" y="${(F.Y(gm) - 11).toFixed(1)}" font-size="8.5" fill="${T.ink}">${String(Math.floor(Math.log10(gm))).replace('-', '−')}</text>`;
    g += `<text x="${F.x0}" y="20" font-size="11.5" fill="${T.dim}">effective wind w:</text>` + bins.map((b, i) => legend(T, F.x0 + 104 + i * 128, 20, [['dot', b[2], b[3].replace('w ', '')]])).join('');
    const c = P.dbm_triples.corr_train || {};
    return {svg: svg(T, W, H, g, this.title),
      caption: `For each clean real shock (density jump ≥ 1.2) the drag model was solved for the drag parameter γ and an effective wind w so that it reproduces both the arrival time at L1 and the measured shock speed. ${P.dbm_triples.n_solved} of ${P.dbm_triples.n_clean_shocks} shocks have a solution; the ${ev.length} training-year ones are shown. These triples are the population every v11/v12 replay is drawn from. Correlations (train): log v₀–log γ ${f1(c.log_v0_log_gamma ?? NaN)}, log γ–w ${f1(c.log_gamma_w ?? NaN)}, log v₀–w ${f1(c.log_v0_w ?? NaN)}. Source: ssw/priors.py.`};
  }});

// F7 — shock detector on the test years
FIGS.push({id: 'detector', title: 'Shock detector on the test years: ML vs the old rule', need: R => R && R.shock_detector && R.shock_detector.ml && !R.shock_detector.error,
  draw(T, R) {
    const S = R.shock_detector, W = 640, H = 236, LW = 178, rows = [['ML detector', 'gradient boosting', S.ml, T.c[1]], ['speed-jump rule', 'old UI', S.rule_baseline, T.c[4]]];
    let g = '';
    const panel = (x, w, title, lo, hi, log, val, fmt, ticks, tf) => {
      const F = frame(T, {W: x + w, H, m: {l: x + 10, r: 34, t: 34, b: 50}, x: {lo, hi, log, ticks, fmt: tf, label: title}, y: {lo: 0, hi: 2, ticks: []}});
      let s = F.g;
      rows.forEach(([, , m, c], i) => {const yc = F.Y(1.5 - i), v = val(m);
        s += `<rect x="${F.x0}" y="${(yc - 18).toFixed(1)}" width="${Math.max(2, F.X(Math.max(lo, v)) - F.x0).toFixed(1)}" height="36" rx="3" fill="${c}"/>`;
        s += `<text x="${(F.X(Math.max(lo, v)) + 8).toFixed(1)}" y="${(yc + 5).toFixed(1)}" font-size="13" font-weight="600" fill="${T.ink}">${fmt(v)}</text>`});
      return {s, F};
    };
    const a = panel(LW, 220, 'shocks found (%)', 0, 100, false, m => m.pod * 100, v => Math.round(v) + ' %', [0, 50, 100], v => v + ' %');
    const b = panel(LW + 230, W - LW - 230, 'false alarms per 30 days', .1, 100, true, m => m.false_alarms_per_30d, v => v < 1 ? v.toFixed(2) : v.toFixed(1), [.1, 1, 10, 100], v => String(v));
    g += a.s + b.s;
    rows.forEach(([n, d, m], i) => {const yc = a.F.Y(1.5 - i);
      g += `<text x="${LW - 4}" y="${(yc - 3).toFixed(1)}" text-anchor="end" font-size="12.5" font-weight="600" fill="${T.ink}">${esc(n)}</text><text x="${LW - 4}" y="${(yc + 12).toFixed(1)}" text-anchor="end" font-size="11" fill="${T.dim}">${esc(d)} · precision ${Math.round(m.precision * 100)} %</text>`});
    g += `<text x="${a.F.x0}" y="20" font-size="11.5" fill="${T.dim}">higher is better</text><text x="${b.F.x0}" y="20" font-size="11.5" fill="${T.dim}">lower is better (log scale)</text>`;
    return {svg: svg(T, W, H, g, this.title),
      caption: `Automatic detection of interplanetary shocks in 1-min L1 data, ${S.n_shocks_test} DONKI-catalogued shocks over ${f0(S.test_days)} test days (from ${S.test_period[0]}), decision ${S.decision_delay_min} min after the jump. The trained detector finds fewer shocks than the speed-jump rule (${Math.round(S.ml.pod * 100)} % vs ${Math.round(S.rule_baseline.pod * 100)} %) but raises ${f1(S.rule_baseline.false_alarms_per_30d / S.ml.false_alarms_per_30d)}× fewer false alarms (${S.ml.false_alarms_per_30d.toFixed(2)} vs ${f1(S.rule_baseline.false_alarms_per_30d)} per 30 days). ${esc(S.caveat)} Source: ssw/shock_detector.py.`};
  }});

// F8 — reliability of the swarm
FIGS.push({id: 'reliability', title: 'Chance the swarm can still measure in 3D', need: R => R && R.reliability && R.reliability.table && R.reliability.table.length,
  draw(T, R) {
    const Rl = R.reliability, row = Rl.table.find(r => r.p_annual == .1 && r.p_early == .1) || Rl.table[0], names = Object.keys(Rl.single_loss_tolerated);
    const W = 640, H = 400, cols = [T.c[3], T.c[0], T.c[1], T.c[2]], yrs = [[1, 'y1'], [3, 'y3'], [5, 'y5']], nm = names.filter(n => row[n]);
    const F = frame(T, {W, H, m: {l: 64, r: 16, t: 44, b: 50}, x: {lo: 0, hi: yrs.length, ticks: []}, y: {lo: 0, hi: 100, ticks: [0, 20, 40, 60, 80, 100], fmt: v => v + ' %', label: 'P(≥ 4 working craft, usable 3-D shape)'}});
    let g = F.g;
    const gw = (F.x1 - F.x0) / yrs.length, bw = Math.min(46, gw * .72 / nm.length);
    yrs.forEach(([y, k], j) => {
      const cx = F.X(j + .5);
      g += `<text x="${cx.toFixed(1)}" y="${F.y0 + 18}" text-anchor="middle" font-size="12" fill="${T.ink}">after ${y} year${y > 1 ? 's' : ''}</text>`;
      nm.forEach((n, i) => {const v = row[n][k]; if (!fin(v)) return; const x = cx + (i - nm.length / 2) * bw;
        g += `<rect x="${(x + 2).toFixed(1)}" y="${F.Y(v * 100).toFixed(1)}" width="${(bw - 4).toFixed(1)}" height="${(F.y0 - F.Y(v * 100)).toFixed(1)}" rx="2" fill="${cols[i]}"><title>${esc(n)}: ${Math.round(v * 100)} % after ${y} yr</title></rect>`;
        g += `<text x="${(x + bw / 2).toFixed(1)}" y="${(F.Y(v * 100) - 5).toFixed(1)}" text-anchor="middle" font-size="11" fill="${T.ink}">${Math.round(v * 100)}</text>`});
    });
    const lab = n => esc(n.replace(' (current)', ', as designed').replace(' (best spot)', '').replace(/\s*[—–-]\s*S5 as/, ', S5 as'));
    let lx = F.x0; nm.forEach((n, i) => {g += legend(T, lx, 20, [['bar', cols[i], lab(n)]]); lx += 34 + lab(n).length * 6.2});
    g += `<text x="${F.x1}" y="${F.y0 + 38}" text-anchor="end" font-size="11" fill="${T.dim}">${Math.round(row.p_annual * 100)} % failure per craft per year, ${Math.round(row.p_early * 100)} % early loss (assumed)</text>`;
    return {svg: svg(T, W, H, g, this.title),
      caption: `Exact probability that at least four working craft still form a usable 3-D tetrahedron (quality Q ≥ ${Rl.q_min}), for ${Math.round(row.p_annual * 100)} % failure per craft per year plus ${Math.round(row.p_early * 100)} % early loss (assumed; ${Rl.table.length} combinations were swept and the order never changes). ${esc(Rl.trade_off)} Source: ssw/reliability.py.`};
  }});

function build(theme, R, P, SSP) {
  const T = THEMES[theme] || THEMES.dark, out = [];
  FIGS.forEach((f, i) => {
    let r = null, err = null;
    try {if (f.need(R, P)) r = f.draw(T, R, P, SSP)} catch (e) {err = e}
    out.push({id: f.id, n: i + 1, title: f.title, svg: r && r.svg, caption: r && r.caption, stats: r && r.stats, error: err ? String(err && err.message || err) : (r ? null : 'needs the data pipeline (python run_all.py all)')});
  });
  return out;
}

const SSFig = {THEMES, FIGS, build, historicalPairs, niceTicks};
if (typeof module === 'object' && module.exports) module.exports = SSFig; else root.SSFig = SSFig;
})(typeof self !== 'undefined' ? self : this);
