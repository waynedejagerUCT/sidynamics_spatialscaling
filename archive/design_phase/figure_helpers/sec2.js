// FIGURE HELPER (not pipeline code): data section or Node test harness for a plots/*.html figure, kept for reference.
// ---- measured distributions, 15–30 Jul 2019 (percentiles 0,5,25,50,75,95,100) ----
// Computed from the files in ~/Data/seaicedrift/osisaf (scratchpad script, not part of the pipeline).
// Vectors with t1 in [15 Jul 00:00, 31 Jul 00:00) UTC. OSI455 status_flag 20/21/30; raw S2S flag 0/13/17.
// t0 and t1 in hours since 00:00 UTC of the day containing t0 (day n); f48 = fraction with t1 after 24:00 of day n+1.
const S = {"merged":{"n":34840,"t0":[12,12,12,12,12,12,12],"t1":[36,36,36,36,36,36,36],"dur":[24,24,24,24,24,24,24],"f48":0},"single":{"n":33980,"t0":[2.19,8.43,10.12,12.5,13.97,14.94,17.53],"t1":[26.19,32.43,34.11,36.5,37.97,38.94,41.54],"dur":[12.22,21.87,23.23,23.97,24.62,26.49,38.18],"f48":0},"s2s_lt6":{"n":95861,"t0":[0.0,0.75,3.52,8.86,17.53,23.05,23.99],"t1":[1.61,2.53,6.28,11.07,19.48,25.18,28.82],"dur":[1.61,1.61,1.63,1.63,3.23,4.87,4.91],"f48":0},"s2s_6_20":{"n":294110,"t0":[0.0,0.77,3.49,10.12,16.78,22.91,23.99],"t1":[6.47,10.01,17.26,24.13,27.56,36.22,43.79],"dur":[6.44,6.5,9.65,13.37,15.04,18.23,19.87],"f48":0},"s2s_gt20":{"n":898640,"t0":[0.0,0.75,2.99,8.63,16.23,22.52,23.99],"t1":[21.46,26.27,37.39,49.01,58.29,69.71,72.3],"dur":[21.42,23.08,24.72,38.12,47.8,62.78,70.9],"f48":0.5397}};
(() => {
  const B = [
    { k: 'merged', id: 'OSI455_merged', c: 1, st: 'kept', point: [12, 36], note: 'nominal' },
    { k: 'single', id: 'OSI455_single (AMSR2)', c: 2, st: 'kept' },
    { k: null, id: 'S2S_inv', c: 4, st: 'kept', point: [12, 36], note: 'assumed' },
    { k: 's2s_6_20', id: 'Raw S2S, 6–20 h', c: 3, st: 'kept' },
    { k: 's2s_lt6', id: 'Raw S2S, < 6 h', c: 0, st: 'drop' },
    { k: 's2s_gt20', id: 'Raw S2S, > 20 h', c: 0, st: 'long' },
  ];
  const svg = document.getElementById('cv2');
  const col = b => b.c ? `var(--chart-categorical-${b.c})` : 'var(--text-muted)';
  const defs = mk('defs', {}, svg);
  const hp = mk('pattern', { id: 'hatchGrey', width: 6, height: 6, patternUnits: 'userSpaceOnUse', patternTransform: 'rotate(45)' }, defs); mk('rect', { width: 2.5, height: 6, fill: 'var(--text-muted)' }, hp);
  const A0 = 190, A1 = 610, D0 = 660, D1 = 910, AMAX = 48, RH = 22, GAP = 14, TOP = 40;
  const axr = h => A0 + h / AMAX * (A1 - A0), ax = h => axr(Math.min(h, AMAX)), dx = h => D0 + h / 72 * (D1 - D0);
  const hm = h => { const t = Math.round(h * 60), d = Math.floor(t / 1440), r = t - d * 1440, s = `${String(Math.floor(r / 60)).padStart(2, '0')}:${String(r % 60).padStart(2, '0')}`; return s + (d === 0 ? ' day n' : ` day n+${d}`); };
  const hh = h => h.toFixed(1) + ' h';
  let y = TOP; B.forEach(b => { b.y0 = y; y += 2 * RH; b.y1 = y; y += GAP; });
  const yAx = y - GAP + 8;
  // day n+1 tint, grid, 12:00 references
  mk('rect', { x: axr(24), y: TOP - 14, width: axr(48) - axr(24), height: yAx - TOP + 14, fill: 'var(--chart-reference-tint)' }, svg);
  for (let h = 0; h <= 48; h += 3) {
    mk('line', { x1: axr(h), y1: TOP - 14, x2: axr(h), y2: yAx, class: 'gl', 'stroke-dasharray': h % 24 === 0 ? null : h % 6 ? '2 3' : null }, svg);
    if (h % 6 === 0) txt(svg, axr(h), yAx + 16, h === 48 ? '24:00' : `${String(h % 24).padStart(2, '0')}:00`, 'tk', { 'text-anchor': 'middle' });
  }
  [12, 36].forEach(h => mk('line', { x1: axr(h), y1: TOP - 14, x2: axr(h), y2: yAx, stroke: 'var(--text-muted)', 'stroke-width': 1, 'stroke-dasharray': '4 3' }, svg));
  txt(svg, axr(12), TOP - 20, 'day n', 'lbl', { 'text-anchor': 'middle' });
  txt(svg, axr(36), TOP - 20, 'day n+1', 'lbl', { 'text-anchor': 'middle' });
  for (let h = 0; h <= 72; h += 12) { mk('line', { x1: dx(h), y1: TOP - 14, x2: dx(h), y2: yAx, class: 'gl', 'stroke-dasharray': h === 24 ? null : '2 3' }, svg); txt(svg, dx(h), yAx + 16, String(h), 'tk', { 'text-anchor': 'middle' }); }
  [[A0, A1], [D0, D1]].forEach(([a, b]) => mk('line', { x1: a, y1: yAx, x2: b, y2: yAx, class: 'ax' }, svg));
  txt(svg, (A0 + A1) / 2, yAx + 34, 'time (UTC), day of t0 and the day after; dashed: 12:00', 'tk', { 'text-anchor': 'middle' });
  txt(svg, (D0 + D1) / 2, yAx + 34, 'duration t1 − t0 (h)', 'tk', { 'text-anchor': 'middle' });
  const STL = { kept: 'analysed', drop: 'disregarded (< ~6 h)', long: 'not analysed as raw S2S (> ~20 h)' };
  const diamond = (g, x, yc, b) => mk('path', { d: `M${x} ${yc - 6} L${x + 6} ${yc} L${x} ${yc + 6} L${x - 6} ${yc} Z`, fill: col(b) }, g);
  function box(g, p, x, xmax, yc, b, what, f48) {
    const hb = 12, s = col(b), f = b.st === 'kept' ? s : b.st === 'long' ? 'url(#hatchGrey)' : 'none', dash = b.st === 'drop' ? '3 2' : null;
    const over = v => v > xmax;
    mk('line', { x1: x(p[1]), y1: yc, x2: x(p[5]), y2: yc, stroke: s, 'stroke-width': 1.5 }, g);
    [1, 5].forEach(i => { if (!over(p[i])) mk('line', { x1: x(p[i]), y1: yc - 4, x2: x(p[i]), y2: yc + 4, stroke: s, 'stroke-width': 1.5 }, g); });
    if (!over(p[2])) mk('rect', { x: x(p[2]), y: yc - hb / 2, width: Math.max(2, x(p[4]) - x(p[2])), height: hb, rx: 3, fill: f, stroke: b.st === 'kept' ? 'none' : s, 'stroke-width': 1.5, 'stroke-dasharray': dash }, g);
    if (!over(p[3])) mk('line', { x1: x(p[3]), y1: yc - hb / 2 - 2, x2: x(p[3]), y2: yc + hb / 2 + 2, stroke: b.st === 'kept' ? 'var(--surface-1)' : s, 'stroke-width': 2.5 }, g);
    [0, 6].forEach(i => { if (!over(p[i])) mk('circle', { cx: x(p[i]), cy: yc, r: 2.5, fill: 'var(--text-muted)' }, g); });
    if (over(p[6])) { const xe = x(xmax); mk('path', { d: `M${xe + 2} ${yc - 5} L${xe + 9} ${yc} L${xe + 2} ${yc + 5} Z`, fill: s }, g); }
    const f2 = what === 'duration' ? hh : hm;
    const hit = mk('rect', { x: x(p[0]) - 6, y: yc - RH / 2, width: x(p[6]) - x(p[0]) + 16, height: RH, fill: 'transparent' }, g);
    bindTip(hit, `<b>${b.id}</b> · ${what}<br><span class="m">median</span> ${f2(p[3])} · <span class="m">middle half</span> ${f2(p[2])} – ${f2(p[4])}<br><span class="m">5–95%</span> ${f2(p[1])} – ${f2(p[5])}<br><span class="m">min–max</span> ${f2(p[0])} – ${f2(p[6])}` +
      (f48 ? `<br>${Math.round(f48 * 100)}% end after 24:00 day n+1 (beyond the axis)` : '') + `<br><span class="m">vectors</span> ${S[b.k].n.toLocaleString('en-GB')} · ${STL[b.st]}`);
  }
  B.forEach(b => {
    txt(svg, 12, b.y0 + 15, b.id, 'lblp');
    mk('rect', { x: 12, y: b.y0 + 22, width: 26, height: 3, rx: 1.5, fill: col(b) }, svg);
    txt(svg, 44, b.y0 + 26, b.k ? `n = ${S[b.k].n.toLocaleString('en-GB')}` : 'not yet available', 'tk');
    txt(svg, A0 - 8, b.y0 + RH / 2 + 4, 't0', 'tk', { 'text-anchor': 'end' });
    txt(svg, A0 - 8, b.y0 + RH * 1.5 + 4, 't1', 'tk', { 'text-anchor': 'end' });
    const g = mk('g', {}, svg), ym = b.y0 + RH;
    if (b.point) {
      const tipT = b.note === 'nominal'
        ? `12:00 UTC for all ${S.merged.n.toLocaleString('en-GB')} vectors: the files hold the nominal window, not the sensing time. Real sensing ~08–16 UTC (ATBD) is folded into σ.`
        : 'Not yet delivered. Shown here as 12–12 UTC bins, the preferred convention (matches OSI455); the convention is TBC with the author (Lavergne).';
      if (b.note === 'nominal') [[8, 16, b.y0 + 4], [32, 40, ym + 4]].forEach(([a, c, yy]) => mk('rect', { x: axr(a), y: yy, width: axr(c) - axr(a), height: RH - 8, rx: 3, fill: col(b), opacity: 0.18 }, g));
      b.point.forEach((t, i) => bindTip(diamond(g, axr(t), b.y0 + RH * (i + 0.5), b), `<b>${b.id}</b> · ${i ? 't1' : 't0'} 12:00 ${i ? 'day n+1' : 'day n'}<br>${tipT}`));
      if (b.note === 'nominal') { txt(g, axr(16) + 6, b.y0 + RH / 2 + 4, 'all pixels 12:00 (nominal)', 'tk'); txt(g, axr(40) + 6, ym + RH / 2 + 4, 'shade: real sensing', 'tk'); }
      bindTip(diamond(g, dx(24), ym, b), `<b>${b.id}</b> · duration<br>${b.note === 'nominal' ? '24 h for every vector (nominal).' : 'Exactly 24 h by design.'}`);
      txt(g, dx(24) + 10, ym + 4, b.note === 'nominal' ? '24 h, all pixels' : '24 h by design', 'tk');
    } else {
      box(g, S[b.k].t0, ax, AMAX, b.y0 + RH / 2, b, 't0', 0);
      box(g, S[b.k].t1, ax, AMAX, b.y0 + RH * 1.5, b, 't1', S[b.k].f48);
      box(g, S[b.k].dur, dx, 72, ym, b, 'duration', 0);
    }
    if (b !== B[B.length - 1]) mk('line', { x1: 12, y1: b.y1 + GAP / 2, x2: D1, y2: b.y1 + GAP / 2, stroke: 'var(--border)', 'stroke-width': 0.5 }, svg);
  });
  svg.setAttribute('viewBox', `0 0 940 ${yAx + 44}`);
  const row = (b, w, p) => `<tr><td>${b.id}</td><td>${w}</td>${p.map(v => `<td>${w === 'duration (h)' ? v.toFixed(1) : hm(v)}</td>`).join('')}</tr>`;
  document.getElementById('tbl2').innerHTML = '<table><tr><th>Product</th><th>Quantity</th><th>min</th><th>5%</th><th>25%</th><th>median</th><th>75%</th><th>95%</th><th>max</th></tr>' +
    B.filter(b => b.k).map(b => row(b, 't0 (UTC)', S[b.k].t0) + row(b, 't1 (UTC)', S[b.k].t1) + row(b, 'duration (h)', S[b.k].dur)).join('') + '</table>' +
    '<p>Day n is the UTC day containing t0. S2S_inv is not yet available (assumed 12:00 day n → 12:00 day n+1). Vector counts: ' + B.filter(b => b.k).map(b => `${b.id} ${S[b.k].n.toLocaleString('en-GB')}`).join(' · ') + '.</p>';
  document.getElementById('foot2').innerHTML =
    `<b>Selection.</b> Vectors whose t1 falls between 15 Jul 00:00 and 31 Jul 00:00 UTC: OSI455 files dated 15–30 Jul (16 files each), raw S2S 7,483 swath-pair files. Retrieved vectors only: OSI455 status_flag 20, 21 or 30 (interpolated and wind-filled vectors excluded); raw S2S flag 0, 13 or 17. Counts are per pixel, so raw S2S pixels covered by many overlapping pairs count once per pair. Day n is the UTC day containing each vector's t0, so t1 is placed relative to that day. ` +
    `<b>What it shows.</b> OSI455_merged files store the nominal 12:00 day n → 12:00 day n+1 window for every pixel, so the real sensing spread (shaded) is not recoverable from them. S2S_inv is not yet available and is drawn with the assumed 12–12 UTC bins. OSI455_single starts around 08–15 UTC on day n and ends around the same time on day n+1, because almost every window is close to 24 h; a few windows run from 12 h to 38 h. Raw S2S starts at any time of day. By pixel count, 7% of its vectors are under 6 h, 23% are 6–20 h (median 13.4 h, ending as late as ~20:00 on day n+1) and 70% are over 20 h; 54% of the over-20 h vectors end after 24:00 on day n+1, beyond the axis.`;
})();
