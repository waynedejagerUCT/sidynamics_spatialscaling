// FIGURE HELPER (not pipeline code): data section or Node test harness for a plots/*.html figure, kept for reference.
// ---- measured distributions, 15–30 Jul 2019 (percentiles 0,5,25,50,75,95,100) ----
// Computed from the files in ~/Data/seaicedrift/osisaf (scratchpad script, not part of the pipeline).
// Vectors with t1 in [15 Jul 00:00, 31 Jul 00:00) UTC. OSI455 status_flag 20/21/30; raw S2S flag 0/13/17.
const S = {"merged":{"n":34840,"t0":[12,12,12,12,12,12,12],"t1":[12,12,12,12,12,12,12],"dur":[24,24,24,24,24,24,24]},"single":{"n":33980,"t0":[2.19,8.43,10.12,12.5,13.97,14.94,17.53],"t1":[2.19,8.43,10.11,12.5,13.97,14.94,17.54],"dur":[12.22,21.87,23.23,23.97,24.62,26.49,38.18]},"s2s_lt6":{"n":95861,"t0":[0.0,0.75,3.52,8.86,17.53,23.05,24.0],"t1":[0.01,1.0,3.95,9.25,14.99,22.63,23.98],"dur":[1.61,1.61,1.63,1.63,3.23,4.87,4.91]},"s2s_6_20":{"n":294110,"t0":[0.0,0.77,3.49,10.12,16.78,22.91,24.0],"t1":[0.0,0.79,3.46,10.37,17.25,22.91,24.0],"dur":[6.44,6.5,9.65,13.37,15.04,18.23,19.87]},"s2s_gt20":{"n":898640,"t0":[0.0,0.75,2.99,8.63,16.23,22.52,24.0],"t1":[0.0,0.86,4.15,10.8,17.77,23.15,24.0],"dur":[21.42,23.08,24.72,38.12,47.8,62.78,70.9]}};
(() => {
  const B = [
    { k: 'merged', id: 'OSI455_merged', c: 1, st: 'kept', nominal: true },
    { k: 'single', id: 'OSI455_single (AMSR2)', c: 2, st: 'kept' },
    { k: null, id: 'S2S_inv', c: 4, st: 'pending' },
    { k: 's2s_6_20', id: 'Raw S2S, 6–20 h', c: 3, st: 'kept' },
    { k: 's2s_lt6', id: 'Raw S2S, < 6 h', c: 3, st: 'drop' },
    { k: 's2s_gt20', id: 'Raw S2S, > 20 h', c: 3, st: 'long' },
  ];
  const svg = document.getElementById('cv2'), col = c => `var(--chart-categorical-${c})`;
  const defs = mk('defs', {}, svg);
  const hp = mk('pattern', { id: 'hatch2', width: 6, height: 6, patternUnits: 'userSpaceOnUse', patternTransform: 'rotate(45)' }, defs); mk('rect', { width: 2.5, height: 6, fill: col(3) }, hp);
  const A0 = 190, A1 = 560, D0 = 610, D1 = 900, RH = 22, GAP = 14, TOP = 40;
  const ax = h => A0 + h / 24 * (A1 - A0), dx = h => D0 + h / 72 * (D1 - D0);
  const hm = h => { const t = Math.round(h * 60), hh = Math.floor(t / 60) % 24, mm = t % 60; return `${String(hh).padStart(2, '0')}:${String(mm).padStart(2, '0')}`; };
  const hh = h => (h < 10 ? h.toFixed(1) : h.toFixed(1)) + ' h';
  let y = TOP; B.forEach(b => { b.y0 = y; y += 2 * RH; b.y1 = y; y += GAP; });
  const yAx = y - GAP + 8;
  // reference marks
  mk('rect', { x: dx(6), y: TOP - 14, width: dx(20) - dx(6), height: yAx - TOP + 14, fill: 'var(--chart-reference-tint)' }, svg);
  txt(svg, (dx(6) + dx(20)) / 2, TOP - 20, 'raw S2S class 6–20 h', 'tk', { 'text-anchor': 'middle' });
  for (let h = 0; h <= 24; h += 3) { mk('line', { x1: ax(h), y1: TOP - 14, x2: ax(h), y2: yAx, class: 'gl', 'stroke-dasharray': h % 6 ? '2 3' : null }, svg); if (h % 6 === 0) txt(svg, ax(h), yAx + 16, hm(h === 24 ? 24 : h).replace('00:00', h === 24 ? '24:00' : '00:00'), 'tk', { 'text-anchor': 'middle' }); }
  for (let h = 0; h <= 72; h += 12) { mk('line', { x1: dx(h), y1: TOP - 14, x2: dx(h), y2: yAx, class: 'gl', 'stroke-dasharray': h === 24 ? null : '2 3' }, svg); txt(svg, dx(h), yAx + 16, String(h), 'tk', { 'text-anchor': 'middle' }); }
  mk('line', { x1: ax(12), y1: TOP - 14, x2: ax(12), y2: yAx, stroke: 'var(--text-muted)', 'stroke-width': 1, 'stroke-dasharray': '4 3' }, svg);
  txt(svg, ax(12), TOP - 20, '12:00 UTC (OSI455 nominal)', 'tk', { 'text-anchor': 'middle' });
  [[A0, A1], [D0, D1]].forEach(([a, b]) => mk('line', { x1: a, y1: yAx, x2: b, y2: yAx, class: 'ax' }, svg));
  txt(svg, (A0 + A1) / 2, yAx + 34, 'time of day (UTC)', 'tk', { 'text-anchor': 'middle' });
  txt(svg, (D0 + D1) / 2, yAx + 34, 'duration t1 − t0 (h)', 'tk', { 'text-anchor': 'middle' });
  const STL = { kept: 'analysed', drop: 'disregarded (< ~6 h)', long: 'not analysed as raw S2S (> ~20 h)', pending: 'awaited from the author' };
  function box(g, p, x, yc, b, what) {
    const hb = 12, f = b.st === 'kept' ? col(b.c) : b.st === 'long' ? 'url(#hatch2)' : 'none';
    const s = b.st === 'drop' ? 'var(--text-muted)' : col(b.c), dash = b.st === 'drop' ? '3 2' : null;
    mk('line', { x1: x(p[1]), y1: yc, x2: x(p[5]), y2: yc, stroke: s, 'stroke-width': 1.5 }, g);
    [1, 5].forEach(i => mk('line', { x1: x(p[i]), y1: yc - 4, x2: x(p[i]), y2: yc + 4, stroke: s, 'stroke-width': 1.5 }, g));
    mk('rect', { x: x(p[2]), y: yc - hb / 2, width: Math.max(2, x(p[4]) - x(p[2])), height: hb, rx: 3, fill: f, stroke: b.st === 'kept' ? 'none' : s, 'stroke-width': 1.5, 'stroke-dasharray': dash }, g);
    mk('line', { x1: x(p[3]), y1: yc - hb / 2 - 2, x2: x(p[3]), y2: yc + hb / 2 + 2, stroke: b.st === 'kept' ? 'var(--surface-1)' : s, 'stroke-width': 2.5 }, g);
    [0, 6].forEach(i => mk('circle', { cx: x(p[i]), cy: yc, r: 2.5, fill: 'var(--text-muted)' }, g));
    const f2 = what === 'dur' ? hh : hm;
    const hit = mk('rect', { x: x(p[0]) - 6, y: yc - RH / 2, width: x(p[6]) - x(p[0]) + 12, height: RH, fill: 'transparent' }, g);
    bindTip(hit, `<b>${b.id}</b> · ${what === 'dur' ? 'duration' : what}<br><span class="m">median</span> ${f2(p[3])} · <span class="m">middle half</span> ${f2(p[2])}–${f2(p[4])}<br><span class="m">5–95%</span> ${f2(p[1])}–${f2(p[5])} · <span class="m">min–max</span> ${f2(p[0])}–${f2(p[6])}<br><span class="m">vectors</span> ${S[b.k].n.toLocaleString('en-GB')} · ${STL[b.st]}`);
  }
  B.forEach(b => {
    txt(svg, 12, b.y0 + 15, b.id, 'lblp');
    mk('rect', { x: 12, y: b.y0 + 22, width: 26, height: 3, rx: 1.5, fill: b.st === 'drop' ? 'var(--text-muted)' : col(b.c) }, svg);
    txt(svg, 44, b.y0 + 26, b.k ? `n = ${S[b.k].n.toLocaleString('en-GB')}` : 'not yet available', 'tk');
    txt(svg, A0 - 8, b.y0 + RH / 2 + 4, 't0', 'tk', { 'text-anchor': 'end' });
    txt(svg, A0 - 8, b.y0 + RH * 1.5 + 4, 't1', 'tk', { 'text-anchor': 'end' });
    const g = mk('g', {}, svg), ym = b.y0 + RH;
    if (b.nominal) {
      [b.y0 + RH / 2, b.y0 + RH * 1.5].forEach((yc, i) => {
        const d = mk('path', { d: `M${ax(12)} ${yc - 6} L${ax(12) + 6} ${yc} L${ax(12)} ${yc + 6} L${ax(12) - 6} ${yc} Z`, fill: col(b.c) }, g);
        bindTip(d, `<b>${b.id}</b> · ${i ? 't1' : 't0'}<br>12:00 UTC for all ${S.merged.n.toLocaleString('en-GB')} vectors: the files hold the nominal window, not the sensing time.<br>Real sensing ~08–16 UTC (ATBD) is folded into σ.`);
      });
      mk('rect', { x: ax(8), y: b.y0 + 4, width: ax(16) - ax(8), height: 2 * RH - 8, rx: 3, fill: col(b.c), opacity: 0.15 }, g);
      txt(g, ax(16) + 6, b.y0 + RH / 2 + 4, 'all pixels 12:00 (nominal)', 'tk');
      txt(g, ax(16) + 6, b.y0 + RH * 1.5 + 4, 'shade: real sensing ~08–16', 'tk');
      const d2 = mk('path', { d: `M${dx(24)} ${ym - 6} L${dx(24) + 6} ${ym} L${dx(24)} ${ym + 6} L${dx(24) - 6} ${ym} Z`, fill: col(b.c) }, g);
      bindTip(d2, `<b>${b.id}</b> · duration<br>24 h for every vector (nominal).`);
      txt(g, dx(24) + 10, ym + 4, '24 h, all pixels', 'tk');
    } else if (!b.k) {
      [b.y0 + RH / 2, b.y0 + RH * 1.5].forEach((yc, i) => {
        mk('path', { d: `M${ax(12)} ${yc - 6} L${ax(12) + 6} ${yc} L${ax(12)} ${yc + 6} L${ax(12) - 6} ${yc} Z`, fill: 'none', stroke: col(b.c), 'stroke-width': 1.5 }, g);
        mk('path', { d: `M${ax(0) + 6} ${yc - 6} L${ax(0) + 12} ${yc} L${ax(0) + 6} ${yc + 6} L${ax(0)} ${yc} Z`, fill: 'none', stroke: col(b.c), 'stroke-width': 1.2, 'stroke-dasharray': '2 2' }, g);
      });
      txt(g, ax(12) + 12, b.y0 + RH / 2 + 4, 'expected 12:00 bin edges (or 00:00, TBC)', 'pend');
      mk('path', { d: `M${dx(24)} ${ym - 6} L${dx(24) + 6} ${ym} L${dx(24)} ${ym + 6} L${dx(24) - 6} ${ym} Z`, fill: 'none', stroke: col(b.c), 'stroke-width': 1.5 }, g);
      txt(g, dx(24) + 10, ym + 4, 'exactly 24 h by design', 'pend');
      const hit = mk('rect', { x: A0, y: b.y0, width: D1 - A0, height: 2 * RH, fill: 'transparent' }, g);
      bindTip(hit, `<b>S2S_inv</b><br>Not yet delivered. Each vector should span exactly 24 h; whether the bins run 12–12 (preferred, matches OSI455) or 00–00 UTC is TBC with the author (Lavergne).`);
    } else {
      box(g, S[b.k].t0, ax, b.y0 + RH / 2, b, 't0');
      box(g, S[b.k].t1, ax, b.y0 + RH * 1.5, b, 't1');
      box(g, S[b.k].dur, dx, ym, b, 'dur');
    }
    if (b !== B[B.length - 1]) mk('line', { x1: 12, y1: b.y1 + GAP / 2, x2: D1, y2: b.y1 + GAP / 2, stroke: 'var(--border)', 'stroke-width': 0.5 }, svg);
  });
  svg.setAttribute('viewBox', `0 0 940 ${yAx + 44}`);
  const row = (b, w, p) => `<tr><td>${b.id}</td><td>${w}</td>${p.map((v, i) => `<td>${w === 'duration (h)' ? v.toFixed(1) : hm(v)}</td>`).join('')}</tr>`;
  document.getElementById('tbl2').innerHTML = '<table><tr><th>Product</th><th>Quantity</th><th>min</th><th>5%</th><th>25%</th><th>median</th><th>75%</th><th>95%</th><th>max</th></tr>' +
    B.filter(b => b.k).map(b => row(b, 't0 (UTC)', S[b.k].t0) + row(b, 't1 (UTC)', S[b.k].t1) + row(b, 'duration (h)', S[b.k].dur)).join('') + '</table>' +
    '<p>Vector counts: ' + B.filter(b => b.k).map(b => `${b.id} ${S[b.k].n.toLocaleString('en-GB')}`).join(' · ') + '.</p>';
  document.getElementById('foot2').innerHTML =
    `<b>Selection.</b> Vectors whose t1 falls between 15 Jul 00:00 and 31 Jul 00:00 UTC: OSI455 files dated 15–30 Jul (16 files each), raw S2S 7,483 swath-pair files. Retrieved vectors only: OSI455 status_flag 20, 21 or 30 (interpolated and wind-filled vectors excluded); raw S2S flag 0, 13 or 17. Counts are per pixel, so raw S2S pixels covered by many overlapping pairs count once per pair. ` +
    `<b>What it shows.</b> OSI455_merged files store the nominal 12:00 → 12:00 window for every pixel, so the real sensing spread is not recoverable from them. OSI455_single sensing clusters around 08–15 UTC, and t1 has the same time of day as t0 because almost every window is close to 24 h; a few windows run from 12 h to 38 h. Raw S2S samples every time of day. By pixel count, 7% of its vectors are under 6 h, 23% are 6–20 h (median 13.4 h) and 70% are over 20 h.`;
})();
