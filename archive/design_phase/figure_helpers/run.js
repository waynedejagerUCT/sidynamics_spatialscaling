// FIGURE HELPER (not pipeline code): data section or Node test harness for a plots/*.html figure, kept for reference.
const el = () => new Proxy(function(){}, { get: (t,k) => k==='getBoundingClientRect' ? ()=>({left:0,width:940}) : k==='querySelectorAll'? ()=>[] : el(), set: () => true, apply: () => el() });
global.document = { getElementById: () => el(), querySelectorAll: () => [], createElementNS: () => el(), documentElement: el() };
global.mk = () => el(); global.txt = () => el(); global.sci = v => String(v); global.tipShow=()=>{}; global.tipHide=()=>{};
const P = {"n":386023,"files":214,"mean":23.997,"median":23.968,"sd":1.373,"p":[11.93,19.76,20.05,21.21,21.93,23.24,23.97,24.62,26.43,27.26,28.2,28.36,38.18],"skew":0.25,"kurt":1.79,"bowley":-0.06,"kelly":0.046,"g2":[0.06428632490810134,0.04550026389635839],"g3":[0.01864396681026778,0.0026997960632601866],"g4":[5.181038435533634e-05,6.334248366623973e-05],"e0":10,"de":0.1,"hist":[0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,2,1,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,2,0,1,0,0,0,0,0,0,0,0,0,1,0,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,0,1,0,0,173,337,744,824,758,780,376,729,382,292,335,331,358,347,351,338,296,1677,1583,1135,1335,983,689,1618,2002,1928,2049,1976,1892,4525,9803,11173,5765,7140,6330,6872,6835,8877,7755,6881,7119,22337,5986,7046,10803,52191,22322,8944,9527,11424,8124,8371,12700,6262,5801,6015,6199,6422,4410,5508,8272,3098,3276,3798,2819,1732,1306,1844,1962,1699,2060,1522,1404,1924,853,1356,552,532,614,561,473,504,428,478,925,564,897,619,1000,1408,941,490,1,0,0,1,0,0,3,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,0,1,0,0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,2,0,0,0,0,0,0,0,0,0,0,0,1,1,0,0,0,0,0,0,0,0,0,2,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0],"monthly":{"4":[15178,23.999852967013663,23.99972222222222,0.22438826028636266,21.481819444444444,26.692743055555553],"5":[30826,23.99441337399165,23.969166666666666,0.18677243253896453,21.27201388888889,26.8409375],"6":[46627,24.000546577686272,23.969166666666666,0.20925491392975776,20.92897222222222,27.655013888888888],"7":[63232,23.993345097770465,23.968055555555555,0.25406171808592604,21.173333333333332,27.37388888888889],"8":[74549,24.00285502376513,23.968055555555555,0.2725568340227564,21.20075,27.321833333333334],"9":[76978,23.99444475477842,23.96763888888889,0.27355080400432924,21.293333333333333,27.143493055555556],"10":[76403,23.994112044029684,23.968055555555555,0.25749442822778856,21.254180555555557,27.09498611111111],"11":[2230,24.00487269556552,23.96611111111111,0.2697373218702665,21.63004861111111,27.147020833333332]},"top":[[1438,39361],[1411,10197],[1444,8148],[1477,7594],[1412,6069]],"ndist":537};
const PL = { min: 0, p05: 1, p1: 2, p25: 3, p5: 4, q25: 5, med: 6, q75: 7, p95: 8, p975: 9, p99: 10, p995: 11, max: 12 };
const q = k => P.p[PL[k]];
const N = P.n, DE = P.de, X0 = 70, X1 = 900, XA = 10, XB = 40, TOP = 92, BOT = 360;
const dens = P.hist.map(c => c / (N * DE));
const gauss = x => Math.exp(-0.5 * ((x - P.mean) / P.sd) ** 2) / (P.sd * Math.sqrt(2 * Math.PI));
const sx = x => X0 + (x - XA) / (XB - XA) * (X1 - X0);
const f2 = v => v.toFixed(2), pct = v => (100 * v).toFixed(v < 0.001 ? 4 : 2) + '%';
const svg = document.getElementById('cv');
let mode = 'lin';
document.getElementById('sub').textContent = `Probability density of the per-pixel window length t1 − t0 for every retrieved vector (status_flag 20, 21 or 30) in the ${P.files} daily files that hold any (Apr–Nov 2019): ${N.toLocaleString('en-GB')} vectors, 0.1 h bins. Dashed: a Gaussian with the same mean and standard deviation.`;
function draw() {
  svg.innerHTML = ''; const lin = mode === 'lin';
  const YMAX = 0.6, LMIN = 1e-6, LMAX = 1;
  const sy = lin ? v => BOT - Math.min(v, YMAX) / YMAX * (BOT - TOP) : v => v <= 0 ? BOT + 1 : BOT - (Math.log10(Math.max(v, LMIN)) - Math.log10(LMIN)) / (Math.log10(LMAX) - Math.log10(LMIN)) * (BOT - TOP);
  // grid + y ticks
  const yt = lin ? [0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6] : [1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 1e-1, 1];
  yt.forEach(v => { mk('line', { x1: X0, y1: sy(v), x2: X1, y2: sy(v), class: 'gl' }, svg); txt(svg, X0 - 8, sy(v) + 4, lin ? v.toFixed(1) : sci(v), 'tk', { 'text-anchor': 'end' }); });
  for (let x = XA; x <= XB; x += 2) { if (x % 6 === 0) mk('line', { x1: sx(x), y1: TOP, x2: sx(x), y2: BOT, class: 'gl', 'stroke-dasharray': '2 3' }, svg); txt(svg, sx(x), BOT + 18, String(x), 'tk', { 'text-anchor': 'middle' }); }
  mk('line', { x1: X0, y1: BOT, x2: X1, y2: BOT, class: 'ax' }, svg);
  txt(svg, (X0 + X1) / 2, BOT + 38, 'window length t1 − t0 (h)', 'tk', { 'text-anchor': 'middle' });
  txt(svg, 14, (TOP + BOT) / 2, 'probability density (per hour)', 'tk', { 'text-anchor': 'middle', transform: `rotate(-90 14 ${(TOP + BOT) / 2})` });
  // interval brackets above the plot
  [['99% central interval', q('p05'), q('p995'), 20], ['95% central interval', q('p25'), q('p975'), 44], ['90% (5th–95th percentile)', q('p5'), q('p95'), 68]].forEach(([lab, a, b, yy], i) => {
    mk('path', { d: `M${sx(a)} ${yy + 6} V${yy} H${sx(b)} V${yy + 6}`, fill: 'none', stroke: 'var(--text-secondary)', 'stroke-width': 1.2 }, svg);
    [a, b].forEach(v => mk('line', { x1: sx(v), y1: yy + 6, x2: sx(v), y2: BOT, stroke: 'var(--text-muted)', 'stroke-width': 1, 'stroke-dasharray': '1 3' }, svg));
    txt(svg, sx(b) + 8, yy + 4, `${lab}: ${f2(a)}–${f2(b)} h`, 'tk');
  });
  // histogram as filled step
  let d = `M${sx(XA)} ${BOT}`; dens.forEach((v, i) => { const x0 = P.e0 + i * DE, y = v > 0 ? sy(v) : BOT; d += ` V${y} H${sx(x0 + DE)}`; }); d += ` V${BOT} Z`;
  mk('path', { d, fill: 'var(--chart-categorical-2)', 'fill-opacity': 0.35, stroke: 'var(--chart-categorical-2)', 'stroke-width': 1.2 }, svg);
  if (!lin) dens.forEach((v, i) => { if (v > 0 && P.hist[i] <= 3) mk('circle', { cx: sx(P.e0 + (i + 0.5) * DE), cy: sy(v), r: 3, fill: 'var(--chart-categorical-2)', stroke: 'var(--surface-1)', 'stroke-width': 1.5 }, svg); });
  // gaussian
  let g = ''; for (let x = XA; x <= XB + 1e-9; x += 0.05) { const v = gauss(x); if (!lin && v < LMIN) continue; g += (g ? ' L' : 'M') + `${sx(x).toFixed(1)} ${sy(v).toFixed(1)}`; }
  mk('path', { d: g, fill: 'none', stroke: 'var(--text-secondary)', 'stroke-width': 1.5, 'stroke-dasharray': '5 4' }, svg);
  // mean / median
  mk('line', { x1: sx(P.median), y1: TOP, x2: sx(P.median), y2: BOT, stroke: 'var(--text-primary)', 'stroke-width': 1.5 }, svg);
  mk('line', { x1: sx(P.mean), y1: TOP, x2: sx(P.mean), y2: BOT, stroke: 'var(--text-primary)', 'stroke-width': 1.5, 'stroke-dasharray': '4 2' }, svg);
  txt(svg, sx(P.median) - 6, TOP + 12, `median ${f2(P.median)} h`, 'lblp', { 'text-anchor': 'end' });
  txt(svg, sx(P.mean) + 6, TOP + 12, `mean ${f2(P.mean)} h`, 'lblp');
  // tail annotations (log only)
  if (!lin) {
    const lo = P.hist.slice(0, (18 - P.e0) / DE).reduce((a, b) => a + b, 0), hi = P.hist.slice(Math.round((30 - P.e0) / DE)).reduce((a, b) => a + b, 0);
    txt(svg, sx(14), sy(3e-4), `${lo} vectors < 18 h`, 'tk', { 'text-anchor': 'middle' });
    txt(svg, sx(35), sy(3e-4), `${hi} vectors > 30 h`, 'tk', { 'text-anchor': 'middle' });
  }
  // hover
  const cross = mk('line', { x1: 0, y1: TOP, x2: 0, y2: BOT, stroke: 'var(--text-muted)', 'stroke-width': 1, visibility: 'hidden' }, svg);
  const hit = mk('rect', { x: X0, y: TOP, width: X1 - X0, height: BOT - TOP, fill: 'transparent' }, svg);
  hit.addEventListener('pointermove', e => {
    const r = svg.getBoundingClientRect(), x = XA + ((e.clientX - r.left) / r.width * 940 - X0) / (X1 - X0) * (XB - XA);
    const i = Math.max(0, Math.min(dens.length - 1, Math.floor((x - P.e0) / DE))), xl = P.e0 + i * DE;
    cross.setAttribute('x1', sx(xl + DE / 2)); cross.setAttribute('x2', sx(xl + DE / 2)); cross.setAttribute('visibility', 'visible');
    tipShow(e, `<b>${xl.toFixed(1)}–${(xl + DE).toFixed(1)} h</b><br><span class="m">vectors</span> ${P.hist[i].toLocaleString('en-GB')}<br><span class="m">density</span> ${dens[i] ? (dens[i] >= 0.001 ? dens[i].toFixed(4) : sci(+dens[i].toPrecision(2))) : 0} per h<br><span class="m">Gaussian</span> ${gauss(xl + DE / 2) >= 0.001 ? gauss(xl + DE / 2).toFixed(4) : sci(+gauss(xl + DE / 2).toPrecision(2))} per h`);
  });
  hit.addEventListener('pointerleave', () => { cross.setAttribute('visibility', 'hidden'); tipHide(); });
}
document.querySelectorAll('#ysc button').forEach(b => b.onclick = () => { mode = b.dataset.m; document.querySelectorAll('#ysc button').forEach(c => c.setAttribute('aria-pressed', c === b)); draw(); });
draw();
document.getElementById('lg').innerHTML =
  `<span><span class="box-sw" style="background:var(--chart-categorical-2);opacity:.55"></span>observed density (0.1 h bins)</span>` +
  `<span><span class="sw dash" style="border-color:var(--text-secondary)"></span>Gaussian, same mean and SD</span>` +
  `<span><span class="sw" style="border-color:var(--text-primary)"></span>median</span>` +
  `<span><span class="sw dash" style="border-color:var(--text-primary)"></span>mean</span>`;
const mo = ['', 'Jan', 'Feb', 'Mar', 'Apr', 'May', 'Jun', 'Jul', 'Aug', 'Sep', 'Oct', 'Nov', 'Dec'];
document.getElementById('tbl').innerHTML =
  '<table><tr><th>Statistic</th><th>Value</th></tr>' +
  [['vectors', N.toLocaleString('en-GB')], ['mean', f2(P.mean) + ' h'], ['median', f2(P.median) + ' h'], ['standard deviation', f2(P.sd) + ' h'],
   ['95th percentile', f2(q('p95')) + ' h'], ['99th percentile', f2(q('p99')) + ' h'], ['5th percentile', f2(q('p5')) + ' h'], ['1st percentile', f2(q('p1')) + ' h'],
   ['95% central interval (2.5th–97.5th)', `${f2(q('p25'))}–${f2(q('p975'))} h`], ['99% central interval (0.5th–99.5th)', `${f2(q('p05'))}–${f2(q('p995'))} h`],
   ['interquartile range', `${f2(q('q25'))}–${f2(q('q75'))} h`], ['minimum – maximum', `${f2(q('min'))}–${f2(q('max'))} h`],
   ['moment skewness', P.skew.toFixed(2)], ['excess kurtosis', P.kurt.toFixed(2)], ['quartile (Bowley) skewness', P.bowley.toFixed(3)], ['10–90% (Kelly) skewness', P.kelly.toFixed(3)],
   ['beyond ±2 SD: observed / Gaussian', `${pct(P.g2[0])} / ${pct(P.g2[1])}`], ['beyond ±3 SD: observed / Gaussian', `${pct(P.g3[0])} / ${pct(P.g3[1])}`]]
   .map(r => `<tr><td>${r[0]}</td><td>${r[1]}</td></tr>`).join('') + '</table>' +
  '<table style="margin-top:10px"><tr><th>Month</th><th>vectors</th><th>mean (h)</th><th>median (h)</th><th>skewness</th><th>95% interval (h)</th></tr>' +
  Object.entries(P.monthly).map(([m, v]) => `<tr><td>${mo[m]}</td><td>${v[0].toLocaleString('en-GB')}</td><td>${f2(v[1])}</td><td>${f2(v[2])}</td><td>${v[3].toFixed(2)}</td><td>${f2(v[4])}–${f2(v[5])}</td></tr>`).join('') + '</table>';
document.getElementById('dsc').textContent = `Mean ${f2(P.mean)} h, median ${f2(P.median)} h, SD ${f2(P.sd)} h; 95th percentile ${f2(q('p95'))} h, 99th ${f2(q('p99'))} h; 95% central interval ${f2(q('p25'))}–${f2(q('p975'))} h. Sharply peaked, nearly symmetric body, heavier tails than a Gaussian, isolated outliers from 11.9 to 38.2 h.`;
document.getElementById('foot').innerHTML =
  `<b>Shape.</b> Not Gaussian. The body is nearly symmetric (quartile skewness ${P.bowley.toFixed(2)}, 10–90% skewness ${P.kelly.toFixed(2)}; mean and median differ by ${(60 * (P.mean - P.median)).toFixed(1)} min) but much more sharply peaked than a Gaussian, with heavier shoulders (excess kurtosis ${P.kurt.toFixed(1)}; ${pct(P.g3[0])} of vectors lie beyond ±3 SD against ${pct(P.g3[1])} for a Gaussian). The moment skewness of +${P.skew.toFixed(2)} comes from the tail, not the body. Window lengths are also discrete: they take only ${P.ndist} distinct minute values, and 23.97 h alone holds ${pct(P.top[0][1] / N)} of all vectors, because they are set by the AMSR2 overpass times. ` +
  `<b>Tails.</b> The 5th–95th percentile range is ${f2(q('p5'))}–${f2(q('p95'))} h and almost every vector lies within 18–30 h. The 12 h and 38 h values are isolated outliers: switch to the log axis to see them. ` +
  `<b>Season.</b> The monthly means stay within 0.01 h of 24.00 h from April to November (table view).`;
