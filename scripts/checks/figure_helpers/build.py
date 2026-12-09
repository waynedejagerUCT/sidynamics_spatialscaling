# FIGURE HELPER (not pipeline code): assembled the explainer pages in plots/ from HTML fragments (not kept), kept for reference.
import re, sys, pathlib
V = pathlib.Path(sys.argv[1]); P = pathlib.Path(sys.argv[2])
ref = (P / 'vp_loops_vs_evp_nudging.html').read_text()
head = ref[:ref.index('</style>') + len('</style>')]
head = re.sub(r'<link id="icon-font"[^>]*>', '', head)
head = re.sub(r'<noscript>.*?</noscript>', '', head, flags=re.S)
defs = '''<svg style="position:absolute;width:0;height:0" aria-hidden="true"><defs><marker id="arrow" viewBox="0 0 10 10" refX="8" refY="5" markerWidth="6" markerHeight="6" orient="auto-start-reverse"><path d="M2 1L8 5L2 9" fill="none" stroke="context-stroke" stroke-width="1.5" stroke-linecap="round" stroke-linejoin="round"></path></marker></defs></svg>'''
common = (V / 'common.html').read_text()
out = {'A': ('explainer_scale_lenses.html', 'Same storm, different lenses'),
       'B': ('effective_resolution_bars.html', 'Where each dataset stops seeing'),
       'C': ('signal_noise_vs_scale.html', 'Signal vs noise against scale'),
       'D': ('correlation_vs_scale.html', 'Pattern agreement vs scale')}
for k, (fn, title) in out.items():
    body = (V / f'{k}.html').read_text()
    h = head.replace('<meta charset="utf-8">', f'<meta charset="utf-8"><title>{title}</title>', 1)
    html = h + '\n' + common + '\n</head><body>' + defs + '\n' + body + '\n</body></html>\n'
    (P / fn).write_text(html); print(fn, len(html))
