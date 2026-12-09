# DATA CHECK (not pipeline code): throwaway check, kept for reference. Run from this folder; paths are hard-coded to ~/Data.
exec(open('delta.py').read().split("A=[];As")[0])
tot=0;lost=0;nflag=0;nother=0
for n in range(15,30):
    a,b=load(fs[n]),load(fs[n+1])
    fl=nc.Dataset(fs[n+1])['status_flag'][0].filled(-1)
    xc,yc=b['xc'],b['yc']; fi=(a['x1']-xc[0])/(xc[1]-xc[0]); fj=(a['y1']-yc[0])/(yc[1]-yc[0])
    src=a['V']&np.isfinite(fi)&np.isfinite(fj); i0=np.clip(np.floor(np.nan_to_num(fi)).astype(int),0,142); j0=np.clip(np.floor(np.nan_to_num(fj)).astype(int),0,142)
    allv=src.copy(); anyflag=np.zeros_like(src)
    for J,I in [(j0,i0),(j0,i0+1),(j0+1,i0),(j0+1,i0+1)]:
        allv&=b['V'][J,I]; anyflag|=np.isin(fl[J,I],[21,22,23,24,25])
    tot+=src.sum(); L=src&~allv; lost+=L.sum(); nflag+=(L&anyflag).sum()
print(f'sources {tot}, chain ends {lost} ({100*lost/tot:.1f}%/link), of which a flag 21-25 node involved {100*nflag/max(lost,1):.0f}%')
print(f'surviving 4 daily links (5 days) at that rate: {100*(1-lost/tot)**4:.0f}%')
