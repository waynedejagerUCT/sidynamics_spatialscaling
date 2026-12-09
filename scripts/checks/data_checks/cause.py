# DATA CHECK (not pipeline code): throwaway check, kept for reference. Run from this folder; paths are hard-coded to ~/Data.
exec(open('delta.py').read().split("A=[];As")[0])
cats=['off grid','land (1)','no ice (2)','coast/edge (3)','missing/other (0,4,5)','retrieval failed (10-13)','flag 22','flags 23-25','flag 21','outside 18-30 h','seam cell']
prim={c:0 for c in cats}; anyc={c:0 for c in cats}; tot=0; ends=0
for n in range(15,30):
    a,b=load(fs[n]),load(fs[n+1]); fl=nc.Dataset(fs[n+1])['status_flag'][0].filled(0)
    xc,yc=b['xc'],b['yc']; fi=(a['x1']-xc[0])/(xc[1]-xc[0]); fj=(a['y1']-yc[0])/(yc[1]-yc[0])
    src=a['V']&np.isfinite(fi)&np.isfinite(fj); tot+=src.sum()
    i0=np.floor(np.nan_to_num(fi)).astype(int); j0=np.floor(np.nan_to_num(fj)).astype(int)
    off=src&((i0<0)|(j0<0)|(i0>len(xc)-2)|(j0>len(yc)-2))
    i0=np.clip(i0,0,len(xc)-2); j0=np.clip(j0,0,len(yc)-2)
    F=np.stack([fl[J,I] for J,I in [(j0,i0),(j0,i0+1),(j0+1,i0),(j0+1,i0+1)]])
    DU=np.stack([b['dur'][J,I] for J,I in [(j0,i0),(j0,i0+1),(j0+1,i0),(j0+1,i0+1)]])
    good=np.isin(F,[20,30]); badur=good&~((DU>=18)&(DU<=30))
    has={'off grid':off,'land (1)':(F==1).any(0),'no ice (2)':(F==2).any(0),'coast/edge (3)':(F==3).any(0),
         'missing/other (0,4,5)':np.isin(F,[0,4,5]).any(0),'retrieval failed (10-13)':np.isin(F,[10,11,12,13]).any(0),
         'flag 22':(F==22).any(0),'flags 23-25':np.isin(F,[23,24,25]).any(0),'flag 21':(F==21).any(0),
         'outside 18-30 h':badur.any(0),'seam cell':b['seamc'][j0,i0]}
    for k in has: has[k]=has[k]&src&(~off if k!='off grid' else True)
    end=np.zeros_like(src)
    for k in cats: end|=has[k]
    ends+=end.sum(); left=end.copy()
    for k in cats:
        anyc[k]+=has[k].sum(); p=left&has[k]; prim[k]+=p.sum(); left&=~p
print(f'vertices {tot}, chain ends {ends} = {100*ends/tot:.1f}% per link')
print(f"{'cause':28s}{'primary %ends':>14s}{'any-node %ends':>16s}{'primary %vertices':>19s}")
for k in cats: print(f'{k:28s}{100*prim[k]/ends:14.1f}{100*anyc[k]/ends:16.1f}{100*prim[k]/tot:19.2f}')
