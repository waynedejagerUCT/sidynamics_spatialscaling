# PROTOTYPE (not pipeline code): scratch code behind design-note numbers, kept for reference. Run from this folder; paths are hard-coded to ~/Data.
import sys, glob, numpy as np, xarray as xr
sys.path.insert(0,"/home/waynedj/Projects/sidynamics_spatialscaling/scripts")
import kinematics as K
R=K.DATA_ROOTS["v2"]
for m in ("ORCA2","ORCA1","ORCA05","ORCA025"):
    g=K.load_grid(m,R); dom=g["dom"]; ic=K.interior_cols(g)
    lat=dom.gphit.values; band=(lat>-66)&(lat<-64)
    print(m, dom.glamt.shape, "interior", ic, "has_output", K.has_output(m,R), "e1t@65S med km %.1f e2t %.1f"%(np.median(g["e1t"][band])/1e3,np.median(g["e2t"][band])/1e3), "domain vars:", [v for v in ("glamu","gphiu","glamv","gphiv","glamf","gphif") if v in dom])
    fs=sorted(glob.glob(f"{R}/{m}/*_3h_icemod_*.nc")); ds=xr.open_dataset(fs[0])
    b=ds.time_counter_bounds.values
    print("  files",len(fs),"recs",ds.sizes["time_counter"],"first bounds",b[0],"op",ds.sivelu.attrs.get("online_operation"),"cellmethods",ds.sivelu.attrs.get("cell_methods"),"units",ds.sivelu.attrs.get("units"))
    if m=="ORCA025": print("  vars",list(ds.data_vars))
ds=xr.open_dataset(sorted(glob.glob(f"{R}/ORCA025/*_3h_sbcwind_*.nc"))[0]); print("sbcwind", {v:(ds[v].dims,ds[v].attrs.get("long_name"),ds[v].attrs.get("units")) for v in ds.data_vars})
ds=xr.open_dataset(sorted(glob.glob(f"{R}/ORCA025/*_3h_icemod_*.nc"))[-1]); print("last file bounds", ds.time_counter_bounds.values[[0,-1]])
