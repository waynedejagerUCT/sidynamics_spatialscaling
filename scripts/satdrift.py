"""Readers for the satellite drift streams: OSI455_merged, OSI455_single and raw S2S pairs.

Purpose : turn each product file into one standard xarray Dataset on the product's native
          grid, so the operator, Parcels and inversion steps never read product files.
Design  : PipelineDesign_ModelSatellite.md §2 (products), §6 (sigma), D2 (windows), D5 (flags,
          window limits), §9 (this module); constants in config.py.
Status  : build step 1 (2026-12-11). S2S_inv reader waits for its delivery (§2).
Usage   : import satdrift as sd
          for t_end, path in sd.osi455_files("single", *sd.span()): ds = sd.read_osi455(path, "single")
          for p in sd.s2s_pairs(*sd.span()): ds = sd.read_s2s(p)

Standard Dataset (dims y, x = the product's native grid, in file order):
  lon0, lat0, lon1, lat1   start (node) and end positions, degrees (OSI455 end = node + dX/dY,
                           mapped back; the single-sensor lat1/lon1 fields are inconsistent)
  x0, y0, x1, y1           the same in the product's own projection, km
  t0, t1                   absolute UTC start and end time per node (datetime64[s])
  T                        duration, h
  de, dn                   true displacement east / north, km (geodesic on the product's ellipsoid,
                           decomposed by the start azimuth); never the projected dX/dY
  u, v                     mean velocity east / north over the window, m s-1 (de, dn / T)
  sigma_d, sigma_u         1-sigma displacement (km) and velocity (m s-1) uncertainty per component
  flag                     the product's own flag
  valid_main, valid_sens   main-set and sensitivity-set masks (flags, finite values, window rules)
  cov_<flag>               covariate masks (OSI455 21; S2S 13 and 17)
Attributes: product, window_id, duration_class, source_file, crs (proj4 or EPSG), notes.
Every vector is returned; masks decide use. Cell-level rules (seam flag) belong to step 2.
"""
import datetime as dt
import glob
from pathlib import Path

import netCDF4 as nc
import numpy as np
import xarray as xr
from pyproj import CRS, Geod, Transformer

import config as C

H = 3600.0
UTC = dt.timezone.utc
EPOCH_1978 = dt.datetime(1978, 1, 1, tzinfo=UTC)
OSI455_CRS = "EPSG:6932"


# ----------------------------------------------------------------------------- shared
def span():
    """The initial-phase span (config.SPAN_UTC) as two aware datetimes."""
    return tuple(dt.datetime.strptime(s, "%Y-%m-%dT%H:%M:%SZ").replace(tzinfo=UTC) for s in C.SPAN_UTC)


def _to_dt64(sec, epoch):
    """Seconds since an aware epoch (float array, NaN allowed) -> datetime64[s] (NaT where NaN)."""
    base = np.datetime64(epoch.replace(tzinfo=None), "s")
    out = np.full(np.shape(sec), np.datetime64("NaT"), "datetime64[s]")
    ok = np.isfinite(sec)
    out[ok] = base + np.round(sec[ok]).astype("int64").astype("timedelta64[s]")
    return out


def _geodesic_en(geod, lon0, lat0, lon1, lat1):
    """True displacement (km) east and north, by the start azimuth; NaN where any input is NaN."""
    ok = np.isfinite(lon0) & np.isfinite(lat0) & np.isfinite(lon1) & np.isfinite(lat1)
    de = np.full(lon0.shape, np.nan); dn = np.full(lon0.shape, np.nan)
    az, _, dist = geod.inv(lon0[ok], lat0[ok], lon1[ok], lat1[ok])
    de[ok] = dist * np.sin(np.radians(az)) / 1e3
    dn[ok] = dist * np.cos(np.radians(az)) / 1e3
    return de, dn


def _standard(product, window_id, source, crs, lon0, lat0, lon1, lat1, x0, y0, x1, y1,
              t0, t1, flag, sigma_d, geod, masks, notes, duration_class, xc, yc):
    T = (t1 - t0).astype("timedelta64[s]").astype("float64") / H          # NaN where NaT
    de, dn = _geodesic_en(geod, lon0, lat0, lon1, lat1)
    with np.errstate(invalid="ignore", divide="ignore"):
        u = de * 1e3 / (T * H); v = dn * 1e3 / (T * H)
        sigma_u = sigma_d * 1e3 / (T * H)
    finite = np.isfinite(de) & np.isfinite(dn) & np.isfinite(T) & (T > 0) & np.isfinite(sigma_d)
    dims = ("y", "x")
    data = dict(lon0=lon0, lat0=lat0, lon1=lon1, lat1=lat1, x0=x0, y0=y0, x1=x1, y1=y1,
                t0=t0, t1=t1, T=T, de=de, dn=dn, u=u, v=v, sigma_d=sigma_d, sigma_u=sigma_u, flag=flag)
    ds = xr.Dataset({k: (dims, np.asarray(a)) for k, a in data.items()}, coords=dict(xc=("x", xc), yc=("y", yc)))
    for k, m in masks.items():
        ds[k] = (dims, m & finite if k.startswith("valid") else m)
    units = dict(lon0="degrees_east", lat0="degrees_north", lon1="degrees_east", lat1="degrees_north",
                 x0="km", y0="km", x1="km", y1="km", T="h", de="km", dn="km", u="m s-1", v="m s-1",
                 sigma_d="km", sigma_u="m s-1")
    for k, un in units.items(): ds[k].attrs["units"] = un
    ds.attrs.update(product=product, window_id=window_id, duration_class=duration_class,
                    source_file=str(source), crs=crs, notes=notes)
    return ds


# ----------------------------------------------------------------------------- OSI455
def osi455_files(stream, start, end, apply_months=True):
    """(window end, path) for OSI455 daily files whose window lies inside [start, end].

    The file stamp is the nominal window end (12:00 UTC); the window starts 24 h earlier.
    Daily files only (<YYYY>/<MM>/*.nc): the yearly aggregate in <YYYY>/ is never read (§2).
    """
    out = []
    for y in range(start.year, end.year + 1):
        for f in sorted(glob.glob(str(C.OSI455_ROOTS[stream] / f"{y}/[01][0-9]/*.nc"))):
            stamp = Path(f).stem.split("-")[-1][:12]
            t_end = dt.datetime.strptime(stamp, "%Y%m%d%H%M").replace(tzinfo=UTC)
            if t_end - dt.timedelta(hours=24) < start or t_end > end: continue
            if apply_months and t_end.month not in C.OSI455_MONTHS[stream]: continue
            out.append((t_end, f))
    return out


def read_osi455(path, stream):
    """One OSI455 daily file (stream 'merged' or 'single') as the standard Dataset."""
    with nc.Dataset(path) as d:
        d.set_auto_mask(True)
        g = lambda k: np.ma.filled(d[k][0].astype("f8"), np.nan)
        xc = d["xc"][:].data.astype("f8"); yc = d["yc"][:].data.astype("f8")
        lat0 = np.ma.filled(d["lat"][:].astype("f8"), np.nan); lon0 = np.ma.filled(d["lon"][:].astype("f8"), np.nan)
        dX, dY = g("dX"), g("dY")
        t0s, t1s = g("t0"), g("t1")
        flag = np.ma.filled(d["status_flag"][0].astype("i2"), -1)
        sigma_d = g("uncert_dX_and_dY")
        t_end = float(d["time_bnds"][0, 1])
    # End point = node + (dX, dY) in EASE2 km, mapped back to lon/lat. In the merged files this equals the
    # file's lat1/lon1 to < 1 m; in the single-sensor files lat1/lon1 disagree with dX/dY (median ~22 km,
    # step 1 check) while dX/dY agree with merged, so lat1/lon1 are not used. dX/dY place the end point
    # only; displacements are then geodesic (never the projected dX/dY lengths).
    X0, Y0 = np.meshgrid(xc, yc)
    x1 = X0 + dX; y1 = Y0 + dY
    inv = Transformer.from_crs(OSI455_CRS, "EPSG:4326", always_xy=True)
    lon1, lat1 = (np.asarray(a) for a in inv.transform(x1 * 1e3, y1 * 1e3))
    bad = ~np.isfinite(x1); lon1[bad] = np.nan; lat1[bad] = np.nan
    notes = ["end point from dX/dY (file lat1/lon1 not used; step 1)"]
    if stream == "merged":
        # exact 12:00 -> 12:00 UTC windows by definition (D2); the file's per-pixel t0/t1 are kept as a check
        has = np.isfinite(t0s)
        t1s = np.where(has, t_end, np.nan); t0s = np.where(has, t_end - 24 * H, np.nan)
        notes.append("merged: t0/t1 set to the nominal 12:00 -> 12:00 UTC window (D2)")
    t0 = _to_dt64(t0s, EPOCH_1978); t1 = _to_dt64(t1s, EPOCH_1978)
    T = (t1s - t0s) / H
    win_ok = np.isfinite(T)
    if stream == "single":
        lo, hi = C.OSI455_SINGLE_WINDOW_HOURS
        win_ok &= (T >= lo) & (T <= hi)
    masks = dict(valid_main=np.isin(flag, C.OSI455_FLAGS_MAIN) & win_ok,
                 valid_sens=np.isin(flag, C.OSI455_FLAGS_SENSITIVITY) & win_ok)
    for f_ in C.OSI455_FLAG_COVARIATES: masks[f"cov_{f_}"] = flag == f_
    geod = CRS(OSI455_CRS).get_geod()
    stamp = Path(path).stem.split("-")[-1][:12]
    return _standard(f"OSI455_{stream}", stamp, path, OSI455_CRS, lon0, lat0, lon1, lat1, X0, Y0, x1, y1,
                     t0, t1, flag.astype("i2"), sigma_d, geod, masks, "; ".join(notes), "24h", xc, yc)


# ----------------------------------------------------------------------------- raw S2S
def _parse_iso(s):
    return dt.datetime.strptime(s, "%Y-%m-%dT%H:%M:%SZ").replace(tzinfo=UTC)


def s2s_pairs(start, end, pair_hours=None):
    """Raw S2S pair files whose start and end swaths lie inside [start, end] and whose swath-level
    duration is within pair_hours (default config.S2S_PAIR_HOURS). Returns dicts sorted by start
    time: path, s_id, e_id, ts, te (aware datetimes), hours. Per-pixel offsets (<= ~18 min) can put
    a pixel's end time slightly past the swath time; read_s2s re-checks duration per pixel."""
    lo, hi = pair_hours or C.S2S_PAIR_HOURS
    out = []
    day = (start - dt.timedelta(days=1)).date()
    while day <= end.date():
        for f in sorted(glob.glob(str(C.S2S_ROOT / f"{day:%Y/%m/%d}/*.nc"))):
            stem = Path(f).stem.split("_")
            ts = dt.datetime.strptime(stem[-2][:14], "%Y%m%d%H%M%S").replace(tzinfo=UTC)
            te = dt.datetime.strptime(stem[-1][:14], "%Y%m%d%H%M%S").replace(tzinfo=UTC)
            h = (te - ts).total_seconds() / H
            if ts >= start and te <= end and lo <= h <= hi:
                out.append(dict(path=f, s_id=stem[-2], e_id=stem[-1], ts=ts, te=te, hours=h))
        day += dt.timedelta(days=1)
    return sorted(out, key=lambda p: (p["ts"], p["te"]))


def s2s_sigma_d(T_hours):
    """Interim S2S node sigma_d(T) (km, per component): config.S2S_SIGMA_D_CURVE, linear in log T,
    held constant beyond the end points."""
    t, s = np.array(C.S2S_SIGMA_D_CURVE).T
    return np.interp(np.log(np.clip(T_hours, 1e-3, None)), np.log(t), s)


def read_s2s(pair, pair_hours=None):
    """One raw S2S pair file (a dict from s2s_pairs, or a path) as the standard Dataset."""
    if not isinstance(pair, dict):
        stem = Path(pair).stem.split("_"); pair = dict(path=str(pair), s_id=stem[-2], e_id=stem[-1])
    lo, hi = pair_hours or C.S2S_PAIR_HOURS
    with nc.Dataset(pair["path"]) as d:
        d.set_auto_mask(True)
        g = lambda k: np.ma.filled(d[k][0].astype("f8"), np.nan)
        xc = d["xc"][:].data.astype("f8"); yc = d["yc"][:].data.astype("f8")
        lat0 = np.ma.filled(d["lat"][:].astype("f8"), np.nan); lon0 = np.ma.filled(d["lon"][:].astype("f8"), np.nan)
        dx, dy = g("driftX"), g("driftY")
        o0, o1 = g("t0"), g("t1")
        flag = np.ma.filled(d["flag"][0].astype("i2"), -1)
        proj4 = d["Polar_Stereographic_Grid"].proj4_string
        ts = _parse_iso(d.start_date_and_time); te = _parse_iso(d.end_date_and_time)
    crs = CRS.from_proj4(proj4)
    X0, Y0 = np.meshgrid(xc, yc)
    x1 = X0 + dx; y1 = Y0 + dy
    inv = Transformer.from_crs(crs, "EPSG:4326", always_xy=True)
    lon1, lat1 = (np.asarray(a) for a in inv.transform(x1 * 1e3, y1 * 1e3))
    bad = ~np.isfinite(x1); lon1[bad] = np.nan; lat1[bad] = np.nan
    t0 = _to_dt64(o0, ts); t1 = _to_dt64(o1, te)
    T = (t1 - t0).astype("timedelta64[s]").astype("float64") / H
    rng = np.isfinite(T) & (T >= lo) & (T <= hi)
    fac = np.ones(flag.shape)
    provisional = []
    for f_, k in C.S2S_SIGMA_FLAG_FACTOR.items():
        if k is None: provisional.append(f_)
        else: fac[flag == f_] = k
    sigma_d = s2s_sigma_d(T) * fac
    masks = dict(valid_main=np.isin(flag, C.S2S_FLAGS_MAIN) & rng,
                 valid_sens=np.isin(flag, C.S2S_FLAGS_SENSITIVITY) & rng)
    for f_ in C.S2S_FLAG_COVARIATES: masks[f"cov_{f_}"] = flag == f_
    notes = "sigma_d: interim L21 curve (§6)"
    if provisional: notes += f"; flag factors for {provisional} not yet set (1.0 used)"
    wid = f"{pair['s_id']}_{pair['e_id']}"
    return _standard("S2S_raw", wid, pair["path"], proj4, lon0, lat0, lon1, lat1, X0, Y0, x1, y1,
                     t0, t1, flag, sigma_d, crs.get_geod(), masks, notes, "pair", xc, yc)
