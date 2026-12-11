"""Build step 1 check: the satellite readers (scripts/satdrift.py) against known values.

Purpose : confirm that OSI455_merged, OSI455_single and raw S2S come out of the readers with
          correct end points, displacements, windows, sigma, flags and counts over the span,
          and measure the S2S sigma factor for flags 13 and 17 by triplet closure.
Design  : PipelineDesign_ModelSatellite.md §2, §6, D2, D5, §11 (step 1).
Inputs  : OSI455 daily files and raw S2S pairs inside config.SPAN_UTC.
Outputs : checks/results/s1_readers.{md,json} and s1_readers.png.
Usage   : python checks/s1_readers.py

Expected values (design note §2, D2):
- OSI455 dX/dY equal the projected end-point differences to < 1 m.
- OSI455 projected dX/dY differ from true displacements by up to ~3.3% in length, ~1.9° in direction.
- Merged windows exactly 24.0 h; single 2019 window lengths median 23.97 h, 5-95% 21.9-26.4 h.
- OSI455_single file sigma 2.9 / 5.3 / 8.3 km for flags 30 / 20 / 21.
- S2S per-pixel time offsets about 135-1078 s; pair counts and durations as in step 0.
Triplet closure: for swaths A < B < C with pairs AB, BC and AC held and AC within the pair range,
r = d_AC - (d_AB + d_BC) at each node (projected km). With independent leg errors of equal sigma,
var(r) = 3 sigma^2; if one leg carries a flag with factor k, var(r) = (2 + k^2) sigma^2, so
k^2 = 3 var_flag / var_0 - 2. Robust variance: (1.4826 MAD)^2.
"""
import collections, datetime as dt, json, logging, subprocess, sys
from pathlib import Path

import numpy as np
from pyproj import CRS, Transformer

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import config as C  # noqa: E402
import satdrift as sd  # noqa: E402

log = logging.getLogger("s1")
H = 3600.0


def git_state():
    try:
        h = subprocess.run(["git", "-C", C.REPO_ROOT, "rev-parse", "--short", "HEAD"], capture_output=True, text=True).stdout.strip()
        dirty = bool(subprocess.run(["git", "-C", C.REPO_ROOT, "status", "--porcelain"], capture_output=True, text=True).stdout.strip())
    except OSError:
        h, dirty = "unknown", True
    return h, dirty


def pct(a, q=(1, 5, 50, 95, 99)):
    a = np.asarray(a, float); a = a[np.isfinite(a)]
    return {f"p{k}": float(np.percentile(a, k)) for k in q} if a.size else None


def robust_var(r):
    r = r[np.isfinite(r)]
    return float((1.4826 * np.median(np.abs(r - np.median(r)))) ** 2) if r.size else np.nan


# ----------------------------------------------------------------------------- OSI455
def check_osi455(stream, start, end):
    import netCDF4 as nc
    files = sd.osi455_files(stream, start, end)
    tr = Transformer.from_crs("EPSG:4326", sd.OSI455_CRS, always_xy=True)
    geod = CRS(sd.OSI455_CRS).get_geod()
    dx_err, rt_err, len_ratio, ang, T_all, sig_by_flag, speed = [], [], [], [], [], collections.defaultdict(set), []
    counts, flags, nan_leak, merged_dev = [], collections.Counter(), 0, 0.0
    for t_end, f in files:
        ds = sd.read_osi455(f, stream)
        m = ds.valid_main.values
        with nc.Dataset(f) as d:
            dX = np.ma.filled(d["dX"][0].astype("f8"), np.nan); dY = np.ma.filled(d["dY"][0].astype("f8"), np.nan)
            flat1 = np.ma.filled(d["lat1"][0].astype("f8"), np.nan); flon1 = np.ma.filled(d["lon1"][0].astype("f8"), np.nan)
            ft0 = np.ma.filled(d["t0"][0].astype("f8"), np.nan); ft1 = np.ma.filled(d["t1"][0].astype("f8"), np.nan)
        x0, y0, x1, y1 = (ds[k].values for k in ("x0", "y0", "x1", "y1"))
        fx1, fy1 = (np.asarray(a) / 1e3 for a in tr.transform(flon1, flat1))                      # file lat1/lon1, projected
        dx_err.append(np.hypot((fx1 - x0) - dX, (fy1 - y0) - dY)[m] * 1e3)                       # m: file end point vs dX/dY
        rx, ry = tr.transform(ds.lon1.values[m], ds.lat1.values[m])
        rt_err.append(np.hypot(np.asarray(rx) / 1e3 - x1[m], np.asarray(ry) / 1e3 - y1[m]) * 1e3)
        # projected (dX, dY) against the true displacement: length ratio and direction difference
        lon0, lat0 = ds.lon0.values[m], ds.lat0.values[m]
        az, _, dist = geod.inv(lon0, lat0, ds.lon1.values[m], ds.lat1.values[m])
        lo_s, la_s, _ = geod.fwd(lon0, lat0, az, np.full(lon0.shape, 1000.0))                 # 1 km along the true azimuth
        xs, ys = tr.transform(lo_s, la_s)
        ux, uy = xs / 1e3 - x0[m], ys / 1e3 - y0[m]
        ok = dist > 5e3                                                                         # ratio and direction for > 5 km
        len_ratio.append((np.hypot(dX[m], dY[m]) / (dist / 1e3))[ok])
        a_true = np.degrees(np.arctan2(uy, ux)); a_proj = np.degrees(np.arctan2(dY[m], dX[m]))
        ang.append(((a_proj - a_true + 180) % 360 - 180)[ok])
        T_all.append(ds.T.values[m])
        for fl in np.unique(ds.flag.values[m]): sig_by_flag[int(fl)].update(np.round(np.unique(ds.sigma_d.values[m & (ds.flag.values == fl)]), 2).tolist())
        speed.append(np.hypot(ds.u.values, ds.v.values)[m] * 100)
        counts.append(dict(window=ds.attrs["window_id"], main=int(m.sum()), sens=int(ds.valid_sens.values.sum()), cov21=int((m & ds.cov_21.values).sum())))
        fl = ds.flag.values; flags.update(fl[fl >= 20].tolist())
        nan_leak += int(sum(np.isnan(ds[k].values[m]).sum() for k in ("de", "dn", "u", "v", "T", "sigma_u", "lon1", "lat1")))
        if stream == "merged":
            has = np.isfinite(ft0) & m
            merged_dev = max(merged_dev, float(np.nanmax(np.abs((ft1 - ft0)[has] / H - 24.0))) if has.any() else 0.0)
    cat = np.concatenate
    lr = cat(len_ratio); an = cat(ang); T = cat(T_all)
    tot = sum(flags.values())
    out = dict(
        windows=len(files), first_window_end=files[0][0].isoformat(), last_window_end=files[-1][0].isoformat(),
        vectors_main_per_window=pct([c["main"] for c in counts], (0, 50, 100)),
        vectors_main_total=int(sum(c["main"] for c in counts)), vectors_sens_total=int(sum(c["sens"] for c in counts)),
        cov21_share=float(sum(c["cov21"] for c in counts) / max(sum(c["main"] for c in counts), 1)),
        flag_share_valid={str(k): v / tot for k, v in sorted(flags.items())},
        file_endpoint_vs_dXdY_m=dict(median=float(np.median(cat(dx_err))), p99=float(np.percentile(cat(dx_err), 99)), max=float(cat(dx_err).max())),
        reader_endpoint_roundtrip_m=float(cat(rt_err).max()),
        projected_length_over_true=dict(min=float(lr.min()), max=float(lr.max()), p1=float(np.percentile(lr, 1)), p99=float(np.percentile(lr, 99))),
        projected_minus_true_direction_deg=dict(min=float(an.min()), max=float(an.max()), p1=float(np.percentile(an, 1)), p99=float(np.percentile(an, 99))),
        window_hours=dict(**pct(T, (0, 1, 5, 50, 95, 99, 100)), mean=float(T.mean())),
        sigma_km_by_flag={str(k): sorted(v)[:3] + (["…"] if len(v) > 3 else []) for k, v in sorted(sig_by_flag.items())},
        speed_cm_s=pct(cat(speed)),
        nan_in_valid=nan_leak)
    if stream == "merged": out["file_t1_minus_t0_max_dev_from_24h"] = merged_dev
    return out, T


# ----------------------------------------------------------------------------- S2S
def check_s2s(start, end):
    pairs = sd.s2s_pairs(start, end)
    lo, hi = C.S2S_PAIR_HOURS
    log.info("S2S: %d pairs in span", len(pairs))
    first = sd.read_s2s(pairs[0])
    crs = CRS.from_proj4(first.attrs["crs"])
    fwd = Transformer.from_crs("EPSG:4326", crs, always_xy=True)
    xs, ys = fwd.transform(first.lon0.values, first.lat0.values)
    node_rt = float(np.nanmax(np.hypot(xs / 1e3 - first.x0.values, ys / 1e3 - first.y0.values)) * 1e3)
    store = {}                                                   # (s_id, e_id) -> (dx, dy, flag) for triplets
    off0, off1, end_rt, speed, n_main, n_by_flag, dur, nan_leak, pix_out = [], [], 0.0, [], [], collections.Counter(), [], 0, 0
    for n, p in enumerate(pairs):
        if n % 500 == 0: log.info("S2S pair %d/%d", n, len(pairs))
        ds = sd.read_s2s(p)
        m = ds.valid_main.values; f = ds.flag.values
        anyv = np.isin(f, C.S2S_FLAGS_MAIN) & np.isfinite(ds.de.values)
        t0 = ds.t0.values; t1 = ds.t1.values
        ts64 = np.datetime64(p["ts"].replace(tzinfo=None), "s"); te64 = np.datetime64(p["te"].replace(tzinfo=None), "s")
        if anyv.any():
            off0.append((t0[anyv] - ts64).astype("f8")); off1.append((t1[anyv] - te64).astype("f8"))
            pix_out += int((anyv & ~m).sum())
        if m.any():
            x1, y1 = ds.x1.values[m], ds.y1.values[m]
            xs, ys = fwd.transform(ds.lon1.values[m], ds.lat1.values[m])
            end_rt = max(end_rt, float(np.max(np.hypot(xs / 1e3 - x1, ys / 1e3 - y1)) * 1e3))
            speed.append(np.hypot(ds.u.values, ds.v.values)[m] * 100)
            nan_leak += int(sum(np.isnan(ds[k].values[m]).sum() for k in ("de", "dn", "u", "v", "T", "sigma_u", "lon1", "lat1")))
            n_by_flag.update(f[m].tolist())
        n_main.append(int(m.sum())); dur.append(p["hours"])
        store[(p["s_id"], p["e_id"])] = ((ds.x1.values - ds.x0.values).astype("f4"), (ds.y1.values - ds.y0.values).astype("f4"),
                                          np.where(np.isfinite(ds.x1.values), f, -1).astype("i2"))
    tri = triplets(pairs, store)
    cat = np.concatenate
    tot = sum(n_by_flag.values())
    return dict(
        pairs=len(pairs), pairs_lt_3h=int(sum(d < 3 for d in dur)), duration_hours=pct(dur, (0, 5, 50, 95, 100)),
        first_start=pairs[0]["ts"].isoformat(), last_end=pairs[-1]["te"].isoformat(),
        vectors_main_per_pair=pct(n_main, (5, 50, 95)), vectors_main_total=int(sum(n_main)),
        flag_share_main={str(k): v / tot for k, v in sorted(n_by_flag.items())},
        pixel_offsets_s=dict(t0=pct(cat(off0), (0, 50, 100)), t1=pct(cat(off1), (0, 50, 100))),
        pixels_dropped_by_per_pixel_duration=pix_out,
        node_projection_roundtrip_m=node_rt, end_point_roundtrip_m=end_rt,
        speed_cm_s=pct(cat(speed)), nan_in_valid=nan_leak, triplets=tri), dur


def triplets(pairs, store):
    """Closure residuals by flag class over all held triplets with AC in the pair range."""
    by_end = collections.defaultdict(list)
    for (s, e) in store: by_end[s].append(e)
    t_of = {}
    for p in pairs: t_of[p["s_id"]] = p["ts"]; t_of[p["e_id"]] = p["te"]
    keys = ["0", "13x1", "13x2", "13x3", "17x1", "17x2", "17x3", "mixed"]
    res = {k: [] for k in keys}
    ntri = 0
    for (a, c) in store:
        for b in by_end[a]:
            if b == c or (b, c) not in store or not (t_of[a] < t_of[b] < t_of[c]): continue
            ntri += 1
            (x1, y1, f1), (x2, y2, f2), (x3, y3, f3) = store[(a, b)], store[(b, c)], store[(a, c)]
            ok = np.isin(f1, C.S2S_FLAGS_MAIN) & np.isin(f2, C.S2S_FLAGS_MAIN) & np.isin(f3, C.S2S_FLAGS_MAIN)
            if not ok.any(): continue
            rx = x3 - (x1 + x2); ry = y3 - (y1 + y2)
            n13 = (f1 == 13).astype(int) + (f2 == 13) + (f3 == 13)
            n17 = (f1 == 17).astype(int) + (f2 == 17) + (f3 == 17)
            sels = [("0", ok & (n13 == 0) & (n17 == 0)), ("mixed", ok & (n13 > 0) & (n17 > 0))]
            sels += [(f"13x{n}", ok & (n13 == n) & (n17 == 0)) for n in (1, 2, 3)]
            sels += [(f"17x{n}", ok & (n17 == n) & (n13 == 0)) for n in (1, 2, 3)]
            for key, sel in sels:
                if sel.any(): res[key].append(np.concatenate([rx[sel], ry[sel]]))
    out = dict(triplets=ntri)
    v0 = None
    for key, lst in res.items():
        r = np.concatenate(lst).astype("f8") if lst else np.array([])
        rv = robust_var(r)
        d = dict(n_components=int(r.size), sigma_closure_robust_km=float(np.sqrt(rv)) if r.size else None,
                 sigma_closure_rms_km=float(np.sqrt(np.mean(r ** 2))) if r.size else None)
        if key == "0":
            v0 = rv; d["sigma_leg_robust_km"] = float(np.sqrt(rv / 3)); d["sigma_leg_rms_km"] = float(np.sqrt(np.mean(r ** 2) / 3))
            v0_rms = float(np.mean(r ** 2))
        elif key != "mixed" and r.size and v0:
            n = int(key[-1])                                    # legs carrying the flag: var = ((3 - n) + n k^2) sigma^2
            k2 = (3 * rv / v0 - (3 - n)) / n; k2r = (3 * float(np.mean(r ** 2)) / v0_rms - (3 - n)) / n
            d["factor_k_robust"] = float(np.sqrt(k2)) if k2 > 0 else 0.0
            d["factor_k_rms"] = float(np.sqrt(k2r)) if k2r > 0 else 0.0
        out[key] = d
        out[f"_r_{key}"] = r
    return out


# ----------------------------------------------------------------------------- report
def main():
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s")
    out = C.CHECK_RESULTS; out.mkdir(parents=True, exist_ok=True)
    start, end = sd.span()
    R = {}
    T_osi = {}
    for stream in ("merged", "single"):
        log.info("OSI455 %s", stream)
        R[f"OSI455_{stream}"], T_osi[stream] = check_osi455(stream, start, end)
    R["S2S_raw"], dur = check_s2s(start, end)
    tri = R["S2S_raw"]["triplets"]
    resid = {k[3:]: tri.pop(k) for k in list(tri) if k.startswith("_r_")}
    git_h, dirty = git_state()
    S = dict(provenance=dict(script="checks/s1_readers.py", git_commit=git_h, uncommitted_changes=dirty,
                             created=dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"), span_utc=list(C.SPAN_UTC)),
             results=R)
    (out / "s1_readers.json").write_text(json.dumps(S, indent=1))
    figure(out, T_osi["single"], dur, resid)
    write_md(out, S)
    log.info("done: %s", out)


S1, S2, INK, INK2 = "#257de0", "#f47230", "#191919", "#666666"


def _style(ax):
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    for s in ("left", "bottom"): ax.spines[s].set_color(INK2)
    ax.tick_params(colors=INK2, labelsize=8); ax.grid(color="#e6e6e6", lw=0.6); ax.set_axisbelow(True)


def figure(out, T_single, dur, resid):
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axs = plt.subplots(1, 3, figsize=(14, 3.8), constrained_layout=True)
    ax = axs[0]; _style(ax)
    ax.hist(T_single, bins=np.arange(18, 30.25, 0.25), color=S1, edgecolor="white", linewidth=0.5)
    ax.set_xlabel("OSI455_single window length (h), main set, span", fontsize=8, color=INK2); ax.set_ylabel("vectors", fontsize=8, color=INK2)
    ax = axs[1]; _style(ax)
    t = np.geomspace(1.5, 24, 200)
    ax.plot(t, sd.s2s_sigma_d(t), color=S1, lw=2, label="interim σ_d(T) (config)")
    pts = np.array(C.S2S_SIGMA_D_CURVE); ax.plot(pts[:, 0], pts[:, 1], "o", color=S1, ms=6)
    ax2 = ax.twinx(); hv, _, _ = ax2.hist(dur, bins=np.arange(0, 24.5, 1), color="#cce3fd", zorder=0)
    ax2.set_ylim(0, 3 * hv.max()); ax2.set_yticks([]); ax.set_zorder(ax2.get_zorder() + 1); ax.patch.set_visible(False)
    ax.set_xlim(0, 50)
    ax.set_xlabel("S2S pair duration (h); bars: pairs in span", fontsize=8, color=INK2); ax.set_ylabel("σ_d per component (km)", fontsize=8, color=INK2)
    ax.legend(fontsize=8, frameon=False, loc="upper left")
    ax = axs[2]; _style(ax)
    bins = np.linspace(-4, 4, 81)
    for key, col, lab in (("0", S1, "all flag 0"), ("13x1", S2, "one flag-13 leg"), ("17x3", "#00b894", "three flag-17 legs")):
        r = resid.get(key, np.array([]))
        if r.size: ax.hist(r, bins=bins, density=True, histtype="step", lw=2, color=col, label=f"{lab} (n={r.size})")
    ax.set_xlabel("S2S triplet closure residual (km, per component)", fontsize=8, color=INK2); ax.set_ylabel("density", fontsize=8, color=INK2)
    ax.legend(fontsize=8, frameon=False)
    fig.savefig(out / "s1_readers.png", dpi=130); plt.close(fig)


def write_md(out, S):
    R = S["results"]; L = []
    f = lambda v, p=".2f": "–" if v is None else format(v, p)
    L.append("# Step 1: readers check (ROADMAP C2; design note §11, step 1)\n")
    L.append(f"Generated by `checks/s1_readers.py` on {S['provenance']['created']} at commit `{S['provenance']['git_commit']}`"
             f"{' (with uncommitted changes)' if S['provenance']['uncommitted_changes'] else ''}. Span {S['provenance']['span_utc'][0]} → {S['provenance']['span_utc'][1]}. "
             "Numbers: `s1_readers.json`. Expected values: the script's docstring.\n")
    L.append("## OSI455\n")
    L.append("| check | expected | merged | single |"); L.append("|---|---|---|---|")
    m, s = R["OSI455_merged"], R["OSI455_single"]
    rows = [
        ("windows (ends)", "14 (16–29 Jul, 12 UTC)", f"{m['windows']}", f"{s['windows']}"),
        ("main-set vectors, total (per window min / median / max)", "–",
         f"{m['vectors_main_total']} ({m['vectors_main_per_window']['p0']:.0f} / {m['vectors_main_per_window']['p50']:.0f} / {m['vectors_main_per_window']['p100']:.0f})",
         f"{s['vectors_main_total']} ({s['vectors_main_per_window']['p0']:.0f} / {s['vectors_main_per_window']['p50']:.0f} / {s['vectors_main_per_window']['p100']:.0f})"),
        ("sensitivity-set vectors {20, 30}", "–", f"{m['vectors_sens_total']}", f"{s['vectors_sens_total']}"),
        ("flag-21 share of main set", "~1% merged; ~5% single", f"{m['cov21_share']:.1%}", f"{s['cov21_share']:.1%}"),
        ("file lat1/lon1 vs node + dX/dY: median / max (m)", "< 1", f"{m['file_endpoint_vs_dXdY_m']['median']:.2f} / {m['file_endpoint_vs_dXdY_m']['max']:.2f}",
         f"{s['file_endpoint_vs_dXdY_m']['median']:.0f} / {s['file_endpoint_vs_dXdY_m']['max']:.0f}"),
        ("reader end point lon/lat → x/y round trip, max (m)", "< 0.01", f(m['reader_endpoint_roundtrip_m'], ".4f"), f(s['reader_endpoint_roundtrip_m'], ".4f")),
        ("projected / true length, min–max (vectors > 5 km)", "within ±3.3%", f"{m['projected_length_over_true']['min']:.4f}–{m['projected_length_over_true']['max']:.4f}",
         f"{s['projected_length_over_true']['min']:.4f}–{s['projected_length_over_true']['max']:.4f}"),
        ("projected − true direction, min–max (°; vectors > 5 km)", "within ±1.9°", f"{m['projected_minus_true_direction_deg']['min']:.2f}–{m['projected_minus_true_direction_deg']['max']:.2f}",
         f"{s['projected_minus_true_direction_deg']['min']:.2f}–{s['projected_minus_true_direction_deg']['max']:.2f}"),
        ("window length (h): median; 5–95%; range", "merged 24.0; single 23.97, 21.9–26.4 (2019)",
         f"{m['window_hours']['p50']:.2f}; {m['window_hours']['p5']:.2f}–{m['window_hours']['p95']:.2f}; {m['window_hours']['p0']:.2f}–{m['window_hours']['p100']:.2f}",
         f"{s['window_hours']['p50']:.2f}; {s['window_hours']['p5']:.2f}–{s['window_hours']['p95']:.2f}; {s['window_hours']['p0']:.2f}–{s['window_hours']['p100']:.2f}"),
        ("σ_d by flag (km; first values)", "single 30: 2.9, 20: 5.3, 21: 8.3",
         "; ".join(f"{k}: {', '.join(map(str, v))}" for k, v in m["sigma_km_by_flag"].items()),
         "; ".join(f"{k}: {', '.join(map(str, v))}" for k, v in s["sigma_km_by_flag"].items())),
        ("speed (cm/s): 5 / 50 / 95%", "plausible", f"{m['speed_cm_s']['p5']:.1f} / {m['speed_cm_s']['p50']:.1f} / {m['speed_cm_s']['p95']:.1f}",
         f"{s['speed_cm_s']['p5']:.1f} / {s['speed_cm_s']['p50']:.1f} / {s['speed_cm_s']['p95']:.1f}"),
        ("NaN in valid vectors", "0", f"{m['nan_in_valid']}", f"{s['nan_in_valid']}"),
    ]
    for r in rows: L.append("| " + " | ".join(r) + " |")
    L.append(f"\nMerged files' own t1 − t0: largest departure from 24 h = {m['file_t1_minus_t0_max_dev_from_24h']:.3f} h (the reader uses the nominal window).\n")
    L.append("## Raw S2S (0–24 h pairs)\n")
    q = R["S2S_raw"]
    L.append("| check | expected | result |"); L.append("|---|---|---|")
    rows = [
        ("pairs in span (of which < 3 h)", "≤ 3472 (all holdings, step 0)", f"{q['pairs']} ({q['pairs_lt_3h']})"),
        ("first start / last end swath", "inside 15 Jul 00 – 30 Jul 00 UTC", f"{q['first_start']} / {q['last_end']}"),
        ("main-set vectors per pair: 5 / 50 / 95%", "median ~95 nominal (all pairs)",
         f"{q['vectors_main_per_pair']['p5']:.0f} / {q['vectors_main_per_pair']['p50']:.0f} / {q['vectors_main_per_pair']['p95']:.0f} (total {q['vectors_main_total']})"),
        ("flag shares of main set", "–", ", ".join(f"{k}: {v:.1%}" for k, v in q["flag_share_main"].items())),
        ("pixel offsets t0 / t1 (s): min–max", "~135–1078 (design-phase sample)",
         f"{q['pixel_offsets_s']['t0']['p0']:.0f}–{q['pixel_offsets_s']['t0']['p100']:.0f} / {q['pixel_offsets_s']['t1']['p0']:.0f}–{q['pixel_offsets_s']['t1']['p100']:.0f}"),
        ("vectors dropped by per-pixel duration", "few", f"{q['pixels_dropped_by_per_pixel_duration']}"),
        ("node lon/lat → x/y round trip, max (m)", "< 1 (file lat/lon are float32)", f"{q['node_projection_roundtrip_m']:.2f}"),
        ("end point x/y → lon/lat → x/y, max (m)", "< 0.01", f"{q['end_point_roundtrip_m']:.4f}"),
        ("speed (cm/s): 5 / 50 / 95%", "plausible", f"{q['speed_cm_s']['p5']:.1f} / {q['speed_cm_s']['p50']:.1f} / {q['speed_cm_s']['p95']:.1f}"),
        ("NaN in valid vectors", "0", f"{q['nan_in_valid']}"),
    ]
    for r in rows: L.append("| " + " | ".join(r) + " |")
    t = q["triplets"]
    L.append(f"\n**Triplet closure** ({t['triplets']} held triplets with AC in 0–24 h; residual per component):\n")
    L.append("| legs | components | σ_closure robust / rms (km) | implied leg σ (km) or factor k on σ_d |"); L.append("|---|---|---|---|")
    labs = [("0", "all flag 0")] + [(f"{fl}x{n}", f"{n} flag-{fl} leg{'s' if n > 1 else ''}, rest 0") for fl in (13, 17) for n in (1, 2, 3)] + [("mixed", "flag-13 and flag-17 legs")]
    for key, lab in labs:
        d = t.get(key, {})
        extra = (f"leg σ {d['sigma_leg_robust_km']:.2f} / {d['sigma_leg_rms_km']:.2f}" if key == "0"
                 else (f"k = {d['factor_k_robust']:.2f} (robust) / {d['factor_k_rms']:.2f} (rms)" if "factor_k_robust" in d else "–"))
        L.append(f"| {lab} | {d.get('n_components', 0)} | {f(d.get('sigma_closure_robust_km'))} / {f(d.get('sigma_closure_rms_km'))} | {extra} |")
    L.append("\nk is the multiplier on the interim σ_d(T) for a vector carrying that flag (config.S2S_SIGMA_FLAG_FACTOR), "
             "assuming independent leg errors; geolocation offsets cancel in the closure, so these are matching errors only.\n")
    L.append("![readers check](s1_readers.png)\n")
    (out / "s1_readers.md").write_text("\n".join(L))


if __name__ == "__main__":
    main()
