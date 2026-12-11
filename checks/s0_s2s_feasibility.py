"""Build step 0: S2S feasibility data checks for S2S_tinv (ROADMAP B8; design note verification 13).

Purpose : decide whether raw S2S pair tensors can be inverted to sub-daily (3, 6 or 12 h)
          fixed-cell tensors, the starting bin length, and the S2S flag rule. Data check
          only: no pipeline code, nothing written to ~/Data.
Design  : PipelineDesign_ModelSatellite.md §2 (S2S_tinv), D2, D5, §8, §11 (step 0).
Inputs  : raw S2S pair files (config.S2S_ROOT/<YYYY>/<MM>/<DD>/*.nc); ORCA025 v2 `_icemod`
          time_counter_bounds (record alignment only).
Outputs : checks/results/s0_s2s_feasibility.{md,json} and s0_*.png.
Usage   : python checks/s0_s2s_feasibility.py                      # defaults: July 2019, config pair range
          python checks/s0_s2s_feasibility.py --pair-hours 3 24    # the earlier 3-24 h range
          python checks/s0_s2s_feasibility.py --min-bin-share 0.6  # revise a threshold

Definitions (step 0, revised 2026-12-11 second run):
- Pair range: --pair-hours (default config.S2S_PAIR_HOURS, 0-24 h since the step 0 decisions).
- Cell: dual quad of 2 x 2 adjacent 62.5 km S2S nodes. A pair gives a valid four-corner tensor
  in a cell when all four corners carry a flag in the tested set (and finite drift) and the
  cell-mean pair duration T = (t_end + t1) - (t_start + t0) is within the pair range.
- Valid swath time for a cell: a swath that is the start or end of a valid pair in that cell,
  at the cell-mean per-pixel time. Swaths passing over the cell with flagged corners do not count.
- Usable span: the 3 h bins for which every in-range swath pair that could overlap the bin is
  held as a file (so coverage near the ends of the holdings is not under-counted).
- Observed day for a cell: a UTC day in the usable span holding >= 1 valid swath time for it.
- Per-cell share (bin length b): fraction of the b-hour bins on the cell's observed days that
  contain >= 1 valid swath time. (On an observed day at least one bin is hit, so the share has
  a floor of b/24: 12.5% at 3 h, 25% at 6 h, 50% at 12 h.)
- All cells with >= 1 observed day are assessed; no core/edge split, no model-ice condition.
  Area statistics weight each cell by its true area.
- Redundancy: valid pairs with both swath times in the span / (valid swath times in span - 1),
  i.e. pairs per independent swath-to-swath increment.
- Overpass cluster: valid swath times less than 3 h apart (consecutive orbits).
- Decision: for b = 3, 6, 12 h in turn, take the first b at which >= 50% of the assessed area
  has share >= 70% and the area-weighted median redundancy is >= 2; else not viable below
  daily resolution. All thresholds are arguments and are reported with the result.
"""
import argparse, datetime as dt, glob, json, logging, subprocess, sys
from pathlib import Path

import numpy as np
import netCDF4 as nc
from pyproj import Proj

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import config as C  # noqa: E402

log = logging.getLogger("s0")
H = 3600.0
EPOCH = dt.datetime(1970, 1, 1, tzinfo=dt.timezone.utc)


def to_s(t):                       # datetime -> seconds since 1970 (float)
    return (t - EPOCH).total_seconds()


def parse_iso(s):
    return dt.datetime.strptime(s, "%Y-%m-%dT%H:%M:%SZ").replace(tzinfo=dt.timezone.utc)


def git_state():
    root = C.REPO_ROOT
    try:
        h = subprocess.run(["git", "-C", root, "rev-parse", "--short", "HEAD"], capture_output=True, text=True).stdout.strip()
        dirty = bool(subprocess.run(["git", "-C", root, "status", "--porcelain"], capture_output=True, text=True).stdout.strip())
    except OSError:
        h, dirty = "unknown", True
    return h, dirty


# ----------------------------------------------------------------------------- S2S inventory
def list_pairs(year, month):
    files = sorted(glob.glob(str(C.S2S_ROOT / f"{year}/{month:02d}/*/*.nc")))
    pairs = []
    for f in files:
        with nc.Dataset(f) as d:
            pairs.append(dict(path=f, s_id=Path(f).stem.split("_")[-2], e_id=Path(f).stem.split("_")[-1],
                              ts=to_s(parse_iso(d.start_date_and_time)), te=to_s(parse_iso(d.end_date_and_time))))
    return pairs


def read_grid(path):
    with nc.Dataset(path) as d:
        return (d["xc"][:].data.astype("f8"), d["yc"][:].data.astype("f8"),
                d["lat"][:].data.astype("f8"), d["lon"][:].data.astype("f8"),
                d["Polar_Stereographic_Grid"].proj4_string)


def read_pair(path):
    with nc.Dataset(path) as d:
        d.set_auto_mask(True)
        flag = d["flag"][0]
        flag = np.where(np.ma.getmaskarray(flag), -1, flag.filled(-1)).astype("i2")
        dx = d["driftX"][0]
        finite = ~np.ma.getmaskarray(dx) & np.isfinite(dx.filled(np.nan))
        t0 = d["t0"][0].astype("f8").filled(np.nan)
        t1 = d["t1"][0].astype("f8").filled(np.nan)
    return flag, finite, t0, t1


def corners(a):
    return a[:-1, :-1], a[:-1, 1:], a[1:, :-1], a[1:, 1:]


def cmean(a):
    c = corners(a)
    return (c[0] + c[1] + c[2] + c[3]) / 4.0


# ----------------------------------------------------------------------------- usable span
def usable_span(pairs, lo_h, hi_h):
    """3 h bins in which every candidate in-range swath pair overlapping the bin is held."""
    sw = {}
    for p in pairs:
        sw[p["s_id"]] = p["ts"]; sw[p["e_id"]] = p["te"]
    ids = sorted(sw, key=sw.get); t = np.array([sw[i] for i in ids])
    held = {(p["s_id"], p["e_id"]) for p in pairs}
    missing = []
    for i, si in enumerate(ids):
        for j in range(i + 1, len(ids)):
            dtj = (t[j] - t[i]) / H
            if dtj > hi_h: break
            if dtj >= lo_h and (si, ids[j]) not in held:
                missing.append((t[i], t[j]))
    day0 = np.floor(t.min() / 86400) * 86400
    nb = int(np.ceil((t.max() - day0) / (3 * H))) + 1
    edges = day0 + 3 * H * np.arange(nb + 1)
    ok = np.ones(nb, bool)
    for a, b in missing:                       # bins overlapped by a missing candidate pair
        ok[(edges[:-1] < b) & (edges[1:] > a)] = False
    ok[edges[:-1] < t.min() + hi_h * H] = False   # could be crossed by a pair starting before the first held swath
    ok[edges[1:] > t.max() - hi_h * H] = False    # could be crossed by a pair ending after the last held swath
    # longest contiguous run of complete bins
    best, cur, start, bstart = 0, 0, 0, 0
    for k, v in enumerate(ok):
        if v:
            if cur == 0: start = k
            cur += 1
            if cur > best: best, bstart = cur, start
        else:
            cur = 0
    span = (edges[bstart], edges[bstart + best])
    return span, dict(swaths=len(ids), candidate_missing=len(missing), swath_ids=ids, swath_t=t)


# ----------------------------------------------------------------------------- model
def model_alignment(member):
    """Are the model 3 h records on the 3 h UTC grid, 3 h wide and contiguous?"""
    root = C.NEMO_ROOTS["v2"] / member
    off = to_s(dt.datetime(1900, 1, 1, tzinfo=dt.timezone.utc))
    b = []
    for f in sorted(root.glob("*_3h_icemod_*.nc")):
        with nc.Dataset(f) as d:
            b.append(d["time_counter_bounds"][:].astype("f8") + off)
    b = np.concatenate(b)
    aligned = bool(np.all(np.mod(b, 3 * H) == 0) and np.all(b[:, 1] - b[:, 0] == 3 * H) and np.all(b[1:, 0] == b[:-1, 1]))
    return dict(aligned=aligned, n_records=int(len(b)), first=float(b[0, 0]), last=float(b[-1, 1]))


def wquant(v, w, q):
    """Area-weighted quantile."""
    o = np.argsort(v); c = np.cumsum(w[o])
    return float(v[o][min(np.searchsorted(c, q * c[-1]), v.size - 1)])


# ----------------------------------------------------------------------------- main pass
def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--year", type=int, default=2019)
    ap.add_argument("--month", type=int, default=7)
    ap.add_argument("--member", default="ORCA025")
    ap.add_argument("--pair-hours", type=float, nargs=2, default=list(C.S2S_PAIR_HOURS), help="pair duration range (h)")
    ap.add_argument("--bin-hours", type=float, nargs="+", default=[3.0, 6.0, 12.0], help="bin lengths, tested in order")
    ap.add_argument("--min-bin-share", type=float, default=0.7, help="per-cell share of bins with a valid swath time")
    ap.add_argument("--min-area-frac", type=float, default=0.5, help="share of assessed area that must reach min-bin-share")
    ap.add_argument("--min-redundancy", type=float, default=2.0)
    ap.add_argument("--out", default=str(C.CHECK_RESULTS))
    a = ap.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s")
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    lo_h, hi_h = a.pair_hours
    bins = tuple(a.bin_hours)
    assert all(24 % b == 0 and b % 3 == 0 for b in bins), "bin lengths must divide 24 h and be multiples of 3 h"
    CLUSTER_H = 3.0
    sets = C.S2S_FLAG_SETS; sk = list(sets)

    pairs = list_pairs(a.year, a.month)
    log.info("%d pair files", len(pairs))
    xc, yc, lat, lon, proj4 = read_grid(pairs[0]["path"])
    span, inv = usable_span(pairs, lo_h, hi_h)
    ndays = int((span[1] - span[0]) // 86400)
    span = (span[0], span[0] + ndays * 86400)                  # whole UTC days
    log.info("usable span %s -> %s (%d days)", dt.datetime.fromtimestamp(span[0], dt.timezone.utc),
             dt.datetime.fromtimestamp(span[1], dt.timezone.utc), ndays)
    ids = inv["swath_ids"]; sidx = {s: k for k, s in enumerate(ids)}; tsw = inv["swath_t"]; nsw = len(ids)
    ny, nx = lat.shape[0] - 1, lat.shape[1] - 1
    nbins = {bh: int(ndays * 24 / bh) for bh in bins}

    valid_sw = np.zeros((len(sk), nsw, ny, nx), bool)          # swath valid in cell (per flag set)
    sw_off = np.full((nsw, ny, nx), np.nan)                    # cell-mean per-pixel time offset of swath
    off_dev = 0.0
    npairs_span = np.zeros((len(sk), ny, nx), int)
    flag_all, flag_rng, drift_by_flag = {}, {}, {}
    n_cells_C = np.zeros((ny, nx), int); n_with13 = np.zeros((ny, nx), int); n_with17 = np.zeros((ny, nx), int)
    dur_swath = np.array([(p["te"] - p["ts"]) / H for p in pairs])

    for n, p in enumerate(pairs):
        if n % 1000 == 0: log.info("pair %d/%d", n, len(pairs))
        flag, finite, t0, t1 = read_pair(p["path"])
        u, c = np.unique(flag, return_counts=True)
        T_sw = (p["te"] - p["ts"]) / H
        for uu, cc in zip(u.tolist(), c.tolist()):
            flag_all[uu] = flag_all.get(uu, 0) + cc
            if lo_h <= T_sw <= hi_h: flag_rng[uu] = flag_rng.get(uu, 0) + cc
            dd = drift_by_flag.setdefault(uu, [0, 0]); dd[0] += cc; dd[1] += int((finite & (flag == uu)).sum())
        ts_c = p["ts"] + cmean(t0); te_c = p["te"] + cmean(t1)
        T_c = (te_c - ts_c) / H
        in_rng = np.isfinite(T_c) & (T_c >= lo_h) & (T_c <= hi_h)
        both_in = (ts_c >= span[0]) & (te_c <= span[1])
        for k, s in enumerate(sk):
            ok = np.isin(flag, sets[s]) & finite
            c4 = corners(ok); cell = c4[0] & c4[1] & c4[2] & c4[3] & in_rng
            if not cell.any(): continue
            valid_sw[k, sidx[p["s_id"]]] |= cell; valid_sw[k, sidx[p["e_id"]]] |= cell
            npairs_span[k] += cell & both_in
            if s == sk[-1]:
                n_cells_C += cell
                f4 = corners(flag)
                n_with13 += cell & ((f4[0] == 13) | (f4[1] == 13) | (f4[2] == 13) | (f4[3] == 13))
                n_with17 += cell & ((f4[0] == 17) | (f4[1] == 17) | (f4[2] == 17) | (f4[3] == 17))
            for i_sw, tc, base in ((p["s_id"], ts_c, p["ts"]), (p["e_id"], te_c, p["te"])):   # cell-mean swath time offsets
                j = sidx[i_sw]; o = tc - base
                have = np.isfinite(sw_off[j]) & cell
                if have.any(): off_dev = max(off_dev, float(np.nanmax(np.abs(sw_off[j][have] - o[have]))))
                sw_off[j] = np.where(cell & ~np.isfinite(sw_off[j]), o, sw_off[j])

    m = model_alignment(a.member)

    # cell areas (true area of a 62.5 km projected cell)
    P = Proj(proj4)
    xm = 0.5 * (xc[:-1] + xc[1:]) * 1e3; ym = 0.5 * (yc[:-1] + yc[1:]) * 1e3
    XX, YY = np.meshgrid(xm, ym)
    lo_, la_ = P(XX, YY, inverse=True)
    area = (abs(xc[1] - xc[0]) * abs(yc[1] - yc[0])) / P.get_factors(lo_, la_).areal_scale   # km2

    # swath times per cell, observed days, shares, redundancy, clusters
    t_cell = tsw[:, None, None] + sw_off
    res = {}
    for k, s in enumerate(sk):
        vin = valid_sw[k] & np.isfinite(t_cell) & (t_cell >= span[0]) & (t_cell < span[1])
        nswt = vin.sum(0)
        hits = {}
        for bh in bins:
            hit = np.zeros((nbins[bh], ny, nx), bool)
            for j in range(nsw):
                v = vin[j]
                if not v.any(): continue
                bi = np.floor((t_cell[j] - span[0]) / (bh * H)); yy, xx = np.nonzero(v)
                hit[bi[v].astype(int), yy, xx] = True
            hits[bh] = hit
        bpd = int(24 / bins[0])
        obs_day = hits[bins[0]].reshape(ndays, bpd, ny, nx).any(1)
        nobs = obs_day.sum(0)
        anyv = nobs > 0
        w = area[anyv]
        shares = {bh: np.where(anyv, hits[bh].sum(0) / np.maximum(nobs * 24 / bh, 1), np.nan) for bh in bins}
        red = np.where(nswt > 1, npairs_span[k] / np.maximum(nswt - 1, 1), np.nan)
        rv = anyv & np.isfinite(red)
        med_red = wquant(red[rv], area[rv], 0.5)
        dec = {}
        for bh in bins:
            sh = shares[bh][anyv]
            dec[f"{bh:g}h"] = dict(area_frac_ge_thr=float(w[sh >= a.min_bin_share].sum() / w.sum()),
                                   median_share=wquant(sh, w, 0.5), p25_share=wquant(sh, w, 0.25), p75_share=wquant(sh, w, 0.75),
                                   share_floor=bh / 24)
        start = "not viable below daily"
        for bh in bins:
            if dec[f"{bh:g}h"]["area_frac_ge_thr"] >= a.min_area_frac and med_red >= a.min_redundancy:
                start = f"{bh:g} h"; break
        gaps, ncl, cl_len, cw = [], [], [], []
        for yy, xx in zip(*np.nonzero(anyv)):
            tt = np.sort(t_cell[vin[:, yy, xx], yy, xx]); g = np.diff(tt) / H; gaps.extend(g)
            brk = np.concatenate([[0], np.nonzero(g >= CLUSTER_H)[0] + 1, [tt.size]])
            ncl.append((len(brk) - 1) / nobs[yy, xx]); cw.append(area[yy, xx])
            cl_len.extend((tt[brk[1:] - 1] - tt[brk[:-1]]) / H)
        gaps = np.array(gaps); ncl = np.array(ncl); cl_len = np.array(cl_len); cw = np.array(cw)
        inter = gaps[gaps >= CLUSTER_H]
        clusters = dict(per_observed_day_median=wquant(ncl, cw, 0.5), per_observed_day_p10=wquant(ncl, cw, 0.1),
                        per_observed_day_p90=wquant(ncl, cw, 0.9),
                        span_hours_median=float(np.median(cl_len)), span_hours_p90=float(np.percentile(cl_len, 90)),
                        inter_cluster_gap_hours=dict(p10=float(np.percentile(inter, 10)), p50=float(np.median(inter)),
                                                     p90=float(np.percentile(inter, 90)), max=float(inter.max()))) if inter.size else None
        res[s] = dict(
            cells=dict(assessed=int(anyv.sum()), assessed_area_km2=float(w.sum())),
            observed_days=dict(of=ndays, area_median=wquant(nobs[anyv].astype(float), w, 0.5),
                               area_p10=wquant(nobs[anyv].astype(float), w, 0.1), area_p90=wquant(nobs[anyv].astype(float), w, 0.9)),
            decision=dec, median_redundancy=med_red, start_bin=start,
            valid_swath_times_per_observed_day_median=wquant(nswt[anyv] / nobs[anyv], w, 0.5),
            gap_hours=dict(p10=float(np.percentile(gaps, 10)), p50=float(np.median(gaps)), p90=float(np.percentile(gaps, 90))) if gaps.size else None,
            overpass_clusters=clusters,
            _maps=dict(anyv=anyv, nobs=nobs, red=red, **{f"share{bh:g}": shares[bh] for bh in bins}),
            _gaps=gaps)

    tot_all = sum(flag_all.values()); tot_rng = sum(flag_rng.values())
    git_h, dirty = git_state()
    summary = dict(
        provenance=dict(script="checks/s0_s2s_feasibility.py", args=vars(a), git_commit=git_h, uncommitted_changes=dirty,
                        created=dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"), s2s_root=str(C.S2S_ROOT)),
        thresholds=dict(min_bin_share=a.min_bin_share, min_area_frac=a.min_area_frac, min_redundancy=a.min_redundancy,
                        pair_hours=[lo_h, hi_h], bin_hours=list(bins), cluster_hours=CLUSTER_H),
        inventory=dict(pair_files=len(pairs), swaths=inv["swaths"], candidate_in_range_pairs_not_held=inv["candidate_missing"],
                       usable_span_utc=[dt.datetime.fromtimestamp(x, dt.timezone.utc).isoformat() for x in span], usable_days=ndays,
                       swath_time_offset_max_inconsistency_s=off_dev),
        durations=dict(swath_level_hours=dict(p5=float(np.percentile(dur_swath, 5)), p50=float(np.median(dur_swath)), p95=float(np.percentile(dur_swath, 95)),
                                              min=float(dur_swath.min()), max=float(dur_swath.max())),
                       pairs_in_range=int(((dur_swath >= lo_h) & (dur_swath <= hi_h)).sum()),
                       pairs_lt_3h=int((dur_swath < 3).sum()), pairs_gt_range=int((dur_swath > hi_h).sum())),
        flags=dict(share_all={str(k): v / tot_all for k, v in sorted(flag_all.items())},
                   share_in_range={str(k): v / tot_rng for k, v in sorted(flag_rng.items())},
                   finite_drift_share={str(k): v[1] / v[0] for k, v in sorted(drift_by_flag.items())},
                   meanings={str(k): v for k, v in C.S2S_FLAG_MEANINGS.items()},
                   cells_valid_f0_13_17_with_13_corner=float(n_with13.sum() / max(n_cells_C.sum(), 1)),
                   cells_valid_f0_13_17_with_17_corner=float(n_with17.sum() / max(n_cells_C.sum(), 1))),
        model=m,
        by_flag_set={s: {k: v for k, v in r.items() if not k.startswith("_")} for s, r in res.items()})
    (out / "s0_s2s_feasibility.json").write_text(json.dumps(summary, indent=1))

    figures(out, xc, yc, res, sk, a, bins, ndays, dur_swath, n_cells_C, n_with13, area)
    write_md(out, summary, sk, bins)
    log.info("done: %s", out)


# ----------------------------------------------------------------------------- figures and report
BLUE = ["#cce3fd", "#9dc8f7", "#6aabf1", "#338ced", "#2370cd", "#1757ac", "#0e3d7e"]
SER = ["#257de0", "#f47230", "#00b894"]
INK, INK2 = "#191919", "#666666"


def _style(ax):
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    for s in ("left", "bottom"): ax.spines[s].set_color(INK2)
    ax.tick_params(colors=INK2, labelsize=8)
    ax.grid(color="#e6e6e6", lw=0.6); ax.set_axisbelow(True)


def _zoom(ax, X, Y, mask):
    """Limit a map to the cells in mask (projection km), with a 100 km margin."""
    if not mask.any(): return
    jj, ii = np.nonzero(mask)
    ax.set_xlim(X[ii].min() - 100, X[ii + 1].max() + 100)
    ys = np.concatenate([Y[jj], Y[jj + 1]]); ax.set_ylim(ys.min() - 100, ys.max() + 100)


def _map(ax, X, Y, z, mask, cmap, vmin, vmax, title):
    im = ax.pcolormesh(X, Y, np.where(mask, z, np.nan), cmap=cmap, vmin=vmin, vmax=vmax, shading="flat")
    ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
    ax.set_title(title, fontsize=9, color=INK); _zoom(ax, X, Y, mask)
    return im


def _lab(s):
    return "{" + s[1:].replace("_", ", ") + "}"


def figures(out, xc, yc, res, sk, a, bins, ndays, dur_swath, nC, n13, area):
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap
    cmap = LinearSegmentedColormap.from_list("blue", BLUE); cmap.set_bad("#f2f2f2")

    fig, axs = plt.subplots(len(bins), len(sk), figsize=(4.2 * len(sk), 4.1 * len(bins)), constrained_layout=True, squeeze=False)
    for j, s in enumerate(sk):
        r = res[s]["_maps"]
        for i, bh in enumerate(bins):
            im = _map(axs[i, j], xc, yc, r[f"share{bh:g}"], r["anyv"], cmap, 0, 1, f"flags {_lab(s)}, {bh:g} h bins")
    fig.colorbar(im, ax=axs, shrink=0.5, label="share of bins with ≥ 1 valid swath time (observed days)").ax.tick_params(labelsize=8)
    fig.suptitle("Per-cell share of bins containing a valid swath time, over each cell's observed days", fontsize=10, color=INK)
    fig.savefig(out / "s0_share_maps.png", dpi=110); plt.close(fig)

    fig, axs = plt.subplots(1, len(bins), figsize=(4.0 * len(bins), 3.4), constrained_layout=True, sharey=True, squeeze=False)
    for i, bh in enumerate(bins):
        ax = axs[0, i]; _style(ax)
        for j, s in enumerate(sk):
            r = res[s]["_maps"]; m = r["anyv"]
            v = r[f"share{bh:g}"][m]; w = area[m]; o = np.argsort(v)
            ax.step(v[o], np.cumsum(w[o]) / w.sum(), where="post", color=SER[j % len(SER)], lw=2, label=f"flags {_lab(s)}")
        ax.axvline(a.min_bin_share, color=INK2, lw=1, ls="--"); ax.axhline(1 - a.min_area_frac, color=INK2, lw=0.8, ls=":")
        ax.set_xlim(0, 1.02); ax.set_title(f"{bh:g} h bins", fontsize=9, color=INK)
        ax.set_xlabel("per-cell share of bins (observed days)", fontsize=8, color=INK2)
        if i == 0: ax.set_ylabel("cumulative fraction of assessed area", fontsize=8, color=INK2); ax.legend(fontsize=8, frameon=False, loc="upper left")
    fig.savefig(out / "s0_share_cdf.png", dpi=130); plt.close(fig)

    s_mid = sk[1] if len(sk) > 1 else sk[0]
    fig, axs = plt.subplots(1, 4, figsize=(17, 3.8), constrained_layout=True)
    ax = axs[0]; _style(ax)
    ax.hist(dur_swath, bins=np.arange(0, 73, 1), color=SER[0], edgecolor="white", linewidth=0.5)
    for v in a.pair_hours: ax.axvline(v, color=INK2, ls="--", lw=1)
    ax.set_xlabel("pair duration (h), swath level, all files", fontsize=8, color=INK2); ax.set_ylabel("pairs", fontsize=8, color=INK2)
    gaps = res[s_mid]["_gaps"]
    ax = axs[1]; _style(ax)
    if gaps.size: ax.hist(gaps, bins=np.arange(0, 25, 0.5), color=SER[0], edgecolor="white", linewidth=0.5)
    ax.axvline(3, color=INK2, ls="--", lw=1)
    ax.set_xlabel(f"gap between valid swath times (h), assessed cells, flags {_lab(s_mid)}", fontsize=8, color=INK2)
    ax.set_ylabel("gaps", fontsize=8, color=INK2)
    r = res[s_mid]["_maps"]
    im = _map(axs[2], xc, yc, r["nobs"].astype(float), r["anyv"], cmap, 0, ndays, f"observed days (of {ndays}), flags {_lab(s_mid)}")
    fig.colorbar(im, ax=axs[2], shrink=0.8).ax.tick_params(labelsize=8)
    z = n13 / np.maximum(nC, 1)
    im = _map(axs[3], xc, yc, z, nC > 0, cmap, 0, max(0.05, float(np.nanpercentile(z[nC > 0], 99))), "share of valid tensors with a flag-13 corner")
    fig.colorbar(im, ax=axs[3], shrink=0.8).ax.tick_params(labelsize=8)
    fig.savefig(out / "s0_durations_gaps_days.png", dpi=120); plt.close(fig)


def write_md(out, S, sk, bins):
    th = S["thresholds"]; inv = S["inventory"]; du = S["durations"]; fl = S["flags"]; m = S["model"]
    lo, hi = th["pair_hours"]; rng = f"{lo:g}–{hi:g} h"
    f = lambda v, p=".0%": "–" if v is None else format(v, p)
    L = []
    L.append("# Step 0: S2S feasibility checks (ROADMAP B8; design note verification 13)\n")
    L.append(f"Generated by `checks/s0_s2s_feasibility.py` on {S['provenance']['created']} at commit "
             f"`{S['provenance']['git_commit']}`{' (with uncommitted changes)' if S['provenance']['uncommitted_changes'] else ''}. "
             "Numbers: `s0_s2s_feasibility.json`. Definitions: the script's docstring.\n")
    L.append("## Settings and thresholds\n")
    L.append(f"- Pair duration {rng}. Bins tested in order: {', '.join(f'{b:g} h' for b in bins)}.")
    L.append("- Assessed cells: every cell with a valid swath time on at least one span day; the share is taken over each cell's "
             "observed days only. No core/edge split and no model-ice condition. Area statistics are weighted by true cell area.")
    L.append(f"- Decision: ≥ {th['min_area_frac']:.0%} of assessed area with share ≥ {th['min_bin_share']:.0%}, and area-weighted "
             f"median redundancy ≥ {th['min_redundancy']:g}.")
    L.append("- The share has a floor of (bin length)/24 on an observed day: " + ", ".join(f"{b / 24:.1%} at {b:g} h" for b in bins) + ".\n")
    L.append("## Inventory and usable span\n")
    L.append(f"- {inv['pair_files']} pair files, {inv['swaths']} distinct swaths; candidate {rng} swath pairs not held as files: {inv['candidate_in_range_pairs_not_held']}.")
    L.append(f"- Usable span (every {rng} pair crossing a bin is held): {inv['usable_span_utc'][0]} → {inv['usable_span_utc'][1]} ({inv['usable_days']} days).")
    L.append(f"- Swath time offsets consistent across pairs to {inv['swath_time_offset_max_inconsistency_s']:.1f} s (cell means).\n")
    L.append("## Pair durations\n")
    sw = du["swath_level_hours"]
    L.append(f"- Swath level, all files: median {sw['p50']:.1f} h (5–95%: {sw['p5']:.1f}–{sw['p95']:.1f} h; range {sw['min']:.1f}–{sw['max']:.1f} h).")
    L.append(f"- {rng}: {du['pairs_in_range']} pairs (of which < 3 h: {du['pairs_lt_3h']}); > {hi:g} h: {du['pairs_gt_range']}.\n")
    L.append("## Flags\n")
    L.append(f"| flag | meaning | share, all pairs | share, {rng} pairs | share with finite drift |")
    L.append("|---|---|---|---|---|")
    for k in sorted(fl["share_all"], key=int):
        if k == "-1": continue
        L.append(f"| {k} | {fl['meanings'].get(k, '?')} | {fl['share_all'][k]:.2%} | {fl['share_in_range'].get(k, 0):.2%} | {fl['finite_drift_share'][k]:.0%} |")
    L.append(f"\nOf valid four-corner tensors under {{0, 13, 17}}: {fl['cells_valid_f0_13_17_with_13_corner']:.1%} have a flag-13 corner, "
             f"{fl['cells_valid_f0_13_17_with_17_corner']:.1%} a flag-17 corner. (Shares exclude fill values.)\n")
    L.append("## Model record alignment (ORCA025)\n")
    L.append(f"- All {m['n_records']} `time_counter_bounds` on the 3 h UTC grid, 3 h wide and contiguous: **{'yes' if m['aligned'] else 'NO'}**.\n")
    L.append("## Decision numbers by flag set\n")
    hdr = "| flag set | assessed cells (area, 10³ km²) | observed days, median (10–90%) | " + \
          " | ".join(f"{b:g} h: area ≥ thr / median share" for b in bins) + " | median redundancy | valid swath times per observed day | start bin |"
    L.append(hdr); L.append("|---|---|---|" + "---|" * len(bins) + "---|---|---|")
    for s in sk:
        r = S["by_flag_set"][s]; c = r["cells"]; od = r["observed_days"]
        cols = " | ".join(f"{f(r['decision'][f'{b:g}h']['area_frac_ge_thr'])} / {f(r['decision'][f'{b:g}h']['median_share'])}" for b in bins)
        L.append(f"| {_lab(s)} | {c['assessed']} ({c['assessed_area_km2'] / 1e3:.0f}) | {od['area_median']:.0f} ({od['area_p10']:.0f}–{od['area_p90']:.0f}) of {od['of']} | "
                 f"{cols} | {f(r['median_redundancy'], '.1f')} | {f(r['valid_swath_times_per_observed_day_median'], '.1f')} | **{r['start_bin']}** |")
    L.append("\nShare quartiles (area-weighted, 25 / 50 / 75%):\n")
    L.append("| flag set | " + " | ".join(f"{b:g} h" for b in bins) + " |"); L.append("|---|" + "---|" * len(bins))
    for s in sk:
        d = S["by_flag_set"][s]["decision"]
        L.append(f"| {_lab(s)} | " + " | ".join(f"{d[f'{b:g}h']['p25_share']:.0%} / {d[f'{b:g}h']['median_share']:.0%} / {d[f'{b:g}h']['p75_share']:.0%}" for b in bins) + " |")
    L.append(f"\n**Overpass clusters (assessed cells).** Valid swath times less than {th['cluster_hours']:g} h apart (consecutive orbits) form one cluster:\n")
    L.append("| flag set | clusters per observed day, median (10–90%) | cluster length, median / 90% (h) | gap between clusters, 10 / 50 / 90% / max (h) |")
    L.append("|---|---|---|---|")
    for s in sk:
        c = S["by_flag_set"][s]["overpass_clusters"]
        if c:
            g = c["inter_cluster_gap_hours"]
            L.append(f"| {_lab(s)} | {c['per_observed_day_median']:.1f} ({c['per_observed_day_p10']:.1f}–{c['per_observed_day_p90']:.1f}) | "
                     f"{c['span_hours_median']:.1f} / {c['span_hours_p90']:.1f} | {g['p10']:.1f} / {g['p50']:.1f} / {g['p90']:.1f} / {g['max']:.1f} |")
    L.append("\nFigures: `s0_share_maps.png`, `s0_share_cdf.png`, `s0_durations_gaps_days.png`.\n")
    L.append("![share maps](s0_share_maps.png)\n\n![share CDFs](s0_share_cdf.png)\n\n![durations, gaps, observed days, flag 13](s0_durations_gaps_days.png)\n")
    (out / "s0_s2s_feasibility.md").write_text("\n".join(L))


if __name__ == "__main__":
    main()
