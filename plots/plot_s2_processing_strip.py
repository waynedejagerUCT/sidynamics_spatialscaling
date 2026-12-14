#!/usr/bin/env python3
"""Explanatory figure for build step 2: node -> cell -> box for one window.

Purpose : one OSI455_single window through the step 2 chain as a five-panel strip on a shared
          zoom region: (1) node vectors by flag, (2) dual cells and masks, (3) native inset-polygon
          vorticity, (4) 150 km boxes, (5) 300 km boxes. Optional second row (--with-s2s): the
          same for one raw S2S pair of about 18-24 h, with one straddling cell split by its
          exact overlap fractions to show fractional weighting.
Design  : PipelineDesign_ModelSatellite.md D1 (cells, ladder, coverage, fractional overlap),
          D4 (operator, aggregation), D5 (four-corner rule, seam flag, covariates).
Status  : explanatory figure for build step 2 (2026-12-11); uses scripts/satdrift.py and
          scripts/comparison_grid.py, no operator code of its own.
Usage   : python plots/plot_s2_processing_strip.py [--out-dir plots/] [--window 2019-07-16]
              [--bbox XMIN XMAX YMIN YMAX] [--with-s2s]
          bbox in EASE2 km (default: a 1200 x 1200 km Weddell Sea box). Writes
          s2_processing_strip.png (200 dpi) and .pdf (s2_processing_strip_s2s.* with --with-s2s).
          Run in env010.
"""
import argparse, datetime as dt, sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection, LineCollection
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle
import shapely
from pyproj import Transformer

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import config as C  # noqa: E402
import satdrift as sd  # noqa: E402
import comparison_grid as cg  # noqa: E402

BLUE, ORANGE, GREEN, INK, INK2 = "#257de0", "#f47230", "#00b894", "#191919", "#666666"
LIGHT, GREY = "#cce3fd", "#b5b5b5"
RAMP = ["#cce3fd", "#8fbcf0", "#5b9be6", "#257de0", "#0e3d7e"]
DIVMAP = LinearSegmentedColormap.from_list("zeta_div", ["#0e3d7e", "#ececec", "#a8460f"])
ZLIM = 2.0                                     # 1e-6 s-1, symmetric
ARROW_SCALE = 4.0                              # map arrow length = 4 x true displacement
TO_EASE2 = Transformer.from_crs("EPSG:4326", "EPSG:6932", always_xy=True)


def default_bbox():
    x, y = TO_EASE2.transform(-42.0, -66.0)                  # Weddell Sea
    x, y = x / 1e3, y / 1e3
    return (x - 600, x + 600, y - 600, y + 600)


def window_file(day):
    start, end = sd.span()
    files = sd.osi455_files("single", start, end)
    if day is None:
        return files[0]
    for t_end, p in files:
        if t_end.date() == day:
            return t_end, p
    raise SystemExit(f"no OSI455_single window ending {day} in the span")


def ease(lon, lat):
    x, y = TO_EASE2.transform(lon, lat)
    return np.asarray(x) / 1e3, np.asarray(y) / 1e3


def cell_polys(xn, yn, J, I):
    """Start-position quads (EASE2 km) of cells (J, I) from node positions."""
    return np.stack([np.stack([xn[J + dj, I + di], yn[J + dj, I + di]], -1) for dj, di in cg.CORNERS], 1)


def inside(x, y, bb, pad=0.0):
    return (x >= bb[0] - pad) & (x <= bb[1] + pad) & (y >= bb[2] - pad) & (y <= bb[3] + pad)


def frame(ax, bb, scalebar=True):
    ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
    ax.set_xlim(bb[0], bb[1]); ax.set_ylim(bb[2], bb[3])
    for s in ax.spines.values(): s.set_color("#cccccc"); s.set_linewidth(0.6)
    if scalebar:
        x0 = bb[0] + 0.05 * (bb[1] - bb[0]); y0 = bb[2] + 0.05 * (bb[3] - bb[2])
        ax.add_patch(Rectangle((x0, y0), 500, 0.012 * (bb[3] - bb[2]), color=INK, zorder=10))
        ax.text(x0 + 250, y0 + 0.025 * (bb[3] - bb[2]), "500 km", ha="center", va="bottom", fontsize=7, color=INK, zorder=10)


def below(ax, handles, text):
    """Caption (and legend, if any) under a panel, left-aligned."""
    if handles:
        lg = ax.legend(handles=handles, title=text, fontsize=6.8, title_fontsize=7.5, frameon=False,
                       loc="upper left", bbox_to_anchor=(0.0, -0.01), borderaxespad=0, handlelength=1.6)
        lg._legend_box.align = "left"; lg.get_title().set_color(INK2)
    else:
        ax.text(0.0, -0.025, text, transform=ax.transAxes, fontsize=7.5, color=INK2, va="top", ha="left")


def build(ds, cells):
    """Node and cell geometry in EASE2 km, shared by both rows."""
    xn, yn = ease(ds.lon0.values, ds.lat0.values)
    xe, ye = ease(ds.lon1.values, ds.lat1.values)
    ny, nx = xn.shape
    J, I = np.meshgrid(np.arange(ny - 1), np.arange(nx - 1), indexing="ij"); J, I = J.ravel(), I.ravel()
    P = cell_polys(xn, yn, J, I)
    return dict(xn=xn, yn=yn, xe=xe, ye=ye, J=J, I=I, P=P, cx=P[..., 0].mean(1), cy=P[..., 1].mean(1))


def row(fig, axs, ds, cells, flags, bb, label, straddle=False):
    G = build(ds, cells); counts = {}
    vm = ds.valid_main.values
    nin = inside(G["xn"], G["yn"], bb)
    # 1 nodes
    ax = axs[0]; frame(ax, bb)
    bad = nin & ~vm & np.isfinite(ds.flag.values) & (ds.flag.values > 0)
    ax.plot(G["xn"][bad], G["yn"][bad], ".", color=GREY, ms=2.5, zorder=2)
    handles = []
    for fl, col in flags:
        m = nin & vm & (ds.flag.values == fl)
        ax.quiver(G["xn"][m], G["yn"][m], ARROW_SCALE * (G["xe"] - G["xn"])[m], ARROW_SCALE * (G["ye"] - G["yn"])[m],
                  angles="xy", scale_units="xy", scale=1, color=col, width=0.004, headwidth=3.5, zorder=3)
        handles.append(Line2D([], [], color=col, lw=1.5, marker=">", ms=4, label=f"flag {fl} (n = {int(m.sum())})"))
    handles.append(Line2D([], [], color=GREY, marker=".", ls="", ms=5, label="failed node"))
    counts["nodes"] = int((nin & vm).sum())
    below(ax, handles, f"{counts['nodes']} valid nodes in view")
    ax.set_title(f"{label}\n1  nodes (arrows {ARROW_SCALE:g} × displacement)", fontsize=8.5, color=INK, loc="left")
    # cell selections inside the region
    cin = inside(G["cx"], G["cy"], bb, pad=100)                      # drawn (a margin beyond the view)
    cview = inside(G["cx"], G["cy"], bb)                             # counted
    valid = cells.valid_main.values.ravel()
    ncorner = sum(vm[G["J"] + dj, G["I"] + di].astype(int) for dj, di in cg.CORNERS)
    fail4 = cin & (ncorner > 0) & (ncorner < 4)
    seam = cin & cells.seam.values.ravel()
    covk = [k for k in cells.data_vars if k.startswith("ncov_")]
    cov = cin & valid & (cells[covk[0]].values.ravel() > 0) if covk else np.zeros_like(valid)
    v = cin & valid
    # 2 cells and masks
    ax = axs[1]; frame(ax, bb)
    ax.add_collection(PolyCollection(G["P"][v], facecolor=LIGHT, edgecolor="white", linewidth=0.5, zorder=1))
    ax.add_collection(PolyCollection(G["P"][fail4], facecolor="none", edgecolor=GREY, hatch="////", linewidth=0.4, zorder=1))
    if seam.any():
        ax.add_collection(PolyCollection(G["P"][seam], facecolor="none", edgecolor=ORANGE, linewidth=1.3, zorder=3))
    ax.plot(G["cx"][cov], G["cy"][cov], ".", color=INK, ms=2.5, zorder=4)
    covname = covk[0][5:] if covk else "–"
    h2 = [Patch(facecolor=LIGHT, edgecolor="white", label=f"valid main-set cell"),
          Patch(facecolor="white", edgecolor=GREY, hatch="////", label=f"fails four-corner rule (n = {int((fail4 & cview).sum())})"),
          Patch(facecolor="none", edgecolor=ORANGE, lw=1.3, label=f"seam: corner skew > {C.SEAM_SKEW_HOURS:g} h (n = {int((seam & cview).sum())})"),
          Line2D([], [], color=INK, marker=".", ls="", ms=5, label=f"flag-{covname} corner (n = {int((cov & cview).sum())})")]
    if straddle:
        h2 += straddle_cell(ax, cells, bb)
    counts["cells"] = int((v & cview).sum())
    below(ax, h2, f"{counts['cells']} valid cells in view")
    ax.set_title("2  dual cells and masks" + (" over 150 km box edges" if straddle else ""), fontsize=8.5, color=INK, loc="left")
    # 3 native zeta
    ax = axs[2]; frame(ax, bb)
    norm = Normalize(-ZLIM, ZLIM)
    pc = PolyCollection(G["P"][v], array=cells.zeta.values.ravel()[v] * 1e6, cmap=DIVMAP, norm=norm, edgecolor="white", linewidth=0.3)
    ax.add_collection(pc)
    below(ax, None, f"{counts['cells']} cells in view; ζ by Green's theorem\nat midpoint geometry")
    ax.set_title(f"3  native ζ, inset polygon {C.INSET_FRACTION:.2f}–{1 - C.INSET_FRACTION:.2f}", fontsize=8.5, color=INK, loc="left")
    # 4, 5 boxes
    for ax, k in ((axs[3], 2), (axs[4], 4)):
        frame(ax, bb)
        ax.add_collection(PolyCollection(G["P"][v], facecolor="none", edgecolor="#d9d9d9", linewidth=0.3, zorder=1))
        b = cg.aggregate(cells, k); bg = cg.box_grid(k)
        BYi, BXi = np.meshgrid(np.arange(bg["nb"]), np.arange(bg["nb"]), indexing="ij")
        x0 = bg["xe"][BXi]; y1 = bg["ye"][BYi]                             # top-left corner; ye descends
        rects = np.stack([np.stack([x0, y1 - bg["L"]], -1), np.stack([x0 + bg["L"], y1 - bg["L"]], -1),
                          np.stack([x0 + bg["L"], y1], -1), np.stack([x0, y1], -1)], -2)
        bin_ = inside(bg["xm"][BXi], bg["ym"][BYi], bb, pad=bg["L"])
        keep = bin_ & np.isfinite(b.zeta.values); low = bin_ & ~keep & (b.coverage.values > 0)
        ax.add_collection(PolyCollection(rects[keep], array=b.zeta.values[keep] * 1e6, cmap=DIVMAP, norm=norm, edgecolor="white", linewidth=0.6, zorder=2))
        ax.add_collection(PolyCollection(rects[low], facecolor="none", edgecolor=INK2, linewidth=0.6, linestyle=(0, (2, 2)), zorder=3))
        ax.set_title(f"{4 if k == 2 else 5}  {int(bg['L'])} km boxes (coverage ≥ {C.BOX_COVERAGE_MIN:.0%})", fontsize=8.5, color=INK, loc="left")
        kin = keep & inside(bg["xm"][BXi], bg["ym"][BYi], bb)
        n_keep, n_low = int(kin.sum()), int((low & inside(bg["xm"][BXi], bg["ym"][BYi], bb)).sum())
        counts[f"boxes{int(bg['L'])}"], counts[f"low{int(bg['L'])}"] = n_keep, n_low
        below(ax, [Patch(facecolor="none", edgecolor=INK2, linestyle=(0, (2, 2)), label="coverage < 50% (outline only)"),
                   Patch(facecolor="none", edgecolor="#d9d9d9", label="native cells (faint)")],
              f"{n_keep} boxes kept in view, {n_low} under 50% coverage")
    return pc, counts


def straddle_cell(ax, cells, bb):
    """Shade one valid S2S cell that straddles 150 km box edges by its exact overlap fractions."""
    bg = cg.box_grid(2)
    for xe_ in bg["xe"]: ax.axvline(xe_, color=INK2, lw=0.5, zorder=2)
    for ye_ in bg["ye"]: ax.axhline(ye_, color=INK2, lw=0.5, zorder=2)
    J, I, b, fr = cg.overlaps(cells, bg, "valid_main")
    key = J * 10000 + I; n = np.bincount(np.unique(key, return_inverse=True)[1])
    uk = np.unique(key)
    with np.errstate(invalid="ignore"):
        cx = np.nanmean(cells.ex0.values, -1); cy = np.nanmean(cells.ey0.values, -1)
    cand = [u for u, c in zip(uk, n) if c >= 3]
    cand = [u for u in cand if inside(cx[u // 10000, u % 10000], cy[u // 10000, u % 10000], bb, pad=-250)] or [u for u, c in zip(uk, n) if c >= 2]
    u = cand[len(cand) // 2]; j, i = u // 10000, u % 10000
    quad = shapely.polygons(np.stack([cells.ex0.values[j, i], cells.ey0.values[j, i]], -1))
    sel = key == u; handles = []
    for n_, (bb_, f) in enumerate(sorted(zip(b[sel], fr[sel]), key=lambda t: -t[1])):
        by_, bx_ = divmod(int(bb_), bg["nb"])
        box = shapely.box(bg["xe"][bx_], bg["ye"][by_] - bg["L"], bg["xe"][bx_] + bg["L"], bg["ye"][by_])
        piece = shapely.intersection(quad, box)
        xy = np.asarray(piece.exterior.coords)
        col = RAMP[[4, 3, 2, 1][min(n_, 3)]]
        ax.fill(xy[:, 0], xy[:, 1], color=col, zorder=5, lw=0)
        c = piece.centroid
        ax.annotate(f"{f:.2f}", (c.x, c.y), xytext=(c.x + 120 * (1 if n_ % 2 == 0 else -1), c.y + 110 * (1 if n_ < 2 else -1)),
                    fontsize=6.5, color=INK, ha="center", arrowprops=dict(arrowstyle="-", color=INK2, lw=0.5), zorder=6)
    ax.plot(*np.asarray(quad.exterior.coords).T, color=INK, lw=0.8, zorder=6)
    handles.append(Patch(facecolor=RAMP[3], label="one cell split by its box overlap fractions"))
    return handles


def pick_s2s(t_end, bb):
    """Raw S2S pair of 18-24 h ending inside the OSI455 window with the most main-set nodes in the region."""
    start, end = sd.span(); best = None
    for p in sd.s2s_pairs(start, end):
        ds = sd.read_s2s(p)
        if not ds.valid_main.values.any():
            continue
        T = float(np.nanmedian(ds["T"].values[ds.valid_main.values]))
        te = np.nanmax(ds.t1.values[ds.valid_main.values]).astype("datetime64[s]").astype(dt.datetime).replace(tzinfo=dt.timezone.utc)
        if not (18 <= T <= 24 and t_end - dt.timedelta(hours=24) <= te <= t_end + dt.timedelta(hours=12)):
            continue
        x, y = ease(ds.lon0.values, ds.lat0.values)
        n = int((ds.valid_main.values & inside(x, y, bb)).sum())
        if best is None or n > best[0]:
            best = (n, ds, T)
    return best


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--out-dir", default=str(ROOT / "plots"))
    ap.add_argument("--window", default=None, help="OSI455_single window end date YYYY-MM-DD (default: first in the span)")
    ap.add_argument("--bbox", nargs=4, type=float, metavar=("XMIN", "XMAX", "YMIN", "YMAX"), help="zoom region, EASE2 km")
    ap.add_argument("--with-s2s", action="store_true", help="add a row for one raw S2S pair of about 18-24 h")
    a = ap.parse_args()
    bb = tuple(a.bbox) if a.bbox else default_bbox()
    t_end, path = window_file(dt.date.fromisoformat(a.window) if a.window else None)
    ds = sd.read_osi455(path, "single"); cells = cg.cell_tensors(ds)
    nrow = 2 if a.with_s2s else 1
    fig = plt.figure(figsize=(19, 5.6 * nrow))
    gs = fig.add_gridspec(nrow, 6, width_ratios=[1, 1, 1, 1, 1, 0.05], left=0.01, right=0.96, top=0.89 if nrow == 1 else 0.945,
                          bottom=0.22 if nrow == 1 else 0.11, wspace=0.05, hspace=0.55)
    rows = []
    axs = [fig.add_subplot(gs[0, c]) for c in range(5)]
    pc, cnt = row(fig, axs, ds, cells, ((30, BLUE), (20, ORANGE), (21, GREEN)), bb,
                  f"OSI455_single, window ending {t_end:%d %b %Y} 12 UTC (~24 h)")
    rows.append((axs, cnt))
    if a.with_s2s:
        best = pick_s2s(t_end, bb)
        if best is None:
            raise SystemExit("no 18-24 h raw S2S pair in the region for this window")
        _, s2, T = best
        c2 = cg.cell_tensors(s2)
        axs2 = [fig.add_subplot(gs[1, c]) for c in range(5)]
        _, cnt2 = row(fig, axs2, s2, c2, ((0, BLUE), (17, ORANGE), (13, GREEN)), bb,
                      f"raw S2S pair {s2.attrs['window_id']} ({T:.1f} h; a step 4 input)", straddle=True)
        rows.append((axs2, cnt2))
    cax = fig.add_subplot(gs[:, 5])
    cb = fig.colorbar(pc, cax=cax); cb.set_label("ζ (10⁻⁶ s⁻¹), window-mean following the ice", fontsize=8, color=INK2)
    cb.ax.tick_params(labelsize=7, colors=INK2)
    fig.suptitle("Node → cell → box: one window through the step 2 operator and aggregation (EASE2, shared zoom)",
                 fontsize=10.5, color=INK, x=0.01, ha="left")
    out = Path(a.out_dir); out.mkdir(parents=True, exist_ok=True)
    for ext, kw in (("png", dict(dpi=200)), ("pdf", {})):
        fig.savefig(out / f"s2_processing_strip{'_s2s' if a.with_s2s else ''}.{ext}", **kw)
    print(rows[0][1], rows[1][1] if len(rows) > 1 else "")


if __name__ == "__main__":
    main()
