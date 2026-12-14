#!/usr/bin/env python3
"""Explanatory figure for build step 2: interior edges cancel.

Purpose : show why the area-weighted mean of native-cell tensors equals Green's theorem on the
          box boundary. (a) One real OSI455_single cell: midpoint quad, corner velocities, each
          edge's circulation contribution, the 0.40-0.60 inset square; corner and inset vorticity
          agree to round-off. (b) One fully valid 225 km box (3 x 3 cells): every cell's edge
          contributions, with paired interior edges offset so both opposite values show, and the
          box boundary; aggregate and boundary vorticity. (c) Verification 6 residuals from
          checks/results/s2_operator.json against box size.
Design  : PipelineDesign_ModelSatellite.md D4 (operator, aggregation), §11 verifications 6 and 12.
Status  : explanatory figure for build step 2 (2026-12-11); uses scripts/sphere_ops.py,
          scripts/comparison_grid.py and scripts/satdrift.py, no operator code of its own.
Usage   : python plots/plot_s2_green_cancellation.py [--out-dir plots/] [--window 2019-07-16]
          Writes s2_green_cancellation.png (200 dpi) and .pdf. Run in env010.
"""
import argparse, datetime as dt, json, sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.lines import Line2D

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import config as C  # noqa: E402
import satdrift as sd  # noqa: E402
import sphere_ops as so  # noqa: E402
import comparison_grid as cg  # noqa: E402

BLUE, ORANGE, GREEN, INK, INK2 = "#257de0", "#f47230", "#00b894", "#191919", "#666666"
RAMP = ["#cce3fd", "#5b9be6", "#0e3d7e"]
DIVMAP = LinearSegmentedColormap.from_list("zeta_div", ["#0e3d7e", "#ececec", "#a8460f"])
K_BOX = 3


def window_file(day):
    start, end = sd.span()
    files = sd.osi455_files("single", start, end)
    if day is None:
        return files[0]
    for t_end, p in files:
        if t_end.date() == day:
            return t_end, p
    raise SystemExit(f"no OSI455_single window ending {day} in the span; ends: {[t.date().isoformat() for t, _ in files]}")


def anticlockwise(*arrs):
    """Reverse vertex order where the polygon (first two arrays = X, Y) is clockwise."""
    X, Y = arrs[0], arrs[1]
    flip = so.polygon_area(X, Y) < 0
    return [np.where(flip[..., None], a[..., ::-1], a) for a in arrs]


def style(ax):
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    for s in ("left", "bottom"): ax.spines[s].set_color(INK2)
    ax.tick_params(colors=INK2, labelsize=7.5); ax.grid(color="#e6e6e6", lw=0.6); ax.set_axisbelow(True)


def frame_off(ax):
    ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values(): s.set_visible(False)


def edge_arrows(ax, X, Y, color=INK, size=7):
    """Small arrowheads at edge midpoints showing the direction of travel."""
    Xn, Yn = np.roll(X, -1), np.roll(Y, -1)
    for x0, y0, x1, y1 in zip(X, Y, Xn, Yn):
        xm, ym = 0.5 * (x0 + x1), 0.5 * (y0 + y1); d = np.hypot(x1 - x0, y1 - y0)
        ax.annotate("", xy=(xm + 0.04 * (x1 - x0), ym + 0.04 * (y1 - y0)), xytext=(xm - 0.04 * (x1 - x0), ym - 0.04 * (y1 - y0)),
                    arrowprops=dict(arrowstyle="-|>", color=color, lw=0, mutation_scale=size), zorder=6)


def segments(X, Y):
    return np.stack([np.stack([X, Y], -1), np.stack([np.roll(X, -1), np.roll(Y, -1)], -1)], -2)


def panel_cell(ax, cax, ds, cells):
    m = cells.valid_main.values.copy()
    m[:2], m[-2:], m[:, :2], m[:, -2:] = False, False, False, False
    J, I = np.nonzero(m)
    z = np.abs(cells.zeta.values[J, I]); pick = np.argsort(z)[int(0.9 * z.size)]          # a cell at the 90th percentile of |zeta|
    J, I = J[pick:pick + 1], I[pick:pick + 1]
    g = cg.corner_geometry(ds, J, I)
    Xc, Yc, Uc, Vc = anticlockwise(*cg.inset_vertices(g, 0.0))
    Xi, Yi, Ui, Vi = anticlockwise(*cg.inset_vertices(g, C.INSET_FRACTION))
    A = so.polygon_area(Xc, Yc); Ai = so.polygon_area(Xi, Yi)
    contrib = cg.edge_circulation(Xc, Yc, Uc, Vc)[0] / A[0] * 1e6                          # 1e-6 s-1, sums to zeta
    zc = cg.edge_circulation(Xc, Yc, Uc, Vc).sum() / A[0]; zi = cg.edge_circulation(Xi, Yi, Ui, Vi).sum() / Ai[0]
    X, Y, Xs, Ys = Xc[0] / 1e3, Yc[0] / 1e3, Xi[0] / 1e3, Yi[0] / 1e3
    lim = np.abs(contrib).max(); norm = TwoSlopeNorm(0, -lim, lim)
    lc = LineCollection(segments(X, Y), cmap=DIVMAP, norm=norm, linewidths=6, capstyle="round", zorder=3)
    lc.set_array(contrib); ax.add_collection(lc)
    edge_arrows(ax, X, Y)
    ax.plot(np.r_[Xs, Xs[0]], np.r_[Ys, Ys[0]], ls=(0, (3, 2)), color=INK2, lw=1, zorder=4)
    sc = 150.0                                                                              # km per (m s-1)
    ax.quiver(X, Y, Uc[0] * sc, Vc[0] * sc, angles="xy", scale_units="xy", scale=1, color=BLUE, width=0.008, zorder=5)
    ax.quiver(Xs, Ys, Ui[0] * sc, Vi[0] * sc, angles="xy", scale_units="xy", scale=1, color=RAMP[1], width=0.006, zorder=5)
    ax.quiver(X.min() - 5, Y.min() - 22, 0.1 * sc, 0, angles="xy", scale_units="xy", scale=1, color=INK2, width=0.006)
    ax.text(X.min() - 5 + 0.1 * sc + 2, Y.min() - 22, "10 cm s⁻¹", fontsize=7.5, color=INK2, va="center")
    for k, (x, y) in enumerate(zip(X, Y)):
        xn, yn = np.roll(X, -1)[k], np.roll(Y, -1)[k]
        mx, my = 0.5 * (x + xn), 0.5 * (y + yn); cx, cy = X.mean(), Y.mean()
        ox, oy = mx - cx, my - cy; r = np.hypot(ox, oy)
        ax.text(mx + 9 * ox / r, my + 9 * oy / r, f"{contrib[k]:+.2f}", fontsize=7.5, color=INK, ha="center", va="center")
    frame_off(ax)
    pad = 40; ax.set_xlim(X.min() - pad, X.max() + pad); ax.set_ylim(Y.min() - pad, Y.max() + pad)
    ax.set_title("(a) one 75 km cell: ζ = (1/A) ∮ u·dl", fontsize=9.5, color=INK, loc="left")
    ax.text(0.0, -0.02, f"corner quad ζ = {zc * 1e6:+.4f} × 10⁻⁶ s⁻¹\ninset 0.40–0.60 ζ = {zi * 1e6:+.4f} × 10⁻⁶ s⁻¹\n"
            f"difference {abs(zi - zc) / abs(zc):.0e} of ζ (both are the mean gradient\nof the bilinear interpolant)",
            transform=ax.transAxes, fontsize=7.5, color=INK, va="top")
    handles = [Line2D([], [], color=BLUE, lw=1.5, marker=">", ms=4, label="corner velocity (midpoint position)"),
               Line2D([], [], color=RAMP[1], lw=1.5, marker=">", ms=4, label="inset vertex velocity (bilinear)"),
               Line2D([], [], color=INK2, lw=1, ls=(0, (3, 2)), label="inset square 0.40–0.60")]
    ax.legend(handles=handles, fontsize=7, frameon=False, loc="upper left", bbox_to_anchor=(0, 1.0))
    cb = plt.colorbar(lc, cax=cax, orientation="horizontal")
    cb.set_label("edge contribution ½(uᵢ + uᵢ₊₁)·Δl / A_cell (10⁻⁶ s⁻¹); sums to ζ", fontsize=7.5, color=INK2); cb.ax.tick_params(labelsize=7, colors=INK2)
    return dict(zeta_corner=zc, zeta_inset=zi)


def panel_box(ax, cax, ds, cells):
    o = cg.box_boundary_tensors(ds, cells, K_BOX)
    BY, BX, q = o
    pick = int(np.argmax(np.abs(q["zeta"])))
    by, bx = BY[pick], BX[pick]
    agg = cg.aggregate(cells, K_BOX, min_cov=0.0)
    z_agg, z_bnd = float(agg.zeta.values[by, bx]), float(q["zeta"][pick])
    # all 16 nodes (midpoint positions) in the box-centre tangent plane, for drawing
    jj, ii = np.meshgrid(np.arange(K_BOX + 1) + by * K_BOX, np.arange(K_BOX + 1) + bx * K_BOX, indexing="ij")
    P0 = so.xyz(ds.lon0.values[jj, ii], ds.lat0.values[jj, ii]); P1 = so.xyz(ds.lon1.values[jj, ii], ds.lat1.values[jj, ii])
    Pc = so.unit((P0 + P1).reshape(-1, 3).sum(0)); fx, fy = so.frame_at(Pc)
    X0, Y0 = so.gnomonic(P0.reshape(1, -1, 3), Pc[None], fx[None], fy[None]); X1, Y1 = so.gnomonic(P1.reshape(1, -1, 3), Pc[None], fx[None], fy[None])
    Xn = (0.5 * (X0 + X1)).reshape(K_BOX + 1, K_BOX + 1) / 1e3; Yn = (0.5 * (Y0 + Y1)).reshape(K_BOX + 1, K_BOX + 1) / 1e3
    # per-cell edge circulation, each in its own tangent plane (the operator's numbers)
    J, I = np.meshgrid(np.arange(K_BOX) + by * K_BOX, np.arange(K_BOX) + bx * K_BOX, indexing="ij"); J, I = J.ravel(), I.ravel()
    g = cg.corner_geometry(ds, J, I)
    Xc, Yc, Uc, Vc = cg.inset_vertices(g, 0.0)
    flip = so.polygon_area(Xc, Yc) < 0
    circ = cg.edge_circulation(Xc, Yc, Uc, Vc)
    circ = np.where(flip[:, None], -circ, circ)                     # anticlockwise sense
    # box boundary circulation in the box plane, anticlockwise
    path = cg.box_path(K_BOX)
    Xb, Yb = Xn[path[:, 0], path[:, 1]] * 1e3, Yn[path[:, 0], path[:, 1]] * 1e3
    Ub = ((X1 - X0).reshape(K_BOX + 1, K_BOX + 1) / (ds["T"].values[jj, ii] * 3600.0))[path[:, 0], path[:, 1]]
    Vb = ((Y1 - Y0).reshape(K_BOX + 1, K_BOX + 1) / (ds["T"].values[jj, ii] * 3600.0))[path[:, 0], path[:, 1]]
    Ab = so.polygon_area(Xb, Yb)
    cb_ = cg.edge_circulation(Xb, Yb, Ub, Vb) * np.sign(Ab)
    Abox = abs(Ab)
    vals_cell = circ / Abox * 1e6; vals_box = cb_ / Abox * 1e6
    lim = max(np.abs(vals_cell).max(), np.abs(vals_box).max()); norm = TwoSlopeNorm(0, -lim, lim)
    segs, vals = [], []
    for n, (j, i) in enumerate(zip(J - by * K_BOX, I - bx * K_BOX)):
        cx = Xn[j:j + 2, i:i + 2].mean(); cy = Yn[j:j + 2, i:i + 2].mean()
        corners = [(j + dj, i + di) for dj, di in cg.CORNERS]
        if flip[n]: corners = corners[::-1]
        for e in range(4):
            (ja, ia), (jb, ib) = corners[e], corners[(e + 1) % 4]
            pa = np.array([Xn[ja, ia], Yn[ja, ia]]); pb = np.array([Xn[jb, ib], Yn[jb, ib]])
            sh = 0.10                                                                      # inward offset, share of the way to the centre
            pa = pa + sh * (np.array([cx, cy]) - pa) ; pb = pb + sh * (np.array([cx, cy]) - pb)
            segs.append([pa, pb]); vals.append(vals_cell[n, e])
    lc = LineCollection(segs, cmap=DIVMAP, norm=norm, linewidths=3.2, capstyle="butt", zorder=3)
    lc.set_array(np.array(vals)); ax.add_collection(lc)
    for s, v in zip(segs, vals):
        a, b = np.array(s)
        ax.annotate("", xy=a + 0.56 * (b - a), xytext=a + 0.44 * (b - a), arrowprops=dict(arrowstyle="-|>", color=INK, lw=0, mutation_scale=6), zorder=6)
    Xbk, Ybk = Xb / 1e3, Yb / 1e3
    lb = LineCollection(segments(Xbk, Ybk), cmap=DIVMAP, norm=norm, linewidths=7, capstyle="round", zorder=2)
    lb.set_array(vals_box); ax.add_collection(lb)
    ax.plot(np.r_[Xbk, Xbk[0]], np.r_[Ybk, Ybk[0]], color=INK, lw=0.6, zorder=2.5)
    frame_off(ax)
    pad = 25; ax.set_xlim(Xn.min() - pad, Xn.max() + pad); ax.set_ylim(Yn.min() - pad - 70, Yn.max() + pad)
    ax.set_title(f"(b) one {int(K_BOX * C.EASE2_SPACING_KM)} km box of {K_BOX} × {K_BOX} cells: shared edges cancel", fontsize=9.5, color=INK, loc="left")
    ax.text(0.0, -0.02, f"Σ Aᵢζᵢ / Σ Aᵢ (aggregate) = {z_agg * 1e6:+.5f} × 10⁻⁶ s⁻¹\n"
            f"box-boundary ζ = {z_bnd * 1e6:+.5f} × 10⁻⁶ s⁻¹\n"
            f"relative difference {abs(z_agg - z_bnd) / abs(z_bnd):.1e} (per-cell tangent planes)",
            transform=ax.transAxes, fontsize=7.5, color=INK, va="top", family="DejaVu Sans")
    handles = [Line2D([], [], color=INK2, lw=3.2, label="each cell's edges, own contribution (offset inward)"),
               Line2D([], [], color=INK2, lw=7, alpha=0.6, label="box boundary, its own contribution")]
    ax.legend(handles=handles, fontsize=7, frameon=False, loc="lower left", bbox_to_anchor=(0.0, 0.0))
    cb = plt.colorbar(lb, cax=cax, orientation="horizontal")
    cb.set_label("edge circulation ½(uᵢ + uᵢ₊₁)·Δl / A_box (10⁻⁶ s⁻¹)", fontsize=7.5, color=INK2); cb.ax.tick_params(labelsize=7, colors=INK2)
    return dict(zeta_agg=z_agg, zeta_boundary=z_bnd)


def panel_v6(ax):
    R = json.loads((C.CHECK_RESULTS / "s2_operator.json").read_text())["results"]
    sizes = [int(k * C.EASE2_SPACING_KM) for k in C.LADDER_CELLS]
    for stream, col, dx in (("merged", ORANGE, -6), ("single", BLUE, 6)):
        v6 = R[f"OSI455_{stream}"]["V6"]
        for q, mk, ls in (("zeta", "o", "-"), ("div", "s", (0, (3, 2)))):
            y = [v6[str(k)][f"{q}_rel"] for k in C.LADDER_CELLS]
            ax.plot(np.array(sizes) + dx, y, marker=mk, ls=ls, color=col, lw=1.2, ms=5, mfc=col, mec="white", mew=1)
    ax.set_yscale("log"); style(ax)
    ax.set_xticks(sizes); ax.set_xlabel("box size (km)", fontsize=8, color=INK2)
    ax.set_ylabel("rms(box boundary − aggregate) / rms signal", fontsize=8, color=INK2)
    ax.set_title("(c) verification 6, all windows", fontsize=9.5, color=INK, loc="left")
    handles = [Line2D([], [], color=ORANGE, lw=1.2, label="OSI455_merged"), Line2D([], [], color=BLUE, lw=1.2, label="OSI455_single"),
               Line2D([], [], color=INK2, marker="o", lw=1.2, label="ζ"), Line2D([], [], color=INK2, marker="s", ls=(0, (3, 2)), lw=1.2, label="δ")]
    ax.legend(handles=handles, fontsize=7, frameon=False, loc="upper left")
    ax.text(0.0, -0.16, "Residual = per-cell tangent-plane difference:\neach cell is integrated in its own plane, the\nbox in one plane; it grows with box size.",
            transform=ax.transAxes, fontsize=7.5, color=INK2, va="top")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--out-dir", default=str(ROOT / "plots"))
    ap.add_argument("--window", default=None, help="OSI455_single window end date YYYY-MM-DD (default: first in the span)")
    a = ap.parse_args()
    day = dt.date.fromisoformat(a.window) if a.window else None
    t_end, path = window_file(day)
    ds = sd.read_osi455(path, "single"); cells = cg.cell_tensors(ds)
    fig = plt.figure(figsize=(15, 5.6))
    gs = fig.add_gridspec(2, 3, width_ratios=[1, 1.25, 0.8], height_ratios=[1, 0.035], left=0.02, right=0.98, top=0.90, bottom=0.17, wspace=0.12, hspace=0.30)
    ax_a, ax_b, ax_c = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[0, 2])
    ra = panel_cell(ax_a, fig.add_subplot(gs[1, 0]), ds, cells)
    rb = panel_box(ax_b, fig.add_subplot(gs[1, 1]), ds, cells)
    panel_v6(ax_c)
    fig.suptitle(f"Interior edges cancel: the area-weighted mean of cell tensors is Green's theorem on the box boundary "
                 f"(OSI455_single, window ending {t_end:%d %b %Y} 12 UTC, midpoint geometry)", fontsize=10.5, color=INK, x=0.02, ha="left")
    out = Path(a.out_dir); out.mkdir(parents=True, exist_ok=True)
    for ext, kw in (("png", dict(dpi=200)), ("pdf", {})):
        fig.savefig(out / f"s2_green_cancellation.{ext}", **kw)
    print({**ra, **rb})


if __name__ == "__main__":
    main()
