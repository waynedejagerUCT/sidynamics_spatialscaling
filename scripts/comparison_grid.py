"""Native-cell tensors (inset-polygon operator) and their aggregation onto the EASE2 box ladder.

Purpose : one operator for every dataset. From a standard vector Dataset (satdrift readers now;
          model parcels at the same nodes from step 3) build the dual cells of 2 x 2 adjacent
          nodes, take the velocity-gradient tensor on each cell's inset polygon at midpoint
          geometry, apply the cell masks, and aggregate the tensors onto 150-600 km EASE2 boxes.
Design  : PipelineDesign_ModelSatellite.md D1 (cells, ladder, coverage, fractional overlap),
          D3 (frame), D4 (operator, aggregation), D5 (four-corner rule, seam flag), §9.
Status  : build step 2 (2026-12-11).
Usage   : import comparison_grid as cg
          cells = cg.cell_tensors(ds)                  # ds from satdrift.read_osi455 / read_s2s
          boxes = cg.aggregate(cells, k=4)             # 300 km boxes, main set

Method (per cell, all in the tangent plane at the cell's midpoint centre, polar frame, D3):
  - each corner's start and end positions are projected gnomonically; corner velocity =
    (end - start) / own duration, position = midpoint (x0 + x1) / 2;
  - the inset polygon's vertices (0.40-0.60 in node-index space) take positions and velocities
    by bilinear interpolation from the four corners (inset = 0 gives the corner quad itself);
  - Green's theorem on that polygon gives the window-mean tensor du/dx, du/dy, dv/dx, dv/dy;
  - the corner quads give the start, midpoint and end areas; div_area = ln(A1/A0) / T is the
    independent divergence check (D4).
Box aggregation: area-weighted mean of the cell tensors, weight = overlap fraction x midpoint
area of the parent cell (never the inset polygon); overlap is the exact intersection of the
cell's start quad (projected to EASE2) with the box, so OSI455 cells tile the boxes (fraction 1)
and S2S cells enter fractionally. Invariants are recomputed from the box tensor.
"""
import numpy as np
import shapely
import xarray as xr
from pyproj import Transformer

import config as C
import sphere_ops as so

_TO_EASE2 = Transformer.from_crs("EPSG:4326", "EPSG:6932", always_xy=True)
_FROM_EASE2 = Transformer.from_crs("EPSG:6932", "EPSG:4326", always_xy=True)
CORNERS = ((0, 0), (0, 1), (1, 1), (1, 0))            # (dj, di) around the cell
TENSOR = ("ux", "uy", "vx", "vy")


def _corner(a, J, I):
    """Values of node array a (ny, nx, ...) at the four corners of cells (J, I): (n, 4, ...)."""
    return np.stack([a[J + dj, I + di] for dj, di in CORNERS], 1)


def _square(f):
    """Inset square vertices (s along j, w along i) in the same order as CORNERS."""
    return ((f, f), (f, 1 - f), (1 - f, 1 - f), (1 - f, f))


def _bilinear(c, s, w):
    """Bilinear interpolation of corner values c (n, 4) at (s, w) in [0, 1]^2 (CORNERS order)."""
    return (1 - s) * (1 - w) * c[:, 0] + (1 - s) * w * c[:, 1] + s * w * c[:, 2] + s * (1 - w) * c[:, 3]


def four_corner(mask):
    """Cell mask (ny-1, nx-1): all four corner nodes pass."""
    m = np.asarray(mask, bool)
    return m[:-1, :-1] & m[:-1, 1:] & m[1:, 1:] & m[1:, :-1]


def cell_tensors(ds, inset=None, masks=("valid_main", "valid_sens")):
    """Inset-polygon tensors on every cell that passes the four-corner rule for any of `masks`.

    ds: standard vector Dataset (satdrift). inset: fraction (default config.INSET_FRACTION; 0 = corner quad).
    Returns a Dataset on dims (cy, cx) = (ny-1, nx-1), NaN where not computed:
      ux, uy, vx, vy           window-mean tensor, polar frame at the midpoint centre (s-1)
      zeta, div, ten, shr, D, W derived quantities (D4)
      div_area                 ln(A1/A0) / T from the corner quads (s-1)
      area0, area_mid, area1   corner-quad areas at start, midpoint, end (km2)
      lon_c, lat_c             midpoint centre; lon_s, lat_s start centre (degrees)
      T                        mean corner duration (h); skew_h  largest corner t0 or t1 spread (h)
      seam                     skew_h > config.SEAM_SKEW_HOURS
      <mask>                   four-corner rule on that node mask, and not seam
      ncov_<flag>              corners carrying covariate flag <flag>
      ex0, ey0                 start-quad corners in EASE2 (km), dims (cy, cx, corner), for overlap
    """
    f = C.INSET_FRACTION if inset is None else inset
    ny, nx = ds.sizes["y"], ds.sizes["x"]
    cmask = {m: four_corner(ds[m].values) for m in masks}
    anyc = np.logical_or.reduce(list(cmask.values()))
    J, I = np.nonzero(anyc)
    n = J.size

    P0 = so.xyz(ds.lon0.values, ds.lat0.values); P1 = so.xyz(ds.lon1.values, ds.lat1.values)
    c0, c1 = _corner(P0, J, I), _corner(P1, J, I)                       # (n, 4, 3)
    Tn = _corner(ds["T"].values, J, I) * 3600.0                         # (n, 4) s
    Pc = so.unit(np.sum(c0 + c1, 1))                                     # midpoint centre
    bx, by = so.frame_at(Pc)
    X0, Y0 = so.gnomonic(c0, Pc, bx, by); X1, Y1 = so.gnomonic(c1, Pc, bx, by)
    Xm, Ym = 0.5 * (X0 + X1), 0.5 * (Y0 + Y1)
    U, V = (X1 - X0) / Tn, (Y1 - Y0) / Tn

    sq = _square(f)
    Xi = np.stack([_bilinear(Xm, s, w) for s, w in sq], 1); Yi = np.stack([_bilinear(Ym, s, w) for s, w in sq], 1)
    Ui = np.stack([_bilinear(U, s, w) for s, w in sq], 1); Vi = np.stack([_bilinear(V, s, w) for s, w in sq], 1)
    t = so.green_tensor(Xi, Yi, Ui, Vi)
    q = so.invariants(*t)

    A0, Am, A1 = (so.polygon_area(a, b) for a, b in ((X0, Y0), (Xm, Ym), (X1, Y1)))
    Tc = Tn.mean(1)
    lon_c, lat_c = so.lonlat(Pc); lon_s, lat_s = so.lonlat(np.sum(c0, 1))
    t0 = _corner(ds.t0.values.astype("datetime64[s]").astype("f8"), J, I)
    t1 = _corner(ds.t1.values.astype("datetime64[s]").astype("f8"), J, I)
    skew = np.maximum(np.ptp(t0, 1), np.ptp(t1, 1)) / 3600.0
    ex, ey = _TO_EASE2.transform(_corner(ds.lon0.values, J, I), _corner(ds.lat0.values, J, I))

    def full(v, extra=()):
        out = np.full((ny - 1, nx - 1) + extra, np.nan); out[J, I] = v; return out

    data = {k: full(v) for k, v in zip(TENSOR, t)}
    data.update({k: full(v) for k, v in q.items()})
    with np.errstate(divide="ignore", invalid="ignore"):
        data["div_area"] = full(np.log(A1 / A0) / Tc)
    data.update(area0=full(np.abs(A0) / 1e6), area_mid=full(np.abs(Am) / 1e6), area1=full(np.abs(A1) / 1e6),
                lon_c=full(lon_c), lat_c=full(lat_c), lon_s=full(lon_s), lat_s=full(lat_s),
                T=full(Tc / 3600.0), skew_h=full(skew))
    out = xr.Dataset({k: (("cy", "cx"), v) for k, v in data.items()})
    out["ex0"] = (("cy", "cx", "corner"), full(np.asarray(ex) / 1e3, (4,)))
    out["ey0"] = (("cy", "cx", "corner"), full(np.asarray(ey) / 1e3, (4,)))
    seam = np.zeros((ny - 1, nx - 1), bool); seam[J, I] = skew > C.SEAM_SKEW_HOURS
    out["seam"] = (("cy", "cx"), seam)
    for m, cm in cmask.items():
        out[m] = (("cy", "cx"), cm & ~seam)
    for k in ds.data_vars:
        if k.startswith("cov_"):
            cnt = np.zeros((ny - 1, nx - 1), "i1"); cnt[J, I] = _corner(ds[k].values, J, I).sum(1)
            out["ncov_" + k[4:]] = (("cy", "cx"), cnt)
    out.attrs = dict(ds.attrs, inset_fraction=f, operator="inset-polygon Green's theorem, midpoint geometry (D4)")
    for k in TENSOR + tuple(q) + ("div_area",):
        out[k].attrs["units"] = "s-1"
    return out


# ----------------------------------------------------------------------------- box ladder
def box_grid(k):
    """EASE2 boxes of k x k OSI455 cells, anchored at the first OSI455 node (config.EASE2_NODE0_KM).
    Returns dict with x/y edges (km; y descending), centres, lon/lat of centres, side L (km), shape."""
    L = k * C.EASE2_SPACING_KM
    nb = (C.EASE2_NODES - 1) // k
    x0, y0 = C.EASE2_NODE0_KM
    xe = x0 + L * np.arange(nb + 1); ye = y0 - L * np.arange(nb + 1)
    xm, ym = 0.5 * (xe[:-1] + xe[1:]), 0.5 * (ye[:-1] + ye[1:])
    lon, lat = _FROM_EASE2.transform(*np.meshgrid(xm * 1e3, ym * 1e3))
    return dict(k=k, L=L, nb=nb, xe=xe, ye=ye, xm=xm, ym=ym, lon=np.asarray(lon), lat=np.asarray(lat))


def overlaps(cells, bg, mask):
    """Exact overlap of each masked cell's start quad (EASE2) with the boxes of bg.
    Returns cell indices (J, I), flat box index b and area fraction of the start quad in that box.
    A quad (<= ~90 km, smaller than any box) touches at most the 2 x 2 boxes from its lowest corner indices."""
    J, I = np.nonzero(cells[mask].values)
    ex, ey = cells.ex0.values[J, I], cells.ey0.values[J, I]                 # (n, 4) km
    polys = shapely.polygons(np.stack([ex, ey], -1))
    qa = shapely.area(polys)
    bx = np.floor((ex - bg["xe"][0]) / bg["L"]).astype(int).min(1); by = np.floor((bg["ye"][0] - ey) / bg["L"]).astype(int).min(1)
    rows = []
    for dy in (0, 1):                                   # a quad smaller than a box spans at most 2 x 2 boxes
        for dx in (0, 1):
            cx, cy = bx + dx, by + dy
            ok = (cx >= 0) & (cx < bg["nb"]) & (cy >= 0) & (cy < bg["nb"])
            if not ok.any():
                continue
            X0 = bg["xe"][0] + cx[ok] * bg["L"]; Y1 = bg["ye"][0] - cy[ok] * bg["L"]
            frac = shapely.area(shapely.intersection(polys[ok], shapely.box(X0, Y1 - bg["L"], X0 + bg["L"], Y1))) / qa[ok]
            rows.append((J[ok], I[ok], cy[ok] * bg["nb"] + cx[ok], frac))
    J, I, b, fr = (np.concatenate(z) for z in zip(*rows)) if rows else (np.array([], int),) * 3 + (np.array([]),)
    keep = fr > 1e-9                                                    # drop round-off slivers on shared edges
    return J[keep], I[keep], b[keep], fr[keep]


def aggregate(cells, k, mask="valid_main", min_cov=None):
    """Box tensors at rung k (box side k x 75 km) from cell tensors, for cells passing `mask`.

    Weight = overlap fraction x midpoint area. Coverage = sum(fraction x start-quad EASE2 area) / box
    area (EASE2 is equal-area). Boxes below min_cov (config.BOX_COVERAGE_MIN) are NaN.
    Returns a Dataset on dims (by, bx): ux, uy, vx, vy, derived quantities, coverage, n_cells
    (sum of fractions), cov_share_<flag> (weight share of cells with any corner carrying <flag>),
    lon, lat of the box centre, and the box edges."""
    min_cov = C.BOX_COVERAGE_MIN if min_cov is None else min_cov
    bg = box_grid(k); nb2 = bg["nb"] ** 2
    J, I, b, fr = overlaps(cells, bg, mask)
    w = fr * cells.area_mid.values[J, I]
    ex, ey = cells.ex0.values[J, I], cells.ey0.values[J, I]
    qa = np.abs(so.polygon_area(ex, ey))                                     # km2, EASE2 = true area
    sw = np.bincount(b, w, nb2)
    cov = np.bincount(b, fr * qa, nb2) / bg["L"] ** 2
    keep = (cov >= min_cov) & (sw > 0)
    shape = (bg["nb"], bg["nb"])
    data = {}
    for t in TENSOR:
        m = np.bincount(b, w * cells[t].values[J, I], nb2) / np.where(sw > 0, sw, 1)
        data[t] = np.where(keep, m, np.nan).reshape(shape)
    q = so.invariants(*(data[t] for t in TENSOR))
    out = xr.Dataset({kk: (("by", "bx"), v) for kk, v in {**data, **q}.items()})
    out["coverage"] = (("by", "bx"), cov.reshape(shape))
    out["n_cells"] = (("by", "bx"), np.bincount(b, fr, nb2).reshape(shape))
    for v in cells.data_vars:
        if v.startswith("ncov_"):
            s = np.bincount(b, w * (cells[v].values[J, I] > 0), nb2) / np.where(sw > 0, sw, 1)
            out["cov_share_" + v[5:]] = (("by", "bx"), np.where(keep, s, np.nan).reshape(shape))
    out = out.assign_coords(lon=(("by", "bx"), bg["lon"]), lat=(("by", "bx"), bg["lat"]),
                            xm=("bx", bg["xm"]), ym=("by", bg["ym"]))
    out.attrs = dict(cells.attrs, box_km=bg["L"], k=k, mask=mask, min_coverage=min_cov)
    return out
