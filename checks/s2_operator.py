"""Build step 2 check: the inset-polygon operator and tensor aggregation (scripts/sphere_ops.py,
scripts/comparison_grid.py).

Purpose : test the operator on synthetic fields placed on the real product grids, the aggregation
          across the box ladder, and the operator on the real streams; redo the design-phase
          checks that used the inconsistent OSI455_single lat1/lon1 (verifications 10-12).
Design  : PipelineDesign_ModelSatellite.md D1, D3, D4, D5, §11 (verifications 1, 2, 3, 6, 7, 10-12).
Inputs  : OSI455 merged and single windows and raw S2S pairs inside config.SPAN_UTC (step 1 readers).
Outputs : checks/results/s2_operator.{md,json} and s2_operator.png.
Usage   : python checks/s2_operator.py

Tests and what to expect:
- V1 synthetic, instantaneous (displacements over 60 s, so geometry is fixed): rotation, divergence,
  shear, tension (2e-6 s-1) and a Gaussian vortex (e-folding 300 km, peak zeta 2e-6 s-1) defined in
  the tangent plane at a field centre (Weddell -40E 68S, Ross 170W 74S), placed on the OSI455 and S2S
  nodes within 1000 km. Truth per cell = the continuum gradient at the cell's centre (1 km circle).
  Linear fields: error at the tangent-plane level (< 1e-3 of the amplitude). Vortex: the cell mean
  differs from the point value by the curvature of the field over the cell (a few % at 75 km).
- V1 window mean, 24 h: linear fields advected exactly (matrix exponential) over 24 h, cells within
  300 km of the centre; truth = B M^-1 with B = (E - I)/T, M = (E + I)/2 (midpoint geometry).
- V7: Green's-theorem divergence against ln(A1/A0)/T. Linear divergence field: ln(A1/A0)/T = tr A
  exactly, Green gives (4/T) tanh(tr A T / 4), a relative gap of (tr A T)^2/48. Real data: merged
  (uniform T) shows the second-order gap plus noise; single adds the per-corner window differences.
- V2: sphere operator against the planar operator on projected coordinates (EASE2 for OSI455, polar
  stereographic for S2S): the size of the error the sphere operator avoids.
- V3: box aggregates of the linear fields equal the truth at every rung (tangent-plane tolerance);
  vortex aggregates against the analytic box-boundary integral, for OSI455 (exact tiling) and S2S
  (fractional overlap); S2S overlap fractions sum to 1 per cell.
- V6: on real OSI455 boxes with every cell valid, the aggregate equals Green's theorem on the box
  boundary at midpoint geometry (tangent-plane tolerance).
- V12 rerun: inset tensor = corner-quad tensor (machine precision); polygon loss per link against
  inset size, OSI455_single (design phase: 0.40-0.60 lost 6.3%, corners 22.4%).
- V10(b) rerun: t0 of window n+1 interpolated at each main-set vector's end position minus its t1.
- V11 rerun: flag-21 table for {20, 21, 30} against {20, 30}, single and merged, with a white-noise
  Monte Carlo (20 draws, each node's stored sigma) for the share of flag-21 excess variance explained.
"""
import datetime as dt, json, logging, subprocess, sys
from pathlib import Path

import numpy as np
import xarray as xr
from pyproj import Transformer
from scipy.linalg import expm

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import config as C  # noqa: E402
import satdrift as sd  # noqa: E402
import sphere_ops as so  # noqa: E402
import comparison_grid as cg  # noqa: E402

log = logging.getLogger("s2")
R = so.R_EARTH
CENTRES = {"Weddell": (-40.0, -68.0), "Ross": (-170.0, -74.0)}
AMP, VORTEX_S = 2e-6, 300e3
LINEAR = {"rotation": [[0, -AMP / 2], [AMP / 2, 0]], "divergence": [[AMP / 2, 0], [0, AMP / 2]],
          "shear": [[0, AMP / 2], [AMP / 2, 0]], "tension": [[AMP / 2, 0], [0, -AMP / 2]]}
INSETS = (0.0, 0.10, 0.25, 0.33, 0.40, 0.45)
INV = ("zeta", "div", "D")
_FROM_EASE2 = Transformer.from_crs("EPSG:6932", "EPSG:4326", always_xy=True)


def git_state():
    try:
        h = subprocess.run(["git", "-C", C.REPO_ROOT, "rev-parse", "--short", "HEAD"], capture_output=True, text=True).stdout.strip()
        dirty = bool(subprocess.run(["git", "-C", C.REPO_ROOT, "status", "--porcelain"], capture_output=True, text=True).stdout.strip())
    except OSError:
        h, dirty = "unknown", True
    return h, dirty


rms = lambda a: float(np.sqrt(np.nanmean(np.square(a)))) if np.isfinite(a).any() else float("nan")
p99 = lambda a: float(np.nanpercentile(np.abs(a), 99)) if np.isfinite(a).any() else float("nan")


# ----------------------------------------------------------------------------- synthetic fields
class Field:
    """A velocity field defined in the tangent plane at a centre; flow(P, T) moves unit vectors P over T s."""

    def __init__(self, kind, centre):
        self.kind, self.Pc = kind, so.xyz(*centre)
        self.bx, self.by = so.frame_at(self.Pc)
        self.A = np.array(LINEAR[kind]) if kind in LINEAR else None

    def plane(self, P):
        d = P @ self.Pc
        return R * (P @ self.bx) / d, R * (P @ self.by) / d

    def sphere(self, X, Y):
        return so.unit(R * self.Pc + X[..., None] * self.bx + Y[..., None] * self.by)

    def vel(self, X, Y):
        if self.A is not None:
            return self.A[0, 0] * X + self.A[0, 1] * Y, self.A[1, 0] * X + self.A[1, 1] * Y
        psi = -AMP * VORTEX_S ** 2 / 2 * np.exp(-(X ** 2 + Y ** 2) / (2 * VORTEX_S ** 2))
        return psi * Y / VORTEX_S ** 2, -psi * X / VORTEX_S ** 2           # u = -psi_y, v = psi_x

    def flow(self, P, T):
        X, Y = self.plane(P)
        if self.A is not None:
            E = expm(self.A * T)
            return self.sphere(E[0, 0] * X + E[0, 1] * Y, E[1, 0] * X + E[1, 1] * Y)
        u, v = self.vel(X, Y)
        return self.sphere(X + u * T, Y + v * T)

    def window_truth(self, T):
        E = expm(self.A * T); G = (E - np.eye(2)) / T @ np.linalg.inv((E + np.eye(2)) / 2)
        return so.invariants(G[0, 0], G[0, 1], G[1, 0], G[1, 1])


def point_truth(field, lon, lat, T, r=1e3, nv=16):
    """Continuum gradient at points (1 km circle, same Green's theorem, displacements over T)."""
    Pq = so.xyz(lon, lat); bx, by = so.frame_at(Pq)
    a = np.linspace(0, 2 * np.pi, nv, endpoint=False)
    V = so.unit(R * Pq[:, None] + r * np.cos(a)[None, :, None] * bx[:, None] + r * np.sin(a)[None, :, None] * by[:, None])
    V1 = field.flow(V, T)
    X0, Y0 = so.gnomonic(V, Pq, bx, by); X1, Y1 = so.gnomonic(V1, Pq, bx, by)
    return so.invariants(*so.green_tensor(0.5 * (X0 + X1), 0.5 * (Y0 + Y1), (X1 - X0) / T, (Y1 - Y0) / T))


def synth_ds(lon0, lat0, field, T, rmax=1000e3):
    """Standard vector Dataset with the field's displacements on the given nodes (within rmax of the centre)."""
    P0 = so.xyz(lon0, lat0); ok = P0 @ field.Pc > np.cos(rmax / R)
    lon1, lat1 = so.lonlat(field.flow(P0, T))
    t0 = np.full(lon0.shape, np.datetime64("2019-07-15T00:00:00", "s"))
    nan = lambda a: np.where(ok, a, np.nan)
    d = dict(lon0=lon0, lat0=lat0, lon1=nan(lon1), lat1=nan(lat1), T=np.full(lon0.shape, T / 3600.0),
             t0=t0, t1=t0 + np.timedelta64(int(round(T)), "s"), valid_main=ok, valid_sens=ok)
    return xr.Dataset({k: (("y", "x"), v) for k, v in d.items()}, attrs=dict(product="synthetic"))


def box_boundary_truth(field, k, T, n=60):
    """Analytic box-boundary Green's theorem for every EASE2 box of rung k (box-centre tangent plane)."""
    bg = cg.box_grid(k); L = bg["L"]
    X0, Y1 = np.meshgrid(bg["xe"][:-1], bg["ye"][:-1])                  # box top-left corners (km)
    s = np.arange(n) / n
    ex = np.concatenate([s * L, np.full(n, L), L - s * L, np.zeros(n)]); ey = np.concatenate([np.zeros(n), -s * L, np.full(n, -L), -L + s * L])
    bx_ = X0[..., None] + ex; by_ = Y1[..., None] + ey
    lon, lat = _FROM_EASE2.transform(bx_ * 1e3, by_ * 1e3)
    P0 = so.xyz(np.asarray(lon), np.asarray(lat)); P1 = field.flow(P0, T)
    Pc = so.unit(np.sum(P0 + P1, -2)); fx, fy = so.frame_at(Pc)
    A0, B0 = so.gnomonic(P0, Pc, fx, fy); A1, B1 = so.gnomonic(P1, Pc, fx, fy)
    return so.invariants(*so.green_tensor(0.5 * (A0 + A1), 0.5 * (B0 + B1), (A1 - A0) / T, (B1 - B0) / T)), Pc


def check_synthetic(grids):
    res = dict(V1_instant={}, V1_window={}, V7_synthetic={}, V3={}, V3_s2s_fraction_sum_maxdev=0.0)
    for gname, (lon0, lat0) in grids.items():
        for cname, centre in CENTRES.items():
            for kind in list(LINEAR) + ["vortex"]:
                f = Field(kind, centre)
                key = f"{gname}|{cname}|{kind}"
                # instantaneous
                T = 60.0
                cells = cg.cell_tensors(synth_ds(lon0, lat0, f, T))
                m = cells.valid_main.values
                tr = point_truth(f, cells.lon_c.values[m], cells.lat_c.values[m], T)
                res["V1_instant"][key] = {q: float(np.max(np.abs(cells[q].values[m] - tr[q])) / AMP) for q in INV}
                res["V1_instant"][key]["cells"] = int(m.sum())
                if kind == "vortex":
                    res["V1_instant"][key]["rms_rel"] = {q: rms(cells[q].values[m] - tr[q]) / AMP for q in INV}
                # aggregation (V3)
                for k in C.LADDER_CELLS:
                    b = cg.aggregate(cells, k)
                    near = (so.xyz(b.lon.values, b.lat.values) @ f.Pc) > np.cos(700e3 / R)
                    sel = near & np.isfinite(b.zeta.values) & (b.coverage.values > 0.999)
                    if kind == "vortex":
                        tb, _ = box_boundary_truth(f, k, T)
                        err = {q: float(np.max(np.abs(b[q].values[sel] - tb[q][sel])) / AMP) if sel.any() else None for q in INV}
                    else:
                        tp = point_truth(f, b.lon.values[sel], b.lat.values[sel], T)
                        err = {q: float(np.max(np.abs(b[q].values[sel] - tp[q])) / AMP) if sel.any() else None for q in INV}
                    res["V3"][f"{key}|{k}"] = dict(err, boxes=int(sel.sum()))
                    if gname == "S2S" and kind == "rotation" and cname == "Weddell":
                        J, I, bb, fr = cg.overlaps(cells, cg.box_grid(k), "valid_main")
                        s = np.bincount(J * 10000 + I, fr); s = s[s > 0]
                        res["V3_s2s_fraction_sum_maxdev"] = max(res["V3_s2s_fraction_sum_maxdev"], float(np.max(np.abs(s - 1))))
                # 24 h window, linear only, cells within 300 km
                if kind in LINEAR:
                    T = 86400.0
                    cells = cg.cell_tensors(synth_ds(lon0, lat0, f, T, rmax=300e3))
                    m = cells.valid_main.values; wt = f.window_truth(T)
                    res["V1_window"][key] = {q: float(np.max(np.abs(cells[q].values[m] - wt[q])) / AMP) for q in INV}
                    res["V1_window"][key]["cells"] = int(m.sum())
                    if kind == "divergence":
                        res["V7_synthetic"][key] = dict(
                            green_rel_gap=float(np.median(cells.div.values[m]) / AMP - 1),
                            area_rel_gap=float(np.max(np.abs(cells.div_area.values[m] / AMP - 1))),
                            expected_green_gap=float(4 / T * np.tanh(AMP * T / 4) / AMP - 1))
    return res


# ----------------------------------------------------------------------------- real data helpers
def planar_cells(ds, cells):
    """Planar operator on projected corner coordinates (km), corner quad, midpoint geometry."""
    J, I = np.nonzero(cells.valid_main.values)
    c = lambda a: cg._corner(a, J, I)
    Tn = c(ds["T"].values) * 3600.0
    x0, y0, x1, y1 = (c(ds[k].values) * 1e3 for k in ("x0", "y0", "x1", "y1"))
    q = so.invariants(*so.green_tensor(0.5 * (x0 + x1), 0.5 * (y0 + y1), (x1 - x0) / Tn, (y1 - y0) / Tn))
    return {k: q[k] - cells[k].values[J, I] for k in INV}, {k: cells[k].values[J, I] for k in INV}


def box_boundary_real(ds, cells, k):
    """Green's theorem on the boundary of every fully valid OSI455 box of rung k, midpoint geometry."""
    bg = cg.box_grid(k); nb = bg["nb"]
    m = cells.valid_main.values
    full = np.zeros((nb, nb), bool)
    for by in range(nb):
        for bx in range(nb):
            full[by, bx] = m[by * k:(by + 1) * k, bx * k:(bx + 1) * k].all()
    BY, BX = np.nonzero(full)
    if not BY.size:
        return None
    top = [(0, i) for i in range(k)]; right = [(j, k) for j in range(k)]
    bottom = [(k, i) for i in range(k, 0, -1)]; left = [(j, 0) for j in range(k, 0, -1)]
    path = np.array(top + right + bottom + left)
    Jn = BY[:, None] * k + path[None, :, 0]; In = BX[:, None] * k + path[None, :, 1]
    P0 = so.xyz(ds.lon0.values[Jn, In], ds.lat0.values[Jn, In]); P1 = so.xyz(ds.lon1.values[Jn, In], ds.lat1.values[Jn, In])
    Tn = ds["T"].values[Jn, In] * 3600.0
    Pc = so.unit(np.sum(P0 + P1, 1)); fx, fy = so.frame_at(Pc)
    X0, Y0 = so.gnomonic(P0, Pc, fx, fy); X1, Y1 = so.gnomonic(P1, Pc, fx, fy)
    q = so.invariants(*so.green_tensor(0.5 * (X0 + X1), 0.5 * (Y0 + Y1), (X1 - X0) / Tn, (Y1 - Y0) / Tn))
    b = cg.aggregate(cells, k, min_cov=0.0)
    return {kk: (q[kk], b[kk].values[BY, BX]) for kk in ("zeta", "div")}


def link_loss(ds_a, cells_a, cells_b, f, mask):
    """Share of inset polygons (fraction f; 0 = corner quad) lost over one link: a vertex's end position
    falls in a window-b cell that fails `mask` (four-corner rule and seam flag) or off the grid."""
    J, I = np.nonzero(cells_a[mask].values)
    if not J.size:
        return 0, 0
    x1, y1 = cg._corner(ds_a.x1.values, J, I), cg._corner(ds_a.y1.values, J, I)
    xc, yc = ds_a.xc.values, ds_a.yc.values; dx = xc[1] - xc[0]; dy = yc[1] - yc[0]
    mb = cells_b[mask].values; ok = np.ones(J.size, bool)
    for s, w in cg._square(f):
        x, y = cg._bilinear(x1, s, w), cg._bilinear(y1, s, w)
        fi, fj = (x - xc[0]) / dx, (y - yc[0]) / dy
        i0, j0 = np.floor(fi).astype(int), np.floor(fj).astype(int)
        inside = (i0 >= 0) & (j0 >= 0) & (i0 < mb.shape[1]) & (j0 < mb.shape[0])
        ok &= inside & mb[np.clip(j0, 0, mb.shape[0] - 1), np.clip(i0, 0, mb.shape[1] - 1)]
    return int(J.size), int((~ok).sum())


def timing_gap(ds_a, ds_b):
    """(a) same node: t0_b - t1_a; (b) t0_b interpolated at each main-set vector's end position - t1_a (h)."""
    va, vb = ds_a.valid_main.values, ds_b.valid_main.values
    f8 = lambda t: t.astype("datetime64[s]").astype("f8")
    t1a, t0b = f8(ds_a.t1.values), f8(ds_b.t0.values)
    same = ((t0b - t1a) / 3600.0)[va & vb]
    xc, yc = ds_b.xc.values, ds_b.yc.values
    fi = (ds_a.x1.values - xc[0]) / (xc[1] - xc[0]); fj = (ds_a.y1.values - yc[0]) / (yc[1] - yc[0])
    i0 = np.floor(np.nan_to_num(fi, nan=-9)).astype(int); j0 = np.floor(np.nan_to_num(fj, nan=-9)).astype(int)
    ok = va & (i0 >= 0) & (j0 >= 0) & (i0 < len(xc) - 1) & (j0 < len(yc) - 1)
    i0c, j0c = np.clip(i0, 0, len(xc) - 2), np.clip(j0, 0, len(yc) - 2)
    w, s = fi - i0c, fj - j0c
    t = np.zeros(fi.shape)
    for (dj, di), wt in (((0, 0), (1 - s) * (1 - w)), ((0, 1), (1 - s) * w), ((1, 1), s * w), ((1, 0), s * (1 - w))):
        ok &= vb[j0c + dj, i0c + di]; t += wt * np.nan_to_num(t0b[j0c + dj, i0c + di])
    gap = ((t - t1a) / 3600.0)[ok]
    speed = np.hypot(ds_a.de.values, ds_a.dn.values)[ok] / ds_a["T"].values[ok]    # km/h
    return same, gap, speed * np.abs(gap)


def perturbed(ds, rng):
    """Copy of an OSI455 Dataset with white noise of each node's sigma_d on the end point (EASE2 km)."""
    s = ds.sigma_d.values
    x1 = ds.x1.values + s * rng.standard_normal(s.shape); y1 = ds.y1.values + s * rng.standard_normal(s.shape)
    lon1, lat1 = _FROM_EASE2.transform(x1 * 1e3, y1 * 1e3)
    out = ds.copy(); out["lon1"] = (("y", "x"), np.asarray(lon1)); out["lat1"] = (("y", "x"), np.asarray(lat1))
    return out


# ----------------------------------------------------------------------------- real data
def check_osi455(stream, start, end, rng):
    files = sd.osi455_files(stream, start, end)
    D = [sd.read_osi455(p, stream) for _, p in files]
    CL = [cg.cell_tensors(d) for d in D]
    r = dict(windows=len(D))
    # V12: inset = corner quad; loss per link against inset size
    corner = [cg.cell_tensors(d, inset=0.0) for d in D]
    dif = {q: [] for q in INV}; ref = {q: [] for q in INV}
    for a, b in zip(CL, corner):
        m = a.valid_main.values
        for q in INV:
            dif[q].append(a[q].values[m] - b[q].values[m]); ref[q].append(a[q].values[m])
    r["V12_inset_vs_corner_rel"] = {q: rms(np.concatenate(dif[q])) / rms(np.concatenate(ref[q])) for q in INV}
    loss = {}
    for f in INSETS:
        CLf = CL if f == C.INSET_FRACTION else [cg.cell_tensors(d, inset=f) for d in D]
        n = l = 0
        for i in range(len(D) - 1):
            a, b_ = link_loss(D[i], CLf[i], CL[i + 1], f, "valid_main"); n += a; l += b_
        loss[f"{f:.2f}"] = dict(polygons=n, lost_pct=100 * l / n, survive4_pct=100 * (1 - l / n) ** 4)
    r["V12_loss"] = loss
    # V7 and V2
    m_all = [c.valid_main.values for c in CL]
    g = np.concatenate([c.div.values[m] for c, m in zip(CL, m_all)]); a = np.concatenate([c.div_area.values[m] for c, m in zip(CL, m_all)])
    DT = np.concatenate([(c.div.values * c["T"].values * 3600.0)[m] for c, m in zip(CL, m_all)])
    r["V7"] = dict(rms_div=rms(g), rms_diff_rel=rms(a - g) / rms(g), median_diff_rel=float(np.median(a - g)) / rms(g),
                   expected_rel_2nd_order=float(np.sqrt(np.mean(DT ** 4)) / 24 / np.sqrt(np.mean(DT ** 2))))
    d2 = {q: [] for q in INV}; s2 = {q: [] for q in INV}
    for d, c in zip(D, CL):
        dd, ss = planar_cells(d, c)
        for q in INV: d2[q].append(dd[q]); s2[q].append(ss[q])
    r["V2_planar_minus_sphere_rel"] = {q: rms(np.concatenate(d2[q])) / rms(np.concatenate(s2[q])) for q in INV}
    # V6
    v6 = {}
    for k in C.LADDER_CELLS:
        dz, rz, dd, rd, nbx = [], [], [], [], 0
        for d, c in zip(D, corner):
            o = box_boundary_real(d, c, k)
            if o is None: continue
            dz.append(o["zeta"][0] - o["zeta"][1]); rz.append(o["zeta"][1]); dd.append(o["div"][0] - o["div"][1]); rd.append(o["div"][1]); nbx += o["zeta"][0].size
        v6[str(k)] = dict(boxes=nbx, zeta_rel=rms(np.concatenate(dz)) / rms(np.concatenate(rz)) if nbx else None,
                          div_rel=rms(np.concatenate(dd)) / rms(np.concatenate(rd)) if nbx else None)
    r["V6"] = v6
    # summary per rung and the flag-21 table (V11), main and sensitivity sets
    for mask in ("valid_main", "valid_sens"):
        s = {}
        z = np.concatenate([c.zeta.values[c[mask].values] for c in CL])
        s["native"] = dict(cells=int(sum(c[mask].values.sum() for c in CL)), **{f"rms_{q}": rms(np.concatenate([c[q].values[c[mask].values] for c in CL])) for q in INV},
                           p99_abs_zeta=p99(z))
        for k in C.LADDER_CELLS:
            B = [cg.aggregate(c, k, mask=mask) for c in CL]
            v = {q: np.concatenate([b[q].values[np.isfinite(b[q].values)] for b in B]) for q in INV}
            s[str(int(k * C.EASE2_SPACING_KM))] = dict(boxes=int(v["zeta"].size), **{f"rms_{q}": rms(v[q]) for q in INV})
        n = l = 0
        for i in range(len(D) - 1):
            a_, b_ = link_loss(D[i], CL[i], CL[i + 1], C.INSET_FRACTION, mask); n += a_; l += b_
        s["loss_per_link_pct"] = 100 * l / n; s["survive4_pct"] = 100 * (1 - l / n) ** 4
        r[mask] = s
    # flag-21 cells (main set) and white-noise Monte Carlo
    is21 = [c.valid_main.values & (c.ncov_21.values > 0) for c in CL]; oth = [c.valid_main.values & (c.ncov_21.values == 0) for c in CL]
    r["flag21"] = dict(cells_share_pct=100 * sum(x.sum() for x in is21) / r["valid_main"]["native"]["cells"])
    mc = {q: ([], []) for q in ("zeta", "div", "shr")}
    for d, c, m21, mo in zip(D, CL, is21, oth):
        noise = {q: [] for q in mc}
        for _ in range(20):
            cp = cg.cell_tensors(perturbed(d, rng), masks=("valid_main",))
            for q in mc: noise[q].append(cp[q].values - c[q].values)
        for q in mc:
            nv = np.nanvar(np.array(noise[q]), 0)
            mc[q][0].append((c[q].values[m21], nv[m21])); mc[q][1].append((c[q].values[mo], nv[mo]))
    for q in mc:
        v21 = np.concatenate([a for a, _ in mc[q][0]]); n21 = np.concatenate([b for _, b in mc[q][0]])
        vo = np.concatenate([a for a, _ in mc[q][1]]); no = np.concatenate([b for _, b in mc[q][1]])
        r["flag21"][q] = dict(rms_flag21=rms(v21), rms_other=rms(vo), noise_rms_flag21=float(np.sqrt(np.mean(n21))), noise_rms_other=float(np.sqrt(np.mean(no))),
                              excess_explained_pct=100 * (np.mean(n21) - np.mean(no)) / (np.mean(v21 ** 2) - np.mean(vo ** 2)))
    # V10 (single only)
    if stream == "single":
        same, gap, perr = [], [], []
        for i in range(len(D) - 1):
            a_, b_, c_ = timing_gap(D[i], D[i + 1]); same.append(a_); gap.append(b_); perr.append(c_)
        same, gap, perr = np.concatenate(same), np.concatenate(gap), np.concatenate(perr)
        r["V10"] = dict(same_node_n=int(same.size), same_node_max_abs_h=float(np.max(np.abs(same))),
                        end_n=int(gap.size), end_median_h=float(np.median(gap)), end_p5_h=float(np.percentile(gap, 5)), end_p95_h=float(np.percentile(gap, 95)),
                        end_p99_abs_h=float(np.percentile(np.abs(gap), 99)), end_max_abs_h=float(np.max(np.abs(gap))),
                        share_gt_1h_pct=100 * float(np.mean(np.abs(gap) > 1)), share_gt_3h_pct=100 * float(np.mean(np.abs(gap) > 3)),
                        pos_err_p95_km=float(np.percentile(perr, 95)), pos_err_p99_km=float(np.percentile(perr, 99)), pos_err_max_km=float(perr.max()))
    figdata = dict(cells=CL[0], box=cg.aggregate(CL[0], 4), merged_like=(g, a))
    return r, figdata


def check_s2s(start, end):
    pairs = sd.s2s_pairs(start, end)
    classes = [(0, 6), (6, 12), (12, 18), (18, 24.01)]
    acc = {c: dict(n_pairs=0, cells=0, **{q: [] for q in INV}, g=[], a=[], pd={q: [] for q in INV}, ps={q: [] for q in INV},
                   boxes={k: {q: [] for q in INV} for k in C.LADDER_CELLS}) for c in classes}
    fmax = 0.0
    for n, p in enumerate(pairs):
        ds = sd.read_s2s(p)
        if not ds.valid_main.values.any():
            continue
        cells = cg.cell_tensors(ds, masks=("valid_main",))
        m = cells.valid_main.values
        if not m.any():
            continue
        T = float(np.median(ds["T"].values[ds.valid_main.values]))
        c = next(cl for cl in classes if cl[0] <= T < cl[1]); A = acc[c]
        A["n_pairs"] += 1; A["cells"] += int(m.sum())
        for q in INV: A[q].append(cells[q].values[m])
        A["g"].append(cells.div.values[m]); A["a"].append(cells.div_area.values[m])
        dd, ss = planar_cells(ds, cells)
        for q in INV: A["pd"][q].append(dd[q]); A["ps"][q].append(ss[q])
        for k in C.LADDER_CELLS:
            b = cg.aggregate(cells, k)
            for q in INV: A["boxes"][k][q].append(b[q].values[np.isfinite(b[q].values)])
        if n % 10 == 0:
            J, I, _, fr = cg.overlaps(cells, cg.box_grid(2), "valid_main")
            s = np.bincount(J * 10000 + I, fr); fmax = max(fmax, float(np.max(np.abs(s[s > 0] - 1))))
        if n % 500 == 0:
            log.info("S2S pair %d / %d", n, len(pairs))
    out = dict(pairs=len(pairs), fraction_sum_maxdev=fmax, classes={})
    cat = lambda L: np.concatenate(L) if L else np.array([])
    for c, A in acc.items():
        g, a = cat(A["g"]), cat(A["a"])
        e = dict(pairs=A["n_pairs"], cells=A["cells"], **{f"rms_{q}": rms(cat(A[q])) for q in INV},
                 V7_rms_diff_rel=rms(a - g) / rms(g) if g.size else None,
                 V2_planar_minus_sphere_rel={q: rms(cat(A["pd"][q])) / rms(cat(A["ps"][q])) if g.size else None for q in INV})
        e["rungs"] = {str(int(k * C.EASE2_SPACING_KM)): dict(boxes=int(cat(A["boxes"][k]["zeta"]).size), **{f"rms_{q}": rms(cat(A["boxes"][k][q])) for q in INV})
                      for k in C.LADDER_CELLS}
        out["classes"][f"{c[0]:g}-{min(c[1], 24):g} h"] = e
    return out


# ----------------------------------------------------------------------------- outputs
S1, S2, INK, INK2 = "#257de0", "#f47230", "#191919", "#666666"


def _style(ax):
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    for s in ("left", "bottom"): ax.spines[s].set_color(INK2)
    ax.tick_params(colors=INK2, labelsize=8); ax.grid(color="#e6e6e6", lw=0.6); ax.set_axisbelow(True)


def figure(out, fd, R):
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap
    cmap = LinearSegmentedColormap.from_list("div", ["#0e3d7e", "#5b9be6", "#ececec", "#f49a64", "#a8460f"])
    fig, axs = plt.subplots(1, 4, figsize=(17, 4.2), constrained_layout=True)
    c, b = fd["single"]["cells"], fd["single"]["box"]
    m = c.valid_main.values; J, I = np.nonzero(m)
    xc = C.EASE2_NODE0_KM[0] + C.EASE2_SPACING_KM * (I + 0.5); yc = C.EASE2_NODE0_KM[1] - C.EASE2_SPACING_KM * (J + 0.5)
    vmax = 2.0
    for ax, title in ((axs[0], "native 75 km cells"), (axs[1], "300 km boxes")):
        ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
        for s in ax.spines.values(): s.set_color("#cccccc")
        ax.set_title(f"OSI455_single ζ, first window: {title}", fontsize=9, color=INK)
    sc = axs[0].scatter(xc, yc, c=c.zeta.values[m] * 1e6, s=7, marker="s", cmap=cmap, vmin=-vmax, vmax=vmax, linewidths=0)
    bg = cg.box_grid(4)
    axs[1].pcolormesh(bg["xe"], bg["ye"], np.ma.masked_invalid(b.zeta.values * 1e6), cmap=cmap, vmin=-vmax, vmax=vmax)
    for ax in axs[:2]:
        ax.set_xlim(xc.min() - 200, xc.max() + 200); ax.set_ylim(yc.min() - 200, yc.max() + 200)
    cb = fig.colorbar(sc, ax=axs[:2], shrink=0.8, pad=0.01); cb.set_label("ζ (10⁻⁶ s⁻¹)", fontsize=8, color=INK2); cb.ax.tick_params(labelsize=7, colors=INK2)
    ax = axs[2]; _style(ax)
    for stream, col in (("single", S1), ("merged", S2)):
        L = R[f"OSI455_{stream}"]["V12_loss"]
        f = [float(k) for k in L]; v = [L[k]["lost_pct"] for k in L]
        ax.plot(f, v, "o-", color=col, lw=2, ms=6, label=f"OSI455_{stream}")
    ax.set_xlabel("inset fraction (0 = corner quad; 0.40 adopted)", fontsize=8, color=INK2); ax.set_ylabel("polygons lost per daily link (%)", fontsize=8, color=INK2)
    ax.legend(fontsize=8, frameon=False)
    ax = axs[3]; _style(ax)
    for stream, col in (("merged", S2), ("single", S1)):
        g, a = fd[stream]["merged_like"]
        ax.scatter(g * 1e6, a * 1e6, s=2, alpha=0.25, color=col, linewidths=0, label=f"OSI455_{stream}", rasterized=True)
    lim = 4; ax.plot([-lim, lim], [-lim, lim], color=INK2, lw=1); ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim)
    ax.set_xlabel("δ, Green's theorem (10⁻⁶ s⁻¹)", fontsize=8, color=INK2); ax.set_ylabel("δ = ln(A1/A0)/T (10⁻⁶ s⁻¹)", fontsize=8, color=INK2)
    ax.legend(fontsize=8, frameon=False, markerscale=4)
    fig.savefig(out / "s2_operator.png", dpi=130); plt.close(fig)


def write_md(out, S):
    R = S["results"]; L = []
    e = lambda v: "–" if v is None else f"{v:.1e}"
    f = lambda v, p=".2f": "–" if v is None else format(v, p)
    L.append("# Step 2: operator and aggregation check (ROADMAP C3, C4; design note §11, step 2)\n")
    L.append(f"Generated by `checks/s2_operator.py` on {S['provenance']['created']} at commit `{S['provenance']['git_commit']}`"
             f"{' (with uncommitted changes)' if S['provenance']['uncommitted_changes'] else ''}. Span {S['provenance']['span_utc'][0]} → {S['provenance']['span_utc'][1]}. "
             f"Inset {C.INSET_FRACTION:.2f}–{1 - C.INSET_FRACTION:.2f}; box coverage ≥ {C.BOX_COVERAGE_MIN:.0%}. Numbers: `s2_operator.json`. Expected values: the script's docstring.\n")
    Y = R["synthetic"]
    L.append("## Synthetic fields (verifications 1, 3, 7)\n")
    L.append("Largest error over cells (or boxes), as a fraction of the 2 × 10⁻⁶ s⁻¹ amplitude, worst of the two field centres (Weddell, Ross).\n")
    L.append("| test | grid | field | ζ | δ | D | cells / boxes |"); L.append("|---|---|---|---|---|---|---|")
    for test, lab in (("V1_instant", "V1 instantaneous, ≤ 1000 km"), ("V1_window", "V1 24 h window, ≤ 300 km")):
        for g in ("OSI455", "S2S"):
            for kind in list(LINEAR) + (["vortex"] if test == "V1_instant" else []):
                rows = [Y[test][kk] for kk in Y[test] if kk.startswith(f"{g}|") and kk.endswith(f"|{kind}")]
                L.append(f"| {lab} | {g} | {kind} | " + " | ".join(e(max(r[q] for r in rows)) for q in INV) + f" | {min(r['cells'] for r in rows)} |")
    for g in ("OSI455", "S2S"):
        r = [Y["V1_instant"][kk]["rms_rel"] for kk in Y["V1_instant"] if kk.startswith(f"{g}|") and kk.endswith("|vortex")]
        L.append(f"| V1 vortex, rms (not max) | {g} | vortex | " + " | ".join(e(max(x[q] for x in r)) for q in INV) + " | |")
    for g in ("OSI455", "S2S"):
        for kind in list(LINEAR) + ["vortex"]:
            rows = [v for kk, v in Y["V3"].items() if kk.startswith(f"{g}|") and f"|{kind}|" in kk and v["boxes"]]
            if rows:
                L.append(f"| V3 all rungs (boxes ≤ 700 km, full coverage){' vs box-boundary integral' if kind == 'vortex' else ''} | {g} | {kind} | "
                         + " | ".join(e(max(r[q] for r in rows if r[q] is not None)) for q in INV) + f" | {sum(r['boxes'] for r in rows)} |")
    v7 = list(Y["V7_synthetic"].values())
    L.append(f"\nV7 synthetic (24 h divergence field): ln(A1/A0)/T matches tr A to {max(v['area_rel_gap'] for v in v7):.1e}; Green's theorem gives "
             f"{np.median([v['green_rel_gap'] for v in v7]):+.2e} relative (expected {v7[0]['expected_green_gap']:+.2e}). "
             f"S2S overlap fractions sum to 1 per cell within {Y['V3_s2s_fraction_sum_maxdev']:.1e} (synthetic) and {R['S2S_raw']['fraction_sum_maxdev']:.1e} (real pairs).\n")
    L.append("## OSI455, real data (verifications 2, 6, 7, 12)\n")
    L.append("| check | expected | merged | single |"); L.append("|---|---|---|---|")
    m, s = R["OSI455_merged"], R["OSI455_single"]
    rows = [("windows", "14", m["windows"], s["windows"]),
            ("V12 inset − corner quad, rms / rms signal (ζ, δ, D)", "~1e-13", " / ".join(e(m["V12_inset_vs_corner_rel"][q]) for q in INV), " / ".join(e(s["V12_inset_vs_corner_rel"][q]) for q in INV)),
            ("V7 ln(A1/A0)/T − Green δ, rms / rms δ", "small (merged); larger (single)", f(m["V7"]["rms_diff_rel"], ".3f"), f(s["V7"]["rms_diff_rel"], ".3f")),
            ("V7 expected from second order alone", "–", f(m["V7"]["expected_rel_2nd_order"], ".4f"), f(s["V7"]["expected_rel_2nd_order"], ".4f")),
            ("V2 planar (projected) − sphere, rms / rms (ζ, δ, D)", "a few %", " / ".join(f(m["V2_planar_minus_sphere_rel"][q], ".3f") for q in INV), " / ".join(f(s["V2_planar_minus_sphere_rel"][q], ".3f") for q in INV))]
    for k in C.LADDER_CELLS:
        a, b = m["V6"][str(k)], s["V6"][str(k)]
        rows.append((f"V6 {int(k * 75)} km: box-boundary − aggregate, rms / rms (ζ, δ); boxes", "tangent-plane level",
                     f"{e(a['zeta_rel'])} / {e(a['div_rel'])}; {a['boxes']}", f"{e(b['zeta_rel'])} / {e(b['div_rel'])}; {b['boxes']}"))
    for r_ in rows: L.append("| " + " | ".join(str(x) for x in r_) + " |")
    L.append("\n**V12 rerun: polygon loss per daily link against inset size** (main set, seam flag; design phase in brackets, single only):\n")
    old = {"0.00": "22.4", "0.10": "14.8", "0.25": "8.2", "0.33": "6.9", "0.40": "6.3", "0.45": "6.2"}
    L.append("| inset | merged lost / survive 4 links (%) | single lost / survive 4 links (%) |"); L.append("|---|---|---|")
    for k in m["V12_loss"]:
        a, b = m["V12_loss"][k], s["V12_loss"][k]
        L.append(f"| {k}–{1 - float(k):.2f} | {a['lost_pct']:.1f} / {a['survive4_pct']:.0f} | {b['lost_pct']:.1f} / {b['survive4_pct']:.0f} ({old[k]}) |")
    v = s["V10"]
    L.append("\n**V10 rerun (OSI455_single timing gap):** "
             f"(a) same node: largest |t0(n+1) − t1(n)| = {v['same_node_max_abs_h']:.3f} h over {v['same_node_n']} nodes. "
             f"(b) at end positions ({v['end_n']} vectors): median {v['end_median_h']:+.2f} h, 5–95% {v['end_p5_h']:+.2f} to {v['end_p95_h']:+.2f} h, "
             f"99% of |δ| within {v['end_p99_abs_h']:.2f} h, maximum {v['end_max_abs_h']:.2f} h; |δ| > 1 h {v['share_gt_1h_pct']:.2f}%, > 3 h {v['share_gt_3h_pct']:.2f}%. "
             f"Position error speed × |δ|: 95th percentile {v['pos_err_p95_km']:.2f} km, 99th {v['pos_err_p99_km']:.2f} km, maximum {v['pos_err_max_km']:.2f} km "
             "(design phase: median 0, 5–95% −0.18 to +0.15 h, 99% within ±0.5 h, maximum 1.4 h; position error 0.2 / 0.6 / 2.6 km).\n")
    L.append("**V11 rerun (flag-21 sensitivity), 15–29 Jul:**\n")
    L.append("| | single {20, 21, 30} | single {20, 30} | merged {20, 21, 30} | merged {20, 30} |"); L.append("|---|---|---|---|---|")
    cols = [(s, "valid_main"), (s, "valid_sens"), (m, "valid_main"), (m, "valid_sens")]
    L.append("| four-corner cells | " + " | ".join(str(x[k]["native"]["cells"]) for x, k in cols) + " |")
    L.append("| boxes 150 / 225 / 300 km | " + " | ".join(" / ".join(str(x[k][r]["boxes"]) for r in ("150", "225", "300")) for x, k in cols) + " |")
    L.append("| inset polygons lost per link | " + " | ".join(f"{x[k]['loss_per_link_pct']:.1f}%" for x, k in cols) + " |")
    L.append("| surviving 4 links | " + " | ".join(f"{x[k]['survive4_pct']:.0f}%" for x, k in cols) + " |")
    L.append(f"| cells with a flag-21 corner | {s['flag21']['cells_share_pct']:.1f}% | 0 | {m['flag21']['cells_share_pct']:.1f}% | 0 |")
    L.append("| ζ rms, raw (10⁻⁶ s⁻¹) | " + " | ".join(f"{x[k]['native']['rms_zeta'] * 1e6:.2f}" for x, k in cols) + " |")
    L.append("| \\|ζ\\| 99th percentile (10⁻⁶ s⁻¹) | " + " | ".join(f"{x[k]['native']['p99_abs_zeta'] * 1e6:.2f}" for x, k in cols) + " |")
    L.append("\nFlag-21 cells against the rest (main set; white-noise Monte Carlo, 20 draws, stored σ per node):\n")
    L.append("| stream | quantity | rms flag-21 cells | rms other cells | noise rms flag-21 / other | excess variance explained by σ |"); L.append("|---|---|---|---|---|---|")
    for nm, x in (("single", s), ("merged", m)):
        for q in ("zeta", "div", "shr"):
            g = x["flag21"][q]
            L.append(f"| {nm} | {q} | {g['rms_flag21'] * 1e6:.2f} | {g['rms_other'] * 1e6:.2f} | {g['noise_rms_flag21'] * 1e6:.2f} / {g['noise_rms_other'] * 1e6:.2f} | {g['excess_explained_pct']:.0f}% |")
    L.append("\n## Real data across the ladder (main set; 10⁻⁶ s⁻¹; raw, not noise-corrected)\n")
    L.append("| stream | rung | cells or boxes (all windows) | rms ζ | rms δ | rms D |"); L.append("|---|---|---|---|---|---|")
    for nm, x in (("OSI455_merged", m), ("OSI455_single", s)):
        n = x["valid_main"]["native"]
        L.append(f"| {nm} | native 75 km | {n['cells']} | {n['rms_zeta'] * 1e6:.2f} | {n['rms_div'] * 1e6:.2f} | {n['rms_D'] * 1e6:.2f} |")
        for r_ in ("150", "225", "300", "450", "600"):
            b = x["valid_main"][r_]
            L.append(f"| {nm} | {r_} km | {b['boxes']} | {b['rms_zeta'] * 1e6:.2f} | {b['rms_div'] * 1e6:.2f} | {b['rms_D'] * 1e6:.2f} |")
    S2 = R["S2S_raw"]
    for c, x in S2["classes"].items():
        L.append(f"| raw S2S pairs {c} ({x['pairs']} pairs) | native 62.5 km | {x['cells']} | {x['rms_zeta'] * 1e6:.2f} | {x['rms_div'] * 1e6:.2f} | {x['rms_D'] * 1e6:.2f} |")
        for r_, b in x["rungs"].items():
            L.append(f"| raw S2S pairs {c} | {r_} km | {b['boxes']} | {b['rms_zeta'] * 1e6:.2f} | {b['rms_div'] * 1e6:.2f} | {b['rms_D'] * 1e6:.2f} |")
    L.append("\nRaw S2S pair tensors are inputs to the step 4 inversion, not comparison values; magnitudes depend on window length (D4), and short pairs are noise-dominated. "
             "S2S V7 (ln(A1/A0)/T − Green δ, rms / rms δ) and V2 (planar − sphere, ζ / δ / D) by class: "
             + "; ".join(f"{c}: {f(x['V7_rms_diff_rel'], '.3f')}, " + " / ".join(f(x['V2_planar_minus_sphere_rel'][q], '.3f') for q in INV) for c, x in S2["classes"].items()) + ".\n")
    L.append("![step 2 check](s2_operator.png)\n")
    L.append("*Figure: OSI455_single vorticity in the first window on native cells and 300 km boxes; polygon loss per daily link against inset size; "
             "Green's-theorem divergence against the area-change divergence on native cells (all windows).*\n")
    (out / "s2_operator.md").write_text("\n".join(L))


def main():
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s")
    out = C.CHECK_RESULTS; out.mkdir(parents=True, exist_ok=True)
    start, end = sd.span()
    rng = np.random.default_rng(2)
    files = sd.osi455_files("single", start, end)
    o = sd.read_osi455(files[0][1], "single")
    p = next(p for p in sd.s2s_pairs(start, end))
    s = sd.read_s2s(p)
    log.info("synthetic")
    R = dict(synthetic=check_synthetic({"OSI455": (o.lon0.values, o.lat0.values), "S2S": (s.lon0.values, s.lat0.values)}))
    fd = {}
    for stream in ("merged", "single"):
        log.info("OSI455 %s", stream)
        R[f"OSI455_{stream}"], fd[stream] = check_osi455(stream, start, end, rng)
    log.info("S2S")
    R["S2S_raw"] = check_s2s(start, end)
    git_h, dirty = git_state()
    S = dict(provenance=dict(script="checks/s2_operator.py", git_commit=git_h, uncommitted_changes=dirty,
                             created=dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"), span_utc=list(C.SPAN_UTC)),
             results=R)
    (out / "s2_operator.json").write_text(json.dumps(S, indent=1, default=float))
    figure(out, fd, R)
    write_md(out, S)
    log.info("done: %s", out)


if __name__ == "__main__":
    main()
