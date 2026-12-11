# PROTOTYPE (not pipeline code): scratch code behind design-note numbers, kept for reference. Run from this folder; paths are hard-coded to ~/Data.
"""Prototype (scratch) comparison-grid chain: geometry on the sphere, model U/V -> T -> polar frame,
EASE2 block grids, area-weighted box averaging, Green's-theorem gradient tensor on polygons."""
import sys, glob, numpy as np, xarray as xr
sys.path.insert(0, "/home/waynedj/Projects/sidynamics_spatialscaling/scripts")
import kinematics as K

R = 6371.0e3
D2R = np.pi / 180

def xyz(lon, lat):
    lo, la = lon * D2R, lat * D2R
    return np.stack([np.cos(la) * np.cos(lo), np.cos(la) * np.sin(lo), np.sin(la)], -1)

def en_basis(lon, lat):
    lo, la = lon * D2R, lat * D2R
    e = np.stack([-np.sin(lo), np.cos(lo), np.zeros_like(lo)], -1)
    n = np.stack([-np.sin(la) * np.cos(lo), -np.sin(la) * np.sin(lo), np.cos(la)], -1)
    return e, n

def polar_basis(lon, lat):
    """Orthonormal 'polar grid frame' (x, y) at each point: directions of the x/y axes of any south-polar
    azimuthal projection with lon_0 = 0 (EASE2 / NSIDC PS). x = e cos(lon) + n sin(lon) etc."""
    e, n = en_basis(lon, lat); c, s = np.cos(lon * D2R)[..., None], np.sin(lon * D2R)[..., None]
    return e * c + n * s, -e * s + n * c

# ---------- EASE2 (EPSG:6932) helpers ----------
from pyproj import Transformer
_TF = Transformer.from_crs("EPSG:4326", "EPSG:6932", always_xy=True)
_TI = Transformer.from_crs("EPSG:6932", "EPSG:4326", always_xy=True)
def ease_fwd(lon, lat):  x, y = _TF.transform(lon, lat); return x, y
def ease_inv(x, y):      lon, lat = _TI.transform(x, y); return lon, lat

OSI_X = (np.arange(144) - 71.5) * 75e3          # OSI455 xc (m), ascending
OSI_Y = -OSI_X.copy()                            # yc descending in the files (checked below in tests)

def block_grid(k, x=OSI_X, y=OSI_Y):
    """Nodes of the k x k block grid built on the OSI455 75 km lattice: centres (m), lon/lat, block edges."""
    xb = x.reshape(-1, k).mean(1); yb = y.reshape(-1, k).mean(1)
    X, Y = np.meshgrid(xb, yb); lon, lat = ease_inv(X, Y)
    return dict(x=xb, y=yb, X=X, Y=Y, lon=lon, lat=lat, L=75e3 * k, k=k)

def box_average(xp, yp, w, vals, bg, min_cov=0.5):
    """Area-weighted average of point values (cells with projected centres xp, yp, area w) into the square
    boxes of block grid bg. vals: (..., n) with NaN = invalid. Returns mean (..., ny, nx) and coverage."""
    L = bg["L"]; x0 = bg["x"][0] - L / 2; y0 = bg["y"][0] + L / 2
    ix = np.floor((xp - x0) / L).astype(int); iy = np.floor((y0 - yp) / L).astype(int)
    ny, nx = len(bg["y"]), len(bg["x"])
    ok = (ix >= 0) & (ix < nx) & (iy >= 0) & (iy < ny)
    idx = iy[ok] * nx + ix[ok]; ww = w[ok]
    vals = np.asarray(vals)[..., ok]
    good = np.isfinite(vals)
    num = np.zeros(vals.shape[:-1] + (ny * nx,)); den = np.zeros_like(num)
    flat_num = num.reshape(-1, ny * nx); flat_den = den.reshape(-1, ny * nx)
    v2 = np.where(good, vals, 0).reshape(-1, vals.shape[-1]); g2 = good.reshape(-1, vals.shape[-1])
    for r in range(v2.shape[0]):
        flat_num[r] = np.bincount(idx, weights=ww * v2[r], minlength=ny * nx)
        flat_den[r] = np.bincount(idx, weights=ww * g2[r], minlength=ny * nx)
    cov = den / (L * L)          # EASE2 is equal-area: projected box area = true area
    mean = np.where(cov >= min_cov, num / np.where(den > 0, den, 1), np.nan)
    return mean.reshape(vals.shape[:-1] + (ny, nx)), cov.reshape(vals.shape[:-1] + (ny, nx))

# ---------- Green's theorem on polygons (sphere, local tangent plane at each cell centre) ----------
def polygon_geometry(lon_c, lat_c):
    """lon_c, lat_c: (ncell, nv) corner positions (counter-clockwise when seen from above, i.e. from outside).
    Returns local planar corner coords (m) in the polar frame at the cell centre, and the 2x2 rotation that maps
    each corner's polar-frame components into the centre frame (orthogonal projection onto the tangent plane)."""
    P = xyz(lon_c, lat_c)                                         # (nc, nv, 3)
    C = P.mean(1); C /= np.linalg.norm(C, axis=-1, keepdims=True)
    clon = np.arctan2(C[:, 1], C[:, 0]) / D2R; clat = np.arcsin(C[:, 2]) / D2R
    bx, by = polar_basis(clon, clat)                               # (nc, 3)
    G = P / np.einsum("cvk,ck->cv", P, C)[..., None]                # gnomonic projection onto tangent plane
    X = R * np.einsum("cvk,ck->cv", G, bx); Y = R * np.einsum("cvk,ck->cv", G, by)
    px, py = polar_basis(lon_c, lat_c)                             # corner frames (nc, nv, 3)
    rot = np.stack([np.stack([np.einsum("cvk,ck->cv", px, bx), np.einsum("cvk,ck->cv", py, bx)], -1),
                    np.stack([np.einsum("cvk,ck->cv", px, by), np.einsum("cvk,ck->cv", py, by)], -1)], -2)
    return dict(X=X, Y=Y, rot=rot, lon=clon, lat=clat)

def green_tensor(geom, ux, uy):
    """ux, uy: (..., ncell, nv) polar-frame components at the corners. Returns du/dx, du/dy, dv/dx, dv/dy (s-1)
    by Green's theorem with trapezoidal edges: int du/dx dA = oint u dy, int du/dy dA = -oint u dx."""
    rot = geom["rot"]
    u = rot[..., 0, 0] * ux + rot[..., 0, 1] * uy
    v = rot[..., 1, 0] * ux + rot[..., 1, 1] * uy
    X, Y = geom["X"], geom["Y"]
    Xn, Yn = np.roll(X, -1, -1), np.roll(Y, -1, -1)
    un, vn = np.roll(u, -1, -1), np.roll(v, -1, -1)
    dx, dy = Xn - X, Yn - Y
    A = 0.5 * np.sum(X * Yn - Xn * Y, -1)
    ubar, vbar = 0.5 * (u + un), 0.5 * (v + vn)
    ux_ = np.sum(ubar * dy, -1) / A; uy_ = -np.sum(ubar * dx, -1) / A
    vx_ = np.sum(vbar * dy, -1) / A; vy_ = -np.sum(vbar * dx, -1) / A
    return ux_, uy_, vx_, vy_

def invariants(ux, uy, vx, vy):
    div = ux + vy; zeta = vx - uy; ten = ux - vy; shr = uy + vx
    return dict(div=div, zeta=zeta, ten=ten, shr=shr, tdef=np.sqrt(div**2 + ten**2 + shr**2))

def quad_cells(bg):
    """Dual cells of a block grid: corners = 4 neighbouring nodes, ordered counter-clockwise seen from outside
    the sphere in the south (x right, y up in the projection => CCW in x/y)."""
    lon, lat = bg["lon"], bg["lat"]       # rows: y descending
    # corners: (j+1,i) bottom-left, (j+1,i+1) bottom-right, (j,i+1) top-right, (j,i) top-left  -> CCW in x/y
    sl = lambda a: np.stack([a[1:, :-1], a[1:, 1:], a[:-1, 1:], a[:-1, :-1]], -1)
    return sl(lon), sl(lat)

def corners_vals(a):
    return np.stack([a[..., 1:, :-1], a[..., 1:, 1:], a[..., :-1, 1:], a[..., :-1, :-1]], -1)

# ---------- model geometry ----------
def tangent_dir(lon_a, lat_a, lon_b, lat_b, lon_p, lat_p):
    d = xyz(lon_b, lat_b) - xyz(lon_a, lat_a); p = xyz(lon_p, lat_p)
    d -= np.sum(d * p, -1, keepdims=True) * p
    return d / np.linalg.norm(d, axis=-1, keepdims=True)

def model_axes(dom):
    """Unit vectors (3D) of the local i and j axes at U, V and T points from domain_cfg positions."""
    g = lambda k: dom[k].values.astype("f8")
    lt, pt, lu, pu, lv, pv = g("glamt"), g("gphit"), g("glamu"), g("gphiu"), g("glamv"), g("gphiv")
    ri = lambda a: np.roll(a, -1, 1); rim = lambda a: np.roll(a, 1, 1)
    rj = lambda a: np.concatenate([a[1:], a[-1:]], 0); rjm = lambda a: np.concatenate([a[:1], a[:-1]], 0)
    ax = {}
    ax["iU"] = tangent_dir(lt, pt, ri(lt), ri(pt), lu, pu)            # T(i) -> T(i+1)
    ax["jV"] = tangent_dir(lt, pt, rj(lt), rj(pt), lv, pv)            # T(j) -> T(j+1)
    ax["iT"] = tangent_dir(rim(lu), rim(pu), lu, pu, lt, pt)          # U(i-1) -> U(i)
    ax["jT"] = tangent_dir(rjm(lv), rjm(pv), lv, pv, lt, pt)          # V(j-1) -> V(j)
    # last row j: rj duplicates -> zero vector; patch with T-axis copy
    bad = ~np.isfinite(ax["jV"]).all(-1); ax["jV"][bad] = ax["jT"][bad]
    bad = ~np.isfinite(ax["jT"]).all(-1); ax["jT"][bad] = ax["jV"][bad]
    return ax

def model_to_polar(u, v, dom, ax=None):
    """Native U/V-point velocities -> T points (2-point means) -> polar frame components at T."""
    ax = ax or model_axes(dom)
    uT = 0.5 * (u + np.roll(u, 1, -1))
    vT = 0.5 * (v + np.concatenate([v[..., :1, :], v[..., :-1, :]], -2))
    lt, pt = dom["glamt"].values, dom["gphit"].values
    bx, by = polar_basis(lt, pt)
    vec = uT[..., None] * ax["iT"] + vT[..., None] * ax["jT"]
    return np.sum(vec * bx, -1), np.sum(vec * by, -1)

# ---------- conservative remap by sub-sampling model cells ----------
def model_subcells(g, nsub):
    """EASE2 positions and areas of nsub x nsub sub-points per interior T cell, placed bilinearly between the
    cell's F-point corners (T cell (j,i) has corners F(j-1,i-1), F(j-1,i), F(j,i), F(j,i-1)). Returns
    xs, ys (ncell_interior, nsub*nsub), w (ncell, nsub*nsub) and the flat interior T index."""
    dom = g["dom"]; ic = K.interior_cols(g)
    xf, yf = ease_fwd(dom.glamf.values, dom.gphif.values)
    xf = np.vstack([2 * xf[:1] - xf[1:2], xf]); yf = np.vstack([2 * yf[:1] - yf[1:2], yf])   # row j=-1 extrapolated
    c00 = (np.roll(xf, 1, 1)[:-1], np.roll(yf, 1, 1)[:-1]); c10 = (xf[:-1], yf[:-1])
    c11 = (xf[1:], yf[1:]); c01 = (np.roll(xf, 1, 1)[1:], np.roll(yf, 1, 1)[1:])
    s = (np.arange(nsub) + 0.5) / nsub; S, T_ = np.meshgrid(s, s); S, T_ = S.ravel(), T_.ravel()
    def bil(k):
        return ((1 - S) * (1 - T_) * c00[k][..., None] + S * (1 - T_) * c10[k][..., None]
                + S * T_ * c11[k][..., None] + (1 - S) * T_ * c01[k][..., None])
    xs, ys = bil(0)[:, ic], bil(1)[:, ic]
    w = np.repeat((g["e1e2t"][:, ic] / nsub**2)[..., None], nsub * nsub, -1)
    return xs, ys, w

def remap_model(vals, g, bg, nsub, min_cov=0.5, sub=None):
    """vals: (nvar, ny, nx_interior) T values with NaN = invalid (land or no ice). Conservative box means and
    coverage = valid area / model area in the box."""
    xs, ys, w = sub if sub is not None else model_subcells(g, nsub)
    n = xs.shape[-1]
    vv = np.repeat(vals[..., None], n, -1).reshape(vals.shape[0], -1)
    allv = np.ones((1, vv.shape[1]))
    mean, cov_nom = box_average(xs.ravel(), ys.ravel(), w.ravel(), vv, bg, 0.0)
    _, cov_all = box_average(xs.ravel(), ys.ravel(), w.ravel(), allv, bg, 0.0)
    cov = np.where(cov_all[0] > 0, cov_nom[0] / np.where(cov_all[0] > 0, cov_all[0], 1), 0)
    full = cov_all[0] > 0.5                      # box inside the model domain
    mean = np.where((cov >= min_cov) & full, mean, np.nan)
    return mean, cov
