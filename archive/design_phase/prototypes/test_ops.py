# PROTOTYPE (not pipeline code): scratch code behind design-note numbers, kept for reference. Run from this folder; paths are hard-coded to ~/Data.
"""D2 synthetic-field operator tests: native C-grid route (A) vs comparison-grid route (B) vs obs-sampled route (O)."""
import numpy as np, json, sys
from proto import *
from scipy.ndimage import gaussian_filter
rng = np.random.default_rng(1)
OUT = {}

def make_field(kind, lon0, lat0, amp=2e-6, a=200e3):
    c0 = xyz(np.array(lon0), np.array(lat0)); bx0, by0 = polar_basis(np.array(lon0), np.array(lat0))
    def f(lon, lat):
        p = xyz(lon, lat); g = p / np.sum(p * c0, -1, keepdims=True)
        X = R * np.sum(g * bx0, -1); Y = R * np.sum(g * by0, -1)
        if kind == "rot":   uX, uY = -amp / 2 * Y, amp / 2 * X
        elif kind == "div": uX, uY = amp / 2 * X, amp / 2 * Y
        elif kind == "shr": uX, uY = amp / 2 * Y, amp / 2 * X
        elif kind == "ten": uX, uY = amp / 2 * X, -amp / 2 * Y
        elif kind == "vortex":
            e = np.exp(-(X**2 + Y**2) / (2 * a * a)); A = amp * a * a / 2   # peak |zeta| = amp
            uX, uY = A * Y / a**2 * e, -A * X / a**2 * e
        vec = uX[..., None] * bx0 + uY[..., None] * by0
        vec -= np.sum(vec * p, -1, keepdims=True) * p
        return vec
    def dist(lon, lat):
        return R * np.arccos(np.clip(np.sum(xyz(lon, lat) * c0, -1), -1, 1))
    return f, dist

def truth(f, lon, lat, rad=1e3, nv=16):
    th = np.linspace(0, 2 * np.pi, nv, endpoint=False)
    bx, by = polar_basis(lon, lat); p = xyz(lon, lat)
    pts = p[..., None, :] + (rad / R) * (np.cos(th)[:, None] * bx[..., None, :] + np.sin(th)[:, None] * by[..., None, :])
    pts /= np.linalg.norm(pts, axis=-1, keepdims=True)
    lo = np.arctan2(pts[..., 1], pts[..., 0]) / D2R; la = np.arcsin(pts[..., 2]) / D2R
    lo, la = lo.reshape(-1, nv), la.reshape(-1, nv)
    geom = polygon_geometry(lo, la)
    vec = f(lo, la); px, py = polar_basis(lo, la)
    t = green_tensor(geom, np.sum(vec * px, -1), np.sum(vec * py, -1))
    return {k: v.reshape(lon.shape) for k, v in invariants(*t).items()}

def route_A(f, g, ax, noise=0.0):
    dom = g["dom"]
    u = np.sum(f(dom.glamu.values, dom.gphiu.values) * ax["iU"], -1)
    v = np.sum(f(dom.glamv.values, dom.gphiv.values) * ax["jV"], -1)
    if noise: u = u + rng.normal(0, noise, u.shape); v = v + rng.normal(0, noise, v.shape)
    div, ten, s2 = K.strain_components(u, v, g)
    return dict(zeta=K.vorticity_f(u, v, g), div=div, ten=ten, shr_abs=np.sqrt(s2), u=u, v=v)

SUB = {}
def route_B(u, v, g, ax, bg, min_cov=0.999, nsub=4):
    dom = g["dom"]; ux, uy = model_to_polar(u, v, dom, ax)
    ic = K.interior_cols(g); m = g["tmask"][:, ic]
    key = (id(g), nsub)
    if key not in SUB: SUB[key] = model_subcells(g, nsub)
    vals = np.stack([np.where(m, ux[:, ic], np.nan), np.where(m, uy[:, ic], np.nan)])
    mean, cov = remap_model(vals, g, bg, nsub, min_cov, SUB[key])
    return mean, cov[None]

def ideal_B(f, g, bg):
    dom = g["dom"]; ic = K.interior_cols(g); lt, pt = dom.glamt.values[:, ic], dom.gphit.values[:, ic]
    vec = f(lt, pt); bx, by = polar_basis(lt, pt)
    xp, yp = ease_fwd(lt, pt); m = g["tmask"][:, ic]
    vals = np.stack([np.where(m, np.sum(vec * bx, -1), np.nan), np.where(m, np.sum(vec * by, -1), np.nan)])
    key = (id(g), 4)
    if key not in SUB: SUB[key] = model_subcells(g, 4)
    return remap_model(vals, g, bg, 4, 0.999, SUB[key])

def grad_on_grid(mean, bg):
    lc, pc = quad_cells(bg); geom = polygon_geometry(lc.reshape(-1, 4), pc.reshape(-1, 4))
    t = green_tensor(geom, corners_vals(mean[0]).reshape(-1, 4), corners_vals(mean[1]).reshape(-1, 4))
    inv = invariants(*t); sh = lc.shape[:2]
    return {k: v.reshape(sh) for k, v in inv.items()}, geom["lon"].reshape(sh), geom["lat"].reshape(sh)

def route_O(f, bg_k, k, noise=0.0, corr_cells=0.0):
    b1 = block_grid(1); vec = f(b1["lon"], b1["lat"]); bx, by = polar_basis(b1["lon"], b1["lat"])
    ux, uy = np.sum(vec * bx, -1), np.sum(vec * by, -1)
    if noise:
        nx_, ny_ = rng.normal(0, 1, ux.shape), rng.normal(0, 1, ux.shape)
        if corr_cells:
            nx_ = gaussian_filter(nx_, corr_cells); ny_ = gaussian_filter(ny_, corr_cells)
            nx_ /= nx_.std(); ny_ /= ny_.std()
        ux = ux + noise * nx_; uy = uy + noise * ny_
    blk = lambda a: a.reshape(144 // k, k, 144 // k, k).mean((1, 3))
    return np.stack([blk(ux), blk(uy)])

def stats(est, ref, sel):
    e, r = est[sel], ref[sel]; ok = np.isfinite(e) & np.isfinite(r)
    e, r = e[ok], r[ok]
    return dict(n=int(ok.sum()), bias=float(np.mean(e - r)), rms=float(np.sqrt(np.mean((e - r) ** 2))),
                ref_rms=float(np.sqrt(np.mean(r ** 2))))

if __name__ == "__main__":
    # ----------------------------------------------------------------------------------------------
    LON0, LAT0 = -30.0, -65.0         # central Weddell Sea, open ocean for > 800 km
    g = K.load_grid("ORCA025", K.DATA_ROOTS["v2"]); ax = model_axes(g["dom"]); dom = g["dom"]
    lf, pf = dom.glamf.values, dom.gphif.values; lt, pt = dom.glamt.values, dom.gphit.values

    print("=== T1 linear fields: native route A (ORCA025) and comparison route B / obs route O, truth = constants")
    T1 = {}
    for kind, key in [("rot", "zeta"), ("div", "div"), ("shr", "shr"), ("ten", "ten")]:
        f, dist = make_field(kind, LON0, LAT0)
        A = route_A(f, g, ax)
        selF = (dist(lf, pf) < 400e3) & (g["fmask"] > 0); selT = (dist(lt, pt) < 400e3) & g["tmask"]
        tr = 2e-6
        resA = {"zeta_F": float(np.median(A["zeta"][selF])), "div_T": float(np.median(A["div"][selT])),
                "ten_T": float(np.median(A["ten"][selT])), "|shr|_T": float(np.median(A["shr_abs"][selT]))}
        resB = {}
        for k in (1, 2, 4):
            bg = block_grid(k); mean, cov = route_B(A["u"], A["v"], g, ax, bg)
            inv, clon, clat = grad_on_grid(mean, bg); sel = dist(clon, clat) < 400e3
            meanO = route_O(f, bg, k); invO, _, _ = grad_on_grid(meanO, bg)
            resB[f"B_L{75*k}"] = {q: float(np.nanmedian(inv[q][sel])) for q in ("div", "zeta", "shr", "ten")}
            resB[f"O_L{75*k}"] = {q: float(np.nanmedian(invO[q][sel])) for q in ("div", "zeta", "shr", "ten")}
        T1[kind] = dict(A=resA, **resB)
        print(kind, "truth", key, "=", tr); print("  A:", {k: f"{v/tr:+.4f}" for k, v in resA.items()})
        for k, v in resB.items(): print(f"  {k}:", {q: f"{x/tr:+.4f}" for q, x in v.items()})
    OUT["T1"] = T1

    print("=== T2 Gaussian vortex: peak recovery and route A vs route B at the same scale")
    T2 = {}
    for a in (75e3, 150e3, 300e3):
        f, dist = make_field("vortex", LON0, LAT0, a=a)
        A = route_A(f, g, ax)
        selF = (dist(lf, pf) < 3 * a) & (g["fmask"] > 0)
        trF = truth(f, lf[selF], pf[selF])["zeta"]
        eA = A["zeta"][selF] - trF
        row = {"A_native_rel_rms": float(np.sqrt(np.mean(eA**2)) / np.sqrt(np.mean(trF**2))),
               "A_native_peak_ratio": float(A["zeta"][selF].min() / trF.min())}
        for k in (1, 2, 4):
            bg = block_grid(k)
            mean, cov = route_B(A["u"], A["v"], g, ax, bg); invB, clon, clat = grad_on_grid(mean, bg)
            meanI, _ = ideal_B(f, g, bg); invI, _, _ = grad_on_grid(meanI, bg)
            meanO = route_O(f, bg, k); invO, _, _ = grad_on_grid(meanO, bg)
            # route A' : native zeta_F box-averaged to node boxes, then mean of the 4 corners of each quad
            xF, yF = ease_fwd(lf, pf); zA = np.where(g["fmask"] > 0, A["zeta"], np.nan)
            zbox, _ = box_average(xF.ravel(), yF.ravel(), (g["e1f"] * g["e2f"]).ravel(), zA.ravel()[None], bg, 0.9)
            zA4 = corners_vals(zbox[0]).mean(-1)
            sel = dist(clon, clat) < 2.5 * a + 75e3 * k
            tq = truth(f, clon[sel], clat[sel])["zeta"]
            row[f"L{75*k}"] = dict(
                B_peak_over_truth=float(np.nanmin(invB["zeta"][sel]) / tq.min()), truth_peak_at_L=float(tq.min()/-2e-6),
                O_peak_over_truth=float(np.nanmin(invO["zeta"][sel]) / tq.min()), B_peak_rel_amp=float(np.nanmin(invB["zeta"][sel])/-2e-6),
                B_vs_ideal_rel_rms=float(np.sqrt(np.nanmean((invB["zeta"][sel] - invI["zeta"][sel])**2)) / np.sqrt(np.nanmean(invI["zeta"][sel]**2))),
                B_vs_Abox_rel_rms=float(np.sqrt(np.nanmean((invB["zeta"][sel] - zA4[sel])**2)) / np.sqrt(np.nanmean(zA4[sel]**2))),
                O_vs_B_rel_rms=float(np.sqrt(np.nanmean((invO["zeta"][sel] - invB["zeta"][sel])**2)) / np.sqrt(np.nanmean(invB["zeta"][sel]**2))),
                B_spurious_div_rel=float(np.nanmax(abs(invB["div"][sel])) / abs(tq).max()),
            )
        T2[f"a{int(a/1e3)}km"] = row; print(f"a = {a/1e3:.0f} km:", json.dumps(row, indent=1))
    OUT["T2"] = T2

    print("=== T3 noise: velocity noise sigma = 0.03 m/s (= 2.6 km/day), zero signal")
    sig = 0.03; f0, dist = make_field("rot", LON0, LAT0, amp=0.0)
    T3 = {}
    A = route_A(f0, g, ax, noise=sig); selF = (dist(lf, pf) < 1000e3) & (g["fmask"] > 0)
    T3["A_native_zeta_std"] = float(A["zeta"][selF].std())
    for k in (1, 2, 3, 4, 6, 8):
        bg = block_grid(k)
        mean, _ = route_B(A["u"], A["v"], g, ax, bg); invB, clon, clat = grad_on_grid(mean, bg)
        sel = (dist(clon, clat) < 1500e3)
        row = {"B_model_noise": float(np.nanstd(invB["zeta"][sel]))}
        for cc, lab in ((0, "white"), (1.0, "corr75"), (2.0, "corr150")):
            z = [];  d_ = []
            for rep in range(20):
                invO, _, _ = grad_on_grid(route_O(f0, bg, k, noise=sig, corr_cells=cc), bg)
                z.append(invO["zeta"][sel]); d_.append(invO["div"][sel])
            row[f"O_{lab}_zeta"] = float(np.std(z)); row[f"O_{lab}_div"] = float(np.std(d_))
        row["analytic_white"] = float(np.sqrt(2) * sig / k / (75e3 * k))
        T3[f"L{75*k}"] = row; print(f"L = {75*k} km", {q: f"{v:.2e}" for q, v in row.items()})
    print("native A zeta std", f"{T3['A_native_zeta_std']:.2e}")
    OUT["T3"] = T3

    print("=== T4 coast: solid-body rotation centred near the Weddell coast; error vs distance from land")
    f, dist = make_field("rot", -45.0, -74.0)
    A = route_A(f, g, ax)
    tm = g["tmask"]; near = np.zeros_like(tm, bool)
    from scipy.ndimage import distance_transform_cdt
    dl = distance_transform_cdt(tm, metric="chessboard")       # T cells to nearest land cell
    dF = np.minimum.reduce([dl, np.roll(dl, -1, 1), np.vstack([dl[1:], dl[-1:]]), np.roll(np.vstack([dl[1:], dl[-1:]]), -1, 1)])
    reg = dist(lf, pf) < 600e3
    zt = K.vorticity_t(A["u"], A["v"], g)
    T4 = {}
    for dd in (0, 1, 2, 3, 5):
        s = reg & (dF == dd) & (dl >= 0)
        sT = (dist(lt, pt) < 600e3) & (dl == dd) & tm
        T4[f"d{dd}"] = dict(zetaF_rel=float(np.median(A["zeta"][s]) / 2e-6) if s.any() else None, nF=int(s.sum()),
                             zetaT_rel=float(np.median(zt[sT]) / 2e-6) if sT.any() else None, nT=int(sT.sum()))
    print(json.dumps(T4))
    for k in (2, 4):
        bg = block_grid(k); mean, cov = route_B(A["u"], A["v"], g, ax, bg, min_cov=0.0)
        covc = corners_vals(cov[0]).min(-1)
        inv, clon, clat = grad_on_grid(mean, bg); sel = dist(clon, clat) < 600e3
        res = {}
        for lo_, hi_ in ((0.999, 1.01), (0.9, 0.999), (0.75, 0.9), (0.5, 0.75), (0.0, 0.5)):
            s = sel & (covc >= lo_) & (covc < hi_)
            res[f"cov{lo_}-{hi_}"] = (float(np.nanmedian(inv["zeta"][s]) / 2e-6) if s.any() else None, int(s.sum()))
        T4[f"B_L{75*k}"] = res; print(f"B L={75*k}", res)
    OUT["T4"] = T4

    print("=== T5 ORCA05 halo seam")
    g5 = K.load_grid("ORCA05", K.DATA_ROOTS["v2"]); ax5 = model_axes(g5["dom"]); d5 = g5["dom"]
    seam_lon = float(d5.glamt.values[150, 1]); print("ORCA05 seam (column 1) lon at row 150:", seam_lon, "lat", float(d5.gphit.values[150, 1]))
    lat_s = -62.0
    f, dist = make_field("rot", seam_lon, lat_s)
    A5 = route_A(f, g5, ax5)
    lf5, pf5 = d5.glamf.values, d5.gphif.values
    reg = (dist(lf5, pf5) < 500e3) & (g5["fmask"] > 0)
    cols = np.arange(lf5.shape[1])
    T5 = {}
    for name, cs in (("col0", [0]), ("col1", [1]), ("col-2", [lf5.shape[1] - 2]), ("col-1", [lf5.shape[1] - 1]),
                     ("interior", list(range(5, lf5.shape[1] - 5)))):
        s = reg & np.isin(cols, cs)[None, :]
        T5[name] = float(np.median(A5["zeta"][s]) / 2e-6) if s.any() else None
    print(T5); OUT["T5"] = T5
    for k in (2,):
        bg = block_grid(k); mean, cov = route_B(A5["u"], A5["v"], g5, ax5, bg)
        inv, clon, clat = grad_on_grid(mean, bg); sel = dist(clon, clat) < 500e3
        OUT["T5"]["B_L150_rel"] = [float(np.nanmin(inv["zeta"][sel]) / 2e-6), float(np.nanmax(inv["zeta"][sel]) / 2e-6)]
        print("ORCA05 route B L=150 zeta/truth min,max:", OUT["T5"]["B_L150_rel"])
    json.dump(OUT, open("test_ops_results.json", "w"), indent=1)
