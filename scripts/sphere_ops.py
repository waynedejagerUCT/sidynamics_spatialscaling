"""Sphere geometry and the Green's-theorem velocity-gradient operator.

Purpose : geometry shared by every product and model member: unit vectors on the sphere, the
          polar grid frame, gnomonic tangent planes, polygon areas, the tensor from a polygon's
          vertex velocities (Green's theorem, trapezoidal edges) and the derived quantities.
Design  : PipelineDesign_ModelSatellite.md D3 (polar frame), D4 (operator, derived quantities),
          §9 (this module).
Status  : build step 2 (2026-12-11).
Usage   : import sphere_ops as so
          bx, by = so.polar_basis(lon, lat); X, Y = so.gnomonic(P, Pc, bx, by)
          ux, uy, vx, vy = so.green_tensor(X, Y, U, V); q = so.invariants(ux, uy, vx, vy)

Conventions: lon/lat in degrees; positions on the sphere as unit vectors (..., 3); planar
coordinates in metres, velocities in m s-1, gradients in s-1. The polar frame at a point is the
orthonormal basis aligned with the x/y axes of a south-polar azimuthal projection with lon_0 = 0
(EASE2, NSIDC polar stereographic): x = e cos(lon) + n sin(lon), y = -e sin(lon) + n cos(lon).
It is right-handed seen from above, so vorticity is positive anticlockwise seen from above.
"""
import numpy as np

R_EARTH = 6371.0e3          # m; sphere radius for the tangent planes (scale factors cancel in gradients)
D2R = np.pi / 180.0


def xyz(lon, lat):
    """Unit vectors (..., 3) from lon/lat (degrees)."""
    lo, la = np.asarray(lon) * D2R, np.asarray(lat) * D2R
    return np.stack([np.cos(la) * np.cos(lo), np.cos(la) * np.sin(lo), np.sin(la)], -1)


def lonlat(P):
    """lon/lat (degrees) of vectors (..., 3), normalised first."""
    P = P / np.linalg.norm(P, axis=-1, keepdims=True)
    return np.arctan2(P[..., 1], P[..., 0]) / D2R, np.arcsin(np.clip(P[..., 2], -1, 1)) / D2R


def unit(P):
    return P / np.linalg.norm(P, axis=-1, keepdims=True)


def polar_basis(lon, lat):
    """Polar-frame unit vectors (bx, by), each (..., 3), at lon/lat."""
    lo, la = np.asarray(lon) * D2R, np.asarray(lat) * D2R
    e = np.stack([-np.sin(lo), np.cos(lo), np.zeros_like(lo)], -1)
    n = np.stack([-np.sin(la) * np.cos(lo), -np.sin(la) * np.sin(lo), np.cos(la)], -1)
    c, s = np.cos(lo)[..., None], np.sin(lo)[..., None]
    return e * c + n * s, -e * s + n * c


def frame_at(Pc):
    """Polar-frame basis at unit vectors Pc (..., 3)."""
    return polar_basis(*lonlat(Pc))


def gnomonic(P, Pc, bx, by):
    """Gnomonic projection of P (..., nv, 3) onto the tangent plane at Pc (..., 3), in the frame (bx, by).
    Returns planar X, Y (m), each (..., nv). Scale error at distance r from Pc is about (r/R)^2."""
    G = P / np.einsum("...vk,...k->...v", P, Pc)[..., None]
    return R_EARTH * np.einsum("...vk,...k->...v", G, bx), R_EARTH * np.einsum("...vk,...k->...v", G, by)


def polygon_area(X, Y):
    """Signed area (shoelace) of polygons with vertices (..., nv); positive if anticlockwise."""
    Xn, Yn = np.roll(X, -1, -1), np.roll(Y, -1, -1)
    return 0.5 * np.sum(X * Yn - Xn * Y, -1)


def green_tensor(X, Y, U, V):
    """Mean velocity gradient over polygons by Green's theorem with trapezoidal edges.
    X, Y: vertex positions (m); U, V: vertex velocities (m s-1) in the same planar frame; all (..., nv).
    int du/dx dA = oint u dy, int du/dy dA = -oint u dx. Dividing by the signed area makes the result
    independent of vertex order (either orientation). Returns du/dx, du/dy, dv/dx, dv/dy (s-1)."""
    Xn, Yn = np.roll(X, -1, -1), np.roll(Y, -1, -1)
    dX, dY = Xn - X, Yn - Y
    A = polygon_area(X, Y)
    ub, vb = 0.5 * (U + np.roll(U, -1, -1)), 0.5 * (V + np.roll(V, -1, -1))
    return (np.sum(ub * dY, -1) / A, -np.sum(ub * dX, -1) / A,
            np.sum(vb * dY, -1) / A, -np.sum(vb * dX, -1) / A)


def invariants(ux, uy, vx, vy):
    """Derived quantities (D4): vorticity, divergence, normal and shear strain (frame-dependent),
    total deformation D = sqrt(sigma_n^2 + sigma_s^2) and Okubo-Weiss W = sigma_n^2 + sigma_s^2 - zeta^2."""
    zeta = vx - uy; div = ux + vy; ten = ux - vy; shr = uy + vx
    D2 = ten ** 2 + shr ** 2
    return dict(zeta=zeta, div=div, ten=ten, shr=shr, D=np.sqrt(D2), W=D2 - zeta ** 2)
