"""MOC for lip-fan nozzles with a free jet boundary: plug / aerospike / E-D off-design.

Geometry: a sharp lip at (x_l, y_l) where a centred Prandtl–Meyer fan expands the
throat flow; a solid wall (spike, linear-plug ramp or E-D outer wall) on one side and
the free jet boundary (p = p_a) leaving the lip on the other.

``side=+1``: lip above the wall (plug, aerospike) — fan waves are C−, reflections C+.
``side=-1``: lip below the wall (expansion-deflection, deflector edge) — roles swapped.

Compatibility along C± (δ = 1 axisymmetric, 0 planar):
  d(θ ∓ ν) = ∓ δ·sinμ·sinθ / (y·cos(θ ± μ)) dx
Euler predictor + averaged corrector. Rays of the fan family are marched from the lip
(or the free boundary once the fan ends at ν_a) down to the wall; compression waves
reflected by the wall and re-reflected by the free boundary are captured. Shocks are
not: coalescing compression waves are smeared (isentropic recompression).
"""

from __future__ import annotations

import numpy as np


def lip_fan_wall_pressure(gas, *, lip, wall_x, wall_y, nu_e: float, nu_a: float,
                          axisym: bool = True, side: int = 1, nu0: float | None = None,
                          n0: int = 40, n_fan: int = 30) -> dict[str, np.ndarray]:
    """March the lip fan (to ν_a) and the free boundary; return wall x, y, M.

    ``nu_e``: design exit Prandtl–Meyer angle (flow axial at ν_e); ``nu_a``: ν at
    p = p_a (fan end). Lip flow angle θ = U·(ν − ν_e), U = ``side``.
    """
    U = side  # family of waves travelling wall → free boundary
    D = -U    # fan family travelling lip → wall
    dl = 1.0 if axisym else 0.0
    wall_x, wall_y = np.asarray(wall_x, float), np.asarray(wall_y, float)
    slope = np.gradient(wall_y, wall_x)

    def src(p):  # arc-length source: d(θ − fam·ν) = −fam·δ·sinμ·sinθ/y·ds
        x, y, th, nu, mu = p
        return 0.0 if (dl == 0 or y < 1e-12) else np.sin(mu) * np.sin(th) / y

    def ds(p0, x, y, ang):
        return (x - p0[0]) * np.cos(ang) + (y - p0[1]) * np.sin(ang)

    def pt(x, y, th, nu):
        return (x, y, th, nu, float(np.arcsin(1 / gas.mach_from_prandtl_meyer(max(nu, 1e-9)))))

    def avg(a, b):
        return tuple(0.5 * (u + v) for u, v in zip(a, b, strict=True))

    def riemann(A, fam, P, x, y, ang):
        sa = src(A) if P is None else 0.5 * (src(A) + src(P))
        return A[2] - fam * A[3] - fam * sa * ds(A, x, y, ang)

    def interior(A, B):  # A on family U, B on family D
        P = None
        for _ in range(2):
            a, b = (A, B) if P is None else (avg(A, P), avg(B, P))
            aa, ab = a[2] + U * a[4], b[2] + D * b[4]
            ta, tb = np.tan(aa), np.tan(ab)
            x = (B[1] - A[1] + ta * A[0] - tb * B[0]) / (ta - tb)
            y = A[1] + ta * (x - A[0])
            Ra, Rb = riemann(A, U, P, x, y, aa), riemann(B, D, P, x, y, ab)
            P = pt(x, y, 0.5 * (Ra + Rb), (Rb - Ra) / (2 * U))
        return P

    def free(A, C, nu_b):  # A on family U, C previous boundary point
        P = None
        for _ in range(2):
            a = A if P is None else avg(A, P)
            ts = np.tan(C[2] if P is None else 0.5 * (C[2] + P[2]))
            aa = a[2] + U * a[4]
            ta = np.tan(aa)
            x = (C[1] - A[1] + ta * A[0] - ts * C[0]) / (ta - ts)
            y = A[1] + ta * (x - A[0])
            P = pt(x, y, riemann(A, U, P, x, y, aa) + U * nu_b, nu_b)
        return P

    def wall(B):  # B on family D; intersect with the wall curve
        P = None
        for _ in range(2):
            b = B if P is None else avg(B, P)
            ang = b[2] + D * b[4]
            c, s_ = np.cos(ang), np.sin(ang)
            # signed distance of wall nodes from the ray line; nearest forward crossing
            dist = (wall_y - B[1]) * c - (wall_x - B[0]) * s_
            idx = np.nonzero(np.sign(dist[:-1]) * np.sign(dist[1:]) <= 0)[0]
            best = None
            for i in idx:
                t = dist[i] / (dist[i] - dist[i + 1]) if dist[i] != dist[i + 1] else 0.0
                xi = wall_x[i] + t * (wall_x[i + 1] - wall_x[i])
                yi = wall_y[i] + t * (wall_y[i + 1] - wall_y[i])
                along = (xi - B[0]) * c + (yi - B[1]) * s_
                if along > -1e-12 and (best is None or along < best[0]):
                    best = (along, xi, yi)
            if best is None:
                return None
            _, x, y = best
            if dl and y < 0.02 * lip[1]:
                return None  # spike tip: axis singularity; ring area there ~0
            th = float(np.arctan(np.interp(x, wall_x, slope)))
            P = pt(x, y, th, (th - riemann(B, D, P, x, y, ang)) / D)
        return P

    def inside(p):  # node on the solid side of the wall
        return (wall_x[0] <= p[0] <= wall_x[-1]
                and U * (p[1] - np.interp(p[0], wall_x, wall_y)) < 0)
    xl, yl = lip
    nu0 = nu0 if nu0 is not None else float(gas.prandtl_meyer(1.02))
    th0 = U * (nu0 - nu_e)
    lip0 = pt(xl, yl, th0, nu0)
    w0 = wall(lip0)
    if w0 is None:
        raise ValueError("first fan wave misses the wall")
    s = np.linspace(0, 1, n0 + 1)
    ray = [pt(xl + t * (w0[0] - xl), yl + t * (w0[1] - yl), th0, nu0) for t in s[:-1]] + [w0]
    walls = [w0]
    nus = np.linspace(nu0, nu_a, n_fan + 1)[1:]
    for j in range(len(nus) + 100000):
        prev = ray
        if j < len(nus):
            ray = [pt(xl, yl, U * (nus[j] - nu_e), nus[j])]
            for k in range(1, len(prev)):
                p = interior(prev[k], ray[k - 1])
                if inside(p):
                    break
                ray.append(p)
        else:
            if len(prev) < 3:
                break
            ray = [free(prev[1], prev[0], nu_a)]
            for k in range(1, len(prev) - 1):
                p = interior(prev[k + 1], ray[k - 1])
                if inside(p):
                    break
                ray.append(p)
        w = wall(ray[-1])
        if w is None:
            break
        ray.append(w)
        walls.append(w)
    W = np.array(walls)
    M = np.array([float(gas.mach_from_prandtl_meyer(max(v, 1e-9))) for v in W[:, 3]])
    return {"x": W[:, 0], "y": W[:, 1], "theta": W[:, 2], "M": M}


def merge_wall(wall_x, wall_y, wall_M, w: dict) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Design wall upstream of the first marched point (unchanged by p_a), marched wall
    after it, and the last marched Mach held to the wall end if the march stopped early."""
    wall_x, wall_y, wall_M = (np.asarray(a, float) for a in (wall_x, wall_y, wall_M))
    up = wall_x < w["x"][0]
    dn = wall_x > w["x"][-1]
    return (np.r_[wall_x[up], w["x"], wall_x[dn]], np.r_[wall_y[up], w["y"], wall_y[dn]],
            np.r_[wall_M[up], w["M"], np.full(dn.sum(), w["M"][-1])])


def lip_nozzle_cf(gas, *, wall_x, wall_y, wall_M, throat_area: float, theta_throat: float,
                  pa_pc: float, axisym: bool = True, side: int = 1, base_area: float = 0.0,
                  pb_pc: float | None = None) -> float:
    """Cf = [((γ+1)p*/p_c − p_a/p_c)·A_t·cosθ_t + ∫(p_w − p_a)/p_c dA_x
    + (p_b − p_a)/p_c·A_base] / A_t, with dA_x = −side·dy·(2πy if axisymmetric)."""
    g = gas.gamma
    ps = (2 / (g + 1)) ** (g / (g - 1))
    p = 1 / np.asarray(gas.pressure_ratio(np.asarray(wall_M)), float) - pa_pc
    y = np.asarray(wall_y, float)
    w = 2 * np.pi * 0.5 * (y[1:] + y[:-1]) if axisym else 1.0
    wall_int = float(np.sum(0.5 * (p[1:] + p[:-1]) * (-side * np.diff(y)) * w))
    base = ((pb_pc if pb_pc is not None else pa_pc) - pa_pc) * base_area
    return (((g + 1) * ps - pa_pc) * np.cos(theta_throat) * throat_area + wall_int
            + base) / throat_area


def base_pressure(pa: float, *, pa_close: float, k_open: float = 1.0,
                  k_closed: float = 1.0) -> float:
    """Open/closed-wake base pressure: p_b = k_open·p_a above the wake-closure ambient
    ``pa_close``; frozen at k_closed·pa_close below it (closed wake is independent of
    p_a — Hagemann et al. 1998). Calibrate k's from tests/CFD (T5 truncated spike:
    p_b/p_a = 1.21 at the design point)."""
    return k_open * pa if pa > pa_close else k_closed * pa_close
