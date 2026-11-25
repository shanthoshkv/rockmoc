"""Axisymmetric MOC: uniform exit flow + centred lip fan + constant-pressure boundary.

Uniform flow (M₁, θ = 0) leaves a lip at (0, R); the boundary turns by Δθ through a
centred Prandtl–Meyer fan and then holds constant pressure (constant wall Mach M₂).
The boundary streamline is the constant-pressure dual-bell extension wall (or the
free-jet boundary of an underexpanded jet at p_a = p(M₂)).

Compatibility (Zucrow & Hoffman, irrotational, axisymmetric):
  C+ (dy/dx = tan(θ+μ)):  d(θ − ν) = −sinμ sinθ / (y cos(θ+μ)) dx
  C− (dy/dx = tan(θ−μ)):  d(θ + ν) = +sinμ sinθ / (y cos(θ−μ)) dx
Euler predictor + one averaged corrector; net built along successive C− rays.
"""

from __future__ import annotations

import numpy as np


def _S(p, sgn):
    x, y, th, nu, mu = p
    return 0.0 if y < 1e-12 else np.sin(mu) * np.sin(th) / (y * np.cos(th + sgn * mu))


def cp_boundary(gas, M1: float, R: float, dtheta: float, *, x_max: float = np.inf,
                r_max: float = np.inf, n0: int = 24, n_fan: int = 16,
                max_rays: int = 2000) -> dict[str, np.ndarray]:
    """March the constant-pressure boundary until x ≥ ``x_max`` or r ≥ ``r_max``.

    Returns boundary arrays x, r, theta, M (lip first) and the constant wall Mach.
    """
    nu1 = float(gas.prandtl_meyer(M1))
    nu2 = nu1 + dtheta

    def pt(x, y, th, nu):
        return (x, y, th, nu, float(np.arcsin(1 / gas.mach_from_prandtl_meyer(nu))))

    def interior(A, B):
        P = None
        for _ in range(2):
            a = A if P is None else tuple(0.5 * (u + v) for u, v in zip(A, P, strict=True))
            b = B if P is None else tuple(0.5 * (u + v) for u, v in zip(B, P, strict=True))
            tp, tm = np.tan(a[2] + a[4]), np.tan(b[2] - b[4])
            x = (B[1] - A[1] + tp * A[0] - tm * B[0]) / (tp - tm)
            y = A[1] + tp * (x - A[0])
            Sp = _S(A, 1) if P is None else 0.5 * (_S(A, 1) + _S(P, 1))
            Sm = _S(B, -1) if P is None else 0.5 * (_S(B, -1) + _S(P, -1))
            k1 = A[2] - A[3] - Sp * (x - A[0])
            k2 = B[2] + B[3] + Sm * (x - B[0])
            P = pt(x, max(y, 0.0), 0.5 * (k1 + k2), 0.5 * (k2 - k1))
        return P

    def boundary(A, C):
        P = None
        for _ in range(2):
            a = A if P is None else tuple(0.5 * (u + v) for u, v in zip(A, P, strict=True))
            ts = np.tan(C[2] if P is None else 0.5 * (C[2] + P[2]))
            tp = np.tan(a[2] + a[4])
            x = (C[1] - A[1] + tp * A[0] - ts * C[0]) / (tp - ts)
            y = A[1] + tp * (x - A[0])
            Sp = _S(A, 1) if P is None else 0.5 * (_S(A, 1) + _S(P, 1))
            P = pt(x, y, nu2 + A[2] - A[3] - Sp * (x - A[0]), nu2)
        return P

    mu1 = float(np.arcsin(1 / M1))
    ys = R * (1 - np.arange(n0 + 1) / n0)
    ray = [pt((R - y) / np.tan(mu1), y, 0.0, nu1) for y in ys]
    wall = [pt(0.0, R, dtheta, nu2)]
    # ponytail: no axis reflections — march stays in the domain of dependence of the exit
    # line (C+ from its axis point); enough for dual-bell extensions, raise n0 for finer wall
    done = False
    for j in range(1, n_fan + max_rays):
        prev = ray
        if j <= n_fan:  # fan ray from the lip
            th = dtheta * j / n_fan
            ray = [pt(0.0, R, th, nu1 + th)]
            for k in range(1, len(prev)):
                ray.append(interior(prev[k], ray[k - 1]))
        else:  # boundary point, then down the new C− ray (one C+ line consumed)
            if len(prev) < 2:
                break
            ray = [boundary(prev[1], prev[0])]
            for k in range(1, len(prev) - 1):
                ray.append(interior(prev[k + 1], ray[k - 1]))
            wall.append(ray[0])
            if ray[0][0] >= x_max or ray[0][1] >= r_max:
                done = True
                break
            if ray[0][2] <= 0:  # constant-pressure wall has reached its peak radius
                break
    if not done and (np.isfinite(x_max) or np.isfinite(r_max)):
        raise ValueError(f"constant-pressure wall reaches only r = "
                         f"{max(p[1] for p in wall) / R:.3f} R before turning in or leaving "
                         "the exit-line domain of dependence; raise the inflection angle "
                         "or lower the target")
    w = np.array(wall)
    return {"x": w[:, 0], "r": w[:, 1], "theta": w[:, 2],
            "M": np.full(len(w), float(gas.mach_from_prandtl_meyer(nu2))),
            "M_wall": float(gas.mach_from_prandtl_meyer(nu2))}
