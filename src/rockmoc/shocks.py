"""Perfect-gas shock relations: normal, oblique (θ-β-M) and Taylor–Maccoll cone."""

from __future__ import annotations

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, minimize_scalar


def normal_shock(M: float, g: float = 1.4) -> dict:
    M2 = np.sqrt((1 + (g - 1) / 2 * M**2) / (g * M**2 - (g - 1) / 2))
    rr = (g + 1) * M**2 / ((g - 1) * M**2 + 2)
    p0r = rr ** (g / (g - 1)) * ((g + 1) / (2 * g * M**2 - (g - 1))) ** (1 / (g - 1))
    return {"M2": M2, "p2_p1": 1 + 2 * g / (g + 1) * (M**2 - 1), "rho2_rho1": rr, "p02_p01": p0r}


def theta_from_beta(M: float, b: float, g: float = 1.4) -> float:
    return float(
        np.arctan(2 / np.tan(b) * (M**2 * np.sin(b) ** 2 - 1) / (M**2 * (g + np.cos(2 * b)) + 2))
    )


def beta_max(M: float, g: float = 1.4) -> float:
    return float(
        minimize_scalar(
            lambda b: -theta_from_beta(M, b, g),
            bounds=(np.arcsin(1 / M), np.pi / 2),
            method="bounded",
            options={"xatol": 1e-10},
        ).x
    )


def theta_max(M: float, g: float = 1.4) -> float:
    return theta_from_beta(M, beta_max(M, g), g)


def oblique_shock(
    M: float, theta: float, g: float = 1.4, *, strong: bool = False, beta: float | None = None
) -> dict:
    """Wedge shock for deflection ``theta`` [rad] or given ``beta``; ValueError if detached."""
    if beta is None:
        if theta <= 0:
            return {
                "beta": float(np.arcsin(1 / M)),
                "theta": 0.0,
                "M2": M,
                "p2_p1": 1.0,
                "rho2_rho1": 1.0,
                "p02_p01": 1.0,
            }
        bm = beta_max(M, g)
        if theta > theta_from_beta(M, bm, g):
            raise ValueError(
                f"shock detached: theta {np.degrees(theta):.2f}° > theta_max at M {M:.3f}"
            )
        f = lambda b: theta_from_beta(M, b, g) - theta  # noqa: E731
        beta = (
            brentq(f, bm, np.pi / 2 - 1e-12) if strong else brentq(f, np.arcsin(1 / M) + 1e-12, bm)
        )
    theta = theta_from_beta(M, beta, g)
    n = normal_shock(M * np.sin(beta), g)
    return {
        "beta": float(beta),
        "theta": theta,
        "M2": float(n["M2"] / np.sin(beta - theta)),
        "p2_p1": n["p2_p1"],
        "rho2_rho1": n["rho2_rho1"],
        "p02_p01": n["p02_p01"],
    }


def _tm_cone(M: float, beta: float, g: float) -> tuple[float, float]:
    """Taylor–Maccoll inward from shock angle ``beta`` -> (cone angle, surface Mach)."""
    s = oblique_shock(M, 0.0, g, beta=beta)
    d, M2 = s["theta"], s["M2"]
    V = (2 / ((g - 1) * M2**2) + 1) ** -0.5

    def rhs(w, y):
        vr, vt = y
        a = (g - 1) / 2 * (1 - vr**2 - vt**2)
        return [vt, (vt**2 * vr - a * (2 * vr + vt / np.tan(w))) / (a - vt**2)]

    ev = lambda w, y: y[1]  # noqa: E731
    ev.terminal = True
    sol = solve_ivp(
        rhs,
        [beta, 1e-6],
        [V * np.cos(beta - d), -V * np.sin(beta - d)],
        events=ev,
        rtol=1e-10,
        atol=1e-12,
    )
    if not sol.t_events[0].size:
        raise ValueError("Taylor–Maccoll: no cone surface (detached)")
    Vc = sol.y_events[0][0][0]
    return float(sol.t_events[0][0]), float(np.sqrt(2 / (g - 1) * Vc**2 / (1 - Vc**2)))


def cone_shock(
    M: float, theta_c: float | None = None, g: float = 1.4, *, beta: float | None = None
) -> dict:
    """Sharp cone at zero incidence: give half-angle ``theta_c`` or shock angle ``beta`` [rad].

    Returns beta, theta_c, surface Mach Mc, shock p0 ratio, surface pc/p1.
    """
    if beta is None:
        lo, hi = np.arcsin(1 / M) + 1e-6, np.pi / 2 - 1e-6
        bs = np.linspace(
            lo, hi, 60
        )  # cone angle rises then the solution detaches; bracket on the rising part
        cs = []
        for b in bs:
            try:
                cs.append(_tm_cone(M, b, g)[0])
            except ValueError:
                break
        cs = np.array(cs)
        k = int(np.argmax(cs))
        if theta_c > cs[k]:
            raise ValueError(
                f"cone shock detached: {np.degrees(theta_c):.2f}° > {np.degrees(cs[k]):.2f}°"
            )
        i = int(np.searchsorted(cs[: k + 1], theta_c))
        beta = brentq(lambda b: _tm_cone(M, b, g)[0] - theta_c, bs[max(i - 1, 0)], bs[i])
    tc, Mc = _tm_cone(M, beta, g)
    p0r = normal_shock(M * np.sin(beta), g)["p02_p01"]
    iso = lambda m: (1 + (g - 1) / 2 * m**2) ** (g / (g - 1))  # noqa: E731
    return {
        "beta": float(beta),
        "theta_c": tc,
        "Mc": Mc,
        "p02_p01": p0r,
        "pc_p1": p0r * iso(M) / iso(Mc),
    }
