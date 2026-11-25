"""Imperfectly expanded jet: shock-cell (Mach diamond) estimates and a captured-shock map.

Closed form:
  M_j = sqrt(2/(γ−1)·(NPR^((γ−1)/γ) − 1))                        fully expanded Mach
  D_j/D_e = (M_e/M_j)^½·[(1+(γ−1)/2·M_j²)/(1+(γ−1)/2·M_e²)]^((γ+1)/(4(γ−1)))
  L_s ≈ π·D_j·sqrt(M_j² − 1)/2.405  (Prandtl–Pack)              first shock-cell length
  L_MD/D_e = sqrt(NPR/2.4)          (Crist et al. 1966)          Mach disk, underexpanded
  Overexpanded lip shock: p_a/p_e across an oblique shock at M_e; its axis reflection is
  RR below the von Neumann angle, MR above detachment, dual between (shock polars).

Map: :mod:`rockmoc.euler` (MUSCL-HLLC, two-gas, mixing-length shear layer), marched to
steady state. Captures barrel shocks, Mach disks and the cell train. Mixing-length shear
layer gives cell decay; LES/RANS CFD for screech and unsteadiness.
Units: p_a = 1, ρ_a = 1, T_a = T0 (cold-jet convention), D_e = 1.
"""

from __future__ import annotations

import numpy as np
from scipy.optimize import brentq

from rockmoc.shocks import normal_shock, oblique_shock, theta_max


def fully_expanded(NPR: float, Me: float, g: float = 1.4) -> tuple[float, float]:
    """(M_j, D_j/D_e)."""
    Mj = np.sqrt(2 / (g - 1) * (NPR ** ((g - 1) / g) - 1))
    t = lambda m: 1 + (g - 1) / 2 * m**2  # noqa: E731
    return float(Mj), float(np.sqrt(Me / Mj) * (t(Mj) / t(Me)) ** ((g + 1) / (4 * (g - 1))))


def reflection_regime(M: float, theta: float, g: float = 1.4) -> dict:
    """Incident shock (deflection ``theta``) reflecting off a symmetry line at Mach M."""
    pn = normal_shock(M, g)["p2_p1"]
    tmax = theta_max(M, g) * (1 - 1e-6)

    def M2(t):
        return oblique_shock(M, t, g)["M2"]

    gdet = lambda t: (theta_max(M2(t), g) if M2(t) > 1 else 0.0) - t  # noqa: E731
    t_det = brentq(gdet, 1e-6, tmax) if gdet(tmax) < 0 else tmax

    def p3(t):
        s = oblique_shock(M, t, g)
        return s["p2_p1"] * oblique_shock(s["M2"], t, g)["p2_p1"]

    ts = np.linspace(1e-4, t_det * (1 - 1e-6), 200)
    h = np.array([p3(t) - pn for t in ts])
    i = np.nonzero(np.sign(h[:-1]) != np.sign(h[1:]))[0]
    t_vn = brentq(lambda t: p3(t) - pn, ts[i[0]], ts[i[0] + 1]) if i.size else t_det
    reg = "RR" if theta < t_vn else ("dual" if theta <= t_det else "MR")
    return {"theta_vN": float(t_vn), "theta_det": float(t_det), "regime": reg}


def jet_estimates(NPR: float, Me: float, g: float = 1.4) -> dict:
    Mj, dj = fully_expanded(NPR, Me, g)
    pe_pa = NPR / (1 + (g - 1) / 2 * Me**2) ** (g / (g - 1))
    out = {
        "NPR": NPR,
        "Me": Me,
        "pe_pa": pe_pa,
        "Mj": Mj,
        "Dj_De": dj,
        "Ls_De": float(np.pi * dj * np.sqrt(max(Mj**2 - 1, 0)) / 2.405),
        "state": "ideal" if abs(pe_pa - 1) < 1e-3 else ("under" if pe_pa > 1 else "over"),
    }
    if out["state"] == "under":
        out["L_MD_De_crist"] = float(np.sqrt(NPR / 2.4))
    elif out["state"] == "over":
        Mn = np.sqrt((1 / pe_pa - 1) * (g + 1) / (2 * g) + 1)
        if Mn < Me:
            s = oblique_shock(Me, 0.0, g, beta=float(np.arcsin(Mn / Me)))
            out.update(
                lip_beta=s["beta"], lip_theta=s["theta"], **reflection_regime(Me, s["theta"], g)
            )
        else:
            out["regime"] = "normal shock in/at nozzle (separation likely)"
        from rockmoc.analysis.separation import psep_over_pa

        ps = psep_over_pa("schmucker", M=Me, p0_pa=NPR)
        out.update(psep_pa=ps, separated=bool(pe_pa < ps))  # flow separates inside the nozzle
    return out


# ----------------------------------------------------------------------------- field map
def jet_map(
    NPR: float,
    Me: float,
    g: float = 1.4,
    *,
    axisym: bool = True,
    L: float = 10.0,
    R: float = 3.0,
    nx: int = 400,
    nr: int = 120,
    n_flow: float = 6.0,
    exit_profile: dict | None = None,
    gamma_j: float | None = None,
    R_ratio: float = 1.0,
    T0_ratio: float | None = None,
    M_inf: float = 0.0,
    turbulent: bool = True,
    tol: float = 1e-4,
) -> dict:
    """Steady jet field on [0, L]×[0, R] exit diameters; exit (radius ½) at x = 0.

    ``exit_profile``: {"r": r/D_e in [0, ½], "M": Mach, "theta": flow angle [rad]} from the
    real nozzle (e.g. rockmoc design exit line); default uniform M_e. Hot/foreign jet:
    ``gamma_j``, ``R_ratio`` = R_j/R_a, ``T0_ratio`` = T0_j/T_a (default 1/T_e-free cold
    convention T_a = T0). ``M_inf``: coflow Mach. ``turbulent``: mixing-length shear layer.
    """
    from rockmoc.euler import Mix, solve

    gj = g if gamma_j is None else gamma_j
    mix = Mix(g, gj, R_ratio)
    T0 = 1.0 if T0_ratio is None else T0_ratio
    dx, dr = L / nx, R / nr
    x, r = (np.arange(nx) + 0.5) * dx, (np.arange(nr) + 0.5) * dr
    rp = (np.arange(-2, nr + 2) + 0.5) * dr
    if exit_profile is None:
        Mr, th = np.full(rp.size, Me), np.zeros(rp.size)
    else:
        Mr = np.interp(abs(rp), exit_profile["r"], exit_profile["M"])
        th = np.sign(rp) * np.interp(abs(rp), exit_profile["r"], exit_profile["theta"])
    Te = T0 / (1 + (gj - 1) / 2 * Mr**2)
    pe = NPR * (Te / T0) ** (gj / (gj - 1))
    ce = np.sqrt(gj * R_ratio * Te)
    We = np.array(
        [pe / (R_ratio * Te), Mr * ce * np.cos(th), Mr * ce * np.sin(th), pe, np.ones_like(pe)]
    )
    Wa = np.array([1.0, M_inf * np.sqrt(g), 0.0, 1.0, 0.0])
    jet = abs(rp) < 0.5

    def bc(P):
        for k in (0, 1):  # x = 0: nozzle exit | coflow inflow or slip wall (nozzle base)
            m = P[:, 3 - k, :].copy()
            m[1] *= -1
            out = Wa[:, None] * np.ones_like(m) if M_inf > 0 else m
            P[:, k, :] = np.where(jet, We, out)
        for k in (0, 1):  # axis / symmetry
            P[:, :, k] = P[:, :, 3 - k]
            P[2, :, k] *= -1
        P[0, :, -2:], P[3, :, -2:], P[4, :, -2:] = 1.0, 1.0, 0.0  # far field: ambient
        if M_inf > 0:
            P[1, :, -2:] = Wa[1]

    W0 = np.broadcast_to(Wa[:, None, None], (5, nx, nr)).copy()
    W, info = solve(
        W0,
        dx,
        dr,
        bc,
        mix=mix,
        axisym=axisym,
        turb=turbulent,
        kl=0.08 if axisym else 0.098,
        t_end=n_flow * L / We[1, 2],
        tol=tol,
    )
    gm = mix.gR(W[4])[0]
    M = np.hypot(W[1], W[2]) / np.sqrt(gm * W[3] / W[0])
    return {
        "x": x,
        "r": r,
        "M": M,
        "p": W[3],
        "rho": W[0],
        "u": W[1],
        "v": W[2],
        "Y": W[4],
        **info,
        **shock_cells(x, M[:, 0], W[3][:, 0]),
        "estimates": jet_estimates(NPR, Me, g),
    }


def gci(f1: float, f2: float, f3: float, ratio: float) -> dict:
    """Roache grid-convergence index; f1 finest. Returns observed order p, extrapolated f, GCI."""
    e21, e32 = f2 - f1, f3 - f2
    p = abs(np.log(abs(e32 / e21))) / np.log(ratio) if e21 and e32 else np.nan
    fx = f1 - e21 / (ratio**p - 1) if np.isfinite(p) else f1
    return {
        "p": p,
        "f_extrap": fx,
        "gci": 1.25 * abs(e21 / f1) / (ratio**p - 1) if np.isfinite(p) else np.nan,
    }


def jet_grid_study(
    NPR: float, Me: float, *, nx: int = 160, nr: int = 48, ratio: float = 1.5, **kw
) -> dict:
    """Three grids (nx, nr)·ratio^k; GCI on first cell length and first Mach disk position."""
    ms = [
        jet_map(NPR, Me, nx=round(nx * ratio**k), nr=round(nr * ratio**k), **kw) for k in (2, 1, 0)
    ]
    out = {"maps": ms}
    for key, get in (("Ls", lambda m: m["cell_L"][0]), ("x_MD", lambda m: m["mach_disk_x"][0])):
        try:
            out[key] = gci(*[float(get(m)) for m in ms], ratio)
        except IndexError:
            out[key] = None
    return out


def shock_cells(x, M_cl, p_cl) -> dict:
    """Cell boundaries (centreline pressure peaks) and Mach disks (supersonic → subsonic jumps)."""
    from scipy.signal import find_peaks

    pk, _ = find_peaks(p_cl, prominence=0.1 * np.ptp(p_cl))
    sup = M_cl > 1
    md = np.nonzero(sup[:-1] & ~sup[1:])[0]
    return {
        "cell_x": x[pk],
        "cell_L": np.diff(np.concatenate([[0.0], x[pk]])),
        "mach_disk_x": x[md],
    }
