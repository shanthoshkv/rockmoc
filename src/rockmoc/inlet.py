"""Mixed-compression supersonic inlet (2-D ramp or axisymmetric spike).

External: ``n_ext`` equal-strength shocks (Oswatitsch: equal normal Mach Mn), first one a
Taylor–Maccoll cone when ``axisym``; all focused on the cowl lip (shock-on-lip).
Internal: isentropic compression M_entry → M_throat on the cowl, from a planar MLN
(:func:`rockmoc.moc.planar_nasa.design_planar_mln_nasa`) run backwards; terminal normal
shock at M_throat; straight subsonic diffuser to M_face.

Starting: Kantrowitz A_t/A_i ≥ (A*/A)(M_i)·p01/p02(M_i); isentropic limit (A*/A)(M_i).
Default M_entry is the highest that still self-starts with fixed geometry (``start_margin``).
Spillage/additive drag at off-design: dividing streamline traced back from the lip through
the ramp shocks, D_add = ∫(p − p∞) dA_x along it.

ponytail: axisym after the cone uses planar oblique shocks/MOC (annulus treated as a 2-D
channel); cone region pressure = cone-surface value; shock–shock intersections ahead of the
lip ignored; bleed and BL losses only via ``bl_recovery``. Use CFD (back-pressure ramp) for those.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from scipy.optimize import brentq

from rockmoc.shocks import cone_shock, normal_shock, oblique_shock
from rockmoc.thermo.perfect_gas import area_ratio, mach_from_area_ratio


def _A(M, g):
    return float(area_ratio(M, g))


def kantrowitz_limit(M: float, g: float = 1.4) -> float:
    """Minimum A_t/A_i for self-starting at entry Mach M."""
    return 1.0 / (_A(M, g) * normal_shock(M, g)["p02_p01"]) if M > 1 else 1.0


def isentropic_limit(M: float, g: float = 1.4) -> float:
    """Minimum A_t/A_i for started isentropic flow (throat at M = 1)."""
    return 1.0 / _A(M, g)


def mil_e_5007(M: float) -> float:
    """MIL-E-5007 reference total-pressure recovery (1 < M < 5)."""
    return 1.0 if M <= 1 else 1 - 0.075 * (M - 1) ** 1.35


def _shocks(M0, Mn, n, g, axisym):
    out, M = [], M0
    for k in range(n):
        b = np.arcsin(min(Mn / M, 1.0))
        if k == 0 and axisym:
            c = cone_shock(M, g=g, beta=b)
            s = {
                "beta": c["beta"],
                "theta": c["theta_c"],
                "M2": c["Mc"],
                "p02_p01": c["p02_p01"],
                "p2_p1": c["pc_p1"],
            }
        else:
            s = oblique_shock(M, 0.0, g, beta=b)
        if s["M2"] <= 1:
            raise ValueError("subsonic")
        out.append(s)
        M = s["M2"]
    return out


def _isect(P, a, Q, b):
    """Intersection of line P + s(cos a, sin a) and Q + t(cos b, sin b)."""
    d1, d2 = np.array([np.cos(a), np.sin(a)]), np.array([np.cos(b), np.sin(b)])
    s = np.cross(Q - P, d2) / np.cross(d1, d2)
    return P + s * d1


@dataclass
class InletResult:
    M0: float
    gamma: float
    axisym: bool
    M_entry: float
    M_throat: float
    shocks: list
    recovery: float
    recovery_mil: float
    contraction: float  # A_i / A_t
    kantrowitz: float  # A_t/A_i limit at M_entry
    self_starts: bool
    M0_start: float | None  # fixed-geometry overspeed Mach that starts it
    h_capture: float
    lip: np.ndarray
    corners: np.ndarray
    ramp_turn: np.ndarray  # θ_k [rad] (first = cone half-angle if axisym)
    lower: np.ndarray  # (N, 2) ramp + centrebody wall
    cowl: np.ndarray  # (N, 2) cowl inner wall
    h_entry: float
    h_throat: float
    h_face: float
    extra: dict = field(default_factory=dict)


def design_inlet(
    M0: float,
    *,
    n_ext: int = 2,
    gamma: float = 1.4,
    M_throat: float = 1.3,
    M_entry: float | None = None,
    start_margin: float = 1.0,
    axisym: bool = False,
    h_capture: float = 1.0,
    M_face: float = 0.4,
    diffuser_half_angle_deg: float = 3.0,
    throat_length: float = 2.0,
    bl_recovery: float = 1.0,
    dnu_deg: float = 0.5,
    length_m: float = 0.1,
    p_inf: float = 20e3,
    T_inf: float = 217.0,
    viscous: bool = True,
    bleed: dict | None = None,
) -> InletResult:
    """Design at freestream Mach ``M0``; lengths in units of ``h_capture`` (= ``length_m`` metres).

    ``viscous``: turbulent BL on ramp and cowl (δ* added to the internal duct so the effective
    areas match the inviscid design), Korkegi/normal-shock separation flags, Waltrup–Billig
    shock-train length, diffuser friction loss. ``bleed``: {"porosity", "Q", "pr"} porous
    throat bleed (pr = p_plenum/p_wall; Q = flow-coefficient calibration knob).
    """
    g = gamma
    if M_entry is None:  # highest entry Mach that self-starts: A(M_t)·p0n(M_i) = margin
        f = lambda m: _A(M_throat, g) * normal_shock(m, g)["p02_p01"] - start_margin  # noqa: E731
        if f(1.0001) < 0:
            raise ValueError("start_margin unreachable: raise M_throat (A/A* at M_throat < margin)")
        M_entry = M0 if f(M0) >= 0 else brentq(f, 1.0001, M0)
    M_entry = max(min(M_entry, M0), M_throat)

    lo, hi = 1.0, M0  # equal normal Mach reaching M_entry after n_ext shocks
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        try:
            ok = _shocks(M0, mid, n_ext, g, axisym)[-1]["M2"] > M_entry if n_ext else False
        except ValueError:
            ok = False
        lo, hi = (mid, hi) if ok else (lo, mid)
    sh = _shocks(M0, lo, n_ext, g, axisym) if n_ext else []
    M_i = sh[-1]["M2"] if sh else M0

    th = np.array([s["theta"] for s in sh])
    Th = np.concatenate([[0.0], np.cumsum(th)])
    phi = [s["beta"] + Th[k] for k, s in enumerate(sh)]
    lip = np.array([h_capture / np.tan(phi[0]), h_capture]) if sh else np.array([0.0, h_capture])
    C = [np.zeros(2)]
    for k in range(1, len(sh)):
        C.append(_isect(C[-1], Th[k], lip, phi[k]))
    e = np.array([np.cos(Th[-1]), np.sin(Th[-1])])
    nrm = np.array([-e[1], e[0]])
    h_i = float(np.dot(lip - C[-1], nrm))
    P = lip - h_i * nrm  # entry foot on the last ramp

    eta_t = _A(M_throat, g)
    if M_i > M_throat + 1e-3:
        from rockmoc.moc.planar_nasa import design_planar_mln_nasa

        c = design_planar_mln_nasa(M_i, g, dnu_deg=dnu_deg, throat_half_height=1.0).contour
        xi, eta = c.x.max() - c.x[::-1], c.r[::-1]
        keep = eta >= eta_t
        xi, eta = (
            np.append(xi[keep], np.interp(eta_t, eta[::-1], xi[::-1])),
            np.append(eta[keep], eta_t),
        )
        s = h_i / eta[0]
    else:
        xi, eta, s = np.array([0.0]), np.array([h_i]), 1.0

    def area(h, rl):  # flow area normal to the duct axis: slot or conical annulus
        return h if not axisym else np.pi * h * (2 * rl + h * e[0])

    def height(A, rl):
        return (
            A if not axisym else (-2 * rl + np.sqrt(4 * rl**2 + 4 * e[0] * A / np.pi)) / (2 * e[0])
        )

    A_i = area(h_i, P[1])
    hs = [height(A_i * b / eta[0], P[1] + s * a * e[1]) for a, b in zip(xi, eta, strict=True)]
    h_t = hs[-1]
    cowl = [P + s * a * e + h * nrm for a, h in zip(xi, hs, strict=True)]
    p0n = normal_shock(M_throat, g)["p02_p01"]
    A_t = area(h_t, cowl[-1][1] - h_t * nrm[1])
    A_face = A_t / (_A(M_throat, g) * p0n) * float(area_ratio(M_face, g))
    h_face = height(A_face, cowl[-1][1] - h_t * nrm[1])
    L_d = (h_face - h_t) / np.tan(np.radians(diffuser_half_angle_deg))
    x_end = s * xi[-1]
    cowl += [
        cowl[-1] + throat_length * h_t * e,
        cowl[-1] + throat_length * h_t * e + L_d * e + (h_face - h_t) * nrm,
    ]
    lower = np.array(C + [P, P + (x_end + throat_length * h_t + L_d) * e])

    rec = float(np.prod([s["p02_p01"] for s in sh])) * p0n * bl_recovery
    CR = A_i / A_t
    kl = kantrowitz_limit(M_i, g)
    res = InletResult(
        M0,
        g,
        axisym,
        M_i,
        M_throat,
        sh,
        rec,
        mil_e_5007(M0),
        CR,
        kl,
        kl * (1 - 1e-6) <= 1 / CR,
        None,
        h_capture,
        lip,
        np.array(C),
        th,
        lower,
        np.array(cowl),
        h_i,
        h_t,
        h_face,
    )
    res.extra.update(
        A_entry=A_i,
        A_throat=A_t,
        A_face=A_face,
        xi=s * xi,
        eta=eta / eta[0],
        length_m=length_m,
        p_inf=p_inf,
        T_inf=T_inf,
    )
    if viscous:
        _viscous(res, Th, e, nrm, p0n, M_face, L_d, throat_length, bleed)
    if not res.self_starts:
        for Ms in np.arange(M0, M0 + 6.0, 0.02):
            od = inlet_off_design(res, Ms)
            if od.get("self_starts"):
                res.M0_start = float(Ms)
                break
    return res


def inlet_off_design(res: InletResult, M0: float) -> dict:
    """Fixed-geometry operation at freestream Mach ``M0``."""
    g, Th = res.gamma, np.concatenate([[0.0], np.cumsum(res.ramp_turn)])
    sh, M, pk = [], M0, 1.0
    try:
        for k, t in enumerate(res.ramp_turn):
            if k == 0 and res.axisym:
                c = cone_shock(M, t, g)
                s = {"beta": c["beta"], "M2": c["Mc"], "p02_p01": c["p02_p01"], "p2_p1": c["pc_p1"]}
            else:
                s = oblique_shock(M, t, g)
            if s["M2"] <= 1:
                raise ValueError("subsonic")
            pk *= s["p2_p1"]
            sh.append({**s, "p_pinf": pk})
            M = s["M2"]
    except ValueError as err:
        return {
            "M0": M0,
            "started": False,
            "self_starts": False,
            "detached": True,
            "buzz_risk": True,
            "recovery": normal_shock(M0, g)["p02_p01"],
            "note": str(err),
        }
    C = res.corners
    phi = [s["beta"] + Th[k] for k, s in enumerate(sh)]

    def behind(P, k):
        d = np.array([np.cos(phi[k]), np.sin(phi[k])])
        return np.cross(d, P - C[k]) < 0

    j = 0
    while j < len(sh) and behind(res.lip, j):
        j += 1
    P, D = res.lip.astype(float), 0.0
    for k in range(j, 0, -1):  # walk upstream along the dividing streamline
        Q = _isect(P, Th[k] + np.pi, C[k - 1], phi[k - 1])
        D += (sh[k - 1]["p_pinf"] - 1.0) * (
            (P[1] ** 2 - Q[1] ** 2) * np.pi if res.axisym else P[1] - Q[1]
        )
        P = Q
    Ac = np.pi * res.h_capture**2 if res.axisym else res.h_capture
    mr = (P[1] / res.h_capture) ** (2 if res.axisym else 1)

    Mi = M
    At_Ai = 1 / res.contraction
    started = _A(Mi, g) * At_Ai >= 1.0
    out = {
        "M0": M0,
        "detached": False,
        "M_entry": Mi,
        "mass_ratio": float(mr),
        "Cd_add": float(D / (g / 2 * M0**2 * Ac)),
        "started": bool(started),
        "self_starts": bool(At_Ai >= kantrowitz_limit(Mi, g) * (1 - 1e-6)),
        "recovery_mil": mil_e_5007(M0),
    }
    p0 = float(np.prod([s["p02_p01"] for s in sh]))
    if started:
        Mt = (
            float(mach_from_area_ratio(_A(Mi, g) * At_Ai, g))
            if _A(Mi, g) * At_Ai > 1 + 1e-12
            else 1.0
        )
        out.update(
            M_throat=Mt,
            recovery=p0 * normal_shock(Mt, g)["p02_p01"] if Mt > 1 else p0,
            buzz_risk=False,
        )
    else:  # expelled terminal shock: subcritical, spillage behind a bow shock
        out.update(recovery=p0 * normal_shock(Mi, g)["p02_p01"], buzz_risk=True)
    return out


# ----------------------------------------------------------------------------- viscous
R_AIR = 287.05


def _mu(T):  # Sutherland, air
    return 1.716e-5 * (T / 273.15) ** 1.5 * (273.15 + 110.4) / (T + 110.4)


def bl_march(s, M, p0, g, T0, *, Hi=1.3, rf=0.89):
    """Compressible turbulent momentum integral along a wall path (s [m], edge M, edge p0 [Pa]).

    dθ = cf/2 ds − θ (2 + H − M²)/(1 + (γ−1)/2 M²) d ln M;  cf = 0.0256 Re_θ*^-¼ T_e/T*
    (Eckert T*, adiabatic wall, recovery ``rf``);  H = H_i T_aw/T_e + rf (γ−1)/2 M².
    Shock jumps enter as finite d ln M steps. Returns θ, δ*, cf, Re_θ, ρ_e U_e.
    """
    s, M, p0 = (np.asarray(a, float) for a in (s, M, p0))
    Te = T0 / (1 + (g - 1) / 2 * M**2)
    pe = p0 * (Te / T0) ** (g / (g - 1))
    rho, U = pe / (R_AIR * Te), M * np.sqrt(g * R_AIR * Te)
    Taw = Te * (1 + rf * (g - 1) / 2 * M**2)
    Ts = Te * (1 + 0.032 * M**2 + 0.58 * (Taw / Te - 1))
    H = Hi * Taw / Te + rf * (g - 1) / 2 * M**2
    th = np.full(s.size, 1e-9)
    cf = np.zeros(s.size)
    for i in range(s.size):
        Re = max(pe[i] / (R_AIR * Ts[i]) * U[i] * th[i] / _mu(Ts[i]), 10.0)
        cf[i] = 0.0256 * Re**-0.25 * Te[i] / Ts[i]
        if i + 1 < s.size:
            dl = np.log(M[i + 1] / M[i])
            k = (2 + H[i] - M[i] ** 2) / (1 + (g - 1) / 2 * M[i] ** 2)
            th[i + 1] = max(th[i] + 0.5 * cf[i] * (s[i + 1] - s[i]) - th[i] * k * dl, 1e-9)
    return {
        "theta": th,
        "dstar": H * th,
        "cf": cf,
        "Re_theta": rho * U * th / _mu(Te),
        "rhoU": rho * U,
    }


def korkegi(M: float, p2_p1: float) -> bool:
    """Turbulent incipient separation (Korkegi 1975): p2/p1 > 1 + 0.3M² (M < 4.5), 0.17 M^2.5."""
    return bool(p2_p1 > (1 + 0.3 * M**2 if M < 4.5 else 0.17 * M**2.5))


def shock_train_length(M: float, D: float, theta: float, Re_theta: float, g: float = 1.4) -> float:
    """Waltrup–Billig: s (M²−1) Re_θ^¼ / √(Dθ) = 50(p2/p1−1) + 170(p2/p1−1)²."""
    pr = normal_shock(M, g)["p2_p1"] - 1
    return float(np.sqrt(D * theta) * (50 * pr + 170 * pr**2) / ((M**2 - 1) * Re_theta**0.25))


def _orifice(pr, g):
    """Mass-flow function of a hole at plenum/wall pressure ratio ``pr`` (choked below critical)."""
    if pr <= (2 / (g + 1)) ** (g / (g - 1)):
        return (2 / (g + 1)) ** ((g + 1) / (2 * (g - 1)))
    return float(np.sqrt(2 / (g - 1) * (pr ** (2 / g) - pr ** ((g + 1) / g))))


def _viscous(res, Th, e, nrm, p0n, M_face, L_d, throat_length, bleed):
    g, ex = res.gamma, res.extra
    Lm, M0 = ex["length_m"], res.M0
    T0 = ex["T_inf"] * (1 + (g - 1) / 2 * M0**2)
    p00 = ex["p_inf"] * (1 + (g - 1) / 2 * M0**2) ** (g / (g - 1))
    p0k = p00 * np.cumprod([1.0] + [s["p02_p01"] for s in res.shocks])
    Mk = [M0] + [s["M2"] for s in res.shocks]
    xi, eta = ex["xi"], ex["eta"]
    A_star = ex["A_entry"] / _A(res.M_entry, g)
    Mint = np.array(
        [float(mach_from_area_ratio(max(ex["A_entry"] * r / A_star, 1 + 1e-9), g)) for r in eta]
    )
    Lt = throat_length * res.h_throat
    pts = list(res.corners) + [res.lower[len(res.corners)]]  # external ramps up to the entry foot
    s_r, M_r, p_r, s0 = [], [], [], 0.0
    for k in range(len(pts) - 1):
        L = float(np.linalg.norm(pts[k + 1] - pts[k]))
        s_r += list(s0 + np.linspace(0, L, 40))
        M_r += [Mk[k + 1]] * 40
        p_r += [p0k[k + 1]] * 40
        s0 += L
    s_c = np.concatenate([xi, xi[-1] + np.linspace(0, Lt, 20)[1:]])
    M_c = np.concatenate([Mint, np.full(19, res.M_throat)])
    p_c = np.full(s_c.size, p0k[-1])
    s_r = np.concatenate([s_r, s0 + s_c[1:]])
    M_r = np.concatenate([M_r, M_c[1:]])
    p_r = np.concatenate([p_r, p_c[1:]])
    br, bcw = bl_march(s_r * Lm, M_r, p_r, g, T0), bl_march(s_c * Lm, M_c, p_c, g, T0)
    d_r = np.interp(s0 + s_c, s_r, br["dstar"]) / Lm
    d_c = bcw["dstar"] / Lm
    ex["bleed_fraction"] = 0.0
    if bleed:  # porous bleed over the throat section, both walls
        Tt = T0 / (1 + (g - 1) / 2 * res.M_throat**2)
        pw = p0k[-1] * (Tt / T0) ** (g / (g - 1))
        q, por = bleed.get("Q", 0.4), bleed.get("porosity", 0.1)
        mb = q * por * Lt * Lm * pw * np.sqrt(g / (R_AIR * T0)) * _orifice(bleed.get("pr", 0.3), g)
        cut = mb / br["rhoU"][-1] / Lm
        sec = s_c >= xi[-1]
        ramp = cut * (s_c[sec] - xi[-1]) / Lt
        d_r[sec] = np.maximum(d_r[sec] - ramp, 0)
        d_c[sec] = np.maximum(d_c[sec] - ramp, 0)
        rho_inf = ex["p_inf"] / (R_AIR * ex["T_inf"])
        mc = rho_inf * M0 * np.sqrt(g * R_AIR * ex["T_inf"]) * res.h_capture * Lm
        ex["bleed_fraction"] = float(2 * mb / mc)  # per unit span (annulus: thin-layer ratio)
    dt = d_r + d_c
    n_int = xi.size
    cw = res.cowl.copy()
    cw[:n_int] += np.interp(xi, s_c, dt)[:, None] * nrm
    cw[n_int:] += dt[-1] * nrm
    res.cowl = cw
    sb = [
        {
            "where": f"ramp {k + 1}",
            "M": Mk[k],
            "p2_p1": s["p2_p1"],
            "separates": korkegi(Mk[k], s["p2_p1"]),
        }
        for k, s in enumerate(res.shocks)
    ]
    pn = normal_shock(res.M_throat, g)["p2_p1"]
    sep_t = res.M_throat > 1.3 or korkegi(res.M_throat, pn)
    sb.append({"where": "terminal", "M": res.M_throat, "p2_p1": pn, "separates": sep_t})
    Dh = 2 * res.h_throat * Lm
    st = (
        shock_train_length(res.M_throat, Dh, br["theta"][-1], br["Re_theta"][-1], g)
        if res.M_throat > 1
        else 0.0
    )
    Ma = 0.5 * (normal_shock(res.M_throat, g)["M2"] + M_face)
    q_p0 = g / 2 * Ma**2 * (1 + (g - 1) / 2 * Ma**2) ** (-g / (g - 1))
    loss = 4 * br["cf"][-1] * L_d / (res.h_throat + res.h_face) * q_p0
    res.recovery *= 1 - loss
    ex.update(
        dstar_throat=(float(d_r[-1]), float(d_c[-1])),
        h_throat_geo=res.h_throat + float(dt[-1]),
        theta_throat_m=float(br["theta"][-1]),
        Re_theta_throat=float(br["Re_theta"][-1]),
        sbli=sb,
        shock_train_m=st,
        throat_length_m=Lt * Lm,
        shock_train_fits=bool(st <= Lt * Lm),
        diffuser_loss=float(loss),
        cf_throat=float(br["cf"][-1]),
    )


# ----------------------------------------------------------------------------- characteristic
def inlet_characteristic(
    res: InletResult, M0: float | None = None, *, n: int = 60, buzz_fraction: float = 0.85
) -> dict:
    """Recovery vs mass-flow ratio ('cane curve') swept by engine-face Mach demand.

    Supercritical: capture fixed, recovery falls as the terminal shock moves downstream.
    Subcritical: shock expelled, recovery = external chain + normal shock at entry Mach and
    spillage grows. Buzz flag below ``buzz_fraction``·critical mass ratio (heuristic knob:
    calibrate against Ferri/Dailey-type data or unsteady CFD via :func:`inlet_map`).
    """
    g, M0 = res.gamma, M0 or res.M0
    od = inlet_off_design(res, M0)
    Ac = np.pi * res.h_capture**2 if res.axisym else res.h_capture
    Af = res.extra.get("A_face", res.h_face)
    mr_c = od.get("mass_ratio", 1.0)
    pi_c = od["recovery"] * (1 - res.extra.get("diffuser_loss", 0.0))
    pext = float(np.prod([s["p02_p01"] for s in res.shocks]))
    Mi = od.get("M_entry", M0)
    pi_sub = pext * normal_shock(Mi, g)["p02_p01"] if Mi > 1 else pext
    k = Ac / (Af * _A(M0, g))  # continuity at the face: mr·k·(A/A*)(M_f) = π
    Mf = np.linspace(0.05, 0.95, n)
    a = np.array([_A(m, g) for m in Mf])
    sup = mr_c * k * a <= pi_c
    mr = np.where(sup, mr_c, np.minimum(pi_sub / (k * a), mr_c))
    pi = np.where(sup, mr_c * k * a, np.where(mr < mr_c, pi_sub, pi_c))
    return {
        "M_face": Mf,
        "mass_ratio": mr,
        "recovery": pi,
        "critical": (mr_c, pi_c),
        "buzz": mr < buzz_fraction * mr_c,
    }


# ----------------------------------------------------------------------------- 2-D field
def inlet_map(
    res: InletResult,
    back_pressure,
    *,
    nx: int | None = None,
    ny: int | None = None,
    throat_cells: int = 24,
    cowl_angle_deg: float = 4.0,
    cowl_t: float = 0.05,
    tol: float = 1e-4,
    n_flow: float = 8.0,
    W0=None,
) -> dict:
    """Euler field of the inlet (staircase walls) for each back pressure p_b/p∞ in turn.

    Sweeping ``back_pressure`` up then down restarts from the previous state, so unstart and
    restart hysteresis appear. Per run: duct mass ratio, terminal-shock x, started flag.

    ponytail: quick look only. Staircase walls inclined at the ramp angle act as roughness that
    chokes a low-margin duct (M=3 design unstarts even at p_b = p∞). Reference field: the
    body-fitted OpenFOAM case cfd_validation/t8.py. Upgrade path: cut cells or curvilinear grid.
    """
    from rockmoc.euler import Mix, solve

    g = res.gamma
    lo, cw = res.lower, res.cowl
    x0, x1 = -0.1, float(lo[-1, 0])
    tk = np.minimum(np.tan(np.radians(cowl_angle_deg)) * (cw[:, 0] - res.lip[0]), cowl_t)
    Y1 = float((cw[:, 1] + tk).max()) + 0.5 * res.h_capture
    ny = ny or max(120, int(np.ceil(throat_cells * Y1 / res.h_throat)))
    nx = nx or int(np.ceil(ny * (x1 - x0) / Y1))
    dx = (x1 - x0) / nx
    xc = x0 + (np.arange(nx) + 0.5) * dx
    dy = Y1 / ny
    yc = (np.arange(ny) + 0.5) * dy
    ylo = np.interp(xc, lo[:, 0], lo[:, 1], left=0.0)
    yin = np.interp(xc, cw[:, 0], cw[:, 1])
    yout = np.interp(xc, cw[:, 0], cw[:, 1] + tk)
    Yg = yc[None, :]
    inside = (xc >= res.lip[0])[:, None]
    solid = (Yg < ylo[:, None]) | (inside & (Yg >= yin[:, None]) & (Yg <= yout[:, None] + 0.5 * dy))
    duct = (yc > ylo[-1]) & (yc < yin[-1])
    mix = Mix(g)
    u0 = res.M0 * np.sqrt(g)
    Wi = np.array([1.0, u0, 0.0, 1.0, 0.0])
    W = np.broadcast_to(Wi[:, None, None], (5, nx, ny)).copy() if W0 is None else W0.copy()
    mr_design = inlet_off_design(res, res.M0).get("mass_ratio", 1.0)
    j = np.argmin(abs(yc[None, :] - 0.5 * (ylo + yin)[:, None]), axis=1)  # duct mid-line
    rr = yc if res.axisym else np.ones(ny)
    mc = u0 * (np.pi * res.h_capture**2 if res.axisym else res.h_capture)
    out = []
    for pb in np.atleast_1d(back_pressure):

        def bc(P, pb=pb):
            P[:, :2, :] = Wi[:, None, None]  # supersonic freestream in
            P[:, :, -2:] = Wi[:, None, None]
            for k in (0, 1):  # axis / symmetry (below the ramp: solid anyway)
                P[:, :, k] = P[:, :, 3 - k]
                P[2, :, k] *= -1
            c = np.sqrt(g * P[3, -3, 2:-2] / P[0, -3, 2:-2])
            sub = duct & (P[1, -3, 2:-2] < c)  # subsonic duct exit: impose back pressure
            for k in (-1, -2):
                P[3, k, 2:-2] = np.where(sub, pb, P[3, k, 2:-2])

        W, info = solve(
            W,
            dx,
            dy,
            bc,
            mix=mix,
            axisym=res.axisym,
            solid=solid,
            t_end=n_flow * (x1 - x0) / u0,
            tol=tol,
        )
        md = float((W[0, -1] * W[1, -1] * rr * duct).sum() * dy * (2 * np.pi if res.axisym else 1))
        pm = W[3][np.arange(nx), j]
        xs = float(xc[np.argmax(np.diff(pm))])
        started = xs > res.lip[0] and md / mc > 0.97 * mr_design
        out.append(
            {
                "pb": float(pb),
                "mass_ratio": md / mc,
                "x_shock": xs,
                "started": bool(started),
                "steps": info["steps"],
                "converged": info["converged"],
            }
        )
    return {"x": xc, "y": yc, "solid": solid, "W": W, "runs": out}
