"""Validation against published experiments and independent reference designs.

Every number below is transcribed from the cited document (local copies in
``refs/``). Run :func:`run_experimental_validation` or
``python -m rockmoc.validate.experimental`` to regenerate
``docs/validation_experimental.md``.

Sources
-------
TN-D-5377  Boldman, Schmidt & Ehlers, NASA TN D-5377 (1969): turbulent BL
           surveys in a 30°–15° water-cooled conical nozzle, air, M 2.1–4.4.
TN-D-6594  Boldman & Graham, NASA TN D-6594 (1972): measured wall heat-transfer
           coefficients (Table V) and wall temperatures (Table VI), same nozzle.
TN-D-293   Farley & Campbell, NASA TN D-293 (1960): measured thrust of cut-back
           MOC nozzles (M 5.02/5.82/6.85) and a 15° cone, cold air, ε 10–25.
RL10       RL10A-3-3A rated vacuum Isp 444.4 ± 2.5 s at O/F 5.0, 16,500 lbf (NASA NTRS
           20140011176); Pc 475 psia (NRC 2006, AF propulsion review, App. D).
CUFFEL69   Cuffel, Back & Massier, AIAA J. 7(7) (1969): transonic flow,
           45°–15° cone, Rc/Rt = 0.625.
TM-107285  Arrington, Reed & Rivera, NASA TM-107285 (1996): wall points of a
           Rao-code (fixed envelope) bell, Table I.
SP-8120    NASA SP-8120 (1976) Rao θ_N/θ_e chart, 80 % bell, as reproduced in
           Newlands, Aspire Space TOP note (2017); read to ±1°.
ANGELINO   Angelino (1964) centred-fan plug contour, derived here from mass
           conservation across each Mach line from the lip.
HUNTER98   Hunter, AIAA 98-3107 (1998), NTRS 20040090513: 2-D C-D nozzle, A_e/A_t 1.797, separated flow.
BACK65     Back, Massier & Gier, JPL TR 32-415 (1965), NTRS 19650010083: 30°–15° cooled nozzle,
           air-like products, Table B-2 wall static pressure.
RINGLEB    Ringleb (1940) exact planar hodograph flow (Chaplygin stream function, γ = 1.4),
           closed form implemented here; characteristic invariants verified independently.
LOVE59     Love, Grigsby, Lee & Woodling, NASA TR R-6 (1959), NTRS 19980228067: Table II
           (p. 38), characteristic lip fan of a near-sonic jet (M_i = 1.0038) at p_i/p_∞ = 2.
ZEBBICHE   T. Zebbiche, Doctorat d'État thesis, Univ. Blida (open PDF),
           axisymmetric MLN perfect-gas tables.
"""

from __future__ import annotations

import math
import warnings
from dataclasses import dataclass, field

import numpy as np

from rockmoc.exceptions import MOCFallbackWarning
from rockmoc.geometry.contour import Contour
from rockmoc.thermo.perfect_gas import PerfectGas

IN = 0.0254
AIR = PerfectGas(1.4, 287.05)


@dataclass
class Check:
    nozzle: str
    case: str
    quantity: str
    reference: float
    predicted: float
    tol: float  # absolute (``rel=False``) or relative
    source: str
    rel: bool = True
    note: str = ""
    informational: bool = False
    passed: bool = field(init=False)

    def __post_init__(self) -> None:
        err = abs(self.predicted - self.reference)
        self.passed = err <= (self.tol * abs(self.reference) if self.rel else self.tol)

    @property
    def error(self) -> str:
        if self.rel:
            return f"{100.0 * (self.predicted / self.reference - 1.0):+.1f} %"
        return f"{self.predicted - self.reference:+.3g}"


def _sutherland_air(T):
    T = np.asarray(T, dtype=np.float64)
    return 1.716e-5 * (T / 273.15) ** 1.5 * (273.15 + 110.4) / (T + 110.4)


# --- NASA TN D-5377 ------------------------------------------------------------
_D5377 = {
    "dstar": 1.492 * IN, "Rc": 1.5 * IN, "P0": 300 * 6894.757, "T0": 539.0,
    # Table I: x/d*, Pw/P0, Tw adiabatic inlet [K], Tw cooled inlet [K] (inlet z = 0 → throat → exit)
    "xd": [-3.175, -3.026, -2.356, -1.684, -1.446, -1.214, -.979, -.744, -.411, -.117,
           0.0, .087, .171, .263, .425, .818, 1.834, 3.665, 5.497, 6.381, 7.394],
    "pw": [.99932, .99946, .99847, .99565, .99325, .98887, .9804, .9624, .8399, .5733,
           .4600, .3733, .2785, .2084, .1820, .1125, .0375, .0094, .0038, None, .0024],
    "tw_ad": [389, 390, 396, 424, 433, 441, 448, 458, 471, 466, 462, 458, 455, 449, 444, 431, 403, 345, 321, 317, 316],
    "tw_co": [374, 376, 389, 420, 424, 428, 435, 444, 457, 457, 458, 446, 441, 437, 435, 425, 398, 351, 322, 318, 317],
    # Table I(b): nozzle-entrance (θ, δ, Δ) [m]
    "inlet": {"adiabatic": (0.0871e-2, 0.848e-2, 0.00848e-2), "cooled": (0.160e-2, 1.549e-2, 1.402e-2)},
    # Tables II–VII: station x/d*, u_inf [m/s], (θ, δ*) [cm] integrated to edge and to free stream
    "surveys": {
        "adiabatic": {0.818: (706, .0036, .0076, .0086, .0102), 3.665: (891, .013, .014, .061, .066),
                      6.381: (927, .0229, .025, .142, .155)},
        "cooled": {0.818: (708, .0061, .0099, .0048, .0041), 3.665: (888, .0185, .028, .056, .053),
                   6.381: (933, .028, .041, .155, .155)},
    },
}


def _d5377_contour(chamber: bool = True) -> tuple[Contour, float]:
    """30°–15° nozzle wall from the inlet (z = 0, d = 6.5 in) or from the throat."""
    d = _D5377
    Rt, Rc = 0.5 * d["dstar"], d["Rc"]
    a, c = math.radians(15.0), math.radians(30.0)
    x_t = Rc * math.sin(a)
    xc, rc = -Rc * math.sin(c), Rt + Rc * (1 - math.cos(c))
    x0 = xc - (3.25 * IN - rc) / math.tan(c) if chamber else 0.0
    x = np.linspace(x0, 7.394 * d["dstar"], 1500 if chamber else 800)
    r = np.where(x < xc, rc + (xc - x) * math.tan(c),
                 np.where(x <= x_t, Rt + Rc - np.sqrt(np.maximum(Rc**2 - x**2, 0.0)),
                          Rt + Rc * (1 - math.cos(a)) + (x - x_t) * math.tan(a)))
    th = np.where(x < xc, -c, np.where(x <= x_t, np.arcsin(np.clip(x / Rc, -1.0, 1.0)), a))
    # Edge pressure: Table I wall taps + survey free-stream Mach (u_inf, T0). The
    # throat tap (x/d* = 0) is a 2-D wall value, so the 1-D edge is interpolated there.
    pts = {xd: p for xd, p in zip(d["xd"], d["pw"]) if p is not None and xd != 0.0}
    cp = 3.5 * AIR.R
    for st, row in d["surveys"]["adiabatic"].items():
        u = row[0]
        T = d["T0"] - u * u / (2 * cp)
        M = u / math.sqrt(1.4 * AIR.R * T)
        pts[st] = float(AIR.pe_pc_from_mach(M))
    xs = np.array(sorted(pts))
    lp = np.interp(x / d["dstar"], xs, np.log([pts[k] for k in xs]))
    M = np.sqrt(np.maximum(5.0 * (np.exp(-lp) ** (0.4 / 1.4) - 1.0), 1e-8))
    return Contour(x=x, r=r, theta=th, M=M), Rt


def _d5377_bl(inlet: str):
    """Two-layer BL from the measured nozzle-entrance state (TN D-5377 Table I(b))."""
    from rockmoc.analysis.boundary_layer import correct_wall_bl, two_layer_thicknesses

    d = _D5377
    c, Rt = _d5377_contour()
    xd = c.x / d["dstar"]
    Tw = np.interp(xd, d["xd"], d["tw_ad" if inlet == "adiabatic" else "tw_co"])
    th0, d0, D0 = d["inlet"][inlet]
    pt0 = two_layer_thicknesses(float(c.M[0]), Tw[0] / d["T0"], D0 / d0, 1.4)[1]
    bl = correct_wall_bl(c, AIR, throat_radius=Rt, pc=d["P0"], Tc=d["T0"], prandtl=0.71, wall_temperature=Tw,
                         viscosity=_sutherland_air, theta0=th0, phi0=th0 * pt0)
    return bl, xd


def _boundary_layer() -> list[Check]:
    d = _D5377
    out = []
    for inlet in ("adiabatic", "cooled"):
        bl, xd = _d5377_bl(inlet)
        for st, (_, t1, t2, s1, s2) in d["surveys"][inlet].items():
            i = int(np.argmin(np.abs(xd - st)))
            case = f"TN D-5377 {inlet} inlet, x/d*={st}"
            out.append(Check("conical (BL)", case, "θ [cm]", 0.5 * (t1 + t2), 100 * bl.theta_mom[i],
                             0.5 * abs(t2 - t1) / (0.5 * (t1 + t2)) + 0.20, "TN-D-5377 Tables II–VII",
                             note=f"band {t1}–{t2}; momentum+energy integral from inlet"))
            tiny = inlet == "cooled" and st < 1.0  # δ* ≈ 0 here: sign-sensitive, relative error meaningless
            out.append(Check("conical (BL)", case, "δ* [cm]", 0.5 * (s1 + s2), 100 * bl.delta_star[i], 0.35,
                             "TN-D-5377 Tables II–VII", informational=tiny,
                             note=("δ* ≈ 0 (thick cold thermal layer), relative error not meaningful; "
                                   if tiny else "") + f"band {min(s1, s2)}–{max(s1, s2)}"))
    return out


# --- NASA TN D-6594: wall heat transfer, same 30°–15° nozzle, adiabatic inlet 2 ----------
# Table V(a-1) h_i [g/(cm² s)] and Table VI(a-1) T_w [K], smooth wall, T0 = 539 K, stations
# 2–20 (Table II x [cm]). Table VI prints station 18 at x = 18.889: Tables II/V give 13.889.
_D6594_X = [-11.468, -8.928, -6.380, -5.481, -4.602, -3.708, -2.819, -1.557, -.455, 0.0, .330, .648,
            .996, 1.610, 3.101, 6.949, 13.889, 20.831, 28.021]
_D6594 = {  # P0 [N/cm²]: (h_i, T_w)
    206.8: ([.0717, .0823, .1294, .1455, .1638, .1891, .2390, .3122, .3382, .3347, .2587, .2383, .2229,
             .2299, .1955, .0970, .0412, .0214, .0174],
            [406.6, 415.7, 446.6, 449.4, 448.1, 454.8, 463.9, 479.5, 481.0, 478.8, 468.9, 459.8, 451.7,
             452.5, 444.2, 411.0, 365.8, 330.0, 321.6]),
    110.3: ([.0463, .0422, .0543, .0717, .0886, .1097, .1420, .1969, .2172, .2039, .1765, .1631, .1610,
             .1455, .1125, .0539, .0238, .0120, .0139],
            [379.1, 374.6, 393.9, 403.0, 412.1, 422.7, 434.8, 454.3, 457.2, 454.6, 445.0, 437.4, 432.0,
             427.5, 416.6, 380.7, 338.8, 311.9, 311.7]),
}


def _heat_transfer() -> list[Check]:
    """Wall h vs TN D-6594: energy-integral St(Re_φ) (gated) and closed-form Bartz (info)."""
    from rockmoc.analysis.boundary_layer import two_layer_thicknesses
    from rockmoc.engine import heat_flux

    c, Rt = _d5377_contour()
    T0, cp, x = 539.0, 3.5 * AIR.R, np.array(_D6594_X) / 100.0
    th0, d0, D0 = _D5377["inlet"]["adiabatic"]
    out = []
    for p0, (hi, tw) in _D6594.items():
        Tw = np.interp(c.x, x, tw)
        ph0 = th0 * two_layer_thicknesses(float(c.M[0]), Tw[0] / T0, D0 / d0, 1.4)[1]
        hm = 10.0 * np.array(hi)  # kg/(m² s)
        case = f"TN D-6594 30°–15°, adiabatic inlet, P0 {p0} N/cm²"
        for m, kw in (("integral", {"theta0": th0, "phi0": ph0, "viscosity": _sutherland_air}), ("bartz", {})):
            h = heat_flux(c.x, c.r, Rt, AIR, p0 * 1e4, T0, Tw, method=m, cp=cp, Pr=0.71,
                          mu=float(_sutherland_air(T0)), rc_mean=2.01, **kw)
            hp = np.interp(x, c.x, h["h"]) / cp
            info = m == "bartz"
            nz = "heat transfer (Bartz)" if info else "heat transfer (integral)"
            out.append(Check(nz, case, "throat h_i [kg/m²s]", hm[9], hp[9], 0.20, "TN-D-6594 Table V",
                             informational=info, note="Bartz closed form overpredicts the throat" if info else ""))
            rms = float(np.sqrt(np.mean(np.log(hp / hm) ** 2)))
            k = int(np.argmax(np.abs(np.log(hp / hm))))
            out.append(Check(nz, case, "rms log error h_i, 19 stations", 0.0, rms, 0.25, "TN-D-6594 Table V",
                             rel=False, informational=info,
                             note=f"worst {hp[k] / hm[k]:.2f}× at x/d*={x[k] / (2 * Rt):.2f}"))
    return out


# --- NASA TN D-293: measured thrust of truncated MOC nozzles and a 15° cone ---------------
# Unheated dry air, P_N 22,000 lb/ft², throat d 4.75 in, Rc ≈ 0.8 d (8/10 streamline). Ideal
# contours for uniform exit M 5.018 / 5.819 / 6.851, built only to ε 25, cut back to 20, 15, 10.
# C_M = F_vac / (φ A* P_N), Fig. 9 measured points (read from the scan, ±0.002); wall angles at
# each cut from the Fig. 2 table (BL-displacement-corrected walls).
_D293 = {
    "eps": (10, 15, 20, 25),
    "CM": {5.018: (1.607, 1.647, 1.674, 1.690), 5.819: (1.596, 1.635, 1.665, 1.685),
           6.851: (1.577, 1.622, 1.646, 1.667), "cone": (1.616, 1.643, 1.658, 1.672)},
    "wall_deg": {5.018: (12.9, 8.9, 5.7, 2.9), 5.819: (16.8, 14.0, 11.4, 9.8), 6.851: (20.7, 17.5, 15.3, 13.9)},
}


def _thrust_d293() -> list[Check]:
    """Vacuum thrust coefficient of cut-back MOC nozzles and a 15° cone vs measured C_M."""
    from rockmoc.analysis.boundary_layer import correct_wall_bl
    from rockmoc.designers import DesignSpec, design_conical, design_ideal
    from rockmoc.performance.integrated import integrated_performance

    Rt, PN, TN, rc = 2.375 * IN, 22000 * 47.880259, 300.0, 1.6
    out = []
    for key, cms in _D293["CM"].items():
        if key == "cone":
            spec = DesignSpec(gas=AIR, throat_radius=Rt, exit_mach=float(AIR.mach_from_area_ratio(26.0)), throat_rc_over_rt=rc)
            c0, name = design_conical(spec, half_angle_deg=15.0).contour, "15° cone"
        else:
            spec = DesignSpec(gas=AIR, throat_radius=Rt, exit_mach=key, n_characteristics=60, throat_rc_over_rt=rc)
            c0, name = design_ideal(spec).contour, f"MOC ideal M {key:.2f}"
        for eps, cm, ang in zip(_D293["eps"], cms, _D293["wall_deg"].get(key, (None,) * 4)):
            re = Rt * math.sqrt(eps)
            i = int(np.argmax(c0.r >= re))
            x_cut = float(np.interp(re, c0.r[i - 1:i + 1], c0.x[i - 1:i + 1]))
            c = c0.truncate((x_cut - c0.x[0]) / (c0.x[-1] - c0.x[0]))
            bl = correct_wall_bl(c, AIR, throat_radius=Rt, pc=PN, Tc=TN, wall_temperature=TN)
            p = integrated_performance(c, AIR, throat_radius=Rt, exit_mach=float(AIR.mach_from_area_ratio(eps)),
                                       pc=PN, Tc=TN, rc_over_rt=rc, delta_cf_friction=bl.delta_cf_friction)
            case = f"TN D-293 {name}, ε {eps}"
            out.append(Check(name, case, "C_M (vacuum Cf)", cm, p.Cf_vac, 0.01, "TN-D-293 Fig. 9",
                             note="measured ±0.5 %; MOC march + integral BL friction"))
            if ang is not None:
                out.append(Check(name, case, "wall angle at cut [deg]", ang, math.degrees(c.theta[-1]), 1.5,
                                 "TN-D-293 Fig. 2", rel=False, informational=True,
                                 note="reference wall includes the δ* correction"))
    return out


def _engine_rl10() -> list[Check]:
    """RL10A-3-3A vacuum Isp (444.4 ± 2.5 s, NASA 20140011176; Pc 475 psia, NRC 2006 App. D)."""
    try:
        import cantera  # noqa: F401
        import rocketcea  # noqa: F401
    except ImportError:
        return []
    from rockmoc.engine import design_engine

    F, pc, ref = 16500 * 4.4482216, 475 * 6894.757, 444.4
    case, src = "RL10A-3-3A, LOX/LH2 O/F 5.0, Pc 475 psia, ε 61", "NASA 20140011176"
    out = []
    for chem in ("kinetic", "frozen", "equilibrium"):
        r = design_engine(F, pc, propellants=("LOX", "LH2", 5.0), chemistry=chem, kind="rao", area_ratio=61.0,
                          Tw=800.0, uncertainty=chem == "kinetic")
        isp = r["performance"]["Isp_vac_s"]
        note = (f"±{r['isp_uncertainty']['total_s']:.1f} s model band; spec ±2.5 s; c* efficiency not modelled"
                if chem == "kinetic" else f"{chem} bound")
        out.append(Check(f"engine ({chem})", case, "vacuum Isp [s]", ref, isp, 0.01, src,
                         informational=chem != "kinetic", note=note))
    return out


def _throat() -> list[Check]:
    from rockmoc.moc.transonic import HALL_MIN_RC_RT, hall_uv, sauer_offset, sauer_uv

    g = 1.4

    def p_of(V: float) -> float:
        return (1 - (g - 1) / (g + 1) * V * V) ** (g / (g - 1))

    def M_of(V: float) -> float:
        return math.sqrt(2 * V * V / ((g + 1) - (g - 1) * V * V))

    d = _D5377
    Rt, Rc = 0.5 * d["dstar"], d["Rc"]
    out = []
    for xd, pm in ((-0.117, .5733), (0.0, .4600)):  # Table I wall taps, Rc/Rt = 2.01
        x = xd * d["dstar"]
        rw = Rt + Rc - math.sqrt(Rc * Rc - x * x)
        out.append(Check("throat (Hall)", f"TN D-5377 wall, Rc/Rt=2.01, x/d*={xd}", "p_w/p0",
                         pm, p_of(math.hypot(*hall_uv(x, rw, g, Rt, Rc))), 0.02, "TN-D-5377 Table I"))
        us, vs = sauer_uv(x - sauer_offset(g, Rt, Rc), rw, g, Rt, Rc)
        out.append(Check("throat (Sauer)", f"TN D-5377 wall, Rc/Rt=2.01, x/d*={xd}", "p_w/p0",
                         pm, p_of(math.hypot(1 + us, vs)), 0.08, "TN-D-5377 Table I",
                         note="1st order; Hall preferred here", informational=True))
    # Cuffel: Rc/Rt = 0.625 < HALL_MIN_RC_RT, so the library uses Kliegel–Levine there
    from rockmoc.moc.transonic import discharge_coefficient, kl_uv

    for r, Mm, q, tol in ((0.0, 0.8, "axis", 0.05), (1.0, 1.4, "wall", 0.10)):
        out.append(Check("throat (KL)", f"Cuffel 1969 throat plane {q}, Rc/Rt=0.625", "M", Mm,
                         M_of(math.hypot(*kl_uv(0.0, r, g, 1.0, 0.625))), tol, "CUFFEL69 text",
                         note="Kliegel–Levine 3rd order"))
    out.append(Check("throat (KL)", "Cuffel 1969 flow coefficient, Rc/Rt=0.625", "Cd", 0.985,
                     discharge_coefficient(g, 0.625), 0.005, "CUFFEL69 text",
                     note="inviscid KL series; measured 0.985"))
    R = 0.625
    off = sauer_offset(g, 1.0, R)
    for r, Mm, q in ((0.0, 0.8, "axis"), (1.0, 1.4, "wall")):
        u, v = sauer_uv(-off, r, g, 1.0, R)
        out.append(Check("throat (Sauer)", f"Cuffel 1969 throat plane {q}, Rc/Rt=0.625", "M",
                         Mm, M_of(math.hypot(1 + u, v)), 0.30, "CUFFEL69 text", informational=True,
                         note=f"Sauer, for comparison (Hall diverges below Rc/Rt={HALL_MIN_RC_RT})"))
    return out


def _cone() -> list[Check]:
    out = []
    # Table I wall pressure vs 1-D isentropic at the local area ratio (d / d*)²
    for xd, dd, pm in ((3.665, 4.322, .0094), (5.497, 5.792, .0038), (7.394, 7.320, .0024), (0.818, 2.042, .1125)):
        eps = (dd / 1.492) ** 2
        M = float(AIR.mach_from_area_ratio(eps, branch="supersonic"))
        info = xd < 1.0
        out.append(Check("conical", f"TN D-5377 wall, x/d*={xd} (ε={eps:.1f})", "p_w/p0", pm,
                         float(AIR.pe_pc_from_mach(M)), 0.20, "TN-D-5377 Table I",
                         note="2-D near the arc/cone tangency" if info else "1-D", informational=info))
    return out


_TM107285_X = [0.000, 0.157, 0.175, 0.203, 0.231, 0.262, 0.295, 0.330, 0.366, 0.404, 0.444, 0.488, 0.533, 0.579,
               0.632, 0.686, 0.744, 0.805, 0.871, 0.940, 1.016, 1.095, 1.179, 1.267, 1.359, 1.450, 1.544, 1.623,
               1.727, 1.910, 2.217, 2.621, 2.891, 3.152, 3.495, 3.843, 4.280, 4.740, 5.314, 5.928, 6.302, 6.891,
               7.534, 8.037, 8.434, 8.989]
_TM107285_R = [0.638, 0.681, 0.691, 0.709, 0.726, 0.744, 0.765, 0.785, 0.808, 0.833, 0.856, 0.884, 0.912, 0.942,
               0.973, 1.006, 1.041, 1.080, 1.120, 1.161, 1.204, 1.252, 1.298, 1.349, 1.400, 1.450, 1.501, 1.542,
               1.595, 1.687, 1.836, 2.017, 2.129, 2.233, 2.362, 2.487, 2.631, 2.774, 2.936, 3.096, 3.185, 3.315,
               3.444, 3.538, 3.607, 3.693]
# SP-8120 chart, 80 % bell: ε → (θ_N, θ_e) [deg]; ε = 70 is extrapolated on the chart
_SP8120_80 = {10: (26.0, 10.0), 20: (28.5, 9.0), 40: (30.5, 8.0), 70: (33.0, 7.0)}


def _rao() -> list[Check]:
    from rockmoc.designers.rao_control import design_rao_control_surface
    from rockmoc.moc.rao import rao_length_reference

    out = []
    gas = PerfectGas(1.2, 350.0)
    for eps, (tn, te) in _SP8120_80.items():
        Me = float(gas.mach_from_area_ratio(eps, branch="supersonic"))
        _, m, _ = design_rao_control_surface(gas, throat_radius=0.05, exit_mach=Me, length_fraction=0.8, n_chars=80)
        note = "chart extrapolated" if eps > 50 else "chart read ±1°"
        out.append(Check("Rao TOC (MOC)", f"SP-8120 80 % bell, ε={eps}, γ=1.2", "θ_N [deg]", tn, m["theta_n_deg"],
                         1.5, "SP-8120 chart", rel=False, note=note))
        out.append(Check("Rao TOC (MOC)", f"SP-8120 80 % bell, ε={eps}, γ=1.2", "θ_e [deg]", te, m["theta_e_deg"],
                         1.5, "SP-8120 chart", rel=False, note=note))
    X, Rw = np.array(_TM107285_X), np.array(_TM107285_R)
    Rt = Rw[0]
    eps = (Rw[-1] / Rt) ** 2
    f = X[-1] / rao_length_reference(Rt, eps, 0.382 * Rt)
    Me = float(gas.mach_from_area_ratio(eps, branch="supersonic"))
    c, m, _ = design_rao_control_surface(gas, throat_radius=Rt, exit_mach=Me, length_fraction=f, n_chars=80)
    dev = float(np.max(np.abs(np.interp(X, c.x - c.x[0], c.r) - Rw)) / Rw[-1])
    th_e_ref = math.degrees(math.atan((Rw[-1] - Rw[-2]) / (X[-1] - X[-2])))
    out.append(Check("Rao TOC (MOC)", "TM-107285 Rao-code bell, ε=33.5, γ=1.2", "max |Δr| / r_e",
                     0.0, dev, 0.01, "TM-107285 Table I", rel=False, note="whole wall, 46 points"))
    out.append(Check("Rao TOC (MOC)", "TM-107285 Rao-code bell, ε=33.5, γ=1.2", "θ_e [deg]",
                     th_e_ref, m["theta_e_deg"], 1.0, "TM-107285 Table I", rel=False, note="last-segment slope"))
    return out


def _aerospike() -> list[Check]:
    from rockmoc.aerospike import design_spike

    out = []
    for g, eps in ((1.2, 10.0), (1.2, 18.0), (1.4, 8.0)):
        sp = design_spike(Pc=5e6, Tc=3300.0, gamma=g, molar_mass=22.0, Re=1.0, expansion_ratio=eps, n_points=4000)
        gas = PerfectGas(g)
        Me = float(gas.mach_from_area_ratio(eps, branch="supersonic"))
        nu_e = float(gas.prandtl_meyer(Me))
        Ms = np.linspace(1.0001, Me, 2000)
        mu = np.arcsin(1.0 / Ms)
        al = nu_e - gas.prandtl_meyer(Ms) + mu  # Mach-line angle from the lip
        # mass through the conical Mach-line surface: π(re²−r²) sinμ / sinα = (A/A*) A_t
        rr = np.sqrt(np.maximum(1.0 - gas.area_ratio(Ms) * np.sin(al) / (eps * np.sin(mu)), 0.0))
        xx = (1.0 - rr) / np.tan(al)
        m = (xx.min() <= sp.X) & (xx.max() >= sp.X)
        dev = float(np.max(np.abs(sp.R[m] - np.interp(sp.X[m], xx, rr))))
        out.append(Check("aerospike", f"centred-fan plug, γ={g}, ε={eps}", "L / r_e", float(xx.max()),
                         float(sp.X.max()), 1e-3, "ANGELINO"))
        out.append(Check("aerospike", f"centred-fan plug, γ={g}, ε={eps}", "max |Δr| / r_e", 0.0, dev,
                         1e-4, "ANGELINO", rel=False))
    return out


# Zebbiche, Doctorat d'État thesis (Univ. Blida), Tables 5.42–5.47, perfect gas γ = 1.402,
# straight sonic line, lengths / throat radius: M_e → (L/y*, θ* corner, θ_max, y_e/y*)
_ZEBBICHE = {1.5: (2.0143, 2.4138, 3.7584, 1.0843), 2.0: (3.5731, 5.7466, 8.2830, 1.2984),
             3.0: (8.3554, 11.7091, 15.4652, 2.0542), 4.0: (16.8144, 16.1020, 20.2781, 3.2629),
             5.0: (30.7030, 19.2722, 23.5528, 4.9748), 6.0: (51.9449, 21.6141, 25.8751, 7.2440)}


def _mln_invariants() -> list[Check]:
    from rockmoc.designers import DesignSpec, design_mln

    out = []
    gas = PerfectGas(1.402, 287.05)
    for Me, (L, tc, tm, ye) in _ZEBBICHE.items():
        r = design_mln(DesignSpec(gas=gas, throat_radius=1.0, exit_mach=Me, n_characteristics=60,
                                  throat_mach=1.01), store_net=False)
        th = np.degrees(r.contour.theta)
        case = f"Zebbiche axisym MLN, γ=1.402, Me={Me}"
        src = "ZEBBICHE Tables 5.42–5.47"
        out += [Check("MLN (axisym)", case, "L / r*", L, r.metrics.length, 0.01, src),
                Check("MLN (axisym)", case, "corner θ* [deg]", tc, float(th[0]), 0.3, src, rel=False),
                Check("MLN (axisym)", case, "max wall θ [deg]", tm, float(th.max()), 0.3, src, rel=False,
                      note="max is downstream of the corner (inflection)"),
                Check("MLN (axisym)", case, "r_e / r*", ye, float(r.contour.r[-1]), 0.005, src)]
    for g, Me in ((1.4, 2.0), (1.4, 3.0), (1.2, 3.5)):
        gas = PerfectGas(g, 287.05)
        r = design_mln(DesignSpec(gas=gas, throat_radius=1.0, exit_mach=Me, n_characteristics=80), store_net=False)
        eps = float(gas.area_ratio(Me))
        out.append(Check("MLN (axisym)", f"γ={g}, Me={Me}", "A_e/A* (mass)", eps, r.metrics.area_ratio, 0.005,
                         "isentropic A/A*", note="mass-conservation consistency; no public axisym MLN table reachable"))
    return out


def _separation() -> list[Check]:
    """Kalt–Badal separated Cf against RocketCEA's independent implementation."""
    try:
        from rocketcea import separated_Cf as rc_sep
    except ImportError:
        return []
    from rockmoc.analysis.separation import separated_cf

    out = []
    for g, eps, pc, pa in ((1.25, 20.0, 200.0, 14.7), (1.2, 40.0, 1000.0, 14.7), (1.15, 60.0, 500.0, 14.7)):
        ref = rc_sep.ambientCf(gam=g, epsTot=eps, Pc=pc, Pamb=pa)[0]
        r = separated_cf(PerfectGas(g), area_ratio=eps, pc=pc, pa=pa, criterion="kalt_badal", recovery="kalt_badal")
        out.append(Check("separation", f"Kalt–Badal, γ={g}, ε={eps}, p0/pa={pc / pa:.1f}", "separated Cf", ref, r.Cf,
                         1e-4, "RocketCEA separated_Cf", note=f"ε_sep {r.eps_sep:.2f}; code-to-code"))
    return out


def _internal_shock() -> list[Check]:
    """Characteristic-crossing detector: TOP parabolas carry an internal shock, ideal walls do not
    (Frey et al., EUCASS 2017); conical nozzles with a circular-arc throat form one that reaches the
    centreline at z/r_th = 3.94 for Rc/Rt = 0.625 (Cuffel et al. 1969)."""
    from rockmoc.designers import DesignSpec, design_ideal, design_rao
    from rockmoc.moc.analysis import analyze_wall

    gas = PerfectGas(1.2, 350.0)
    spec = DesignSpec(gas=gas, throat_radius=1.0, exit_mach=3.5, n_characteristics=40)
    top = analyze_wall(design_rao(spec).contour, gas, rc_over_rt=1.5)
    ideal = analyze_wall(design_ideal(spec).contour, gas, rc_over_rt=1.5)
    Rc, a = 0.625, math.radians(15.0)
    xt = Rc * math.sin(a)
    x = np.linspace(0.0, 8.0, 1200)
    r = np.where(x <= xt, 1.0 + Rc - np.sqrt(np.maximum(Rc**2 - x**2, 0.0)),
                 1.0 + Rc * (1 - math.cos(a)) + (x - xt) * math.tan(a))
    cone = analyze_wall(Contour(x=x, r=r), AIR)
    src = "Frey et al. EUCASS 2017"
    out = [Check("internal shock", "TOP parabola, ε=13.8, γ=1.2", "shock detected", 1.0, float(top.has_internal_shock),
                 0.0, src, rel=False, note=f"origin x/Rt={top.shock_origin[0]:.2f}" if top.shock_origin else ""),
           Check("internal shock", "ideal contour, ε=13.8, γ=1.2", "shock detected", 0.0, float(ideal.has_internal_shock),
                 0.0, src, rel=False, note="shock-free by design")]
    if cone.shock_origin:
        out.append(Check("internal shock", "Cuffel 45–15° cone, Rc/Rt=0.625", "first crossing x / r_th", 3.94,
                         cone.shock_origin[0], 0.20, "CUFFEL69 text", informational=True,
                         note="reference is where the shock meets the centreline; crossing found near the axis"))
    return out


def _kinetics() -> list[Check]:
    """Finite-rate nozzle: equilibrium end vs NASA CEA, and the frozen / fast-rate limits."""
    try:
        from rocketcea.cea_obj import CEA_Obj

        from rockmoc.thermo.kinetics import kinetic_nozzle
    except ImportError:
        return []
    from rockmoc.designers import DesignSpec, design_rao_control

    c = design_rao_control(DesignSpec(gas=PerfectGas(1.2, 520.0), throat_radius=1.0, exit_mach=4.2,
                                      n_characteristics=40)).contour
    x, r = (c.x - c.x[0]) * 0.05, c.r * 0.05
    eps = float((r[-1] / r.min()) ** 2)
    k = kinetic_nozzle(reactants="H2:3.0, O2:1.0", pc=3e6, x=x, r=r)
    k0 = kinetic_nozzle(reactants="H2:3.0, O2:1.0", pc=3e6, x=x, r=r, rate_multiplier=0.0)
    kf = kinetic_nozzle(reactants="H2:3.0, O2:1.0", pc=3e6, x=x, r=r, rate_multiplier=1e3)
    cea = CEA_Obj(oxName="GOX", fuelName="GH2").get_Isp(Pc=3e6 / 6894.757, MR=32.0 / 6.0, eps=eps, frozen=0)
    case = f"GH2/GO2 MR 5.33, pc 3 MPa, ε={eps:.1f}, Rt 5 cm"
    return [
        Check("kinetics", case, "shifting-eq Isp_vac [s]", cea, k.Isp_shifting, 0.005, "NASA CEA (RocketCEA)"),
        Check("kinetics", case, "zero-rate Isp = frozen [s]", k0.Isp_frozen, k0.Isp_kinetic, 1e-4, "frozen limit",
              note="checks the derived quasi-1D equations"),
        Check("kinetics", case, "fast-rate Isp → shifting [s]", kf.Isp_shifting, kf.Isp_kinetic, 2e-3,
              "equilibrium limit", note=f"η_kin at real rates {k.eta_kinetic:.4f}"),
    ]


def _two_phase() -> list[Check]:
    """Gas–particle lag model: tiny particles must recover the closed-form mixture isentrope."""
    from rockmoc.designers import DesignSpec, design_rao_control
    from rockmoc.performance.two_phase import two_phase_nozzle

    c = design_rao_control(DesignSpec(gas=PerfectGas(1.2, 350.0), throat_radius=1.0, exit_mach=3.0,
                                      n_characteristics=40)).contour
    x, r = (c.x - c.x[0]) * 0.05, c.r * 0.05
    kw = dict(x=x, r=r, gamma_gas=1.2, R_gas=350.0, pc=7e6, Tc=3400.0, particle_mass_fraction=0.3)
    nolag = two_phase_nozzle(diameter=1e-8, **kw)
    typ = two_phase_nozzle(diameter=4e-6, **kw)
    return [
        Check("two-phase", "30 % Al2O3, d → 0, Rt 5 cm", "Isp_lag / Isp_no-lag", 1.0, nolag.eta_two_phase, 1e-4,
              "equilibrium mixture isentrope", note="checks the derived gas–particle equations"),
        Check("two-phase", "30 % Al2O3, d = 4 µm (≈1 µm per inch of throat), Rt 5 cm", "η_2φ", 0.975,
              typ.eta_two_phase, 0.02, "typical 2–4 % loss (Sutton; US pat. 8051640 rule)", informational=True,
              note="plausibility only; Hermsen/SPP correlations not verified"),
    ]


def _hunter_separation() -> list[Check]:
    """Hunter AIAA 98-3107 (NTRS 20040090513): 1-D design point (p. 3) and shock Mach vs NPR (p. 7)."""
    from rockmoc.analysis.separation import separated_cf

    src, case = "HUNTER98 pp. 3, 7", "2-D C-D nozzle, A_e/A_t=1.797, γ=1.4"
    Me = float(AIR.mach_from_area_ratio(1.797))
    out = [Check("separation (Hunter)", case, "1-D design M_e", 2.07, Me, 0.005, src, note="paper: 1-D theory"),
           Check("separation (Hunter)", case, "1-D design NPR", 8.78, float(AIR.pressure_ratio(Me)), 0.005, src,
                 note="paper: 1-D theory")]
    # shock M1 "estimated from p/p01" (approximate in the paper); Kalt-Badal criterion, empirical (±20-30 % in ε_sep)
    for npr, m1 in ((1.4, 1.2), (1.6, 1.4), (1.8, 1.5)):
        r = separated_cf(AIR, area_ratio=1.797, pc=npr * 101325.0, pa=101325.0, criterion="kalt_badal",
                         recovery="none")
        out.append(Check("separation (Hunter)", f"{case}, NPR {npr}", "separation-point M", m1, r.M_sep, 0.15, src,
                         note="paper M1 approximate; Kalt–Badal criterion"))
    return out


def _back65_pressure() -> list[Check]:
    """Subsonic wall p/p_t vs A/A* (JPL TR 32-415 Table B-2, test 319, p_t 35.9 psia): quasi-1-D isentropic."""
    ref = ((2.939, 0.976), (2.255, 0.957), (1.631, 0.908), (1.235, 0.787))
    return [Check("wall pressure (Back)", f"JPL TR 32-415 30°–15°, A/A*={a}", "p_w/p_t", pw,
                  1.0 / float(AIR.pressure_ratio(float(AIR.mach_from_area_ratio(a, branch="subsonic")))), 0.01,
                  "BACK65 Table B-2", informational=a < 1.3,
                  note="γ=1.4; 1-D area ratio" + ("; near-throat 2-D flow, 1-D invalid" if a < 1.3 else ""))
            for a, pw in ref]


def _ringleb_unit_process() -> list[Check]:
    """Planar interior unit process vs the exact Ringleb flow (units: stagnation sound speed 1, γ = 1.4)."""
    from scipy.optimize import fsolve

    from rockmoc.moc.mesh import interior_point
    from rockmoc.moc.types import FlowPoint

    g = 1.4
    rho = lambda q: (1 - (g - 1) / 2 * q * q) ** (1 / (g - 1))  # noqa: E731
    M_of = lambda q: q / math.sqrt(1 - (g - 1) / 2 * q * q)  # noqa: E731

    def J(q):
        c = math.sqrt(1 - (g - 1) / 2 * q * q)
        return 1 / c + 1 / (3 * c**3) + 1 / (5 * c**5) - 0.5 * math.log((1 + c) / (1 - c))

    def xy(q, k):  # hodograph (speed q, streamline k) -> physical plane
        return (1 / q**2 - 2 / k**2) / (2 * rho(q)) + J(q) / 2, math.sqrt(1 - q * q / k**2) / (k * rho(q) * q)

    def theta(q, k, e=1e-6):  # streamline (k = const) tangent, folded to (-90°, 90°]
        (x1, y1), (x2, y2) = xy(q - e, k), xy(q + e, k)
        return math.atan(math.tan(math.atan2(y2 - y1, x2 - x1)))

    def exact(x, y, guess):
        q, k = fsolve(lambda v: np.array(xy(*v)) - [x, y], guess, xtol=1e-12)
        return theta(q, k), M_of(q)

    def pt(x, y, th, M):
        return FlowPoint(x=x, r=y, theta=th, nu=float(AIR.prandtl_meyer(M)), M=M, mu=math.asin(1 / M))

    out, h, src = [], 5e-3, "RINGLEB (exact)"
    for q0, k0 in ((1.1, 1.5), (1.3, 1.7), (1.5, 2.0)):
        x0, y0, t0 = *xy(q0, k0), theta(q0, k0)
        mu = math.asin(1 / M_of(q0))
        ends = [(x0 - h * math.cos(t0 + s * mu), y0 - h * math.sin(t0 + s * mu)) for s in (-1, 1)]
        A, B = (pt(x, y, *exact(x, y, (q0, k0))) for x, y in ends)
        P = interior_point(A, B, AIR, delta=0.0)
        th_e, M_e = exact(P.x, P.r, (q0, k0))
        case = f"Ringleb M={M_of(q0):.2f}, step {h:g}"
        out += [Check("planar MOC unit process", case, "θ at P [deg]", math.degrees(th_e), math.degrees(P.theta),
                      0.01, src, rel=False, note="exact field evaluated at computed P"),
                Check("planar MOC unit process", case, "M at P", M_e, P.M, 1e-3, src),
                Check("planar MOC unit process", case, "|P − P_exact|/step", 0.0,
                      math.hypot(P.x - x0, P.r - y0) / h, 0.05, src, rel=False)]
    return out


def _love59_jet() -> list[Check]:
    """Love et al. TR R-6 Table II (PDF p. 44): near-sonic exit M_i = 1.0038, p_i/p_inf = 2, γ = 1.4."""
    from rockmoc.jet import fully_expanded

    Mi, case, src = 1.0038, "Love 1959 sonic jet, p_i/p_∞=2", "LOVE59 Table II"
    nu_i = float(AIR.prandtl_meyer(Mi))
    # boundary = last lip-fan ray (μ = 0.7155847 rad, θ = 0.2200859 rad); p_i/p_∞ = 2 -> p_0/p_∞
    Mj, _ = fully_expanded(2.0 * float(AIR.pressure_ratio(Mi)), Mi)
    out = [Check("underexpanded jet (Love)", case, "boundary M_j", 1 / math.sin(0.7155847), Mj, 0.005, src,
                 note="M from tabulated Mach angle"),
           Check("underexpanded jet (Love)", case, "initial boundary angle [rad]", 0.2200859,
                 float(AIR.prandtl_meyer(Mj)) - nu_i, 0.005, src, note="ν(M_j) − ν(M_i)")]
    for th, mu in ((0.05864305, 0.9948374), (0.1012291, 0.8901177), (0.1638864, 0.7853980)):
        out.append(Check("underexpanded jet (Love)", case, f"lip-fan θ at μ={mu:.4f}", th,
                         float(AIR.prandtl_meyer(1 / math.sin(mu))) - nu_i, 0.005, src, note="θ = ν − ν_i"))
    return out


def _euler_throat() -> list[Check]:
    """2-D Euler throat solver (Richardson-extrapolated) on Cuffel's Rc/Rt = 0.625 nozzle."""
    from rockmoc.moc.transonic_euler import cuffel_wall, solve_throat_extrapolated

    r = solve_throat_extrapolated(cuffel_wall(0.625, r_inlet=2.0), -1.8, 1.0)
    case, src = "Cuffel 1969 throat plane, Rc/Rt=0.625", "CUFFEL69 text"
    return [Check("throat (Euler)", case, "axis M", 0.8, r["M_axis"], 0.05, src),
            Check("throat (Euler)", case, "wall M", 1.4, r["M_wall"], 0.10, src),
            Check("throat (Euler)", case, "Cd", 0.985, r["Cd"], 0.005, src, note="inviscid; measured 0.985")]


def run_experimental_validation() -> list[Check]:
    """All literature / experiment comparisons (≈1 min)."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", MOCFallbackWarning)
        return [*_boundary_layer(), *_throat(), *_cone(), *_rao(), *_aerospike(), *_mln_invariants(),
                *_separation(), *_internal_shock(), *_kinetics(), *_two_phase(), *_euler_throat(),
                *_heat_transfer(), *_thrust_d293(), *_engine_rl10(), *_hunter_separation(), *_back65_pressure(),
                *_ringleb_unit_process(), *_love59_jet()]


def experimental_report_markdown(rows: list[Check]) -> str:
    gated = [c for c in rows if not c.informational]
    lines = [
        "# Validation against published data",
        "",
        f"Generated by `python -m rockmoc.validate.experimental`. "
        f"Gated checks: {sum(c.passed for c in gated)}/{len(gated)} pass; "
        f"{len(rows) - len(gated)} informational rows (known model limits).",
        "",
        "| Nozzle | Case | Quantity | Reference | rockmoc | Error | Tol | Pass | Source | Note |",
        "|---|---|---|---|---|---|---|---|---|---|",
    ]
    for c in rows:
        tol = f"±{100 * c.tol:.0f} %" if c.rel else f"±{c.tol:g}"
        flag = "info" if c.informational else ("✅" if c.passed else "❌")
        lines.append(f"| {c.nozzle} | {c.case} | {c.quantity} | {c.reference:.4g} | {c.predicted:.4g} | "
                     f"{c.error} | {tol} | {flag} | {c.source} | {c.note} |")
    return "\n".join(lines) + "\n"


if __name__ == "__main__":
    from pathlib import Path

    rows = run_experimental_validation()
    md = experimental_report_markdown(rows)
    out = Path(__file__).resolve().parents[3] / "docs" / "validation_experimental.md"
    out.write_text(md, encoding="utf-8")
    print(md)
