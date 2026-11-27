"""Thrust-chamber sizing and coupled regenerative cooling.

* :func:`chamber_contour` — injector face → throat wall solving V_c = L*·A_t with the
  converging cone and both arcs counted (Huzel & Huang).
* :func:`heat_flux`       — gas-side h along the whole wall: Bartz (1957) closed form,
  or boundary-layer integral Stanton number (Colburn, St = c_f/2·Pr^-2/3) in the
  diverging part with Bartz upstream scaled to match at the throat. Optional gas
  radiation (ε_g σ T⁴) and soot thermal resistance.
* :func:`regen_march`     — coolant-channel march: gas film + soot, wall conduction,
  finned channel (η_f = tanh(mH)/mH), Dittus–Boelter / Sieder–Tate / Taylor (H₂)
  coolant h, Colebrook friction Δp, CoolProp properties when a fluid is named.
* :func:`design_engine`   — thrust → throat → nozzle → chamber → heat → coolant.
"""

from __future__ import annotations

from typing import Any

import numpy as np
from scipy.integrate import trapezoid

from rockmoc.analysis.boundary_layer import bartz_prandtl, bartz_viscosity
from rockmoc.designers.base import DesignSpec

R_U = 8314.462618
SIGMA_SB = 5.670374419e-8
# Characteristic length L* [m], Huzel & Huang Table 4-1 (mid-range)
L_STAR = {"LOX/LH2": 0.89, "LOX/RP1": 1.14, "LOX/CH4": 1.0, "N2O4/MMH": 0.83,
          "N2O4/UDMH": 0.89, "LOX/ETHANOL": 1.27, "H2O2/RP1": 1.4}


# ----------------------------------------------------------------------------- chamber
def chamber_contour(Rt: float, *, L_star: float | str = 1.0, contraction: float | None = None,
                    beta_deg: float = 30.0, r_up: float = 1.5, r_blend: float = 1.0,
                    n: int = 120) -> dict[str, Any]:
    """Chamber wall (x ≤ 0, throat at x = 0) with V_c = L*·A_t exactly.

    ``L_star`` [m] or a propellant key of :data:`L_STAR`. ``contraction`` Ac/At
    (default Huzel & Huang fit 8·D_t[cm]^-0.6 + 1.25). ``r_up`` / ``r_blend`` are the
    throat-upstream and chamber-blend arc radii in units of R_t.
    """
    Ls = L_STAR[L_star.upper()] if isinstance(L_star, str) else float(L_star)
    eps_c = contraction or 8.0 * (200 * Rt) ** -0.6 + 1.25
    Rc, b = Rt * np.sqrt(eps_c), np.radians(beta_deg)
    a1, a2 = r_up * Rt, r_blend * Rt
    # throat arc (centre (0, Rt+a1)) to angle b, cone, blend arc (centre (xb, Rc-a2)) to flat
    xa = -a1 * np.sin(b)
    ra = Rt + a1 * (1 - np.cos(b))
    rb = Rc - a2 * (1 - np.cos(b))
    if rb <= ra:
        raise ValueError("contraction too small for these arc radii")
    xb = xa - (rb - ra) / np.tan(b)
    t1 = np.linspace(b, 0, n // 3)
    arc1 = (-a1 * np.sin(t1), Rt + a1 * (1 - np.cos(t1)))
    xc = np.linspace(xb, xa, n // 3)
    cone = (xc, ra + (xa - xc) * np.tan(b))
    t2 = np.linspace(0, b, n // 3)
    xbc = xb - a2 * np.sin(b)
    arc2 = (xbc + a2 * np.sin(t2), Rc - a2 * (1 - np.cos(t2)))
    x = np.r_[arc2[0], cone[0][1:], arc1[0][1:]]
    r = np.r_[arc2[1], cone[1][1:], arc1[1][1:]]
    V_conv = float(trapezoid(np.pi * r**2, x))
    V = Ls * np.pi * Rt**2
    Lcyl = (V - V_conv) / (np.pi * Rc**2)
    if Lcyl <= 0:
        raise ValueError("L* volume smaller than the converging section; raise L*")
    x = np.r_[x[0] - Lcyl, x]
    r = np.r_[Rc, r]
    return {"x": x, "r": r, "contraction": eps_c, "Rc": Rc, "L_cyl": Lcyl,
            "L_conv": float(-x[1]), "volume": V, "L_star": Ls}


# ----------------------------------------------------------------------------- radiation
# Weighted sum of gray gases, 3 gray + 1 clear gas (Beer, Foster & Siddall; Taylor & Foster
# 1974), as tabulated in the ANSYS CFX-Solver Theory Guide Table 8.1:
#   ε = Σ a_i(T)·(1 − exp(−k_i·(p_H2O + p_CO2)·L)),  a_i = b1_i + b2_i·1e-5·T
# rows (b1, b2 [1e-5/K], k [1/(m·atm)]); key = p_H2O/p_CO2 of the fit.
_WSGG = {2.0: ((0.390, -0.52, 1.88), (0.173, -6.61, 68.83)),
         1.0: ((0.381, -3.96, 2.5), (0.133, -5.01, 109.0))}


def wsgg_emissivity(T, pL_atm_m, *, ratio: float = 2.0):
    """Total emissivity of an H₂O–CO₂ mixture, ``pL`` = (p_H2O + p_CO2)·L [atm·m].

    ``ratio`` = p_H2O/p_CO2; linear blend between the fits at 1 (oils) and 2 (gas).
    """
    # ponytail: fits made for furnaces (≈1200–2400 K, ~1 atm); T clamped to 2400 K and no
    # pressure-broadening correction — swap for a line-by-line / SNB model for hot-fire work
    T = np.minimum(np.asarray(T, float), 2400.0)
    pL = np.asarray(pL_atm_m, float)

    def eps(rows):
        return sum((b1 + b2 * 1e-5 * T) * (1 - np.exp(-kk * pL)) for b1, b2, kk in rows)

    w = float(np.clip(ratio - 1.0, 0.0, 1.0))
    return w * eps(_WSGG[2.0]) + (1 - w) * eps(_WSGG[1.0])


# ----------------------------------------------------------------------------- heat flux
def heat_flux(x, r, Rt, gas, pc, Tc, Tw=800.0, *, rc_mean: float = 1.0,
              method: str = "bartz", cp: float | None = None,
              mu: float | None = None, Pr: float | None = None,
              emissivity: float = 0.0, x_h2o: float = 0.0, x_co2: float = 0.0,
              wall_emissivity: float = 0.8, soot_resistance: float = 0.0,
              theta0: float | None = None, phi0: float | None = None,
              viscosity=None) -> dict[str, Any]:
    """Gas-side heat flux along a wall from injector to exit (throat at min r).

    Radiation: q_rad = (ε_w+1)/2·ε_g·σ(T_g⁴ − T_w⁴) at static T_g; ε_g = ``emissivity``
    or, given mole fractions ``x_h2o``/``x_co2``, :func:`wsgg_emissivity` with the
    mean beam length of a long cylinder, L = 0.95·D. ``rc_mean`` = mean throat radius
    of curvature / R_t. ``cp, mu, Pr`` override the Bartz transport (e.g. RocketCEA
    ``get_Chamber_Transport``).

    ``method="integral"``: compressible momentum + energy integral equations along the
    whole wall (Bartz 1965, :func:`correct_wall_bl`); h = St(Re_φ)·c_p·ρu with the
    energy thickness φ marched from the injector (``theta0``/``phi0`` = entrance
    state; default flat plate). In accelerating flow φ ≫ θ, which a Reynolds analogy
    on c_f misses. Falls back to h = (c_f/2)·Pr^-2/3·c_p·ρu if T_w is not below T0.
    TN D-6594 (30°–15° cone, air): see ``rockmoc.validate.experimental``.
    """
    g, R = gas.gamma, gas.R
    x, r = np.asarray(x, float), np.asarray(r, float)
    Tw = np.broadcast_to(np.asarray(Tw, float), x.shape)
    it = int(np.argmin(r))
    ar = np.maximum((r / Rt) ** 2, 1.0)
    M = np.empty_like(x)
    M[:it] = gas.mach_from_area_ratio(ar[:it], branch="subsonic") if it else []
    M[it:] = gas.mach_from_area_ratio(ar[it:])
    cp = cp or g * R / (g - 1)
    Pr = Pr or bartz_prandtl(g)
    mu = mu or bartz_viscosity(Tc, R_U / R)
    cstar = float(gas.characteristic_velocity(Tc))
    k = 1 + 0.5 * (g - 1) * M**2
    sigma = 1 / ((0.5 * Tw / Tc * k + 0.5) ** 0.68 * k**0.12)
    h = (0.026 / (2 * Rt) ** 0.2 * mu**0.2 * cp / Pr**0.6 * (pc / cstar) ** 0.8
         * (1 / rc_mean) ** 0.1 * (Rt / r) ** 1.8 * sigma)
    if method == "integral":
        from rockmoc.analysis.boundary_layer import correct_wall_bl
        from rockmoc.geometry.contour import Contour

        bl = correct_wall_bl(Contour(x, r), gas, throat_radius=Rt, pc=pc, Tc=Tc,
                             wall_temperature=np.array(Tw), prandtl=Pr, theta0=theta0,
                             phi0=phi0, viscosity=viscosity)
        St = bl.stanton if bl.stanton is not None else np.asarray(bl.cf) / 2 * Pr ** (-2 / 3)
        h = St * cp * pc / cstar * (Rt / r) ** 2
    Taw = Tc * (1 + Pr ** (1 / 3) * (k - 1)) / k
    q = (Taw - Tw) / (1 / h + soot_resistance)
    Tg = Tc / k
    if x_h2o or x_co2:  # WSGG: ε_g from H₂O + CO₂ partial pressures, beam length 0.95·D
        p_static = pc * k ** (-g / (g - 1))
        emissivity = wsgg_emissivity(Tg, (x_h2o + x_co2) * p_static / 101325.0 * 1.9 * r,
                                     ratio=x_h2o / max(x_co2, 1e-12))
    q_rad = 0.5 * (wall_emissivity + 1) * emissivity * SIGMA_SB * (Tg**4 - Tw**4)
    return {"x": x, "r": r, "M": M, "h": h, "Taw": Taw, "q_conv": q, "q_rad": q_rad,
            "q": q + q_rad}


def bartz_heat_flux(x, r, Rt, gas, pc, Tc, Tw=800.0, rc_over_rt=1.5):
    """Bartz closed-form heat flux (back-compat wrapper of :func:`heat_flux`)."""
    return heat_flux(x, r, Rt, gas, pc, Tc, Tw, rc_mean=rc_over_rt)


# ----------------------------------------------------------------------------- coolant
def _colebrook(Re: float, rel_rough: float) -> float:
    if Re < 2300:
        return 64 / Re
    f = 0.02
    for _ in range(20):
        f = (-2 * np.log10(rel_rough / 3.7 + 2.51 / (Re * np.sqrt(f)))) ** -2
    return float(f)


def _props(fluid, T, p, const):
    if fluid is None:
        return const
    from CoolProp.CoolProp import PropsSI

    return {k: PropsSI(c, "T", T, "P", p, fluid) for k, c in
            (("cp", "C"), ("mu", "V"), ("k", "L"), ("rho", "D"))}


def regen_march(x, r, h_g, Taw, *, mdot: float, T_in: float, p_in: float, n_channels: int,
                channel_width: float, channel_height: float, wall_thickness: float = 1e-3,
                k_wall: float = 350.0, roughness: float = 6e-6, fluid: str | None = None,
                props: dict | None = None, correlation: str = "sieder_tate",
                counterflow: bool = True, curvature: bool = True,
                soot_resistance: float = 0.0,
                q_rad=0.0) -> dict[str, Any]:
    """Coupled gas/wall/coolant march along the wall (default CuCrZr wall, k = 350).

    Per station: q = (T_aw − T_b)/(1/h_g + R_soot + t/k + 1/(h_c·η_A)) with
    η_A = (w + 2η_f H)/pitch, η_f = tanh(mH)/(mH), m = √(2h_c/(k·rib)). Coolant
    h_c: ``dittus_boelter`` 0.023Re^.8Pr^.4, ``sieder_tate`` ×(μ_b/μ_w)^.14,
    ``taylor`` (H₂) ×(T_w/T_b)^-(0.57+1.59 D_h/x). ``curvature``: Niino et al. (1982)
    factor [Re·(D_h/2R_c)²]^(±0.05), + where the hot wall is the concave (outer) side of
    the channel bend (r'' > 0, throat), − where convex. ``props`` = constant
    {cp, mu, k, rho} when no CoolProp ``fluid`` is given.
    """
    x, r = np.asarray(x, float), np.asarray(r, float)
    h_g, Taw = np.broadcast_to(h_g, x.shape), np.broadcast_to(Taw, x.shape)
    q_rad = np.broadcast_to(np.asarray(q_rad, float), x.shape)
    order = np.arange(x.size)[::-1] if counterflow else np.arange(x.size)
    r1 = np.gradient(r, x)
    r2 = np.gradient(r1, x)
    kappa = np.abs(r2) / (1 + r1**2) ** 1.5  # wall curvature 1/R_c
    w, H = channel_width, channel_height
    A, Dh = w * H, 4 * w * H / (2 * (w + H))
    Tb, p, s_run = T_in, p_in, 0.0
    out = {k: np.zeros(x.size) for k in ("T_b", "p", "T_wg", "T_wc", "q", "h_c")}
    prev = None
    for i in order:
        ds = 0.0 if prev is None else float(np.hypot(x[i] - x[prev], r[i] - r[prev]))
        s_run += ds
        pitch = 2 * np.pi * (r[i] + wall_thickness + H / 2) / n_channels
        rib = max(pitch - w, 1e-5)
        pr = _props(fluid, Tb, p, props)
        u = mdot / (n_channels * pr["rho"] * A)
        Re = pr["rho"] * u * Dh / pr["mu"]
        Prc = pr["cp"] * pr["mu"] / pr["k"]
        Twc = Tb + 100.0
        for _ in range(4):
            Nu = 0.023 * Re**0.8 * Prc**0.4
            if correlation == "sieder_tate":
                Nu *= (pr["mu"] / _props(fluid, Twc, p, props)["mu"]) ** 0.14
            elif correlation == "taylor":
                Nu *= (Twc / Tb) ** -(0.57 + 1.59 * Dh / max(s_run, Dh))
            if curvature and kappa[i] > 0:
                Nu *= max(1.0, Re * (0.5 * Dh * kappa[i]) ** 2) ** (0.05 * np.sign(r2[i]))
            hc = Nu * pr["k"] / Dh
            m = np.sqrt(2 * hc / (k_wall * rib))
            eta_f = np.tanh(m * H) / (m * H)
            etaA = (w + 2 * eta_f * H) / pitch
            q = ((Taw[i] - Tb) / (1 / h_g[i] + soot_resistance + wall_thickness / k_wall
                                  + 1 / (hc * etaA)) + q_rad[i])
            Twc = Tb + q / (hc * etaA)
        Twg = Twc + q * wall_thickness / k_wall
        out["T_b"][i], out["p"][i], out["T_wg"][i], out["T_wc"][i] = Tb, p, Twg, Twc
        out["q"][i], out["h_c"][i] = q, hc
        # coolant energy and Darcy–Weisbach Δp over the next segment
        prev = i
        seg = 2 * np.pi * r[i] * ds
        Tb += q * seg / (mdot * pr["cp"]) if ds else 0.0
        p -= _colebrook(Re, roughness / Dh) * ds / Dh * 0.5 * pr["rho"] * u**2
    out["dT"], out["dp"] = Tb - T_in, p_in - p
    return out


# ----------------------------------------------------------------------------- engine
# Cantera mechanisms for chemistry="kinetic": fuel tag → (mechanism, fuel species, molar mass, O2 name).
# RP-1 → n-dodecane surrogate (Wang/Reitz skeletal, 100 species, shipped with Cantera): the
# recombination chemistry that sets η_kin is H/O/C1 kinetics, which the skeleton carries in full.
_KINETIC_FUELS = {"H2": ("h2o2.yaml", "H2", 2.016, "O2"), "CH4": ("gri30.yaml", "CH4", 16.043, "O2"),
                  "RP1": ("nDodecane_Reitz.yaml", "c12h26", 170.34, "o2")}


def _kinetic_reactants(ox: str, fuel: str, of: float) -> tuple[str, str]:
    """(mechanism, Cantera reactant string) for O2 with H2, CH4 or RP-1 at mass O/F ``of``."""
    f = fuel.upper().replace("-", "")
    tag = ("H2" if "H2" in f else "CH4" if ("CH4" in f or "METHANE" in f)
           else "RP1" if ("RP1" in f or "KEROSENE" in f or "JET" in f) else None)
    if tag is None or "O" not in ox.upper() or "N2O4" in ox.upper():
        raise ValueError(f"chemistry='kinetic' has no built-in mechanism for {ox}/{fuel}; pass "
                         "kinetic={'mechanism': ..., 'reactants': ...} (O2 with H2, CH4, RP-1 built in)")
    mech, sp, W, o2 = _KINETIC_FUELS[tag]
    # ponytail: reactants at 300 K (no cryogenic enthalpy); η_kin is a ratio, so the
    # ~1 % Tc offset largely cancels. Absolute Isp still comes from the CEA table.
    return mech, f"{sp}:{1.0 / W:.6g}, {o2}:{of / 31.998:.6g}"


def design_engine(thrust, pc, Tc=None, gas=None, *, kind="rao", pa=0.0, Tw=800.0, L_star=1.0,
                  contraction=None, heat_method="integral", coolant: dict | None = None,
                  coolant_mdot=None, coolant_cp=None, propellants: tuple | None = None,
                  chemistry: str = "frozen", kinetic: dict | None = None,
                  friction: bool = True, uncertainty: bool = False,
                  **spec_kw) -> dict[str, Any]:
    """Size throat for ``thrust`` [N] at ``pa``; nozzle, chamber, heat flux, cooling.

    ``spec_kw`` → :class:`DesignSpec` (``exit_mach=`` / ``area_ratio=``). ``coolant`` →
    :func:`regen_march` keywords (``mdot, T_in, p_in, n_channels, channel_width,
    channel_height, fluid`` ...). ``coolant_mdot/cp`` give a plain energy balance.

    Real-gas chemistry: ``propellants=(ox, fuel, of)`` replaces ``gas``/``Tc`` with a NASA
    CEA expansion table (RocketCEA). ``chemistry``:

    * ``"frozen"``      composition frozen at the throat (lower bound on Isp)
    * ``"equilibrium"`` shifting equilibrium (upper bound)
    * ``"kinetic"``     shifting-equilibrium table × η_kin from a Cantera finite-rate
      march along the final wall (:func:`rockmoc.thermo.kinetics.kinetic_nozzle`);
      O2 with H2, CH4 and RP-1 (n-dodecane surrogate, ~3 min) built in, others via
      ``kinetic={"mechanism", "reactants"}``.
      The throat is re-sized once with η_kin.

    ``friction``: wall friction / displacement loss of the wall as designed, from the
    momentum-energy integral BL at ``Tw`` (``delta_cf_uncorrected_vac``; CFD v2: −0.14 %
    Isp on a viscous MLN). ``out["boundary_layer"].corrected`` is the BL-opened wall.

    ``uncertainty``: ``out["isp_uncertainty"]`` = vacuum-Isp 1σ-style budget [s] —
    discretisation (n/2 rerun, Richardson), chemistry (kinetic rates ×0.5…×2, or half the
    frozen–equilibrium span) and friction (integral vs empirical BL, ≥ 20 % of the loss),
    root-sum-squared. Model-form errors outside these (e.g. 2-D throat heat transfer,
    combustion efficiency) are not included.
    """
    from rockmoc import design_ideal, design_mln, design_rao, design_tic

    if chemistry not in ("frozen", "equilibrium", "kinetic"):
        raise ValueError(f"chemistry must be frozen, equilibrium or kinetic; got {chemistry!r}")
    chem = {"model": "perfect" if propellants is None else chemistry, "eta_kinetic": 1.0}
    if propellants is not None:
        from rockmoc.thermo.cea_table import build_cea_table
        from rockmoc.thermo.variable_gamma import VariableGammaGas

        ox, fuel, of = propellants
        eps_req = float(spec_kw.get("area_ratio") or 0.0)
        tb = build_cea_table(ox, fuel, float(of), pc, eps_max=max(400.0, 1.5 * eps_req),
                             mode="frozen" if chemistry == "frozen" else "equilibrium")
        gas, Tc = VariableGammaGas(tb), tb.Tc
    elif gas is None or Tc is None:
        raise ValueError("give gas and Tc, or propellants=(ox, fuel, of)")
    if chemistry == "kinetic" and propellants is None:
        raise ValueError("chemistry='kinetic' needs propellants=(ox, fuel, of)")
    # Bartz / BL heat flux assume one γ: use the throat value of a tabulated gas
    from rockmoc.thermo.perfect_gas import PerfectGas

    heat_gas = gas if isinstance(gas, PerfectGas) else PerfectGas(gas.gamma, gas.R)

    fn = {"rao": design_rao, "mln": design_mln, "ideal": design_ideal, "tic": design_tic}[kind]
    Tw_bl = float(Tw) if np.ndim(Tw) == 0 else None  # ponytail: array Tw spans the chamber too

    def bl_of(d, method="integral"):
        from rockmoc.analysis.boundary_layer import correct_wall_bl

        return correct_wall_bl(d.contour, gas, throat_radius=d.spec.throat_radius, pc=pc, Tc=Tc,
                               wall_temperature=Tw_bl, method=method)

    def build(eta, dcf):
        Cf = fn(DesignSpec(gas, throat_radius=1.0, **spec_kw)).performance(
            pc, Tc, pa, eta_chemical=eta, delta_cf_friction=dcf)["Cf_amb"]
        Rt = float(np.sqrt(thrust / (Cf * pc) / np.pi))
        return Rt, fn(DesignSpec(gas, throat_radius=Rt, **spec_kw))

    Rt, des = build(1.0, 0.0)
    eta, dcf, bl = 1.0, 0.0, None
    if chemistry == "kinetic":
        from rockmoc.thermo.kinetics import kinetic_nozzle

        mech, reac = ((kinetic["mechanism"], kinetic["reactants"]) if kinetic
                      else _kinetic_reactants(ox, fuel, float(of)))

        def kin(d, mult=1.0):
            c = d.contour
            return kinetic_nozzle(mechanism=mech, reactants=reac, pc=pc, x=c.x - c.x[0], r=c.r,
                                  rate_multiplier=mult)

        k = kin(des)
        eta = float(k.eta_kinetic)
        chem.update(eta_kinetic=eta, frac_kinetic=float(k.frac_kinetic),
                    Isp_kinetic_1d=float(k.Isp_kinetic), mechanism=mech)
    if friction:
        # wall as designed (not BL-opened): core sees the effective ε, plus momentum deficit
        bl = bl_of(des)
        dcf = float(bl.meta["delta_cf_uncorrected_vac"])
    if eta != 1.0 or dcf:
        Rt, des = build(eta, dcf)  # re-size the throat so the delivered thrust holds
        if friction:  # BL of the final wall (ΔCf barely moves with Rt; keep the sized one)
            bl = bl_of(des)
    ch = chamber_contour(Rt, L_star=L_star, contraction=contraction)
    rc = des.spec.throat_rc_over_rt
    x = np.r_[ch["x"][:-1], des.contour.x - des.contour.x[0]]
    r = np.r_[ch["r"][:-1], des.contour.r]
    heat = heat_flux(x, r, Rt, heat_gas, pc, Tc, Tw, rc_mean=0.5 * (1.5 + rc), method=heat_method)
    perf = des.performance(pc, Tc, pa, eta_chemical=eta, delta_cf_friction=dcf)
    out = {"throat_radius": Rt, "design": des, "Tc": Tc, "chemistry": chem, "performance": perf,
           "delta_cf_friction": dcf, "boundary_layer": bl,
           "chamber": ch, "heat": heat, "q_max_W_m2": float(heat["q"].max())}
    if uncertainty:
        g0, I0 = 9.80665, perf["Isp_vac_s"]
        cstar = float(gas.characteristic_velocity(Tc))
        # discretisation: n/2 rerun, Richardson for a 2nd-order scheme, |ΔI|/(2² − 1)
        n2 = max(des.spec.n_characteristics // 2, 10)
        d2 = fn(DesignSpec(gas, throat_radius=Rt, **{**spec_kw, "n_characteristics": n2}))
        u_disc = abs(I0 - d2.performance(pc, Tc, pa, eta_chemical=eta,
                                         delta_cf_friction=dcf)["Isp_vac_s"]) / 3.0
        if perf["geometric_model"] == "moc_wall_integral":  # its own march, n 60 → 30
            from rockmoc.performance.integrated import moc_thrust_efficiency

            e60, e30 = (moc_thrust_efficiency(des.contour, gas, rc_over_rt=rc, n_chars=n)["eta"]
                        for n in (60, 30))
            u_disc = max(u_disc, I0 * abs(e60 - e30) / (3.0 * e60))
        # chemistry: kinetic rates ×0.5…×2, or half the frozen–equilibrium span
        if chemistry == "kinetic":
            e_lo, e_hi = (float(kin(des, f).eta_kinetic) for f in (0.5, 2.0))
            u_chem = I0 * abs(e_hi - e_lo) / (2.0 * eta)
        elif propellants is not None:
            other = VariableGammaGas(build_cea_table(
                ox, fuel, float(of), pc, eps_max=max(400.0, 1.5 * eps_req),
                mode="equilibrium" if chemistry == "frozen" else "frozen"))
            eps = float((des.contour.r[-1] / Rt) ** 2)

            def isp1d(gg):
                return gg.thrust_coefficient(0.0, 0.0, area_ratio=eps) * gg.characteristic_velocity(Tc) / g0

            u_chem = 0.5 * abs(isp1d(gas) - isp1d(other))
        else:
            u_chem = float("nan")  # constant-γ gas: no chemistry information
        # friction: integral vs empirical BL model, at least 20 % of the loss (TN D-5377 θ scatter)
        if friction:
            d_emp = float(bl_of(des, "empirical").meta["delta_cf_uncorrected_vac"])
            u_fric = max(abs(dcf - d_emp), 0.2 * abs(dcf)) * cstar / g0
        else:
            u_fric = float("nan")
        parts = {"discretisation_s": u_disc, "chemistry_s": u_chem, "friction_s": u_fric}
        out["isp_uncertainty"] = {**parts, "total_s": float(np.sqrt(np.nansum(
            np.square(list(parts.values()))))), "Isp_vac_s": I0}
    if coolant:
        out["cooling"] = regen_march(x, r, heat["h"], heat["Taw"], q_rad=heat["q_rad"],
                                     **coolant)
    if coolant_mdot:
        ds = np.hypot(np.diff(x), np.diff(r))
        dQ = 0.5 * (heat["q"][1:] * r[1:] + heat["q"][:-1] * r[:-1]) * 2 * np.pi * ds
        out["coolant_dT"] = np.r_[0.0, np.cumsum(dQ)] / (coolant_mdot * coolant_cp)
    return out


def _check() -> None:
    from rockmoc import PerfectGas

    ch = chamber_contour(0.04, L_star=1.0)
    V = trapezoid(np.pi * ch["r"] ** 2, ch["x"])
    assert abs(V / ch["volume"] - 1) < 1e-3, V / ch["volume"]
    g = PerfectGas(gamma=1.2, R=360.0)
    e = design_engine(50e3, 5e6, 3300.0, g, exit_mach=3.0, coolant={
        "mdot": 4.0, "T_in": 300.0, "p_in": 8e6, "n_channels": 120, "channel_width": 1.5e-3,
        "channel_height": 3e-3, "props": {"cp": 2000.0, "mu": 1e-3, "k": 0.12, "rho": 800.0}})
    c = e["cooling"]
    assert abs(e["performance"]["thrust_amb_N"] / 50e3 - 1) < 1e-3
    it, iq = np.argmin(e["heat"]["r"]), np.argmax(e["heat"]["q"])
    assert abs(e["heat"]["x"][iq] - e["heat"]["x"][it]) < 0.5 * e["throat_radius"]
    assert c["dT"] > 0 and c["dp"] > 0 and c["T_wg"].max() > c["T_wc"].max()
    print(f"q_max {e['q_max_W_m2']/1e6:.1f} MW/m2  Twg_max {c['T_wg'].max():.0f} K  "
          f"dT {c['dT']:.0f} K  dp {c['dp']/1e5:.1f} bar  Lcyl {e['chamber']['L_cyl']*1e3:.0f} mm")


if __name__ == "__main__":
    _check()
