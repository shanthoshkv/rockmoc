"""Advanced nozzle concepts and a constrained contour optimiser.

* :func:`optimize_contour`   — max field-integrated thrust (minus BL friction) under a
  length or hoop-stress wall-mass limit; TIC or Rao control-surface family.
* :func:`design_dual_bell`    — ideal base bell + MOC constant-pressure extension,
  mode transition pressure from a separation criterion.
* :func:`design_expansion_deflection` — E-D nozzle (central deflector, annular throat).
* :func:`design_linear_plug` — planar (linear) aerospike ramp, centred lip fan.
* :func:`scarf_nozzle`       — bell cut by an inclined plane: thrust, side force, angle.
"""

from __future__ import annotations

from typing import Any

import numpy as np
from scipy.optimize import brentq

from rockmoc.designers.base import DesignSpec
from rockmoc.geometry.contour import Contour


def cf_1d(gamma: float, eps: float, pc: float, pa: float = 0.0, gas=None) -> float:
    """Ideal 1-D thrust coefficient at area ratio ``eps``."""
    from rockmoc import PerfectGas

    g = gamma
    Me = float((gas or PerfectGas(g)).mach_from_area_ratio(eps))
    pe = pc / float((gas or PerfectGas(g)).pressure_ratio(Me))
    mom = np.sqrt(2 * g**2 / (g - 1) * (2 / (g + 1)) ** ((g + 1) / (g - 1))
                  * (1 - (pe / pc) ** ((g - 1) / g)))
    return float(mom + (pe - pa) / pc * eps)


def wall_mass(contour: Contour, thickness: float = 2e-3, density: float = 8190.0) -> float:
    """Shell mass [kg] of the diverging wall, ``ρ t ∫ 2πr ds`` (default Inconel 718, 2 mm)."""
    ds = np.hypot(np.diff(contour.x), np.diff(contour.r))
    return float(density * thickness * np.sum(np.pi * (contour.r[1:] + contour.r[:-1]) * ds))


def _wall_p(contour: Contour, gas, Rt: float, pc: float) -> np.ndarray:
    M = contour.M if contour.M is not None else gas.mach_from_area_ratio(
        np.maximum((contour.r / Rt) ** 2, 1.0))
    return pc / np.asarray(gas.pressure_ratio(M), float)


# ----------------------------------------------------------------------------- optimiser
def wall_mass_stress(contour: Contour, p_wall, *, sigma_allow: float = 300e6,
                     safety: float = 1.5, t_min: float = 0.5e-3,
                     density: float = 8190.0) -> float:
    """Wall mass [kg] with hoop-stress thickness t = max(t_min, SF·p·r/σ_allow)."""
    t = np.maximum(t_min, safety * np.asarray(p_wall) * contour.r / sigma_allow)
    ds = np.hypot(np.diff(contour.x), np.diff(contour.r))
    return float(density * np.sum(np.pi * (contour.r[1:] * t[1:] + contour.r[:-1] * t[:-1])
                                  * ds))


def optimize_contour(gas, throat_radius: float, *, pc: float, Tc: float, pa: float = 0.0,
                     constraint: str = "length", limit: float, mach_range=(2.0, 4.5),
                     fractions=(0.5, 0.6, 0.7, 0.8, 0.9, 1.0), n_mach: int = 5,
                     wall_temperature: float = 800.0, sigma_allow: float = 300e6,
                     safety: float = 1.5, t_min: float = 0.5e-3, density: float = 8190.0,
                     family: str = "tic", bl_method: str = "integral",
                     refine: bool = True) -> dict[str, Any]:
    """Max-thrust contour with wall length [m] or wall mass [kg] ≤ ``limit``.

    `family="rao_control"`: Rao control-surface (TOC) walls, the variational max-thrust
    wall for a given length and exit Mach (Rao 1958; ~10 s per wall, `fractions` =
    L/L₁₅). `family="tic"` (default, ~1 s): truncated ideal contours, `fractions` =
    truncation. Thrust is field-integrated over the
    MOC exit characteristic minus the boundary-layer friction loss; mass uses the
    hoop-stress wall thickness. A (Me, L/L₁₅) grid is followed by a Nelder–Mead
    refinement with a penalty on the constraint. Known issue: the integral boundary
    layer can stall near Me ≥ 5 at low γ; use `bl_method="empirical"` there.
    """
    from scipy.optimize import minimize

    from rockmoc import design_tic
    from rockmoc.analysis.boundary_layer import correct_wall_bl
    from rockmoc.designers.rao_control import design_rao_control
    from rockmoc.performance.field_cf import field_integrated_cf

    if constraint not in ("length", "mass"):
        raise ValueError("constraint must be 'length' or 'mass'")
    cache: dict = {}

    def evaluate(Me: float, f: float) -> dict:
        key = (round(Me, 4), round(f, 4))
        if key in cache:
            return cache[key]
        try:
            if family == "tic":
                d = design_tic(DesignSpec(gas, throat_radius=throat_radius, exit_mach=float(Me),
                                          n_characteristics=40, truncate_fraction=float(f)),
                               store_net=True)
            else:
                d = design_rao_control(DesignSpec(gas, throat_radius=throat_radius,
                                                  exit_mach=float(Me)),
                                       length_fraction=float(f))
            c = d.contour
            bl = correct_wall_bl(c, gas, throat_radius=throat_radius, pc=pc, Tc=Tc,
                                 wall_temperature=wall_temperature, method=bl_method)
            fc = field_integrated_cf(c, gas, throat_radius=throat_radius, exit_mach_design=Me,
                                     pc=pc, Tc=Tc, pa=pa, net=d.net,
                                     delta_cf_friction=bl.delta_cf_friction)
            m = wall_mass_stress(c, _wall_p(c, gas, throat_radius, pc), sigma_allow=sigma_allow,
                                 safety=safety, t_min=t_min, density=density)
            L = float(c.x[-1] - c.x[0])
            row = {"exit_mach": float(Me), "length_fraction": float(f), "Cf": fc.Cf_amb,
                   "length_m": L, "mass_kg": m, "area_ratio": float((c.r[-1] / throat_radius)
                                                                    ** 2),
                   "feasible": (L if constraint == "length" else m) <= limit, "design": d}
        except Exception as e:  # noqa: BLE001 — infeasible Rao length: skip point
            row = {"exit_mach": float(Me), "length_fraction": float(f), "Cf": -np.inf,
                   "feasible": False, "error": str(e)}
        cache[key] = row
        return row

    rows = [evaluate(Me, f) for Me in np.linspace(*mach_range, n_mach) for f in fractions]
    feas = [r for r in rows if r["feasible"]]
    if not feas:
        raise ValueError(f"no contour meets {constraint} <= {limit}; raise the limit")
    best = max(feas, key=lambda r: r["Cf"])
    if refine:
        key = "length_m" if constraint == "length" else "mass_kg"

        def obj(v):
            r = evaluate(*v)
            if not np.isfinite(r["Cf"]):
                return 10.0
            return -r["Cf"] + 50 * max(0.0, r[key] / limit - 1)

        res = minimize(obj, [best["exit_mach"], best["length_fraction"]], method="Nelder-Mead",
                       options={"xatol": 1e-3, "fatol": 1e-5, "maxfev": 30,
                                "initial_simplex": [[best["exit_mach"], best["length_fraction"]],
                                                    [best["exit_mach"] * 1.05,
                                                     best["length_fraction"]],
                                                    [best["exit_mach"],
                                                     best["length_fraction"] * 0.95]]})
        r = evaluate(*res.x)
        if r["feasible"] and r["Cf"] > best["Cf"]:
            best = r
    table = [{k: v for k, v in r.items() if k != "design"} for r in cache.values()]
    return {**best, "table": table}

# ----------------------------------------------------------------------------- dual bell
def design_dual_bell(gas, throat_radius: float, *, base_mach: float, area_ratio: float,
                     inflection_deg: float = 10.0, criterion: str = "schmucker",
                     plateau: float = 1.0, hysteresis: float = 1.0, pc: float = 5e6,
                     n_characteristics: int = 60, n0: int = 60) -> dict[str, Any]:
    """Dual-bell: ideal base bell to ``base_mach`` + constant-pressure extension.

    At the inflection a centred Prandtl–Meyer fan turns the wall by ``inflection_deg``
    (wall Mach M₁ → M₂); the extension is the constant-pressure streamline from the
    axisymmetric MOC (:func:`rockmoc.moc.cp_boundary.cp_boundary`), run to ``area_ratio``.

    Thrust by wall-pressure integration (exact for this wall):
      altitude mode  Cf = Cf_base,vac + (p_ext/p_c)(ε₂−ε₁) − (p_a/p_c)ε₂
      sea-level mode Cf = Cf_base,vac − (p_a/p_c)ε₁ + (plateau−1)(p_a/p_c)(ε₂−ε₁)
    (separated extension at the recirculation plateau p = plateau·p_a). Transition
    where p_ext = (p_sep/p_a)·p_a from ``criterion`` (ascent). On descent the flow stays
    attached until p_a > ``hysteresis``·p_transition (retransition, Génin & Stark;
    set the factor from test data, 1.0 = no hysteresis).
    """
    from rockmoc import design_ideal
    from rockmoc.analysis.separation import psep_over_pa
    from rockmoc.moc.cp_boundary import cp_boundary

    base = design_ideal(DesignSpec(gas, throat_radius=throat_radius, exit_mach=base_mach,
                                   n_characteristics=n_characteristics))
    bc = base.contour
    Rb = float(bc.r[-1])
    eps1 = float((Rb / throat_radius) ** 2)
    if area_ratio <= eps1:
        raise ValueError(f"area_ratio must exceed base area ratio {eps1:.2f}")
    re = throat_radius * np.sqrt(area_ratio)
    w = cp_boundary(gas, base_mach, Rb, np.radians(inflection_deg), r_max=re, n0=n0,
                    n_fan=max(12, n0 // 3))
    xx = np.r_[w["x"][1:-1], np.interp(re, w["r"], w["x"])]
    rr = np.r_[w["r"][1:-1], re]
    contour = Contour(np.r_[bc.x, bc.x[-1] + xx], np.r_[bc.r, rr])
    M2 = w["M_wall"]
    p_ext = pc / float(gas.pressure_ratio(M2))
    pa_tr = brentq(lambda pa: p_ext - psep_over_pa(criterion, M=M2, p0_pa=pc / pa) * pa,
                   p_ext * 1.0001, pc * 0.999)
    cf_b = base.performance(pc, 3000.0, 0.0)["Cf_vac"]  # perfect gas: Tc-independent
    d_eps = area_ratio - eps1

    def cf(pa: float, ascending: bool = True) -> float:
        """Cf at ambient ``pa``; sea-level mode above the (re)transition pressure."""
        if pa > (pa_tr if ascending else hysteresis * pa_tr):
            return cf_b - pa / pc * eps1 + (plateau - 1) * pa / pc * d_eps
        return cf_b + p_ext / pc * d_eps - pa / pc * area_ratio

    return {"contour": contour, "base": base, "eps_base": eps1, "area_ratio": area_ratio,
            "M_extension_wall": M2, "p_extension_wall": p_ext,
            "extension_length": float(xx[-1]), "pa_transition": float(pa_tr),
            "pa_retransition": float(hysteresis * pa_tr), "cf": cf}

# ----------------------------------------------------------------------------- lip-fan nozzles
def _lip_cf(gas, *, lip, wall_x, wall_y, wall_M, nu_e, throat_area, pa_pc, axisym, side,
            base_area=0.0, pb_pc=None, n0=40, n_fan=30) -> float:
    """Cf of a lip-fan nozzle at ``pa_pc``: design wall pressure when p_a ≤ p_e (wall
    flow unchanged), MOC with a free boundary at p_a when overexpanded."""
    from rockmoc.moc.plume import lip_fan_wall_pressure, lip_nozzle_cf, merge_wall

    pe_pc = 1 / float(gas.pressure_ratio(gas.mach_from_prandtl_meyer(nu_e)))
    x, y, M = wall_x, wall_y, wall_M
    if pa_pc > pe_pc * (1 + 1e-6):
        nu_a = float(gas.prandtl_meyer(_mach_for_p(gas, 1 / pa_pc)))
        w = lip_fan_wall_pressure(gas, lip=lip, wall_x=wall_x, wall_y=wall_y, nu_e=nu_e,
                                  nu_a=nu_a, axisym=axisym, side=side, n0=n0, n_fan=n_fan)
        x, y, M = merge_wall(wall_x, wall_y, wall_M, w)
    return lip_nozzle_cf(gas, wall_x=x, wall_y=y, wall_M=M, throat_area=throat_area,
                         theta_throat=-side * nu_e, pa_pc=pa_pc, axisym=axisym, side=side,
                         base_area=base_area, pb_pc=pb_pc)


def spike_off_design(spike, pa: float, *, k_open: float = 1.0, k_closed: float = 1.0,
                     n0: int = 40, n_fan: int = 30) -> dict[str, Any]:
    """Aerospike Cf at ambient ``pa`` [Pa] from a :func:`design_spike` /
    truncated result: MOC recompression when overexpanded, open/closed-wake base
    pressure (:func:`rockmoc.moc.plume.base_pressure`) on a truncated base.

    T5 OpenFOAM check (ε = 8, γ = 1.25, p_a = 3 p_e): Cf 1.409 vs CFD 1.422
    (fixed-wall model 1.332).
    """
    from rockmoc import PerfectGas
    from rockmoc.moc.plume import base_pressure

    g = PerfectGas(spike.gamma)
    X, R, M = (np.asarray(a, float) for a in (spike.X, spike.R, spike.M))
    pc = spike.Pc
    Me = float(spike.exit_mach) if np.ndim(spike.exit_mach) == 0 else float(M[-1])
    nu_e = float(g.prandtl_meyer(Me))
    pe = pc / float(g.pressure_ratio(Me))
    Ab = float(np.pi * R[-1] ** 2) if R[-1] > 0.02 * spike.Re else 0.0
    pb = base_pressure(pa, pa_close=pe, k_open=k_open, k_closed=k_closed) if Ab else pa
    cf = _lip_cf(g, lip=(0.0, spike.Re), wall_x=X, wall_y=R, wall_M=M, nu_e=nu_e,
                 throat_area=spike.At, pa_pc=pa / pc, axisym=True, side=1, base_area=Ab,
                 pb_pc=pb / pc, n0=n0, n_fan=n_fan)
    return {"Cf": cf, "thrust_N": cf * pc * spike.At, "p_base": pb, "base_area": Ab}


def design_expansion_deflection(gas, *, throat_area: float, deflector_radius: float,
                                area_ratio: float, pc: float = 5e6, n: int = 400,
                                k_open: float = 1.0, k_closed: float = 1.0) -> dict[str, Any]:
    """Expansion-deflection nozzle by the Lee/Angelino lip-fan mass balance, mirrored.

    A centred fan at the deflector edge (0, R_d) turns the throat flow (θ_t = +ν_e) to
    axial. Each fan Mach line (angle α = θ + μ) meets the outer wall where its frustum
    passes the full mass flow: π(2R_d + l·sinα)·l·sinμ = A_t·(A/A*)(M). ``area_ratio``
    is the flow area ratio (sets M_e). Off-design ``cf(pa)``: MOC with the wake
    boundary at p_a (open wake, p_a > p_e); closed wake below with frozen base
    pressure on the deflector base π R_d² (:func:`rockmoc.moc.plume.base_pressure`).
    """
    from rockmoc.moc.plume import base_pressure

    Rd, At = deflector_radius, throat_area
    Me = float(gas.mach_from_area_ratio(area_ratio))
    nu_e = float(gas.prandtl_meyer(Me))
    M = np.linspace(1.0, Me, n)
    nu = np.asarray(gas.prandtl_meyer(M), float)
    mu = np.arcsin(1 / M)
    th = nu_e - nu
    al = th + mu
    a = np.pi * np.sin(mu) * np.sin(al)
    b = 2 * np.pi * Rd * np.sin(mu)
    c = -At * np.asarray(gas.area_ratio(M), float)
    ln = np.where(np.abs(a) > 1e-12, (-b + np.sqrt(b**2 - 4 * a * c)) / (2 * a + 1e-300),
                  -c / b)
    x, r = ln * np.cos(al), Rd + ln * np.sin(al)
    pe = pc / float(gas.pressure_ratio(Me))

    def cf(pa: float) -> float:
        pb = base_pressure(pa, pa_close=pe, k_open=k_open, k_closed=k_closed)
        return _lip_cf(gas, lip=(0.0, Rd), wall_x=x, wall_y=r, wall_M=M, nu_e=nu_e,
                       throat_area=At, pa_pc=pa / pc, axisym=True, side=-1,
                       base_area=np.pi * Rd**2, pb_pc=pb / pc)

    return {"outer_wall": Contour(x, r), "wall_mach": M, "deflector_radius": Rd,
            "throat_outer_radius": float(r[0]), "exit_radius": float(r[-1]),
            "exit_mach": Me, "length": float(x[-1] - x[0]), "cf": cf}


def _mach_for_p(gas, p0_p: float) -> float:
    return brentq(lambda M: float(gas.pressure_ratio(M)) - p0_p, 1.0, 50.0) if p0_p > float(
        gas.pressure_ratio(1.0)) else 1.0


# ----------------------------------------------------------------------------- linear plug
def design_linear_plug(gas, *, area_ratio: float, throat_height: float, pc: float = 5e6,
                       truncate: float = 1.0, n: int = 200, k_open: float = 1.0,
                       k_closed: float = 1.0) -> dict[str, Any]:
    """Planar (linear) aerospike ramp from a centred expansion fan at the lip.

    Lip at (0, H) with H = ε·h_t; the wall point for Mach M lies on the lip Mach
    line at distance l = M·(A/A*)·h_t (planar mass balance). ``truncate`` keeps
    that fraction of the ramp length; the cut leaves a base of height y_cut per
    unit span. ``cf(pa)``: planar MOC recompression when overexpanded plus
    open/closed-wake base pressure. Thrust per unit span = Cf·p_c·h_t.
    """
    from rockmoc.moc.plume import base_pressure

    Me = float(gas.mach_from_area_ratio(area_ratio))
    nue = float(gas.prandtl_meyer(Me))
    M = np.linspace(1.0, Me, n)
    nu = np.asarray(gas.prandtl_meyer(M), float)
    mu = np.arcsin(1 / M)
    ln = M * np.asarray(gas.area_ratio(M), float) * throat_height
    a = mu + (nue - nu)
    H = area_ratio * throat_height
    x, y = ln * np.cos(a), H - ln * np.sin(a)
    keep = x <= x[0] + truncate * (x[-1] - x[0])
    x, y, M = x[keep], y[keep], M[keep]
    pe = pc / float(gas.pressure_ratio(Me))
    base = float(y[-1]) if truncate < 1 else 0.0

    def cf(pa: float) -> float:
        pb = base_pressure(pa, pa_close=pe, k_open=k_open, k_closed=k_closed)
        return _lip_cf(gas, lip=(0.0, H), wall_x=x, wall_y=y, wall_M=M, nu_e=nue,
                       throat_area=throat_height, pa_pc=pa / pc, axisym=False, side=1,
                       base_area=base, pb_pc=pb / pc)

    c0 = cf(0.0)
    return {"contour": Contour(x, y, M=M), "x": x, "y": y, "wall_mach": M,
            "lip": (0.0, H), "exit_mach": Me,
            "length": float(x[-1] - x[0]), "base_height": base, "Cf_vac": c0,
            "thrust_per_span_N_m": c0 * pc * throat_height, "cf": cf}

# ----------------------------------------------------------------------------- scarf
def scarf_nozzle(design, *, scarf_deg: float, pc: float, Tc: float, pa: float = 0.0,
                 n_phi: int = 181) -> dict[str, Any]:
    """Cut a bell by a plane through the exit lip at φ = π, tilted ``scarf_deg``.

    Exact inviscid control volume when the scarf plane is a supersonic outflow
    surface (normal Mach > 1 everywhere): flow upstream of the plane is the full-nozzle
    flow, so F = F_full − ∫_removed wall (p − p_a)·n dA (the free expansion off the short
    lip happens downstream of the plane and puts no force on the nozzle). Wall pressure
    from the MOC wall Mach (`contour.M`). Returns `normal_mach_min`; < 1 means the
    plane is not an outflow surface and the result is only an estimate (warned).
    """
    c, gas, Rt = design.contour, design.spec.gas, design.spec.throat_radius
    T0 = design.performance(pc, Tc, pa)["thrust_amb_N"]
    p = _wall_p(c, gas, Rt, pc) - pa
    th = c.theta
    phi = np.linspace(-np.pi, np.pi, n_phi)
    X, P = np.meshgrid(c.x, phi, indexing="ij")
    r = c.r[:, None]
    cut = c.x[-1] - np.tan(np.radians(scarf_deg)) * (r * np.cos(P) + c.r[-1]) < X
    ds = np.gradient(c.x) / np.cos(th)
    dA = (r * ds[:, None]) * np.gradient(phi)[None, :]
    w = (p[:, None] * dA) * cut
    Fx = float(np.sum(-np.sin(th)[:, None] * w))  # removed wall's axial force on nozzle
    Fy = float(np.sum(np.cos(th)[:, None] * np.cos(P) * w))
    T, S = T0 + Fx, Fy  # side force > 0 points toward the long (uncut) wall
    # normal Mach of the wall flow crossing the plane (normal at α from the axis)
    Mw = np.asarray(gas.mach_from_area_ratio(np.maximum((c.r / Rt) ** 2, 1.0))) if c.M is None \
        else c.M
    al = np.radians(scarf_deg)
    edge = cut & ~np.roll(cut, 1, axis=0)
    mn = (Mw[:, None] * (np.cos(th)[:, None] * np.cos(al)
                         + np.sin(th)[:, None] * np.sin(al) * np.cos(P)))[edge]
    mn_min = float(mn.min()) if mn.size else float("inf")
    if mn_min < 1:
        import warnings

        warnings.warn(f"scarf plane normal Mach {mn_min:.2f} < 1: not an outflow surface, "
                      "thrust/side force are estimates", stacklevel=2)
    return {"thrust_N": T, "side_force_N": S, "normal_mach_min": mn_min,
            "thrust_angle_deg": float(np.degrees(np.arctan2(S, T))),
            "thrust_loss_pct": 100 * (1 - T / T0), "removed_wall_frac": float(cut.mean())}
