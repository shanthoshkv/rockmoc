"""TOML design specifications — reproducible, version-controllable nozzle designs.

Example ``nozzle.toml``::

    [gas]
    gamma = 1.2
    R = 350.0                 # or: molecular_weight = 23.7
    # model = "perfect"       # perfect (constant γ; default without [propellants]) |
    #                         # equilibrium (default with [propellants]) | frozen |
    #                         # multi_gamma (gamma_c, gamma_t, gamma_e, R)
    # eps_max = 400           # real-gas table limit (area ratio); larger designs are rejected

    [design]
    type = "ideal"            # mln | ideal | tic | rao | rao-toc | rao-top | conical |
                              # aerospike | dual-bell | ed | linear-plug
    throat_radius = 0.05      # in [design] units (default m)
    units = "m"               # input length units: m | cm | mm | in | ft
    exit_mach = 3.0           # or: area_ratio = 4.9
    n_characteristics = 80
    throat_rc_over_rt = 1.5
    truncate_fraction = 0.8   # tic (default 0.8); aerospike, linear-plug (default full)
    length_fraction = 0.8     # rao* (fraction of 15° cone)
    # base_mach = 3.0         # dual-bell (required); area_ratio is then the total ε
    # inflection_deg = 15.0   # dual-bell
    # deflector_radius = 0.075  # ed, in [design] units (default 1.5 * throat_radius)
    # throat_radius: aerospike/ed = radius of a circle of area A_t; linear-plug = throat height

    [propellants]             # RocketCEA real-gas table: γ(T), a, ρ, ν(M) vary along the nozzle
    ox = "LOX"
    fuel = "RP1"
    of = 2.4                  # oxidizer/fuel mass ratio
    pc = 5.0e6                # chamber pressure [Pa] (default: [performance] pc)

    [performance]             # optional: thrust / Isp / mdot in the printed summary
    pc = 5.0e6                # chamber pressure [Pa]
    Tc = 3300.0               # K (default: from [propellants], else 3200)
    pa = 0.0                  # ambient [Pa]   (or: altitude = 10000  # m)

    [boundary_layer]          # optional δ* wall offset
    pc = 5.0e6
    Tc = 3300.0

    [export]
    formats = ["csv", "dxf", "openfoam"]
    units = "mm"              # output units (default: [design] units)
    points = 200              # optional: resample wall to N points
    thickness = 3.0           # "shell" format: outer wall offset, in export units
    out_dir = "out"
    name = "nozzle"
"""

from __future__ import annotations

import json
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

try:
    import tomllib
except ImportError:  # Python 3.10
    import tomli as tomllib  # type: ignore[no-redef]

from rockmoc.exceptions import DesignError

# kinds that return a plain contour + dict instead of a DesignResult
OTHER_KINDS = ("rao-top", "aerospike", "dual-bell", "ed", "linear-plug")
KINDS = ("mln", "ideal", "tic", "rao", "rao-toc", "conical", *OTHER_KINDS)
_EXTRA_KEYS = ("base_mach", "inflection_deg", "deflector_radius")
FORMATS = ("csv", "txt", "cad", "sldcrv", "shell", "dxf", "openfoam", "json")


def load_spec(path: str | Path) -> dict[str, Any]:
    """Read and validate a TOML spec; returns the parsed dictionary."""
    with open(path, "rb") as fh:
        spec = tomllib.load(fh)
    design = spec.get("design", {})
    if design.get("type", "mln") not in KINDS:
        raise DesignError(f"[design] type must be one of {KINDS}")
    bad = [f for f in spec.get("export", {}).get("formats", []) if f not in FORMATS]
    if bad:
        raise DesignError(f"[export] unknown formats {bad}; choose from {FORMATS}")
    return spec


GAS_MODELS = ("perfect", "equilibrium", "frozen", "multi_gamma")


def resolve_gas(spec: dict[str, Any]) -> tuple[Any, float | None]:
    """``(gas, Tc)`` for a spec. ``Tc`` (K) may be None.

    ``[gas] model``: ``perfect`` (constant γ), ``equilibrium`` / ``frozen`` (real-gas
    table from RocketCEA at ``[propellants]`` — γ, T, ρ, a, ν(M) all vary along the
    nozzle), ``multi_gamma`` (γ_c/γ_t/γ_e blended). Default is ``equilibrium`` when
    ``[propellants]`` is given (falls back to ``perfect`` with a warning if RocketCEA is
    missing), else ``perfect``.
    """
    import warnings

    from rockmoc.thermo import PerfectGas, VariableGammaGas

    g = dict(spec.get("gas", {}))
    pr = spec.get("propellants")
    perf = spec.get("performance", {})
    explicit = "model" in g
    model = g.get("model", "equilibrium" if pr else "perfect")
    if model not in GAS_MODELS:
        raise DesignError(f"[gas] model must be one of {GAS_MODELS}; got {model!r}")
    if model in ("equilibrium", "frozen"):
        if not pr:
            raise DesignError(f"[gas] model = {model!r} needs [propellants] (ox, fuel, of)")
        pc = pr.get("pc", perf.get("pc", 5e6))
        try:
            from rockmoc.thermo.cea_table import build_cea_table

            eps_req = spec.get("design", {}).get("area_ratio", 0)
            eps_max = g.get("eps_max", max(400.0, 1.5 * eps_req))
            tb = build_cea_table(pr.get("ox", "LOX"), pr.get("fuel", "RP1"), pr["of"], pc,
                                 mode=model, eps_max=eps_max, n=g.get("table_points", 70))
            return VariableGammaGas(tb), tb.Tc
        except ImportError:
            if explicit:
                raise
            warnings.warn("RocketCEA not installed: using a constant-γ stand-in gas "
                          "(pip install rocketcea for real-gas tables)", stacklevel=2)
            model = "perfect"
    if model == "multi_gamma":
        from rockmoc.thermo import build_multi_gamma_table

        R = g.get("R", 287.052874)
        if "molecular_weight" in g:
            R = 8314.462618 / g["molecular_weight"]
        Tc = perf.get("Tc", 3200.0)
        tb = build_multi_gamma_table(gamma_c=g["gamma_c"], gamma_t=g["gamma_t"],
                                     gamma_e=g["gamma_e"], R=R, pc=perf.get("pc", 5e6), Tc=Tc,
                                     M_max=g.get("M_max", 8.0), n=g.get("table_points", 400))
        return VariableGammaGas(tb), Tc
    if pr:
        from rockmoc.thermo.propellant import of_props

        pc = pr.get("pc", perf.get("pc", 5e6))
        p = of_props(pr.get("ox", "LOX"), pr.get("fuel", "RP1"), pr["of"], pc)
        return PerfectGas(p["gamma"], p["R"]), p["Tc"]
    if "molecular_weight" in g:
        return PerfectGas.from_molecular_weight(g.get("gamma", 1.4), g["molecular_weight"]), None
    return PerfectGas(gamma=g.get("gamma", 1.4), R=g.get("R", 287.052874)), None


def _design_spec(spec: dict[str, Any]) -> tuple[Any, str, float]:
    from rockmoc.designers import DesignSpec

    gas, _ = resolve_gas(spec)
    d = dict(spec.get("design", {}))
    kind = d.pop("type", "mln")
    length_fraction = d.pop("length_fraction", 0.8)
    for key in _EXTRA_KEYS:
        d.pop(key, None)
    if kind != "tic":
        d.pop("truncate_fraction", None)
    elif "truncate_fraction" not in d:
        d["truncate_fraction"] = 0.8
    ds = DesignSpec.from_units(gas=gas, units=d.pop("units", "m"), **d)
    return ds, kind, length_fraction


def validate_spec(spec: dict[str, Any]) -> None:
    """Check a spec without running the solver; raises DesignError/ValueError."""
    from rockmoc.export import UNITS

    ds, _, _ = _design_spec(spec)
    ds.validate()
    e = spec.get("export", {})
    for u in (e.get("units"), spec.get("design", {}).get("units")):
        if u is not None and u not in UNITS:
            raise DesignError(f"units {u!r} not in {UNITS}")
    if e.get("points") is not None and int(e["points"]) < 2:
        raise DesignError("[export] points must be ≥ 2")
    p = spec.get("performance", {})
    if p.get("pc", 1.0) <= 0 or p.get("Tc", 1.0) <= 0 or p.get("pa", 0.0) < 0:
        raise DesignError("[performance] pc, Tc must be > 0 and pa ≥ 0")


def performance_from_spec(result: Any, spec: dict[str, Any]) -> dict | None:
    """Thrust/Isp/mdot summary if ``[performance]`` or ``[propellants]`` is present."""
    if "performance" not in spec and "propellants" not in spec:
        return None
    from rockmoc.analysis.atmosphere import pressure_at_altitude

    pc, Tc, pa = _conditions(spec, pressure_at_altitude)
    return result.performance(pc=pc, Tc=Tc, pa=pa)


def _conditions(spec: dict[str, Any], at_altitude: Any = None) -> tuple[float, float, float]:
    """``(pc, Tc, pa)`` from ``[performance]`` / ``[propellants]``, with defaults."""
    if at_altitude is None:
        from rockmoc.analysis.atmosphere import pressure_at_altitude as at_altitude
    p = spec.get("performance", {})
    _, Tc_cea = resolve_gas(spec)
    pa = at_altitude(p["altitude"]) if "altitude" in p else p.get("pa", 0.0)
    return (p.get("pc", spec.get("propellants", {}).get("pc", 5e6)),
            p.get("Tc", Tc_cea or 3200.0), pa)


@dataclass
class ContourResult:
    """Non-bell design wrapped so export / CLI treat it like a DesignResult."""

    kind: str
    contour: Any
    info: dict[str, Any]
    cf: Any = None  # pa [Pa] -> Cf
    ref_area: float = 0.0  # thrust = Cf * pc * ref_area
    extra: dict[str, Any] = field(default_factory=dict)  # file suffix -> Contour

    def summary(self) -> dict[str, Any]:
        return {"kind": self.kind, **self.info}

    def performance(self, pc: float, Tc: float, pa: float = 0.0) -> dict | None:
        if self.cf is None:
            return None
        cf = float(self.cf(pa))
        key = "thrust_per_span_N_m" if self.kind == "linear-plug" else "thrust_N"
        return {"pc_Pa": pc, "pa_Pa": pa, "Cf": cf, key: cf * pc * self.ref_area}


def _build_other(ds: Any, kind: str, spec: dict[str, Any]) -> ContourResult:
    import numpy as np

    from rockmoc import advanced
    from rockmoc.export import to_si

    d = spec.get("design", {})
    gas, Rt = ds.gas, ds.throat_radius
    Me = ds.resolved_exit_mach()
    eps = float(ds.area_ratio if ds.area_ratio is not None else gas.area_ratio(Me))
    pc, Tc, pa = _conditions(spec)
    trunc = d.get("truncate_fraction")
    At = float(np.pi * Rt**2)

    if kind == "rao-top":
        from rockmoc.designers.rao import design_rao_top

        contour, info = design_rao_top(gas, throat_radius=Rt, exit_mach=Me,
                                       length_fraction=d.get("length_fraction", 0.8),
                                       rc_over_rt=ds.throat_rc_over_rt)
        return ContourResult(kind, contour, info)
    if kind == "aerospike":
        from rockmoc.aerospike.base_cowl import design_spike_with_cowl
        from rockmoc.aerospike.lee_spike import design_spike_truncated

        out = design_spike_with_cowl(Pc=pc, Tc=Tc, Pa=pa, gamma=float(gas.gamma_at_mach(1.0)),
                                     molar_mass=8314.462618 / gas.R, expansion_ratio=eps,
                                     Re=Rt * float(np.sqrt(eps)))
        spike = out["spike"]
        if trunc is not None and trunc < 1:
            spike = design_spike_truncated(spike, length_fraction=trunc)
        return ContourResult(kind, spike.contour, spike.summary(),
                             cf=lambda p: advanced.spike_off_design(spike, p)["Cf"],
                             ref_area=spike.At, extra={"_cowl": out["cowl"].contour})
    if kind == "dual-bell":
        if "base_mach" not in d:
            raise DesignError("dual-bell needs base_mach (CLI: --base-mach)")
        out = advanced.design_dual_bell(gas, Rt, base_mach=d["base_mach"], area_ratio=eps, pc=pc,
                                        inflection_deg=d.get("inflection_deg", 10.0))
        ref = At
    elif kind == "ed":
        # ponytail: default deflector 1.5 Rt is a placeholder; set deflector_radius for real designs
        Rd = (to_si(d["deflector_radius"], d.get("units", "m"))
              if "deflector_radius" in d else 1.5 * Rt)
        out = advanced.design_expansion_deflection(gas, throat_area=At, deflector_radius=Rd,
                                                   area_ratio=eps, pc=pc)
        out["contour"] = out.pop("outer_wall")
        ref = At
    else:  # linear-plug
        out = advanced.design_linear_plug(gas, area_ratio=eps, throat_height=Rt, pc=pc,
                                          truncate=1.0 if trunc is None else trunc)
        ref = Rt
    info = {k: v for k, v in out.items() if isinstance(v, (int, float))}
    return ContourResult(kind, out["contour"], info, cf=out["cf"], ref_area=ref)


def build_design(spec: dict[str, Any]) -> Any:
    """Run the design described by a spec dict; returns a DesignResult
    (:class:`ContourResult` for ``OTHER_KINDS``)."""
    from rockmoc.designers import design_ideal, design_mln, design_tic
    from rockmoc.designers.rao_control import design_rao_control

    ds, kind, length_fraction = _design_spec(spec)
    bl = spec.get("boundary_layer")
    if kind in OTHER_KINDS:
        if bl:
            raise DesignError(f"[boundary_layer] is not supported for type {kind!r}")
        return _build_other(ds, kind, spec)
    if kind == "rao":
        result = design_rao_control(ds, length_fraction=length_fraction)
    elif kind == "rao-toc":
        from rockmoc.designers.rao_toc import design_rao_toc

        result = design_rao_toc(ds, length_fraction=length_fraction)
    elif kind == "conical":
        from rockmoc.designers.conical import design_conical

        result = design_conical(ds)
    else:
        result = {"mln": design_mln, "ideal": design_ideal, "tic": design_tic}[kind](ds)
    if bl:
        result = result.with_boundary_layer(**bl)
    return result


def export_design(result: Any, spec: dict[str, Any]) -> list[Path]:
    """Write the formats listed in ``[export]``; returns the written paths."""
    from rockmoc import export as ex

    e = spec.get("export", {})
    out = Path(e.get("out_dir", "."))
    out.mkdir(parents=True, exist_ok=True)
    name = e.get("name", "nozzle")
    units = e.get("units", spec.get("design", {}).get("units", "mm"))
    n = e.get("points")
    formats = e.get("formats", ["csv"])
    # shell offsets and the wedge mesh assume a bell (flow inside the wall)
    bad = [f for f in formats if f in ("shell", "openfoam")]
    if bad and getattr(result, "kind", None) in ("aerospike", "ed", "linear-plug"):
        raise DesignError(f"formats {bad} are only for bell nozzles, not {result.kind!r}")
    walls = {"": result.contour, **getattr(result, "extra", {})}
    written: list[Path] = []
    for fmt in formats:
        if fmt in ("csv", "txt", "cad", "sldcrv", "dxf"):
            for tag, c in walls.items():
                stem = f"{name}{tag}"
                if fmt == "csv":
                    p = ex.export_csv(c, out / f"{stem}.csv", units=units, n=n)
                elif fmt == "txt":
                    p = ex.export_contour(c, out / f"{stem}.txt", units=units, n=n)
                elif fmt == "cad":
                    p = ex.export_cad_points(c, out / f"{stem}_xyz.txt", units=units, n=n)
                elif fmt == "sldcrv":  # SolidWorks Insert > Curve > Curve Through XYZ Points
                    p = ex.export_cad_points(c, out / f"{stem}.sldcrv", units=units, n=n)
                else:
                    p = ex.export_dxf(c, out / f"{stem}.dxf", units=units,
                                      mirror=e.get("mirror", False))
                written.append(p)
        elif fmt == "shell":
            written.append(ex.export_shell(result.contour, out / f"{name}_shell.csv",
                                           e.get("thickness", 3.0), units=units, n=n))
        elif fmt == "openfoam":
            of = e.get("openfoam", {})
            bm = out / name / "system" / "blockMeshDict"
            written.append(ex.export_blockmesh(result.contour, bm, **{"units": units, **of}))
        elif fmt == "json":
            p = out / f"{name}.json"
            doc = {"units": {"summary": "SI (m, Pa, K, rad)", "wall_export": units},
                   **result.summary()}
            perf = performance_from_spec(result, spec)
            if perf:
                doc["performance"] = perf
            p.write_text(json.dumps(doc, indent=2, default=str), encoding="utf-8")
            written.append(p)
    return written
