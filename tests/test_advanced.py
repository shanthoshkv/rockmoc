import numpy as np
import pytest

from rockmoc import DesignSpec, PerfectGas, design_rao, design_spike
from rockmoc.advanced import (
    _mach_for_p,
    cf_1d,
    design_dual_bell,
    design_expansion_deflection,
    design_linear_plug,
    optimize_contour,
    scarf_nozzle,
    spike_off_design,
)

G = PerfectGas(gamma=1.2, R=360.0)


def test_linear_plug_geometry_and_moc_off_design():
    p = design_linear_plug(G, area_ratio=10.0, throat_height=0.01)
    assert abs(p["y"][-1]) < 1e-9 and p["x"][0] < 0 < p["x"][-1]
    assert p["Cf_vac"] == pytest.approx(cf_1d(1.2, 10.0, 5e6), rel=1e-3)
    pe = 5e6 / float(G.pressure_ratio(p["exit_mach"]))
    assert p["cf"](pe) == pytest.approx(cf_1d(1.2, 10.0, 5e6, pe), rel=1e-3)
    # overexpanded: recompression beats the frozen design wall, stays below ideal compensation
    pa = 3 * pe
    frozen = p["Cf_vac"] - pa / 5e6 * 10.0
    ideal = cf_1d(1.2, float(G.area_ratio(_mach_for_p(G, 5e6 / pa))), 5e6, pa)
    assert frozen < p["cf"](pa) < ideal
    t = design_linear_plug(G, area_ratio=10.0, throat_height=0.01, truncate=0.3)
    assert t["length"] < 0.35 * p["length"] and t["base_height"] > 0


def test_spike_overexpanded_matches_openfoam_t5():
    s = design_spike(Pc=5e6, Tc=3200.0, gamma=1.25, molar_mass=22.0, Re=0.05,
                     expansion_ratio=8.0, Pa=0.0, n_points=600)
    cf = spike_off_design(s, 3 * s.Pe)["Cf"]
    assert cf == pytest.approx(1.4224, rel=0.02)  # T5 CFD; fixed-wall model gave 1.3321


def test_ed_design_point_and_altitude_compensation():
    e = design_expansion_deflection(G, throat_area=np.pi * 0.05**2, deflector_radius=0.08,
                                    area_ratio=25.0, pc=7e6)
    pe = 7e6 / float(G.pressure_ratio(e["exit_mach"]))
    assert e["cf"](pe) == pytest.approx(cf_1d(1.2, 25.0, 7e6, pe), rel=1e-3)
    assert e["cf"](101325.0) > cf_1d(1.2, 25.0, 7e6, 101325.0)


def test_dual_bell_modes_and_hysteresis():
    d = design_dual_bell(G, 0.05, base_mach=3.5, area_ratio=25.0, inflection_deg=12.0,
                         pc=7e6, hysteresis=1.1)
    assert d["contour"].r[-1] == pytest.approx(0.05 * np.sqrt(25.0))
    pt = d["pa_transition"]
    assert d["cf"](0.0) > d["cf"](pt * 0.99)
    assert 1.5 < pt / d["p_extension_wall"] < 6  # psep/pa ~ 0.2-0.6
    assert d["cf"](pt * 1.05) != d["cf"](pt * 1.05, ascending=False)


def test_scarf_side_force_grows_with_angle():
    d = design_rao(DesignSpec(G, throat_radius=0.05, exit_mach=3.0), length_fraction=0.8)
    s0 = scarf_nozzle(d, scarf_deg=0.0, pc=5e6, Tc=3000.0)
    s1 = scarf_nozzle(d, scarf_deg=10.0, pc=5e6, Tc=3000.0)
    s2 = scarf_nozzle(d, scarf_deg=20.0, pc=5e6, Tc=3000.0)
    assert abs(s0["side_force_N"]) < 1e-6 * s0["thrust_N"]
    assert 0 < s1["thrust_angle_deg"] < s2["thrust_angle_deg"] < 20
    assert 0 < s1["thrust_loss_pct"] < s2["thrust_loss_pct"]
    assert s2["normal_mach_min"] > 1


@pytest.mark.parametrize("constraint,limit", [("length", 0.6), ("mass", 1.5)])
def test_optimizer_respects_limit(constraint, limit):
    o = optimize_contour(G, 0.05, pc=5e6, Tc=3000.0, constraint=constraint, limit=limit,
                         mach_range=(2.5, 4.0), n_mach=2, fractions=(0.6, 1.0), refine=False)
    key = "length_m" if constraint == "length" else "mass_kg"
    assert o[key] <= limit
    feas = [r["Cf"] for r in o["table"] if r["feasible"]]
    assert o["Cf"] == max(feas)


def test_cp_boundary_converges():
    from rockmoc.moc.cp_boundary import cp_boundary

    xs = [np.interp(1.15, b["r"], b["x"]) for b in
          (cp_boundary(G, 3.0, 1.0, np.radians(5), r_max=1.15, n0=n, n_fan=n // 3)
           for n in (30, 60))]
    assert abs(xs[0] - xs[1]) < 5e-3
    with pytest.raises(ValueError, match="raise the inflection"):
        cp_boundary(G, 3.0, 1.0, np.radians(5), r_max=2.0)
