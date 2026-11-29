import numpy as np
import pytest
from scipy.integrate import trapezoid

from rockmoc import PerfectGas, design_engine
from rockmoc.engine import chamber_contour

G = PerfectGas(gamma=1.2, R=360.0)
PROPS = {"cp": 2000.0, "mu": 1e-3, "k": 0.12, "rho": 800.0}


def test_chamber_volume_matches_lstar():
    ch = chamber_contour(0.04, L_star="LOX/RP1")
    V = trapezoid(np.pi * ch["r"] ** 2, ch["x"])
    assert abs(V / ch["volume"] - 1) < 1e-3 and ch["L_star"] == 1.14


def test_design_engine_thrust_heat_and_regen():
    e = design_engine(50e3, 5e6, 3300.0, G, exit_mach=3.0, coolant={
        "mdot": 4.0, "T_in": 300.0, "p_in": 8e6, "n_channels": 120,
        "channel_width": 1.5e-3, "channel_height": 3e-3, "props": PROPS})
    assert abs(e["performance"]["thrust_amb_N"] / 50e3 - 1) < 1e-3
    h, c = e["heat"], e["cooling"]
    assert abs(h["x"][np.argmax(h["q"])] - h["x"][np.argmin(h["r"])]) < 0.5 * e["throat_radius"]
    assert c["dT"] > 0 and c["dp"] > 0 and np.all(c["T_wg"] > c["T_wc"])


def test_integral_heat_flux_close_to_bartz_at_throat():
    b = design_engine(50e3, 5e6, 3300.0, G, exit_mach=3.0)["heat"]
    i = design_engine(50e3, 5e6, 3300.0, G, exit_mach=3.0, heat_method="integral")["heat"]
    it = np.argmin(b["r"])
    assert 0.8 < i["h"][it] / b["h"][it] < 1.3

def test_wsgg_radiation_and_niino_curvature():
    from rockmoc.engine import heat_flux, wsgg_emissivity

    e1, e2 = wsgg_emissivity(1500.0, 0.1), wsgg_emissivity(1500.0, 1.0)
    assert 0 < e1 < e2 < 0.5
    cool = {"mdot": 4.0, "T_in": 300.0, "p_in": 8e6, "n_channels": 120,
            "channel_width": 1.5e-3, "channel_height": 3e-3, "props": PROPS}
    on = design_engine(50e3, 5e6, 3300.0, G, exit_mach=3.0, coolant=cool)
    off = design_engine(50e3, 5e6, 3300.0, G, exit_mach=3.0,
                        coolant={**cool, "curvature": False})
    it = np.argmin(on["heat"]["r"])
    assert on["cooling"]["h_c"][it] > off["cooling"]["h_c"][it]  # concave hot wall at throat
    h = on["heat"]
    hf = heat_flux(h["x"], h["r"], on["throat_radius"], G, 5e6, 3300.0, x_h2o=0.35, x_co2=0.15)
    assert 0 < hf["q_rad"][0] < hf["q_conv"][0]


def test_engine_real_gas_chemistry_brackets():
    """CEA tables: 1-D Isp = CEA in both modes; kinetic lies between frozen and equilibrium."""
    pytest.importorskip("rocketcea")
    pytest.importorskip("cantera")
    from rocketcea.cea_obj import CEA_Obj

    kw = dict(pa=0.0, area_ratio=40.0, propellants=("LOX", "LH2", 6.0), friction=False)
    r = {c: design_engine(20e3, 5e6, chemistry=c, **kw) for c in ("frozen", "equilibrium", "kinetic")}
    cea = CEA_Obj(oxName="LOX", fuelName="LH2")
    for c, fz in (("frozen", 1), ("equilibrium", 0)):
        p = r[c]["performance"]
        isp_1d = p["Isp_vac_s"] / p["loss_stack"]["eta_geometric"]
        assert isp_1d == pytest.approx(cea.get_Isp(5e6 / 6894.757, 6.0, 40.0, frozen=fz,
                                                   frozenAtThroat=fz), rel=2e-3)
        assert 0.97 < p["loss_stack"]["eta_geometric"] < 1.0
    isp = {c: r[c]["performance"]["Isp_vac_s"] for c in r}
    assert isp["frozen"] < isp["kinetic"] < isp["equilibrium"]
    k = r["kinetic"]
    assert 0.9 < k["chemistry"]["eta_kinetic"] < 1.0
    assert k["performance"]["thrust_vac_N"] == pytest.approx(20e3, rel=2e-3)  # re-sized throat


@pytest.mark.slow
def test_engine_rp1_kinetic_surrogate():
    """LOX/RP-1 kinetic via the n-dodecane surrogate: bracketed, closer to equilibrium when large."""
    pytest.importorskip("rocketcea")
    pytest.importorskip("cantera")
    kw = dict(pa=0.0, area_ratio=25.0, propellants=("LOX", "RP1", 2.6), friction=False, chemistry="kinetic")
    big, small = design_engine(50e3, 7e6, **kw), design_engine(2e3, 1e6, **kw)
    assert 0.98 < big["chemistry"]["eta_kinetic"] < 1.0
    assert 0.9 < small["chemistry"]["eta_kinetic"] < big["chemistry"]["eta_kinetic"]


def test_engine_friction_and_uncertainty_budget():
    """Friction loss lowers Isp but the re-sized throat holds the thrust; budget is RSS of parts."""
    kw = dict(gas=G, Tc=3300.0, area_ratio=30.0, pa=0.0)
    e0 = design_engine(50e3, 7e6, friction=False, **kw)
    e = design_engine(50e3, 7e6, uncertainty=True, **kw)
    p0, p = e0["performance"], e["performance"]
    assert 0.005 < e["delta_cf_friction"] / p0["Cf_vac"] < 0.04
    assert p["Isp_vac_s"] < p0["Isp_vac_s"] and e["throat_radius"] > e0["throat_radius"]
    assert p["thrust_vac_N"] == pytest.approx(50e3, rel=2e-3)
    u = e["isp_uncertainty"]
    assert u["discretisation_s"] > 0 and u["friction_s"] > 0 and np.isnan(u["chemistry_s"])
    assert u["total_s"] == pytest.approx(np.hypot(u["discretisation_s"], u["friction_s"]))
