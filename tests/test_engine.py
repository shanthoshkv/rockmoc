import numpy as np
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
