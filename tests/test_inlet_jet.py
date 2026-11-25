import numpy as np
import pytest

from rockmoc.inlet import _A, design_inlet, inlet_off_design, kantrowitz_limit
from rockmoc.jet import jet_estimates, jet_map, reflection_regime
from rockmoc.shocks import cone_shock, normal_shock, oblique_shock


def test_shocks_vs_tables():
    assert normal_shock(2.0)["p02_p01"] == pytest.approx(0.7209, abs=1e-4)
    assert np.degrees(oblique_shock(2.0, np.radians(10))["beta"]) == pytest.approx(39.31, abs=0.02)
    assert np.degrees(cone_shock(2.0, np.radians(10))["beta"]) == pytest.approx(
        31.2, abs=0.1
    )  # NACA 1135


@pytest.mark.parametrize("axisym", [False, True])
def test_inlet_design_and_off_design(axisym):
    r = design_inlet(3.0, n_ext=2, axisym=axisym)
    pi = np.prod([s["p02_p01"] for s in r.shocks])
    if not axisym:  # planar mass balance capture → entry
        assert r.h_capture / _A(3.0, 1.4) == pytest.approx(
            pi * r.h_entry / _A(r.M_entry, 1.4), rel=1e-9
        )
    assert r.self_starts and 1 / r.contraction >= kantrowitz_limit(r.M_entry) * (1 - 1e-6)
    d = inlet_off_design(r, 3.0)
    assert (
        d["mass_ratio"] == pytest.approx(1.0)
        and d["started"]
        and d["Cd_add"] == pytest.approx(0.0, abs=1e-9)
    )
    lo = inlet_off_design(r, 2.5)
    assert lo["mass_ratio"] < 1 and lo["Cd_add"] > 0


def test_reflection_and_jet():
    rr = reflection_regime(3.0, np.radians(15))
    assert np.degrees(rr["theta_vN"]) == pytest.approx(19.6, abs=0.3) and rr["regime"] == "RR"
    e = jet_estimates(5.5, 1.5)
    m = jet_map(5.5, 1.5, nx=120, nr=36, L=6, R=2.5, n_flow=2.5)
    assert m["cell_L"][0] == pytest.approx(e["Ls_De"], rel=0.15)  # Prandtl–Pack


def test_inlet_viscous_and_characteristic():
    from rockmoc.inlet import inlet_characteristic, korkegi, shock_train_length

    assert korkegi(2.0, 2.3) and not korkegi(2.0, 2.1)
    assert 0 < shock_train_length(1.5, 0.05, 5e-4, 1e4) < 1.0
    r = design_inlet(3.0, n_ext=2)
    assert 0 < r.extra["dstar_throat"][0] < 0.1 * r.h_throat
    assert r.extra["h_throat_geo"] > r.h_throat
    rb = design_inlet(3.0, n_ext=2, bleed={"pr": 0.3})
    assert 0 < rb.extra["bleed_fraction"] < 0.15 and sum(rb.extra["dstar_throat"]) < sum(
        r.extra["dstar_throat"]
    )
    c = inlet_characteristic(r)
    assert (
        c["mass_ratio"].max() <= 1 + 1e-9
        and c["recovery"].max() <= c["critical"][1] + 1e-9
        and c["buzz"].any()
    )


def test_gci():
    from rockmoc.jet import gci

    g = gci(1.0 + 0.01, 1.0 + 0.04, 1.0 + 0.16, 2.0)  # 2nd-order sequence
    assert g["p"] == pytest.approx(2.0) and g["f_extrap"] == pytest.approx(1.0)
