import numpy as np
import pytest

from rockmoc.jet import jet_estimates, jet_map, reflection_regime
from rockmoc.shocks import cone_shock, normal_shock, oblique_shock


def test_shocks_vs_tables():
    assert normal_shock(2.0)["p02_p01"] == pytest.approx(0.7209, abs=1e-4)
    assert np.degrees(oblique_shock(2.0, np.radians(10))["beta"]) == pytest.approx(39.31, abs=0.02)
    assert np.degrees(cone_shock(2.0, np.radians(10))["beta"]) == pytest.approx(
        31.2, abs=0.1
    )  # NACA 1135


def test_reflection_and_jet():
    rr = reflection_regime(3.0, np.radians(15))
    assert np.degrees(rr["theta_vN"]) == pytest.approx(19.6, abs=0.3) and rr["regime"] == "RR"
    e = jet_estimates(5.5, 1.5)
    m = jet_map(5.5, 1.5, nx=120, nr=36, L=6, R=2.5, n_flow=2.5)
    assert m["cell_L"][0] == pytest.approx(e["Ls_De"], rel=0.15)  # Prandtl–Pack


def test_gci():
    from rockmoc.jet import gci

    g = gci(1.0 + 0.01, 1.0 + 0.04, 1.0 + 0.16, 2.0)  # 2nd-order sequence
    assert g["p"] == pytest.approx(2.0) and g["f_extrap"] == pytest.approx(1.0)
