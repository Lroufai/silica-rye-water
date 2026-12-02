import numpy as np
import pytest

from pdi import PARAMS, PDI, H_WILT, field_capacity_head
from richards import feddes_alpha, rho_factor, run, uptake, roots


@pytest.fixture(scope="module")
def soils():
    return {k: PDI(**p) for k, p in PARAMS.items()}


def test_retention_and_conductivity_shapes(soils):
    psi = np.logspace(0, 4, 200)
    for k, s in soils.items():
        th = s.theta_h(-psi)
        K = s.K_h(-psi)
        assert s.theta_h(-1e-3) == pytest.approx(PARAMS[k]["theta_s"], abs=1e-3)
        assert np.all(np.diff(th) <= 1e-12)
        assert np.all(np.diff(K) <= 0)
        assert s.K_h(-1e-3) == pytest.approx(PARAMS[k]["ks"], rel=0.02)


def test_published_plant_available_water(soils):
    """Zarebanadkouki et al. (2022): +21 % (1 % Aerosil 300) and +99 % (5 %) over the control."""
    paw = {}
    for k, s in soils.items():
        paw[k] = s.theta_h(-field_capacity_head(**PARAMS[k])) - s.theta_h(-H_WILT)
    assert paw["1 % Aerosil 300"] / paw["Control"] == pytest.approx(1.21, abs=0.02)
    assert paw["5 % Aerosil 300"] / paw["Control"] == pytest.approx(1.99, abs=0.03)


def test_rho_matches_steady_rate_derivation():
    """Steady-rate radial flow to a root: S = 4 (M - M0) / (r0^2 - a^2 rm^2 + 2 rm^2 ln(a rm / r0)) up to O(r0^2)."""
    L = np.array([0.5, 1.0, 3.0])
    r0, a = 0.015, 0.53
    rm = 1 / np.sqrt(np.pi * L)
    derived = 4 / (r0 ** 2 - a ** 2 * rm ** 2 + 2 * rm ** 2 * np.log(a * rm / r0))
    assert np.allclose(rho_factor(L, r0, a), derived, rtol=0.01)


def test_feddes_function():
    h = np.array([-100.0, -600.0, -8300.0, -16000.0])
    a = feddes_alpha(h, tp=0.4)                  # h3 = -600 cm at Tp = 0.4 cm/d
    assert a[0] == 1 and a[1] == pytest.approx(1) and a[2] == pytest.approx(0.5, abs=1e-3) and a[3] == 0


def test_flux_uptake_meets_demand_in_wet_soil(soils):
    depth = np.arange(100) + 0.5
    L = roots(depth)
    S = uptake("flux", soils["Control"], np.full(100, -80.0), 0.4, L, rho_factor(L))
    assert np.sum(S) == pytest.approx(0.4, rel=1e-6)


@pytest.mark.parametrize("model", ["feddes", "flux"])
def test_water_balance(soils, model):
    r = run(soils["1 % Aerosil 300"], model, days=5.0)
    assert abs(r["balance_error"]) < 1e-4
