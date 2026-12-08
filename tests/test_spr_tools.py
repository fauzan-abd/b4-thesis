"""Sanity checks against analytic results. Run: python -m pytest -q (from the repository root)."""
import sys, os
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from spr_tools import reflectance_p, resonance_angle, kk_n_pv, kk_n_simpson_masked, n_bk7


def test_single_interface_matches_fresnel():
    n1, n2, lam = 1.5, 1.0 + 0.0j, 633e-9
    th = np.array([10.0, 30.0, 40.0])
    t = np.radians(th); ct = np.cos(t); st = np.sin(t)
    ct2 = np.sqrt(1 - (n1 / n2 * st) ** 2 + 0j)
    rp = (n2 * ct - n1 * ct2) / (n2 * ct + n1 * ct2)
    assert np.allclose(reflectance_p(th, lam, n1, [], n2), np.abs(rp) ** 2)


def test_zero_thickness_layer_has_no_effect():
    th = np.linspace(30, 80, 11)
    a = reflectance_p(th, 633e-9, 1.51, [(0.2 + 3j, 0.0)], 1.0)
    b = reflectance_p(th, 633e-9, 1.51, [], 1.0)
    assert np.allclose(a, b)


def test_thick_metal_resonance_near_spp_wavevector():
    # thick Au-like metal on air: resonance kx ~ Re k_spp = k0 sqrt(eps eps_d / (eps + eps_d))
    lam, n_m, n_p = 633e-9, 0.2 + 3.4j, 1.515
    eps = n_m ** 2
    kspp = np.sqrt(eps / (eps + 1)).real
    th, _ = resonance_angle(lam, n_p, [(n_m, 50e-9)])
    assert abs(n_p * np.sin(np.radians(th)) - kspp) < 0.01


def test_bk7_reference_values():
    assert abs(n_bk7(587.6e-9) - 1.5168) < 2e-4


def lorentz_nk(E, E0=3.0, G=0.5, f=4.0):
    eps = 1 + f / (E0 ** 2 - E ** 2 - 1j * G * E)
    nk = np.sqrt(eps)
    return nk.real, nk.imag


def test_kk_pv_recovers_lorentz_oscillator():
    E = np.linspace(1e-3, 60, 6000)
    n, k = lorentz_nk(E)
    n_kk = kk_n_pv(E, k)
    sel = (E > 1) & (E < 5)
    assert np.nanmax(np.abs(n_kk[sel] - n[sel])) < 0.01
