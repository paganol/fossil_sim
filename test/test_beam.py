from dataclasses import replace

import healpy as hp
import numpy as np
import pytest
from scipy.integrate import quad
from scipy.special import eval_legendre

from fossil_sim.beam import beam_solid_angle_sr, beam_window
from fossil_sim.input_sky import dipole_beam_factor, static_sky_cache_key
from fossil_sim.instrument import etendue_m2_sr


def test_solid_angles():
    sigma = np.deg2rad(1.6) / np.sqrt(8 * np.log(2))
    assert beam_solid_angle_sr(1.6) == pytest.approx(2 * np.pi * sigma**2)
    alpha = np.deg2rad(3.0) / 2
    # small angles: the cylinder area π α²
    assert beam_solid_angle_sr(3.0, "top_hat") == pytest.approx(
        np.pi * alpha**2, rel=2e-4
    )


def test_gaussian_window_is_healpy():
    np.testing.assert_array_equal(
        beam_window(1.6, 50), hp.gauss_beam(np.deg2rad(1.6), lmax=50)
    )


@pytest.mark.parametrize("ell", [0, 1, 2, 37, 200, 383])
def test_top_hat_window_is_the_legendre_transform(ell):
    alpha = np.deg2rad(3.0) / 2
    expected = quad(
        lambda t: eval_legendre(ell, np.cos(t)) * np.sin(t), 0, alpha, limit=500
    )[0] / (1 - np.cos(alpha))
    assert beam_window(3.0, 383, "top_hat")[ell] == pytest.approx(expected, abs=1e-10)


def test_top_hat_dipole_factor():
    alpha = np.deg2rad(3.0) / 2
    assert dipole_beam_factor(3.0, "top_hat") == pytest.approx((1 + np.cos(alpha)) / 2)


def test_unknown_shape_is_rejected():
    with pytest.raises(ValueError):
        beam_solid_angle_sr(1.6, "airy")
    with pytest.raises(ValueError):
        beam_window(1.6, 10, "airy")


def test_etendue_follows_the_beam_shape(config):
    gaussian = replace(
        config.instrument.optics,
        aperture_diameter_m=0.4,
        beam_fwhm_deg=1.6,
        beam_shape="gaussian",
    )
    top_hat = replace(gaussian, beam_fwhm_deg=3.0, beam_shape="top_hat")
    assert etendue_m2_sr(gaussian) * 1e4 == pytest.approx(1.110, abs=1e-3)
    # D = 40 cm and a 3° cylinder: π(0.2)² × π(1.5°)²
    assert etendue_m2_sr(top_hat) * 1e4 == pytest.approx(2.706, abs=1e-3)


def test_static_sky_key_keeps_gaussian_caches(config):
    freq = np.array([100.0, 200.0])
    gaussian = static_sky_cache_key(config.static_sky, freq, 1.6)
    assert static_sky_cache_key(config.static_sky, freq, 1.6, "gaussian") == gaussian
    assert static_sky_cache_key(config.static_sky, freq, 1.6, "top_hat") != gaussian
