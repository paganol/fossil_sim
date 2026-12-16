"""Beam of the telescopes: solid angle and window function.

Two azimuthally symmetric shapes (``instrument.optics.beam_shape``), both set by the
width ``instrument.optics.beam_fwhm_deg``:

- ``"gaussian"``: FWHM θ, σ = θ / √(8 ln 2);
- ``"top_hat"``: uniform response within α = θ / 2 of the axis (a cylinder
  of full width θ, which is also its FWHM), a closer model of a multimode
  beam.
"""

import healpy as hp
import numpy as np


def _sigma_rad(fwhm_deg: float) -> float:
    return np.deg2rad(fwhm_deg) / np.sqrt(8 * np.log(2))


def beam_solid_angle_sr(fwhm_deg: float, shape: str = "gaussian") -> float:
    """Solid angle of the beam normalised to 1 on axis, sr.

    2πσ² (Gaussian) or 2π(1 − cos α) (top-hat).

    >>> round(beam_solid_angle_sr(1.6) * 1e4, 3), round(beam_solid_angle_sr(3.0, "top_hat") * 1e4, 3)
    (8.836, 21.531)
    """
    if shape == "gaussian":
        return float(2 * np.pi * _sigma_rad(fwhm_deg) ** 2)
    if shape == "top_hat":
        return float(2 * np.pi * (1 - np.cos(np.deg2rad(fwhm_deg) / 2)))
    raise ValueError(f"unknown beam shape {shape!r}")


def beam_window(fwhm_deg: float, lmax: int, shape: str = "gaussian") -> np.ndarray:
    """Window function b_ℓ, ℓ = 0 … lmax, with b₀ = 1.

    Gaussian: ``healpy.gauss_beam``. Top-hat of half-width α, x = cos α:
    b_ℓ = [P_{ℓ−1}(x) − P_{ℓ+1}(x)] / [(2ℓ + 1)(1 − x)], with P₋₁ = 1;
    b₁ = (1 + x) / 2. Unlike the Gaussian it decays only as ℓ^(−3/2), with
    sign changes, so a finite lmax truncates it.

    >>> round(float(beam_window(3.0, 1, "top_hat")[1]), 8)
    0.99982866
    """
    if shape == "gaussian":
        return hp.gauss_beam(np.deg2rad(fwhm_deg), lmax=lmax)
    if shape != "top_hat":
        raise ValueError(f"unknown beam shape {shape!r}")
    x = np.cos(np.deg2rad(fwhm_deg) / 2)
    # Legendre P_0 … P_{lmax+1}(x) by upward recurrence (stable for |x| <= 1)
    legendre = np.empty(lmax + 2)
    legendre[0], legendre[1] = 1.0, x
    for ell in range(1, lmax + 1):
        legendre[ell + 1] = (
            (2 * ell + 1) * x * legendre[ell] - ell * legendre[ell - 1]
        ) / (ell + 1)
    ell = np.arange(lmax + 1)
    previous = np.concatenate(([1.0], legendre[:lmax]))  # P_{ℓ−1}, P₋₁ = 1
    return (previous - legendre[1:]) / ((2 * ell + 1) * (1 - x))
