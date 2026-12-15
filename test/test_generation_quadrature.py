"""Quadrature of the IFG frequency integral: midpoint sum and cubic (Filon-type)."""

from dataclasses import replace

import numpy as np
import pytest

from fossil_sim.config import config_from_dict
from fossil_sim.ifg import (
    differential_spectrum_solver,
    midpoint_generation_weights,
    modulation_matrix,
)
from fossil_sim.instrument import (
    detector_units,
    frequency_grid_ghz,
    generation_frequency_grid_ghz,
    generation_mask,
)
from fossil_sim.simulation import SignalModel, build_ifg_table
from fossil_sim.spectra import blackbody_mjy_sr

MAX_GHZ = 3825.0


@pytest.fixture(scope="session")
def config(harmonic_grid_config):
    """IFG machinery tests run on the 15 GHz-harmonic grid (conftest)."""
    return harmonic_grid_config


def quadrature_config(config, quadrature, step, edge_width_ghz=0.0, **response):
    return replace(
        config,
        static_sky=replace(config.static_sky, models=()),
        zodi=replace(config.zodi, enabled=False),
        noise=replace(config.noise, enabled=False),
        instrument=replace(config.instrument, band_edge_width_ghz=edge_width_ghz),
        response=replace(config.response, **response),
        ifg=replace(
            config.ifg,
            simulate=True,
            sky_variation=False,
            generation_freq_step_ghz=step,
            generation_freq_max_ghz=MAX_GHZ,
            generation_quadrature=quadrature,
        ),
    )


def du_weights(cfg, du_index=1):
    """Grid, DU and quadrature of one DU (default HF-L), true response."""
    model = SignalModel(cfg, None)
    du = model.dus[du_index]
    return model, du, model.generation_weights[du.name]


def exact_integrals(cfg, model, du, spectrum):
    """∫ f S dν and ∫ f S cos(2πνx/c) dν by composite Gauss–Legendre on analytic S.

    Independent of the quadrature under test: no grid, panels of 0.25 GHz
    bounded by the edge ends and the gain steps.
    """
    width_ghz = cfg.instrument.band_edge_width_ghz
    lo, hi = du.support_ghz(width_ghz)
    bins = model.freq_ghz[du.band_mask(model.freq_ghz)]
    boundaries = (bins[1:] + bins[:-1]) / 2
    cuts = np.unique(
        np.concatenate(
            [
                np.arange(lo, hi, 0.25),
                [hi],
                du.transmission_breaks_ghz(width_ghz),
                boundaries,
            ]
        )
    )
    cuts = cuts[(cuts >= lo) & (cuts <= hi)]
    g, wg = np.polynomial.legendre.leggauss(12)
    centre, half = (cuts[1:] + cuts[:-1]) / 2, np.diff(cuts) / 2
    nu = (centre[:, None] + half[:, None] * g).ravel()
    gain = model.response.gain[du.name][np.searchsorted(boundaries, nu)]
    w = (
        (half[:, None] * wg).ravel()
        * du.transmission(nu, width_ghz)
        * gain
        * spectrum(nu)
    )
    return w.sum(), modulation_matrix(nu, model.opd_m) @ w


def test_midpoint_weights_are_the_sum(config):
    cfg = quadrature_config(config, "midpoint", 5.0, edge_width_ghz=30.0, gain_rms=0.05)
    model, du, weights = du_weights(cfg)
    grid = model.sky_freq_ghz
    t = du.transmission(grid, 30.0)
    f = 5.0 * t[t > 0] * model.ifg_response.gain[du.name]
    np.testing.assert_allclose(weights.unmodulated, f, rtol=1e-15)
    np.testing.assert_allclose(
        weights.modulated, modulation_matrix(grid[t > 0], model.opd_m) * f, rtol=1e-15
    )
    # and the per-call default of du_interferograms / static_basis_interferograms
    default = midpoint_generation_weights(
        grid, du, model.opd_m, gain=model.ifg_response.gain[du.name], transmission=t
    )
    np.testing.assert_array_equal(default.modulated, weights.modulated)


@pytest.mark.parametrize("edge_width_ghz", [0.0, 30.0])
def test_cubic_weights_are_exact_for_cubic_spectra(config, edge_width_ghz):
    """Cubic interpolation is exact on a cubic, so only rounding remains,
    whatever the edges and with a gain that steps between the bins."""
    cfg = quadrature_config(
        config, "cubic", 15.0, edge_width_ghz=edge_width_ghz, gain_rms=0.05
    )
    model, du, weights = du_weights(cfg)

    def spectrum(nu):
        u = nu / 1000.0
        return 3.0 - 2.0 * u + 1.5 * u**2 - 0.4 * u**3

    unmodulated, modulated = exact_integrals(cfg, model, du, spectrum)
    nodes = model.sky_freq_ghz[weights.band]
    assert weights.unmodulated @ spectrum(nodes) == pytest.approx(
        unmodulated, rel=1e-12
    )
    np.testing.assert_allclose(
        weights.modulated @ spectrum(nodes), modulated, rtol=0, atol=1e-11 * unmodulated
    )


def fitted_error(config, quadrature, step, spectrum, edge_width_ghz=0.0):
    """Max error on the fitted HF bins of S through the quadrature, relative to max S."""
    cfg = quadrature_config(config, quadrature, step, edge_width_ghz=edge_width_ghz)
    model, du, weights = du_weights(cfg)
    solver = differential_spectrum_solver(model.freq_ghz, du, model.opd_m)
    nodes = model.sky_freq_ghz[weights.band]
    exact = solver @ exact_integrals(cfg, model, du, spectrum)[1]
    approx = solver @ (weights.modulated @ spectrum(nodes))
    return np.abs(approx - exact).max() / spectrum(model.freq_ghz).max()


def dust(nu):
    return (
        (nu / 2000.0) ** 1.55
        * blackbody_mjy_sr(nu, 19.6)
        / blackbody_mjy_sr(2000.0, 19.6)
    )


def test_cubic_quadrature_converges_fast_and_beats_the_midpoint_sum(config):
    """Smooth dust spectrum, top-hat band: the midpoint error falls as Δν (the
    cells of the band-edge points overhang the edges by Δν / 2), the cubic
    one as Δν⁴, far below it with fewer points."""
    midpoint = {s: fitted_error(config, "midpoint", s, dust) for s in (1.0, 0.5)}
    cubic = {s: fitted_error(config, "cubic", s, dust) for s in (15.0, 5.0)}
    assert 1.6 < midpoint[1.0] / midpoint[0.5] < 2.5  # first order
    assert cubic[15.0] / cubic[5.0] > 3.0**3.5  # fourth order
    assert cubic[15.0] < 1e-3 * midpoint[0.5]
    assert cubic[5.0] < 1e-9
    # cosine edges: the transmission is in the weights, still fourth order
    tapered = {s: fitted_error(config, "cubic", s, dust, 0.1) for s in (15.0, 5.0)}
    assert tapered[15.0] / tapered[5.0] > 3.0**3.5 and tapered[5.0] < 1e-9


def test_cubic_is_the_default_and_needs_a_generation_grid(config):
    """Without a generation grid (the instrument grid, IFGs on the fit basis)
    the default cubic quadrature falls back to the sum, unchanged results."""
    assert config.ifg.generation_quadrature == "cubic"
    cfg = replace(config, ifg=replace(config.ifg, simulate=True))
    model, _, weights = du_weights(cfg)
    np.testing.assert_array_equal(model.sky_freq_ghz, model.freq_ghz)
    explicit = replace(cfg, ifg=replace(cfg.ifg, generation_quadrature="midpoint"))
    _, _, midpoint = du_weights(explicit)
    np.testing.assert_array_equal(weights.modulated, midpoint.modulated)


def test_cubic_generation_grid(config):
    cfg = quadrature_config(config, "cubic", 15.0, edge_width_ghz=30.0)
    grid = generation_frequency_grid_ghz(cfg)
    np.testing.assert_allclose(np.diff(grid), 15.0)
    inst = cfg.instrument
    hi = inst.band_max_ghz + 15.0
    # one point beyond the top of the transmitted band, not two; at the
    # bottom (15 GHz) the grid stops there (one-sided stencil)
    assert grid[-1] - 15.0 <= hi + 15.0 < grid[-1] + 15.0
    assert grid[0] == 15.0
    for du in detector_units(inst):
        used = grid[generation_mask(cfg, du, grid)]
        a, b = du.support_ghz(0.1)
        assert used[0] <= a and used[-1] > b + 15.0 - 1e-9
        assert np.all(np.diff(used) == pytest.approx(15.0))
        if du.band_min_ghz > inst.band_min_ghz:  # HF: centred at both ends
            assert used[0] < a - 15.0 + 1e-9
    # the bin centres need not be grid points (30 + 15 k vs 15 k: they are
    # here; 9 GHz is not a divisor of the bins and is allowed with cubic)
    nine = quadrature_config(config, "cubic", 9.0)
    assert not np.all(
        np.isin(frequency_grid_ghz(inst), generation_frequency_grid_ghz(nine))
    )


@pytest.mark.parametrize(
    "ifg",
    [
        {"generation_quadrature": "simpson"},
        {
            "generation_quadrature": "cubic",
            "generation_freq_step_ghz": 9.0,
        },  # max missing
        # the grid must reach 2010 GHz, above the 2000 GHz edge
        {
            "generation_quadrature": "cubic",
            "generation_freq_step_ghz": 15.0,
            "generation_freq_max_ghz": 2005.0,
        },
        # midpoint keeps the bin centres among the grid points
        {
            "generation_freq_step_ghz": 9.0,
            "generation_freq_max_ghz": 3825.0,
            "generation_quadrature": "midpoint",
        },
    ],
)
def test_invalid_quadrature_settings(config, ifg):
    values = config.to_dict()
    values["ifg"].update(simulate=True, **ifg)
    with pytest.raises(ValueError):
        config_from_dict(values)


@pytest.fixture(scope="module")
def table(config, orbit):
    table = build_ifg_table(config, orbit, 0)
    return np.concatenate([table[90:110], table[8580:8600]])  # B10 and B01


def test_cubic_simulation_converges(config, orbit, table):
    """End to end (Isotropic backgrounds, BBIR, gain and offset): the cubic
    quadrature on a 15 GHz grid agrees with a 5 GHz one far better than the
    3 GHz midpoint sum does."""
    response = {
        "gain": (1.02, 0.97, 1.05, 0.99),
        "gain_rms": 0.01,
        "offset_emissivity": (1e-3, -2e-3, -1e-3, 5e-4),
    }

    def estimate(quadrature, step):
        cfg = quadrature_config(
            config, quadrature, step, edge_width_ghz=30.0, **response
        )
        return SignalModel(cfg, orbit).compute(table)[1]

    reference = estimate("cubic", 5.0)
    scale = np.abs(reference).max(axis=0)
    cubic = np.abs(estimate("cubic", 15.0) - reference).max(axis=0) / scale
    midpoint = np.abs(estimate("midpoint", 3.0) - reference).max(axis=0) / scale
    assert cubic.max() < 1e-6
    assert cubic.max() < 1e-2 * midpoint.max()
