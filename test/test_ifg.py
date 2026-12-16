import numpy as np
import pytest

from fossil_sim.config import cubic_stencil_range
from fossil_sim.ifg import (
    _interpolated_modulation,
    apodization_line_shape,
    apodization_window,
    cubic_generation_weights,
    differential_spectrum,
    differential_spectrum_solver,
    du_interferograms,
    fit_frequencies_ghz,
    interferogram,
    mirror_positions_m,
    modulation_matrix,
    nyquist_frequency_ghz,
    opd_samples_m,
    sample_weights,
)
from fossil_sim.instrument import detector_units, frequency_grid_ghz
from fossil_sim.spectra import blackbody_mjy_sr, y_distortion_mjy_sr


@pytest.fixture(scope="session")
def config(harmonic_grid_config):
    """IFG machinery tests run on the 15 GHz-harmonic grid (conftest)."""
    return harmonic_grid_config


def test_y_distortion_null_at_217_ghz(config):
    t_cmb_k = config.sky.t_cmb_k
    freq_ghz = np.array([150.0, 217.5, 300.0])
    delta = y_distortion_mjy_sr(freq_ghz, 1e-6, t_cmb_k)
    assert delta[0] < 0 < delta[2]
    assert abs(delta[1]) < 1e-3 * abs(delta[0])


def test_ifg_round_trip_and_output_signs(config):
    t_cmb_k = config.sky.t_cmb_k
    freq_ghz = frequency_grid_ghz(config.instrument.spectral)
    delta_m = opd_samples_m(config.instrument)
    sky = blackbody_mjy_sr(freq_ghz, t_cmb_k) + y_distortion_mjy_sr(
        freq_ghz, 1e-5, t_cmb_k
    )
    bbir = blackbody_mjy_sr(freq_ghz, 2.725)
    dus = {du.name: du for du in detector_units(config.instrument.spectral)}
    for name in ("LF-L", "HF-R"):
        du = dus[name]
        ifg = interferogram(freq_ghz, sky, bbir, du, delta_m)
        recovered = differential_spectrum(freq_ghz, ifg, du, delta_m)
        mask = du.band_mask(freq_ghz)
        expected = du.output_sign * (sky - bbir)
        assert np.allclose(recovered[mask], expected[mask], rtol=0, atol=1e-6)
        assert np.all(np.isnan(recovered[~mask]))
    # L and R modulated parts are opposite
    ifg_l = interferogram(freq_ghz, sky, bbir, dus["LF-L"], delta_m)
    ifg_r = interferogram(freq_ghz, sky, bbir, dus["LF-R"], delta_m)
    total = ifg_l + ifg_r
    assert np.allclose(total, total[0], rtol=1e-12)


def test_mirror_positions_follow_opd_factor(config):
    # Step2 formula cos(4π ν δ / c): δ_max = c / (4 Δν) = 5 mm for 15 GHz bins
    assert np.max(mirror_positions_m(config.instrument)) == pytest.approx(
        299792458.0 / (4 * 15e9), rel=1e-12
    )
    assert np.allclose(
        mirror_positions_m(config.instrument) * 2, opd_samples_m(config.instrument)
    )


@pytest.mark.parametrize("frequency_ghz", [100.0, 300.0])
def test_single_bin_interferogram_uses_explicit_width(config, frequency_ghz):
    freq_ghz = np.array([frequency_ghz])
    du = next(
        du
        for du in detector_units(config.instrument.spectral)
        if du.band_mask(freq_ghz)[0]
    )
    opd_m = opd_samples_m(config.instrument)
    sky, bbir = np.array([10.0]), np.array([3.0])
    width_ghz, efficiency = 15.0, 0.25
    ifg = interferogram(
        freq_ghz, sky, bbir, du, opd_m, efficiency, freq_step_ghz=width_ghz
    )
    from fossil_sim.constants import C_LIGHT_M_S

    expected = (
        efficiency
        * width_ghz
        * (13.0 + 7.0 * np.cos(2 * np.pi * frequency_ghz * 1e9 * opd_m / C_LIGHT_M_S))
    )
    np.testing.assert_allclose(ifg, expected, atol=1e-12)
    recovered = differential_spectrum(
        freq_ghz, ifg, du, opd_m, efficiency, freq_step_ghz=width_ghz
    )
    np.testing.assert_allclose(recovered, [7.0], atol=1e-12)
    with pytest.raises(ValueError, match="freq_step_ghz is required"):
        interferogram(freq_ghz, sky, bbir, du, opd_m)


@pytest.mark.parametrize("width_ghz", [np.nan, 10.0])
def test_explicit_width_must_match_grid(config, width_ghz):
    freq_ghz = frequency_grid_ghz(config.instrument.spectral)
    du = detector_units(config.instrument.spectral)[0]
    opd_m = opd_samples_m(config.instrument)
    port = np.ones(freq_ghz.size)
    with pytest.raises(ValueError, match="freq_step_ghz"):
        interferogram(freq_ghz, port, port, du, opd_m, freq_step_ghz=width_ghz)


def test_single_bin_rejects_nan_width(config):
    freq_ghz = np.array([300.0])
    du = detector_units(config.instrument.spectral)[1]
    with pytest.raises(ValueError, match="freq_step_ghz"):
        interferogram(
            freq_ghz,
            np.ones(1),
            np.ones(1),
            du,
            opd_samples_m(config.instrument),
            freq_step_ghz=np.nan,
        )


@pytest.mark.parametrize(
    "fmin, fmax, step, size", [(1.0, 1.3, 0.1, 3), (30.0, 2000.0, 15.0, 132)]
)
def test_frequency_grid_excludes_maximum(config, fmin, fmax, step, size):
    from dataclasses import replace

    inst = replace(
        config.instrument.spectral,
        freq_min_ghz=fmin,
        freq_max_ghz=fmax,
        freq_step_ghz=step,
    )
    grid = frequency_grid_ghz(inst)
    assert grid.size == size
    assert grid[-1] < fmax
    np.testing.assert_allclose(grid, fmin + step * np.arange(size), rtol=0, atol=0)


@pytest.mark.parametrize("zeros", [False, True])
def test_interpolated_modulation_equals_the_direct_product(zeros):
    """Grouped and constant-window shortcuts equal the product on every window point."""
    rng = np.random.default_rng(1)
    n_ifg, n_freq, n_samples, grid = 12, 40, 64, 8
    weights = sample_weights(n_samples, grid)
    if zeros:  # rows starting or ending with an exact zero form their own groups
        weights[3, np.flatnonzero(weights[3])[0]] = 0.0
        weights[10, np.flatnonzero(weights[10])[-1]] = 0.0
    difference = rng.standard_normal((n_ifg, grid + 3, n_freq))
    difference[::3] = difference[::3, :1]  # constant windows
    modulation = rng.standard_normal((n_samples, n_freq))
    direct = np.einsum("jw,iwk,jk->ij", weights, difference, modulation)
    detected = _interpolated_modulation(difference, modulation, weights)
    np.testing.assert_allclose(detected, direct, rtol=1e-12, atol=1e-12)
    # flags from the caller; a varying window flagged as varying is always exact
    flags = np.zeros(n_ifg, dtype=bool)
    flags[::6] = True
    given = _interpolated_modulation(difference, modulation, weights, flags)
    np.testing.assert_allclose(given, direct, rtol=1e-12, atol=1e-12)


APODIZED = [
    "norton_beer_weak",
    "norton_beer_medium",
    "norton_beer_strong",
    "hann",
    "triangular",
    "kaiser",
]


def test_apodization_windows():
    u = np.linspace(0.0, 1.0, 11)
    for name in APODIZED:
        window = apodization_window(name, u)
        assert window[0] == pytest.approx(1.0, abs=1e-6)
        assert np.all(np.diff(window) <= 1e-12)
    assert apodization_window("hann", u)[-1] == pytest.approx(0.0, abs=1e-15)
    np.testing.assert_allclose(apodization_window("triangular", u), 1 - u)
    kaiser = apodization_window("kaiser", u, kaiser_beta=9.0)
    assert kaiser[-1] == pytest.approx(1 / np.i0(9.0))
    np.testing.assert_allclose(apodization_window("kaiser", u, 1e-4), 1, atol=1e-8)
    assert apodization_window("norton_beer_weak", u)[-1] == pytest.approx(0.384093)
    assert np.all(apodization_window("none", u) == 1)
    with pytest.raises(ValueError, match="unknown apodization"):
        apodization_window("boxcar", u)


@pytest.mark.parametrize("name", APODIZED)
def test_apodized_fit_keeps_smooth_level_and_rejects_constant(config, name):
    freq_ghz = frequency_grid_ghz(config.instrument.spectral)
    opd_m = opd_samples_m(config.instrument)
    du = detector_units(config.instrument.spectral)[1]
    solver = differential_spectrum_solver(freq_ghz, du, opd_m, apodization=name)
    # the rows still annihilate a constant (unmodulated term)
    assert np.abs(solver @ np.ones(opd_m.size)).max() < 1e-12
    flat = np.full(freq_ghz.size, 5.0)
    ifg = interferogram(freq_ghz, flat, np.zeros(freq_ghz.size), du, opd_m)
    recovered = differential_spectrum(freq_ghz, ifg, du, opd_m, apodization=name)
    band = recovered[du.band_mask(freq_ghz)]
    # A(0) = 1: a smooth spectrum keeps its level away from the band edges ...
    # (the triangular sinc² decays as 1/ν² with positive sidelobes only: the
    # line-shape area beyond the band edges is missing, about 1 % in mid-band)
    tolerance = 1.2e-2 if name == "triangular" else 1e-3
    assert np.abs(band[10:-10] / 5 - 1).max() < tolerance
    # ... while the line shape of the edge bins reaches beyond the fitted band
    assert band[-1] < 0.9 * 5


@pytest.mark.parametrize("name", APODIZED)
def test_apodized_fit_is_the_line_shape_of_the_input(config, name):
    """The apodized spectrum is the input seen through the line shape ℓ at the
    bin spacing, exactly. Applying A to the least-squares rows instead (the
    sampled cosines are not exactly orthogonal: endpoints included,
    c / (2 x_max) ≠ Δν) leaked the edge bin into every bin with sign (−1)^k,
    a residual of ~2e-3 of a smooth spectrum."""
    freq_ghz = frequency_grid_ghz(config.instrument.spectral)
    opd_m = opd_samples_m(config.instrument)
    du = detector_units(config.instrument.spectral)[1]
    band = du.band_mask(freq_ghz)
    dust = 1e-4 * blackbody_mjy_sr(freq_ghz, 18.0) * (freq_ghz / 353.0) ** 1.5
    ifg = interferogram(freq_ghz, dust, np.zeros(freq_ghz.size), du, opd_m)
    recovered = differential_spectrum(freq_ghz, ifg, du, opd_m, apodization=name)[band]
    # exactly the input seen through the line shape ℓ at the bin spacing
    ell = apodization_line_shape(name, recovered.size)
    k = np.arange(recovered.size)
    smoothed = ell[np.abs(np.subtract.outer(k, k))] @ dust[band]
    np.testing.assert_allclose(recovered, smoothed, rtol=1e-9)


def test_no_apodization_is_the_plain_least_squares(config):
    freq_ghz = frequency_grid_ghz(config.instrument.spectral)
    opd_m = opd_samples_m(config.instrument)
    du = detector_units(config.instrument.spectral)[0]
    design = np.column_stack(
        [
            np.ones(opd_m.size),
            modulation_matrix(freq_ghz[du.band_mask(freq_ghz)], opd_m),
        ]
    )
    solver = differential_spectrum_solver(freq_ghz, du, opd_m, 0.5, apodization="none")
    np.testing.assert_array_equal(solver, np.linalg.pinv(design)[1:] / (15.0 * 0.5))


def test_apodization_trades_resolution_for_sidelobes_and_correlation(config):
    freq_ghz = frequency_grid_ghz(config.instrument.spectral)
    opd_m = opd_samples_m(config.instrument)
    du = detector_units(config.instrument.spectral)[1]
    k = int(np.flatnonzero(freq_ghz[du.band_mask(freq_ghz)] == 1005.0)[0])
    # line shape of bin k: response to a line scanned across ±150 GHz
    nu_ghz = 1005.0 + np.linspace(-150, 150, 3001)
    lines = modulation_matrix(nu_ghz, opd_m)
    result = {}
    for name in ("none", "norton_beer_medium"):
        solver = differential_spectrum_solver(freq_ghz, du, opd_m, apodization=name)
        shape = solver[k] @ lines
        shape /= shape.max()
        cov = solver @ solver.T
        rho = cov[k, k + 1] / np.sqrt(cov[k, k] * cov[k + 1, k + 1])
        fwhm = np.ptp(nu_ghz[shape >= 0.5])
        result[name] = (-shape.min(), fwhm, cov[k, k], rho)
    (side0, fwhm0, var0, rho0), (side1, fwhm1, var1, rho1) = result.values()
    assert side0 > 0.2 and side1 < 0.02  # first (negative) sidelobe
    assert fwhm0 == pytest.approx(18.1, abs=0.3) and fwhm1 > 1.3 * fwhm0
    assert abs(rho0) < 0.01 and rho1 > 0.5  # neighbouring bins correlated
    assert var1 < var0


def test_apodized_noise_matches_solver_propagation(config):
    freq_ghz = frequency_grid_ghz(config.instrument.spectral)
    opd_m = opd_samples_m(config.instrument)
    du = detector_units(config.instrument.spectral)[1]
    solver = differential_spectrum_solver(
        freq_ghz, du, opd_m, apodization="norton_beer_medium"
    )
    samples = np.random.default_rng(1).standard_normal((20000, opd_m.size))
    spectra = samples @ solver.T
    expected = np.sqrt((solver**2).sum(axis=1))
    np.testing.assert_allclose(spectra.std(axis=0), expected, rtol=0.03)


def test_triangular_line_shape_is_sinc_squared(config):
    """FWHM 1.772 c / (2 x_max) (26.6 GHz at baseline), sidelobes never negative."""
    freq_ghz = frequency_grid_ghz(config.instrument.spectral)
    opd_m = opd_samples_m(config.instrument)
    du = detector_units(config.instrument.spectral)[1]
    k = int(np.flatnonzero(freq_ghz[du.band_mask(freq_ghz)] == 1005.0)[0])
    nu_ghz = 1005.0 + np.linspace(-150, 150, 3001)
    solver = differential_spectrum_solver(freq_ghz, du, opd_m, apodization="triangular")
    shape = solver[k] @ modulation_matrix(nu_ghz, opd_m)
    shape /= shape.max()
    step_ghz = 299792458.0 / (2 * opd_m.max()) / 1e9
    # discrete samples: within one percent of the continuous 1.772
    assert np.ptp(nu_ghz[shape >= 0.5]) == pytest.approx(1.772 * step_ghz, rel=0.01)
    assert shape.min() > -1e-3
    # first sidelobe of sinc², beyond the first zero at 2 c / (2 x_max)
    sidelobe = shape[np.abs(nu_ghz - 1005.0) > 2 * step_ghz + 0.5].max()
    assert sidelobe == pytest.approx(0.047, abs=0.002)


def test_kaiser_beta_trades_resolution_for_sidelobes(config):
    """Larger β: wider line shape, lower sidelobes, smaller and more correlated noise."""
    freq_ghz = frequency_grid_ghz(config.instrument.spectral)
    opd_m = opd_samples_m(config.instrument)
    du = detector_units(config.instrument.spectral)[1]
    k = int(np.flatnonzero(freq_ghz[du.band_mask(freq_ghz)] == 1005.0)[0])
    nu_ghz = 1005.0 + np.linspace(-150, 150, 3001)
    lines = modulation_matrix(nu_ghz, opd_m)
    result = []
    for beta in (2.0, 6.0, 10.0):
        solver = differential_spectrum_solver(
            freq_ghz, du, opd_m, apodization="kaiser", kaiser_beta=beta
        )
        shape = solver[k] @ lines
        shape /= shape.max()
        cov = solver @ solver.T
        rho = cov[k, k + 1] / np.sqrt(cov[k, k] * cov[k + 1, k + 1])
        result.append((np.ptp(nu_ghz[shape >= 0.5]), -shape.min(), cov[k, k], rho))
    fwhm, sidelobe, variance, rho = np.array(result).T
    assert np.all(np.diff(fwhm) > 0) and np.all(np.diff(sidelobe) < 0)
    assert np.all(np.diff(variance) < 0) and np.all(np.diff(rho) > 0)
    # β = 6: close to Norton–Beer strong (29 GHz, 0.4 %)
    assert fwhm[1] == pytest.approx(29.2, abs=0.3)
    assert sidelobe[1] == pytest.approx(0.0065, abs=0.001)


def test_fit_basis_covers_the_transmission_support(config):
    """Top-hat: the band bins; cosine edges: every bin whose cell meets the support."""
    freq_ghz = frequency_grid_ghz(config.instrument.spectral)
    lf, hf = detector_units(config.instrument.spectral)[:2]
    for du in (lf, hf):
        np.testing.assert_array_equal(
            fit_frequencies_ghz(freq_ghz, du), freq_ghz[du.band_mask(freq_ghz)]
        )
    # 40 GHz edges: support 180–2020 GHz (HF) and 10–220 GHz (LF)
    np.testing.assert_allclose(
        fit_frequencies_ghz(freq_ghz, hf, hf.support_ghz(40.0)),
        np.arange(180.0, 2026.0, 15.0),
    )
    np.testing.assert_allclose(
        fit_frequencies_ghz(freq_ghz, lf, lf.support_ghz(40.0)),
        np.arange(15.0, 226.0, 15.0),
    )
    opd_m = opd_samples_m(config.instrument)
    np.testing.assert_array_equal(
        differential_spectrum_solver(freq_ghz, hf, opd_m, support_ghz=None),
        differential_spectrum_solver(freq_ghz, hf, opd_m),
    )


def _cosine_edge_ifg(du, edge, opd_m, spectrum, step=15.0, max_ghz=3825.0):
    grid = step * np.arange(1, int(max_ghz / step) + 1)
    k_lo, k_hi = cubic_stencil_range(*du.support_ghz(edge), step)
    k = np.round(grid / step)
    weights = cubic_generation_weights(
        grid,
        (k >= k_lo) & (k <= k_hi),
        opd_m,
        lambda nu: du.transmission(nu, edge),
        du.support_ghz(edge),
        du.transmission_breaks_ghz(edge),
    )
    s = spectrum(grid)
    return du_interferograms(
        grid,
        s[None, None],
        np.zeros((1, 1, grid.size)),
        du,
        opd_m,
        np.ones((opd_m.size, 1)),
        generation_weights=weights,
    )[0]


def test_widened_fit_basis_removes_the_edge_leakage(config):
    """50 GHz cosine edges: the HF transmission reaches 2025 GHz; with the
    band-only basis that signal spreads over the band as a (−1)^k ripple of
    ~6e-4, with the widened basis it stays in its own bins. No noise penalty."""
    freq_ghz = frequency_grid_ghz(config.instrument.spectral)
    opd_m = opd_samples_m(config.instrument)
    hf, edge = detector_units(config.instrument.spectral)[1], 50.0
    band = freq_ghz[hf.band_mask(freq_ghz)]

    def dust(nu):
        return (
            (nu / 545.0) ** 1.53
            * blackbody_mjy_sr(nu, 19.6)
            / blackbody_mjy_sr(545.0, 19.6)
        )

    ifg = _cosine_edge_ifg(hf, edge, opd_m, dust)
    expected = hf.transmission(band, edge) * dust(band)
    mid = (band > 650.0) & (band < 1550.0)
    error = {}
    for name, width_ghz in (("band", 0.0), ("wide", edge)):
        solver = differential_spectrum_solver(
            freq_ghz,
            hf,
            opd_m,
            support_ghz=hf.support_ghz(width_ghz) if width_ghz else None,
        )
        error[name] = np.abs(ifg @ solver.T - expected)[mid].max() / expected.max()
        error[name + " noise"] = np.sqrt((solver**2).sum(axis=1))
    assert error["band"] > 3e-4
    assert error["wide"] < 0.2 * error["band"]
    np.testing.assert_allclose(error["wide noise"], error["band noise"], rtol=1e-3)


def test_widened_fit_basis_is_exact_on_the_fit_basis(config):
    """A comb on the band bins (instrument-grid IFG) is still recovered exactly."""
    freq_ghz = frequency_grid_ghz(config.instrument.spectral)
    opd_m = opd_samples_m(config.instrument)
    hf = detector_units(config.instrument.spectral)[1]
    sky, bbir = blackbody_mjy_sr(freq_ghz, 2.7255), blackbody_mjy_sr(freq_ghz, 2.73)
    ifg = interferogram(freq_ghz, sky, bbir, hf, opd_m)
    for name in ("none", "norton_beer_medium"):
        plain = differential_spectrum(freq_ghz, ifg, hf, opd_m, apodization="none")
        wide = differential_spectrum(
            freq_ghz, ifg, hf, opd_m, apodization=name, support_ghz=hf.support_ghz(30.0)
        )
        mask = hf.band_mask(freq_ghz)
        if name == "none":
            np.testing.assert_allclose(wide[mask], plain[mask], rtol=0, atol=1e-9)
        # rows annihilate a constant
        const = differential_spectrum(
            freq_ghz,
            np.ones(opd_m.size),
            hf,
            opd_m,
            apodization=name,
            support_ghz=hf.support_ghz(30.0),
        )
        assert np.abs(const[mask]).max() < 1e-9


def test_fit_basis_choices(config):
    """band: the band bins; support: the default; nyquist: every bin up to Nyquist."""
    freq_ghz = frequency_grid_ghz(config.instrument.spectral)
    opd_m = opd_samples_m(config.instrument)
    lf, hf = detector_units(config.instrument.spectral)[:2]
    nyquist = nyquist_frequency_ghz(opd_m)
    assert nyquist == pytest.approx(3832.5)  # matched x_max, 512 samples
    for du in (lf, hf):
        band = freq_ghz[du.band_mask(freq_ghz)]
        np.testing.assert_array_equal(
            fit_frequencies_ghz(freq_ghz, du, du.support_ghz(40.0), basis="band"), band
        )
        full = fit_frequencies_ghz(freq_ghz, du, basis="nyquist", nyquist_ghz=nyquist)
        np.testing.assert_allclose(full, np.arange(15.0, 3826.0, 15.0))
        assert np.all(np.isin(band, full))
    np.testing.assert_array_equal(
        differential_spectrum_solver(freq_ghz, hf, opd_m, 0.5, fit_basis="support"),
        differential_spectrum_solver(freq_ghz, hf, opd_m, 0.5),
    )
    with pytest.raises(ValueError, match="unknown fit basis"):
        fit_frequencies_ghz(freq_ghz, hf, basis="dft")
    with pytest.raises(ValueError, match="needs nyquist_ghz"):
        fit_frequencies_ghz(freq_ghz, hf, basis="nyquist")


@pytest.mark.parametrize("du_index", [0, 1])
def test_nyquist_fit_basis_is_the_fft_of_the_samples(config, du_index):
    """x_max = c / (2Δν): the full cosine basis is the real DFT of length N − 1
    of the samples (end samples averaged, coinciding periodically), so the
    nyquist solver equals ducc0's FFT."""
    import ducc0

    freq_ghz = frequency_grid_ghz(config.instrument.spectral)
    opd_m = opd_samples_m(config.instrument)
    du = detector_units(config.instrument.spectral)[du_index]
    m, step = 0.5, config.instrument.spectral.freq_step_ghz
    solver = differential_spectrum_solver(freq_ghz, du, opd_m, m, fit_basis="nyquist")
    ifgs = np.random.default_rng(3).standard_normal((4, opd_m.size))
    length = opd_m.size - 1
    periodic = ifgs[:, :length].copy()
    periodic[:, 0] = (ifgs[:, 0] + ifgs[:, -1]) / 2
    spectrum = ducc0.fft.r2c(periodic, axes=(1,))
    k = np.round(freq_ghz[du.band_mask(freq_ghz)] / step).astype(int)
    # x_j = x_max (−1 + 2j / (N − 1)): phase (−1)^k from the scan start
    expected = 2 / length * np.real(spectrum[:, k] * (-1.0) ** k) / (step * m)
    np.testing.assert_allclose(ifgs @ solver.T, expected, rtol=0, atol=1e-12)


def test_fit_basis_reaches_the_solvers_of_the_simulation(config):
    from dataclasses import replace

    from fossil_sim.noise import ifg_solvers

    freq_ghz = frequency_grid_ghz(config.instrument.spectral)
    opd_m = opd_samples_m(config.instrument)
    dus = detector_units(config.instrument.spectral)
    cfg = replace(config, ifg=replace(config.ifg, simulate=True, fit_basis="nyquist"))
    solvers = ifg_solvers(cfg, freq_ghz, dus)
    for du in dus:
        expected = differential_spectrum_solver(
            freq_ghz,
            du,
            opd_m,
            cfg.instrument.fts.modulation_efficiency,
            freq_step_ghz=config.instrument.spectral.freq_step_ghz,
            fit_basis="nyquist",
        )
        np.testing.assert_array_equal(solvers[du.name], expected)
