from dataclasses import replace

import numpy as np
import pytest

from fossil_sim.ifg import modulation_matrix, sample_weights
from fossil_sim.instrument import detector_units
from fossil_sim.noise import SampleNoise, noise_sigma_mjy_sr
from fossil_sim.scanning import ring_circles, ring_spin_axes
from fossil_sim.simulation import SignalModel, build_ifg_table, run_simulation


class ProfileSky:
    """Static-sky stub: spectrum A(ν) times a profile g(n̂), no Doppler."""

    def __init__(self, freq_ghz, profile):
        self.amplitude = 1e-2 * (freq_ghz / 100.0) ** 1.5
        self.profile = profile

    def sample(self, direction):
        return self.profile(direction)[:, None] * self.amplitude

    def sample_doppler(self, direction):
        zero = np.zeros((len(direction), self.amplitude.size))
        return zero, zero


class LowRankProfileSky(ProfileSky):
    """ProfileSky with the low-rank interface of StaticSky (rank 1, no Doppler)."""

    @property
    def low_rank(self):
        return [(self.amplitude[:, None], None)]

    def amplitudes(self, direction):
        return [self.profile(direction)[:, None]]


SKY_STUBS = pytest.mark.parametrize("sky_stub", [ProfileSky, LowRankProfileSky])


def blob(center, fwhm_deg=1.6):
    """Gaussian blob of the beam size."""
    sigma = np.deg2rad(fwhm_deg) / np.sqrt(8 * np.log(2))
    return lambda n: np.exp(-np.sum((n - center) ** 2, axis=1) / (2 * sigma**2))


def ifg_config(config, sky_variation=True, noise=False):
    return replace(
        config,
        ifg=replace(config.ifg, simulate=True, sky_variation=sky_variation),
        zodi=replace(config.zodi, enabled=False),
        noise=replace(config.noise, enabled=noise),
    )


@pytest.fixture(scope="module")
def table(config, orbit):
    table = build_ifg_table(config, orbit, 0)
    # science IFGs in both Modes and Recycling (B00) IFGs
    return np.concatenate([table[90:110], table[8580:8600], table[-20:]])


def test_sample_weights_are_exact_for_cubics():
    q, n = 8, 512
    weights = sample_weights(n, q)
    g = np.arange(-1, q + 2)  # window grid, IFG units × q
    u = (np.arange(n) + 0.5) * q / n
    for degree in range(4):
        assert np.allclose(weights @ g**degree, u**degree, rtol=1e-12, atol=1e-9)


def test_ifg_domain_without_sky_variation_matches_spectral(config, orbit, table):
    center = table["boresight"][10]
    spectral = SignalModel(replace(ifg_config(config), ifg=config.ifg), orbit, None)
    spectral.static_sky = ProfileSky(spectral.freq_ghz, blob(center))
    model = SignalModel(ifg_config(config, sky_variation=False), orbit, None)
    model.static_sky = spectral.static_sky
    expected, estimate_expected, _ = spectral.compute(table)
    du_spectra, estimate, _ = model.compute(table)
    for name, s in expected.items():
        assert np.allclose(du_spectra[name], s, rtol=0, atol=1e-9 * np.abs(s).max())
    science = ~np.isnan(estimate_expected[:, 0])
    assert np.allclose(estimate[science], estimate_expected[science], rtol=1e-12)


def test_without_sky_variation_circles_are_the_ifg_centres(config, orbit, table):
    """Static sky read from the Ring circles = sampled at every IFG centre."""
    model = SignalModel(ifg_config(config, sky_variation=False), orbit, None)
    model.static_sky = ProfileSky(model.freq_ghz, blob(table["boresight"][10]))
    circles = model.static_circles(0)
    assert circles.shape[2] == config.timeline.ifgs_per_scan
    from_circles = model.compute(table, circles=circles)[0]
    per_ifg = model.compute(table)[0]
    for name, s in per_ifg.items():
        assert np.allclose(from_circles[name], s, rtol=0, atol=1e-9 * np.abs(s).max())


@pytest.mark.parametrize("freq_ghz", [100.0, 300.0])
def test_single_bin_ifg_matches_spectral(config, orbit, table, freq_ghz):
    cfg = replace(
        ifg_config(config, sky_variation=False),
        instrument=replace(
            config.instrument, freq_min_ghz=freq_ghz, freq_max_ghz=freq_ghz + 1
        ),
    )
    spectral = SignalModel(replace(cfg, ifg=config.ifg), orbit)
    model = SignalModel(cfg, orbit)
    expected, sky_expected, _ = spectral.compute(table)
    recovered, sky_recovered, _ = model.compute(table)
    for name in expected:
        np.testing.assert_allclose(recovered[name], expected[name], atol=1e-10)
    np.testing.assert_allclose(sky_recovered, sky_expected, atol=1e-10)


@SKY_STUBS
def test_sky_on_the_ring_is_interpolated_to_the_samples(config, orbit, table, sky_stub):
    cfg = ifg_config(config)
    model = SignalModel(cfg, orbit, None)
    model.static_sky = sky_stub(model.freq_ghz, blob(table["boresight"][10]))
    circles = model.static_circles(0)
    static = (
        model.sky_windows(table, None, circles)
        - model.sky_mjy_sr(table, include_static=False)[:, None]
    )
    interpolated = np.einsum("jw,iwf->ijf", model.sample_weights, static)
    # exact sky at the sample directions: phase (k + (j + ½) / N_s) / N_I
    n_samples = cfg.ifg.samples_per_ifg
    directions = ring_circles(cfg, ring_spin_axes(cfg, orbit, 0), n_samples)
    k = table["ifg_in_scan"].astype(int)[:, None] * n_samples + np.arange(n_samples)
    exact = model.static_sky.sample(
        directions[table["ring_in_cycle"].astype(int)[:, None], k].reshape(-1, 3)
    ).reshape(interpolated.shape)
    peak = np.abs(exact).max()
    assert np.abs(interpolated - exact).max() < 1e-4 * peak
    # the blob really changes during the IFG it is centred on
    assert np.ptp(exact[10, :, 0]) > 0.03 * np.abs(exact[10, :, 0]).max()


@SKY_STUBS
def test_linear_sky_change_during_the_ifg_cancels(config, orbit, table, sky_stub):
    """A symmetric scan rejects the part of the sky odd in time."""
    i = 10
    tangent = np.cross(
        ring_spin_axes(config, orbit, 0)[table["ring_in_cycle"][i]],
        table["boresight"][i],
    )
    sky = lambda freq: sky_stub(freq, lambda n: n @ tangent)
    model = SignalModel(ifg_config(config), orbit, None)
    model.static_sky = sky(model.freq_ghz)
    fixed = SignalModel(ifg_config(config, sky_variation=False), orbit, None)
    fixed.static_sky = model.static_sky
    varying = model.compute(table[i : i + 1], circles=model.static_circles(0))[0]
    centre = fixed.compute(table[i : i + 1])[0]
    change = np.deg2rad(0.5) * np.abs(model.static_sky.amplitude).max()
    for name, s in varying.items():
        assert np.abs(s - centre[name]).max() < 1e-3 * change


def test_sample_noise_gives_the_spectral_noise_level(config, orbit, table):
    cfg = ifg_config(config, sky_variation=False, noise=True)
    model = SignalModel(cfg, orbit, None)
    rows = np.resize(table[:40], 400)  # science IFGs (B10, B01)
    noiseless = SignalModel(ifg_config(config, sky_variation=False), orbit, None)
    clean = noiseless.compute(rows)[0]
    noise = {name: n[:] for name, n in model.noise_for_cycle(0, rows).items()}
    noisy = model.compute(rows, noise=noise)[0]
    for du in model.dus:
        ratio = (noisy[du.name] - clean[du.name]) / noise_sigma_mjy_sr(cfg, du)
        assert np.std(ratio) == pytest.approx(1.0, abs=0.03)


def test_sample_noise_does_not_depend_on_slicing(config):
    cfg = ifg_config(config, noise=True)
    in_recycling = np.zeros(1000, dtype=bool)
    in_recycling[-100:] = True
    noise = SampleNoise(cfg, detector_units(cfg.instrument)[0], 0, 3, in_recycling)
    whole = noise[:]
    assert whole.shape == (1000, cfg.ifg.samples_per_ifg)
    # other block sizes, any order, repeated calls: same rows
    blocks = {start: noise[start : start + 300] for start in (900, 0, 300, 600)}
    assert np.array_equal(np.concatenate([blocks[s] for s in sorted(blocks)]), whole)
    assert np.array_equal(noise[123:457], whole[123:457])
    assert noise[5:5].shape == (0, cfg.ifg.samples_per_ifg)
    # Recycling rows carry recycling_noise_factor
    ratio = whole[-100:].std() / whole[:-100].std()
    assert ratio == pytest.approx(cfg.noise.recycling_noise_factor, rel=0.02)


def test_fit_noise_per_bin_matches_nominal(config, orbit):
    """Least-squares noise of every band bin within 1.5% of noise_sigma_mjy_sr.

    The sample sigma assumes orthogonal cosines (variance 2 σ² / N); the
    constant term and the end samples make the exact factor bin dependent.
    """
    model = SignalModel(ifg_config(config), orbit, None)
    n = model.opd_m.size
    for du in model.dus:
        cosines = modulation_matrix(
            model.freq_ghz[du.band_mask(model.freq_ghz)], model.opd_m
        )
        design = np.column_stack([np.ones(n), cosines])
        factor = np.sqrt((np.linalg.pinv(design)[1:] ** 2).sum(axis=1) * n / 2)
        assert np.abs(factor - 1).max() < 0.015  # 1.1 % at the 50 GHz edge


@SKY_STUBS
def test_ifg_matches_sample_by_sample_evaluation(config, orbit, table, sky_stub):
    """Interpolated sky windows give the IFG of the exact sky at each sample."""
    from fossil_sim.ifg import differential_spectra, interferogram
    from fossil_sim.signal import bbir_spectra_mjy_sr, port_spectra_mjy_sr

    cfg = ifg_config(config)
    model = SignalModel(cfg, orbit, None)
    model.static_sky = sky_stub(model.freq_ghz, blob(table["boresight"][10]))
    fixed = SignalModel(ifg_config(config, sky_variation=False), orbit, None)
    fixed.static_sky = model.static_sky
    row = table[10:11]
    n_samples = cfg.ifg.samples_per_ifg
    start = int(row["ifg_in_scan"][0]) * n_samples
    directions = ring_circles(cfg, ring_spin_axes(cfg, orbit, 0), n_samples)[
        int(row["ring_in_cycle"][0]), start : start + n_samples
    ]
    sky = model.sky_mjy_sr(row, include_static=False) + model.static_sky.sample(
        directions
    )
    bbir = bbir_spectra_mjy_sr(model.freq_ghz, row["bbir_port_temperature_k"])
    port1, port2 = port_spectra_mjy_sr(
        sky, np.repeat(bbir, n_samples, axis=0), np.repeat(row["mode"], n_samples)
    )
    varying = model.compute(row, circles=model.static_circles(0))[0]
    centre = fixed.compute(row)[0]
    for du in model.dus:
        exact_ifg = np.array(
            [
                interferogram(
                    model.freq_ghz, port1[j], port2[j], du, model.opd_m[j : j + 1]
                )[0]
                for j in range(n_samples)
            ]
        )
        exact = differential_spectra(model.freq_ghz, exact_ifg[None], du, model.opd_m)
        effect = np.abs(exact - centre[du.name]).max()
        assert effect > 1e-4  # the sky change during the IFG is visible...
        # ...and reproduced by the interpolated windows (cubic interpolation,
        # 8 grid points per IFG: ~1e-4 of the blob on the sky)
        assert np.abs(varying[du.name] - exact).max() < 3e-3 * effect


def test_ifg_noise_map_matches_variance_map(config):
    """IFG domain end to end: map residuals follow the propagated variance."""
    quiet = replace(
        ifg_config(config, sky_variation=False, noise=True),
        static_sky=replace(config.static_sky, models=()),
        # shorter Cooler cycle: same statistics, a few seconds
        timeline=replace(config.timeline, scans_per_ring=4, recycling_scans=2),
    )
    noisy = run_simulation(quiet, num_of_cycles=1).spectral_maps
    clean = run_simulation(
        replace(quiet, noise=replace(quiet.noise, enabled=False)), num_of_cycles=1
    ).spectral_maps
    seen = clean.sky_count[64] > 0
    residual = noisy.sky_map(64)[:, seen] - clean.sky_map(64)[:, seen]
    chi = residual / np.sqrt(noisy.sky_variance_map(64)[:, seen])
    assert chi.std() == pytest.approx(1.0, rel=0.02)  # measured 0.998
    assert abs(chi.mean()) < 0.02


@pytest.mark.parametrize("quadrature", ["midpoint", "cubic"])
def test_low_rank_ifgs_equal_per_frequency_ifgs(
    config, orbit, table, tmp_path, quadrature
):
    """Static sky through its basis IFGs = through the full spectra on the window.

    Real StaticSky with Doppler, a spatially varying spectral index, a
    generation grid with cosine band edges, gains and offsets, either
    quadrature of the frequency integral.
    """
    from types import SimpleNamespace

    import healpy as hp

    from fossil_sim.input_sky import StaticSky
    from fossil_sim.instrument import sky_frequency_grid_ghz
    from fossil_sim.simulation import StaticCircles

    nside = 16
    cfg = ifg_config(config)
    cfg = replace(
        cfg,
        static_sky=replace(
            cfg.static_sky, nside=nside, lmax=3 * nside - 1, cache_dir=str(tmp_path)
        ),
        instrument=replace(cfg.instrument, band_edge_width_ghz=30.0),
        ifg=replace(
            cfg.ifg,
            generation_freq_step_ghz=5.0,
            generation_freq_max_ghz=2200.0,
            generation_quadrature=quadrature,
        ),
        response=replace(
            cfg.response,
            gain=(1.1, 0.9, 1.0, 1.05),
            gain_rms=0.01,
            offset_emissivity=(0.01, 0.02, 0.0, 0.01),
        ),
    )
    z = hp.pix2vec(2 * nside, np.arange(hp.nside2npix(2 * nside)))[2]

    def emission(freq_ghz):
        galactic = (2.0 + z) * (freq_ghz / 100.0) ** (1.0 + 0.3 * z)
        return galactic, (5.0 + 0.1 * z) * 100.0 / freq_ghz

    sky = StaticSky(cfg.static_sky, sky_frequency_grid_ghz(cfg), 1.6, emission)
    model = SignalModel(cfg, orbit, sky)
    circles = model.static_circles(0)
    assert isinstance(circles, StaticCircles) and len(circles.sizes) == 3
    reference = SignalModel(
        cfg,
        orbit,
        SimpleNamespace(sample=sky.sample, sample_doppler=sky.sample_doppler),
    )
    expected = reference.compute(table, circles=reference.static_circles(0))[0]
    result = model.compute(table, circles=circles)[0]
    # rank_epsilon = 0: per-frequency synthesis, sky windows on the full grid
    exact_cfg = replace(cfg, static_sky=replace(cfg.static_sky, rank_epsilon=0.0))
    exact_sky = StaticSky(
        exact_cfg.static_sky, sky_frequency_grid_ghz(cfg), 1.6, emission
    )
    exact = SignalModel(exact_cfg, orbit, exact_sky)
    exact_circles = exact.static_circles(0)
    assert not isinstance(exact_circles, StaticCircles)
    without_factorization = exact.compute(table, circles=exact_circles)[0]
    for name, spectra in expected.items():
        scale = np.abs(spectra).max()
        assert np.abs(result[name] - spectra).max() < 1e-10 * scale
        # the factorization error (1e-9 of each frequency map) stays far below
        assert np.abs(result[name] - without_factorization[name]).max() < 1e-7 * scale


def test_cached_generation_weights_give_identical_ifgs(config, orbit, table):
    """The per-DU quadrature built once by SignalModel equals the one built per call."""
    from fossil_sim.ifg import du_interferograms

    model = SignalModel(ifg_config(config, sky_variation=False), orbit, None)
    sky = model.sky_windows(table)
    from fossil_sim.signal import bbir_spectra_mjy_sr, port_spectra_mjy_sr

    bbir = bbir_spectra_mjy_sr(model.sky_freq_ghz, table["bbir_port_temperature_k"])
    port1, port2 = port_spectra_mjy_sr(sky, bbir[:, :, None], table["mode"])
    for du in model.dus:
        args = (model.sky_freq_ghz, port1, port2, du, model.opd_m, model.sample_weights)
        cached = du_interferograms(
            *args, generation_weights=model.generation_weights[du.name]
        )
        assert np.array_equal(cached, du_interferograms(*args))


def test_ifg_noise_maps_follow_the_pixel_covariance(config):
    """Apodized fit and 1/f noise: the map residuals of each pixel, whitened
    with its covariance between bins, are uncorrelated with unit variance."""
    quiet = replace(
        ifg_config(config, sky_variation=False, noise=True),
        static_sky=replace(config.static_sky, models=()),
        timeline=replace(config.timeline, scans_per_ring=4, recycling_scans=2),
    )
    quiet = replace(
        quiet,
        ifg=replace(quiet.ifg, apodization="norton_beer_medium"),
        noise=replace(quiet.noise, fknee_lf_mhz=1000.0, fknee_hf_mhz=1000.0),
    )
    noisy = run_simulation(quiet, num_of_cycles=1).spectral_maps
    clean = run_simulation(
        replace(quiet, noise=replace(quiet.noise, enabled=False)), num_of_cycles=1
    ).spectral_maps
    seen = np.flatnonzero(clean.sky_count[64] > 0)
    residual = noisy.sky_map(64)[:, seen] - clean.sky_map(64)[:, seen]
    for du in detector_units(quiet.instrument)[:2]:  # LF and HF blocks
        band = du.band_mask(noisy.freq_ghz)
        factor = np.linalg.cholesky(noisy.noise_covariance_per_ifg[np.ix_(band, band)])
        whitened = np.linalg.solve(factor, residual[band]) * np.sqrt(
            noisy.sky_count[64][seen]
        )
        assert whitened.std() == pytest.approx(1.0, rel=0.03)
        neighbours = np.mean(whitened[1:] * whitened[:-1])
        assert abs(neighbours) < 0.03
        # without the whitening the neighbouring bins are correlated
        assert noisy.sky_correlation()[band][:, band].diagonal(1).mean() > 0.4
