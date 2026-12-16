import numpy as np
import pytest

from fossil_sim.operations import cycle_timeline
from fossil_sim.orbit import L2Orbit
from fossil_sim.simulation import build_ifg_table, run_simulation


def test_ifg_table(config, orbit):
    table = build_ifg_table(config, orbit, 0)
    assert table.size == 87 * 720
    assert np.all(np.diff(table["time_mid_s"]) == 2.0)
    assert np.all(table["ring_id"][: 69 * 720] >= 0)


@pytest.mark.parametrize("rings_per_cycle,ifgs_per_scan", [(129, 4), (1, 32769)])
def test_ifg_table_preserves_large_local_indices(
    config, orbit, rings_per_cycle, ifgs_per_scan
):
    cfg = config.updated(
        spacecraft={
            "attitude": {
                "spin_period_s": ifgs_per_scan * config.timeline.ifg_duration_s
            }
        },
        schedule={
            "rings_per_cycle": rings_per_cycle,
            "scans_per_ring": 1,
            "recycling_scans": 0,
        },
    )
    timeline = cycle_timeline(cfg, 0)
    table = build_ifg_table(cfg, orbit, 0)
    np.testing.assert_array_equal(table["ring_in_cycle"], timeline.ring_in_cycle)
    np.testing.assert_array_equal(table["ifg_in_scan"], timeline.ifg_in_scan)


def test_short_run_statistics(config):
    result = run_simulation(config, num_of_cycles=3, spectral=False)
    lost = result.lost_fraction()
    assert result.num_ifgs == 3 * 87 * 720
    assert lost["recycling"] == pytest.approx(18 / 87)
    assert lost["mode_switch"] == pytest.approx(3 * 150 / (87 * 720))  # 3 per cycle
    assert lost["saa_exceeded"] == 0.0
    assert (
        result.mode_counts["B10"] + result.mode_counts["B01"] == result.num_valid_ifgs
    )
    assert abs(result.mode_counts["B10"] - result.mode_counts["B01"]) <= 720
    for nside in config.maps.nsides:
        assert result.hit_maps.total(nside).sum() == result.num_valid_ifgs


def test_sky_coverage(config):
    # 85 deg boresight, 7.5 deg Precession over 6 months: 99 % of the sky in
    # ~195 d (96 % in 183 d), 99.9 % in ~260 d
    num_of_cycles = int(np.ceil(200 * 86400 / config.timeline.cycle_duration_s))
    result = run_simulation(config, num_of_cycles=num_of_cycles, spectral=False)
    maps = result.hit_maps
    coverage = maps.coverage_fraction(64, np.array([150, 183, 200]) * 86400.0)
    assert coverage[0] < 0.85
    assert 0.95 < coverage[1] < 0.98
    assert coverage[2] > 0.99
    for mode_row in (1, 2):  # B01, B10 separately: half Rings, every Ring in both
        assert np.mean(maps.hits[64][mode_row] > 0) > 0.99
    # SAA within the stepping offset of the Precession amplitude
    amplitude_deg = config.spacecraft.attitude.precession_amplitude_deg
    assert amplitude_deg < result.max_saa_deg < amplitude_deg + 0.36


def test_spectral_maps_recover_kinematic_dipole(config, tmp_path):
    import h5py
    import healpy as hp

    from fossil_sim.input_sky import isotropic_background_mjy_sr, solar_velocity_km_s
    from fossil_sim.spectra import blackbody_mjy_sr

    # great circles in the ecliptic: two cycles of 85 deg circles bias the fit
    cfg = config.updated(
        spacecraft={
            "attitude": {
                "spin_boresight_angle_deg": 90.0,
                "precession_amplitude_deg": 0.0,
            }
        },
        output={"save_tod": True},
        static_sky={"models": ()},
        zodi={"enabled": False},
        instrument={"detectors": {"noise": False}},
    )
    result = run_simulation(cfg, num_of_cycles=2, output_dir=tmp_path)
    maps = result.spectral_maps
    freq_ghz = maps.freq_ghz
    sky_map = maps.sky_map(64)
    seen = sky_map[0] != hp.UNSEEN
    assert np.array_equal(seen, result.hit_maps.total(64) > 0)

    # ΔT = ΔI / (∂B/∂T) at 150 GHz; fit monopole + dipole on the observed pixels
    i = np.argmin(np.abs(freq_ghz - 150.0))
    t_k = config.sky.t_cmb_k
    dbdt = (
        blackbody_mjy_sr(freq_ghz[i], t_k + 1e-4)
        - blackbody_mjy_sr(freq_ghz[i], t_k - 1e-4)
    ) / 2e-4
    delta_t = np.full(sky_map.shape[1], hp.UNSEEN)
    rest = isotropic_background_mjy_sr(freq_ghz[i], config.sky)
    delta_t[seen] = (sky_map[i, seen] - rest) / dbdt
    _, dipole_k = hp.fit_dipole(delta_t)
    orbit_vel = L2Orbit(
        config.spacecraft.orbit, config.simulation.mission_start_time, 2 * 87 * 1440.0
    )
    v_km_s = (
        solar_velocity_km_s(config.sky) + orbit_vel.position_velocity(87 * 1440.0)[1][0]
    )
    expected_k = t_k * np.linalg.norm(v_km_s) / 299792.458
    # Two cycles cover two thin strips: the fit is degenerate-free only to ~1%
    assert np.linalg.norm(dipole_k) == pytest.approx(expected_k, rel=0.02)

    # Diagnostic maps: B10 and B01 carry opposite sky sign on the same output
    raw = maps.raw_maps(64)  # (output, mode, freq, pix)
    both = (raw[0, 0, i] != hp.UNSEEN) & (raw[0, 1, i] != hp.UNSEEN)
    assert np.all(np.sign(raw[0, 0, i, both]) == -np.sign(raw[0, 1, i, both]))
    assert np.allclose(raw[1, :, i, both], -raw[0, :, i, both])

    with h5py.File(tmp_path / "tod" / "cycle_00001.h5") as f:
        assert f["ifg_table"].shape == (87 * 720,)
        assert f["spectra/HF-R"].shape[0] == 87 * 720
        assert "config_hash" in f.attrs
    assert len(maps.save(tmp_path / "maps")) == 4
