from dataclasses import replace
from pathlib import Path

import healpy as hp
import numpy as np
import pytest

from fossil_sim.config import ORBIT_PRESETS, OrbitConfig, config_from_dict, load_config
from fossil_sim.orbit import L2Orbit, icrs_to_ecliptic_matrix, lissajous_offsets

CONFIG = load_config(Path(__file__).parents[1] / "configs" / "baseline.toml")
DURATION_S = 400 * 86400.0


@pytest.fixture(scope="module")
def orbit():
    return L2Orbit(
        CONFIG.spacecraft.orbit, CONFIG.simulation.mission_start_time, DURATION_S
    )


def test_icrs_to_ecliptic_matches_healpy():
    # healpy "C" -> "E" rotation; agreement to ~0.1 arcsec (frame-bias level)
    healpy_matrix = hp.Rotator(coord=["C", "E"]).mat
    assert np.allclose(icrs_to_ecliptic_matrix(), healpy_matrix, atol=1e-6)


@pytest.mark.parametrize("preset", sorted(ORBIT_PRESETS))
def test_velocity_is_derivative_of_position(preset):
    orbit = L2Orbit(
        OrbitConfig(**ORBIT_PRESETS[preset], preset=preset),
        CONFIG.simulation.mission_start_time,
        DURATION_S,
    )
    time_s = np.linspace(1e5, DURATION_S - 1e5, 50)
    step_s = 60.0
    pos_plus, _ = orbit.position_velocity(time_s + step_s)
    pos_minus, _ = orbit.position_velocity(time_s - step_s)
    _, vel_km_s = orbit.position_velocity(time_s)
    numerical_km_s = (pos_plus - pos_minus) / (2 * step_s)
    assert np.allclose(numerical_km_s, vel_km_s, atol=1e-6)  # 1 mm/s


def test_l2_distance_and_speed(orbit):
    no_lissajous = replace(
        CONFIG.spacecraft.orbit,
        lissajous_amplitude_x_km=0.0,
        lissajous_amplitude_y_km=0.0,
        lissajous_amplitude_z_km=0.0,
    )
    plain = L2Orbit(no_lissajous, CONFIG.simulation.mission_start_time, DURATION_S)
    time_s = np.linspace(0, DURATION_S, 20)
    pos_km, vel_km_s = plain.position_velocity(time_s)
    dist_au = np.linalg.norm(pos_km, axis=1) / 1.495978707e8
    assert np.all((dist_au > 0.98) & (dist_au < 1.03))
    speed_km_s = np.linalg.norm(vel_km_s, axis=1)
    assert np.all((speed_km_s > 29.5) & (speed_km_s < 31.0))
    # The Lissajous term stays within its amplitudes
    full_pos_km, _ = orbit.position_velocity(time_s)
    offset_km = np.linalg.norm(full_pos_km - pos_km, axis=1)
    o = CONFIG.spacecraft.orbit
    amplitudes_km = [
        o.lissajous_amplitude_x_km,
        o.lissajous_amplitude_y_km,
        o.lissajous_amplitude_z_km,
    ]
    assert offset_km.max() <= np.linalg.norm(amplitudes_km) + 1.0


def test_anti_sun_longitude_rate(orbit):
    time_s = np.linspace(0.0, 365.25 * 86400, 1000)
    longitude_rad = orbit.anti_sun_longitude_rad(time_s)
    # One Julian year: ~one full turn (Earth sidereal period is 365.256 d)
    assert np.rad2deg(longitude_rad[-1] - longitude_rad[0]) == pytest.approx(
        360.0, abs=0.2
    )


def test_wmap_preset_is_former_model():
    # Former parametrisation: y = R1 cos(ω1 t), z = R2 sin(ω2 t + φ), no x
    cfg = OrbitConfig(**ORBIT_PRESETS["wmap_lissajous"])
    time_s = np.linspace(0.0, 4 * 365.25 * 86400, 500)
    offset_km, _ = lissajous_offsets(cfg, time_s)
    year_s = 365.25 * 86400
    expected_y = 244450.0 * np.cos(2 * np.pi * 2.02104 * time_s / year_s)
    expected_z = 137388.0 * np.sin(
        2 * np.pi * 1.98507 * time_s / year_s + np.deg2rad(-47.944)
    )
    assert np.allclose(offset_km[:, 0], 0.0)
    assert np.allclose(offset_km[:, 1], expected_y, atol=1e-6)
    assert np.allclose(offset_km[:, 2], expected_z, atol=1e-6)


def test_narrow_preset_eclipse_clearance():
    # Mission team's eclipse-clearance plot: over 4 years the offset from the
    # Sun-Earth line is smallest on day 72, 20.8e3 km, above the ~13.4e3 km
    # penumbra
    cfg = OrbitConfig(**ORBIT_PRESETS["narrow_lissajous"])
    time_days = np.arange(0.0, 4 * 365.0, 0.01)
    offset_km, _ = lissajous_offsets(cfg, time_days * 86400.0)
    distance_km = np.hypot(offset_km[:, 1], offset_km[:, 2])
    closest = np.argmin(distance_km)
    assert distance_km[closest] == pytest.approx(20.8e3, abs=0.1e3)
    assert time_days[closest] == pytest.approx(72.0, abs=1.0)
    assert offset_km[:, 0].max() == pytest.approx(180e3 / 3.2, rel=1e-3)


def test_preset_and_overrides():
    base = CONFIG.to_dict()
    sc = base["spacecraft"]
    sc["orbit"] = {"preset": "narrow_lissajous", "lissajous_amplitude_y_km": 2e5}
    orbit = config_from_dict(base).spacecraft.orbit
    assert orbit.lissajous_amplitude_y_km == 2e5
    assert orbit.lissajous_period_xy_days == 147.0
    sc["orbit"] = {"preset": "no_such_orbit"}
    with pytest.raises(ValueError, match="orbit.preset"):
        config_from_dict(base)
    sc["orbit"] = {"preset": "wmap_lissajous", "lissajous_radius1_km": 1.0}
    with pytest.raises(ValueError, match="Unknown keys"):
        config_from_dict(base)
