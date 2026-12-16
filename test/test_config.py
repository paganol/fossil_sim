import subprocess
import tomllib
from pathlib import Path

import pytest

from fossil_sim.config import config_from_dict, load_config

BASELINE = Path(__file__).parents[1] / "configs" / "baseline.toml"


def baseline_dict() -> dict:
    with open(BASELINE, "rb") as f:
        return tomllib.load(f)


def table(values: dict, path: str) -> dict:
    """The (nested) table ``path`` of ``values``, e.g. "instrument.fts"."""
    for part in path.split("."):
        values = values[part]
    return values


def test_baseline_timeline():
    tl = load_config(BASELINE).timeline
    assert tl.scan_duration_s == 1440.0
    assert tl.scans_per_cycle == 23 * 3 + 18
    assert tl.cycle_duration_s / 3600 == pytest.approx(34.8)


def test_hash_is_stable_and_content_based():
    a = load_config(BASELINE)
    b = config_from_dict(baseline_dict())
    assert a.hash() == b.hash()
    values = baseline_dict()
    values["simulation"]["master_seed"] += 1
    assert config_from_dict(values).hash() != a.hash()
    assert set(a.provenance()) >= {"config_hash", "git_sha", "fossil_sim_version"}


@pytest.mark.parametrize(
    "section, key, value",
    [
        ("spacecraft.attitude", "precession_amplitude_deg", 9.5),  # SAA limit
        ("spacecraft.attitude", "ring_stepping", "continuous"),
        ("spacecraft.attitude", "spin_period_s", 1441.0),  # not whole IFGs
        ("schedule", "mode_pattern", ["B10", "B2"]),
        ("schedule", "mode_switch_interval_s", 1441.0),  # not whole IFGs
        ("schedule", "mode_switch_interval_s", 0.0),
        ("schedule", "mode_switch_dead_time_s", -1.0),
        ("schedule", "recycling_data", "degraded"),
        ("instrument.bbir", "port_offsets_k", [0.0]),
        ("schedule", "scans_per_ring", 0),
        ("simulation", "unknown_key_s", 1.0),
        ("instrument.fts", "unknown_key_s", 1.0),
        ("simulation", "duration_days", 0.0),
        ("schedule", "mode_switch_dead_time_s", 16560.0),  # whole block
        ("instrument.bbir", "hf_cavity_k", 20.0),
        ("instrument.spectral", "freq_min_ghz", 15.0),  # grid outside the band
        ("instrument.spectral", "freq_step_ghz", 0.0),
        ("instrument.spectral", "dichroic_split_ghz", 2500.0),
        ("instrument.optics", "aperture_diameter_m", 0.0),
        ("instrument.optics", "beam_shape", "airy"),
        ("maps", "nsides", [64, 100]),
        ("instrument.fts", "max_opd_m", 0.005),
        ("ifg", "fit_basis", "dft"),
        ("instrument.fts", "modulation_efficiency", 1.5),
        ("instrument.fts", "samples_per_ifg", 1),
        ("simulation", "nthreads", 0),
    ],
)
def test_invalid_values_are_rejected(section, key, value):
    values = baseline_dict()
    table(values, section)[key] = value
    with pytest.raises(ValueError):
        config_from_dict(values)


@pytest.mark.parametrize("section", ["timeline", "noise", "scanning", "unknown"])
def test_unknown_and_former_sections_are_rejected(section):
    values = baseline_dict()
    values[section] = {}
    with pytest.raises(ValueError, match=section):
        config_from_dict(values)


def test_max_opd_defaults_to_the_bin_width_resolution():
    config = load_config(BASELINE)
    assert config.instrument.fts.max_opd_m is None
    assert config.instrument.max_opd_m == pytest.approx(299792458.0 / (2 * 15e9))
    values = baseline_dict()
    values["instrument"]["fts"]["max_opd_m"] = 0.02
    assert config_from_dict(values).instrument.max_opd_m == 0.02


def test_timeline_follows_spin_period_and_ifg_duration():
    config = load_config(BASELINE)
    slower = config.updated(spacecraft={"attitude": {"spin_period_s": 2880.0}})
    assert slower.timeline.ifgs_per_scan == 1440
    assert slower.timeline.cycle_duration_s == 2 * config.timeline.cycle_duration_s


def test_updated_changes_nested_values_and_validates():
    config = load_config(BASELINE)
    cfg = config.updated(
        ifg={"simulate": True}, instrument={"detectors": {"noise": False}}
    )
    assert cfg.ifg.simulate and not cfg.instrument.detectors.noise
    assert cfg.instrument.optics == config.instrument.optics
    with pytest.raises(ValueError, match="scans_per_ring"):
        config.updated(schedule={"scans_per_ring": 0})


def test_ifg_nyquist_is_checked_only_when_simulated():
    values = baseline_dict()
    values["instrument"]["fts"]["samples_per_ifg"] = (
        200  # OPD step above Nyquist at 2 THz
    )
    config_from_dict(values)  # spectral domain: samples_per_ifg unused
    values["ifg"]["simulate"] = True
    with pytest.raises(ValueError, match="samples_per_ifg"):
        config_from_dict(values)


def test_git_sha_is_the_full_commit():
    """Full HEAD hash, with ``-dirty`` for uncommitted changes to tracked files."""
    repo = BASELINE.parents[1]
    if not (repo / ".git").exists():
        pytest.skip("not a git checkout")
    head = subprocess.run(
        ["git", "rev-parse", "HEAD"],
        capture_output=True,
        text=True,
        check=True,
        cwd=repo,
    ).stdout.strip()
    git_sha = load_config(BASELINE).provenance()["git_sha"]
    assert git_sha.removesuffix("-dirty") == head


def test_uncovered_poles_warn():
    values = baseline_dict()
    values["spacecraft"]["attitude"]["spin_boresight_angle_deg"] = 85.0
    values["spacecraft"]["attitude"]["precession_amplitude_deg"] = 0.0
    with pytest.warns(UserWarning, match="poles"):
        config_from_dict(values)


def test_bbir_setpoint_changes_need_recycling():
    """Without Recycling a set-point change would fall in science data."""
    values = baseline_dict()
    values["schedule"]["recycling_scans"] = 0
    config_from_dict(values)  # one set-point: no change
    values["instrument"]["bbir"]["setpoints_k"] = [2.7, 2.8]
    with pytest.raises(ValueError, match="recycling_scans"):
        config_from_dict(values)
    values["schedule"]["recycling_scans"] = 18
    config_from_dict(values)


def test_ifg_apodization_is_validated():
    values = baseline_dict()
    values["ifg"]["apodization"] = "boxcar"
    with pytest.raises(ValueError, match="apodization"):
        config_from_dict(values)
    values["ifg"]["apodization"] = "hann"
    with pytest.warns(UserWarning, match="apodization"):
        config_from_dict(values)  # spectral domain: ignored
    values["ifg"]["simulate"] = True
    assert config_from_dict(values).ifg.apodization == "hann"
    values["ifg"].update(apodization="kaiser", kaiser_beta=8.0)
    assert config_from_dict(values).ifg.kaiser_beta == 8.0
    for beta in (0.0, -1.0, 60.0):
        values["ifg"]["kaiser_beta"] = beta
        with pytest.raises(ValueError, match="kaiser_beta"):
            config_from_dict(values)


def test_nthreads_defaults_to_omp_num_threads(monkeypatch):
    config = config_from_dict(baseline_dict())
    assert config.simulation.nthreads is None
    monkeypatch.delenv("OMP_NUM_THREADS", raising=False)
    assert config.simulation.resolved_nthreads == 1
    monkeypatch.setenv("OMP_NUM_THREADS", "6")
    assert config.simulation.resolved_nthreads == 6
    monkeypatch.setenv("OMP_NUM_THREADS", "4,2")  # nested: first level
    assert config.simulation.resolved_nthreads == 4
    monkeypatch.setenv("OMP_NUM_THREADS", "zero")
    with pytest.raises(ValueError, match="OMP_NUM_THREADS"):
        _ = config.simulation.resolved_nthreads
    values = baseline_dict()
    values["simulation"]["nthreads"] = 3  # explicit value wins
    assert config_from_dict(values).simulation.resolved_nthreads == 3
