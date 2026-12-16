from pathlib import Path

import pytest

from fossil_sim.config import load_config
from fossil_sim.orbit import L2Orbit

BASELINE_PATH = Path(__file__).parents[1] / "configs" / "baseline.toml"


@pytest.fixture(scope="session")
def config():
    return load_config(BASELINE_PATH)


@pytest.fixture(scope="session")
def harmonic_grid_config(config):
    """Baseline on the former 30–2000 GHz grid split at 200 GHz.

    Its bins are multiples of the 15 GHz step, which the unit tests of the
    IFG machinery rely on (the Nyquist basis is then the FFT of the samples,
    generation steps of 3 GHz divide the grid, bin 1005 GHz exists).
    """
    return config.updated(
        instrument={
            "spectral": {
                "freq_min_ghz": 30.0,
                "band_min_ghz": 30.0,
                "dichroic_split_ghz": 200.0,
            }
        }
    )


@pytest.fixture(scope="session")
def orbit(config):
    return L2Orbit(
        config.spacecraft.orbit,
        config.simulation.mission_start_time,
        config.simulation.duration_days * 86400.0,
    )
