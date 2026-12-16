"""Simulation configuration: TOML file -> frozen dataclasses.

Every numerical parameter lives in the TOML file (see
``configs/baseline.toml``), each with a comment giving its source. Unit
suffixes in the key names follow the litebird_sim convention.
"""

import hashlib
import json
import math
import os
import subprocess
import tomllib
import warnings
from dataclasses import asdict, dataclass, field, fields, is_dataclass, replace
from pathlib import Path

import healpy as hp
from astropy.time import Time

from .constants import C_LIGHT_M_S
from .filters import file_sha256, load_filter_curve
from .version import __version__

MODES = ("B00", "B01", "B10", "B11")
RING_STEPPING_RULES = ("equal_per_cycle", "anchor_ring_start", "fixed")
# apodization of the IFG samples before the spectrum fit (fossil_sim.ifg)
APODIZATIONS = (
    "none",
    "norton_beer_weak",
    "norton_beer_medium",
    "norton_beer_strong",
    "hann",
    "triangular",
    "kaiser",
)
# quadrature of the frequency integral of the IFG on the generation grid
# (fossil_sim.ifg): sum at the grid points, or cubic interpolation of the
# spectrum integrated exactly against transmission × gain × cosine; without
# a generation grid (the instrument grid, IFGs on the fit basis) the sum
GENERATION_QUADRATURES = ("midpoint", "cubic")
# cosines of the spectrum fit (fossil_sim.ifg.fit_frequencies_ghz): bins
# covering the transmission support, the band bins only, or every bin up to
# the Nyquist frequency of the OPD sampling (a full cosine transform)
FIT_BASES = ("support", "band", "nyquist")
# beam profiles (fossil_sim.beam): Gaussian of FWHM beam_fwhm_deg, or uniform
# within beam_fwhm_deg / 2 of the axis (a cylinder, its full width the FWHM)
BEAM_SHAPES = ("gaussian", "top_hat")

# Largest Spin-axis/anti-Sun offset produced by the "equal_per_cycle" Ring
# stepping (half a cycle of solar motion, ~1.44 deg / 2), plus margin
SAA_STEPPING_MARGIN_DEG = 0.75


@dataclass(frozen=True)
class SimulationConfig:
    master_seed: int
    mission_start: str
    duration_days: float
    # threads of the threaded libraries (ducc0, numba, BLAS), performance
    # only; None (key omitted): OMP_NUM_THREADS if set, else 1
    nthreads: int | None = None

    @property
    def resolved_nthreads(self) -> int:
        """Number of threads to use, see :func:`resolve_nthreads`."""
        return resolve_nthreads(self.nthreads)

    @property
    def mission_start_time(self) -> Time:
        """``mission_start`` as an astropy Time (TDB scale)."""
        return Time(self.mission_start, scale="tdb")


@dataclass(frozen=True)
class Timeline:
    """IFG / Scan / Ring / Cooler-cycle structure, derived (``Config.timeline``).

    Not a section of the file: ``ifg_duration_s`` comes from
    ``[instrument.fts]``, ``ifgs_per_scan`` from the spin period of
    ``[spacecraft.attitude]`` (one Scan is one spin turn), the rest from
    ``[schedule]``.
    """

    ifg_duration_s: float
    ifgs_per_scan: int
    scans_per_ring: int
    rings_per_cycle: int
    recycling_scans: int

    @property
    def scan_duration_s(self) -> float:
        return self.ifg_duration_s * self.ifgs_per_scan

    @property
    def scans_per_cycle(self) -> int:
        return self.scans_per_ring * self.rings_per_cycle + self.recycling_scans

    @property
    def ifgs_per_cycle(self) -> int:
        return self.scans_per_cycle * self.ifgs_per_scan

    @property
    def cycle_duration_s(self) -> float:
        return self.scans_per_cycle * self.scan_duration_s

    @property
    def observing_ifgs_per_cycle(self) -> int:
        """IFGs of a cycle outside the Recycling window."""
        return self.scans_per_ring * self.rings_per_cycle * self.ifgs_per_scan


@dataclass(frozen=True)
class AttitudeConfig:
    """Pointing of the spacecraft: spin, Ring stepping, Precession."""

    # one Scan is one spin turn: a whole number of IFGs
    spin_period_s: float
    spin_boresight_angle_deg: float
    ring_stepping: str
    fixed_ring_step_deg: float
    precession_amplitude_deg: float
    precession_period_days: float
    precession_phase_deg: float
    max_saa_deg: float


@dataclass(frozen=True)
class OrbitConfig:
    """L2 distance and Lissajous orbit (fossil_sim.orbit).

    Around L2, in the frame (r̂ radial from the Sun, t̂ along-track, ẑ
    ecliptic north): x = −A_x cos(ω_xy t + φ_xy), y = A_y sin(ω_xy t + φ_xy),
    z = A_z sin(ω_z t + φ_z), t from ``mission_start``. ``preset`` names an
    entry of ORBIT_PRESETS whose values fill the keys the file leaves out.
    """

    earth_l2_distance_km: float
    lissajous_amplitude_x_km: float
    lissajous_amplitude_y_km: float
    lissajous_amplitude_z_km: float
    lissajous_period_xy_days: float
    lissajous_period_z_days: float
    lissajous_phase_xy_deg: float
    lissajous_phase_z_deg: float
    preset: str | None = None


_L2_DISTANCE_KM = 1496509.30522  # litebird_sim (constants.EARTH_L2_DISTANCE_KM)
_NARROW_AMPLITUDE_Y_KM = 180000.0
_PLANCK_AMPLITUDE_Y_KM = 400000.0
#: Named orbits for ``[spacecraft.orbit] preset``; keys set in the file override them.
#: Linearised L2 dynamics tie the radial amplitude to the along-track one,
#: A_x ≈ A_y / 3.2 (Richardson 1980), used where the team gave only A_y.
ORBIT_PRESETS = {
    # WMAP orbit (Cavaluzzi, Fink & Coyle 2008), as in litebird_sim: no
    # radial term; φ_xy = 90° makes y = A_y cos(ω_xy t)
    "wmap_lissajous": {
        "earth_l2_distance_km": _L2_DISTANCE_KM,
        "lissajous_amplitude_x_km": 0.0,
        "lissajous_amplitude_y_km": 244450.0,
        "lissajous_amplitude_z_km": 137388.0,
        "lissajous_period_xy_days": 365.25 / 2.02104,
        "lissajous_period_z_days": 365.25 / 1.98507,
        "lissajous_phase_xy_deg": 90.0,
        "lissajous_phase_z_deg": -47.944,
    },
    # Small-amplitude orbit of the mission team (2026-12): no eclipse, the
    # offset from the Sun-Earth line stays > 20.8e3 km over 4 years (penumbra
    # ~13.4e3 km). A_z and the phases read off the team's eclipse-clearance
    # plot (closest approach 20.8e3 km on day 72).
    "narrow_lissajous": {
        "earth_l2_distance_km": _L2_DISTANCE_KM,
        "lissajous_amplitude_x_km": _NARROW_AMPLITUDE_Y_KM / 3.2,
        "lissajous_amplitude_y_km": _NARROW_AMPLITUDE_Y_KM,
        "lissajous_amplitude_z_km": 150000.0,
        "lissajous_period_xy_days": 147.0,
        "lissajous_period_z_days": 183.0,
        "lissajous_phase_xy_deg": 0.0,
        "lissajous_phase_z_deg": 45.0,
    },
    # Planck-like orbit: A_y ~ 400e3 km (mission team); TBD — A_z, periods
    # and phases those of narrow_lissajous
    "planck_lissajous": {
        "earth_l2_distance_km": _L2_DISTANCE_KM,
        "lissajous_amplitude_x_km": _PLANCK_AMPLITUDE_Y_KM / 3.2,
        "lissajous_amplitude_y_km": _PLANCK_AMPLITUDE_Y_KM,
        "lissajous_amplitude_z_km": 150000.0,
        "lissajous_period_xy_days": 147.0,
        "lissajous_period_z_days": 183.0,
        "lissajous_phase_xy_deg": 0.0,
        "lissajous_phase_z_deg": 45.0,
    },
}


@dataclass(frozen=True)
class SpacecraftConfig:
    orbit: OrbitConfig
    attitude: AttitudeConfig


@dataclass(frozen=True)
class ScheduleConfig:
    """Observation plan: Rings per Cooler cycle, Recycling, Modes."""

    scans_per_ring: int
    rings_per_cycle: int
    recycling_scans: int
    recycling_data: str
    recycling_mode: str
    recycling_noise_factor: float
    mode_switch_interval_s: float
    mode_pattern: tuple[str, ...]
    mode_switch_dead_time_s: float


@dataclass(frozen=True)
class MapsConfig:
    nsides: tuple[int, ...]


@dataclass(frozen=True)
class FTSConfig:
    """Moving-mirror hardware of the FTS (fossil_sim.ifg)."""

    ifg_duration_s: float
    samples_per_ifg: int
    opd_per_mirror_position: float
    modulation_efficiency: float
    # None: c / (2 freq_step_ghz), the resolution equal to the bin width
    # (InstrumentConfig.max_opd_m)
    max_opd_m: float | None = None


@dataclass(frozen=True)
class SpectralConfig:
    """Frequency bins, band, dichroic split and filters of the DUs."""

    freq_min_ghz: float
    freq_max_ghz: float
    freq_step_ghz: float
    band_min_ghz: float
    band_max_ghz: float
    dichroic_split_ghz: float
    # width in GHz of each cosine band edge, 0 = top-hat (IFG domain only)
    band_edge_width_ghz: float = 0.0
    # external filter curves (two-column text: GHz, transmission) of the LF
    # and HF DUs, replacing their band model (IFG domain only); relative paths
    # from the directory of the config file
    filter_lf_path: str | None = None
    filter_hf_path: str | None = None


@dataclass(frozen=True)
class OpticsConfig:
    """Telescope (beam, aperture) and emission of the optics."""

    beam_fwhm_deg: float
    # diameter of the entrance pupil (projected M1), m; with the beam it sets
    # the étendue AΩ (fossil_sim.instrument.etendue_m2_sr)
    aperture_diameter_m: float
    efficiency: float
    # one of BEAM_SHAPES; sets the beam solid angle (étendue), the dipole
    # factor b₁ and the window of the Static sky
    beam_shape: str = "top_hat"
    # emitting optical elements (grey bodies) seen by the detectors; photon
    # NEP only
    emissivity: tuple[float, ...] = ()
    temperature_k: tuple[float, ...] = ()


@dataclass(frozen=True)
class DetectorsConfig:
    """Absorption and noise of the DUs (fossil_sim.noise)."""

    absorptivity: float
    nep_lf_w_sqrt_hz: float
    nep_hf_w_sqrt_hz: float
    # false: noiseless data
    noise: bool = True
    # "fixed": nep_lf/hf_w_sqrt_hz; "photon": photon NEP of each DU from its
    # optical loading (fossil_sim.noise.photon_nep_w_sqrt_hz, Coulon et al. 2026)
    nep_model: str = "fixed"
    # 1/f detector noise on the IFG samples (ifg.simulate only), PSD
    # σ² [(f² + f_knee²) / (f² + f_min²)]^(α/2) (ducc0.misc.OofaNoise);
    # f_knee = 0: white noise
    fknee_lf_mhz: float = 0.0
    fknee_hf_mhz: float = 0.0
    one_over_f_alpha: float = 1.0
    one_over_f_fmin_hz: float = 1e-5


@dataclass(frozen=True)
class SkyConfig:
    t_cmb_k: float
    include_cmb_blackbody: bool
    y: float
    y_electron_temperature_kev: float
    mu: float
    cib_amplitude: float
    cib_spectral_index: float
    cib_temperature_k: float
    cib_reference_freq_ghz: float
    co_amplitude: float
    solar_velocity_km_s: float
    solar_velocity_gal_lat_deg: float
    solar_velocity_gal_lon_deg: float
    include_orbital_velocity: bool
    apply_beam_to_dipole: bool


@dataclass(frozen=True)
class StaticSkyConfig:
    models: tuple[str, ...]
    nside: int
    lmax: int
    doppler: bool
    cache_dir: str
    sampling: str
    # relative accuracy of the low-rank factorization in frequency (sampling
    # "alm"); 0 = no factorization, one synthesis per frequency
    rank_epsilon: float = 1e-9


# pysm3 models that would double count the Isotropic backgrounds or are not
# suited to a discrete frequency grid (Galactic CO lines)
FORBIDDEN_STATIC_MODELS = ("dip", "co")
# Extragalactic pysm3 models: their monopole is removed (ADR 0002)
EXTRAGALACTIC_STATIC_MODELS = ("cib", "tsz", "ksz", "rg")


@dataclass(frozen=True)
class ZodiConfig:
    enabled: bool
    model: str
    extrapolate: bool
    gauss_quad_degree: int


def resolve_nthreads(nthreads: int | None = None) -> int:
    """``nthreads``, or ``OMP_NUM_THREADS`` when ``None`` (1 when unset).

    Of a nested ``OMP_NUM_THREADS`` list (e.g. ``"4,2"``) the first level is used.
    """
    if nthreads is not None:
        return nthreads
    env = os.environ.get("OMP_NUM_THREADS", "").split(",")[0].strip()
    if not env:
        return 1
    if not env.isdigit() or int(env) < 1:
        raise ValueError(f"OMP_NUM_THREADS must be a positive integer, got {env!r}")
    return int(env)


@dataclass(frozen=True)
class OutputConfig:
    save_tod: bool


@dataclass(frozen=True)
class IFGConfig:
    """Measurement model and spectrum estimator (not the FTS hardware)."""

    simulate: bool
    sky_variation: bool
    # frequency grid the IFGs are generated on (None: the instrument grid)
    generation_freq_step_ghz: float | None = None
    generation_freq_max_ghz: float | None = None
    # quadrature on the generation grid, one of GENERATION_QUADRATURES (acts
    # only with generation_freq_step_ghz)
    generation_quadrature: str = "cubic"
    # apodization of the samples before the spectrum fit, one of APODIZATIONS
    apodization: str = "none"
    # β of the Kaiser window (apodization = "kaiser" only)
    kaiser_beta: float = 6.0
    # cosines of the spectrum fit, one of FIT_BASES
    fit_basis: str = "support"


@dataclass(frozen=True)
class ResponseConfig:
    """True DU response (``fossil_sim.response``); DU order LF-L, HF-L, LF-R, HF-R."""

    gain: tuple[float, ...] = (1.0, 1.0, 1.0, 1.0)
    gain_rms: float = 0.0
    offset_emissivity: tuple[float, ...] = (0.0, 0.0, 0.0, 0.0)
    instrument_temperature_k: float = 2.725
    # gain drift g → g (1 + δg(t)), one value per IFG and DU, δg with PSD
    # σ² [(f² + f_knee²) / (f² + f_min²)]^(α/2) (ducc0.misc.OofaNoise);
    # σ = 0: no drift, f_knee = 0: white
    gain_drift_sigma: float = 0.0
    gain_drift_fknee_mhz: float = 0.0
    gain_drift_alpha: float = 1.0
    gain_drift_fmin_hz: float = 1e-5


@dataclass(frozen=True)
class BBIRConfig:
    setpoints_k: tuple[float, ...]
    port_offsets_k: tuple[float, float]
    hf_cavity_k: float


@dataclass(frozen=True)
class InstrumentConfig:
    fts: FTSConfig
    spectral: SpectralConfig
    optics: OpticsConfig
    detectors: DetectorsConfig
    bbir: BBIRConfig
    response: ResponseConfig = field(default_factory=ResponseConfig)

    @property
    def max_opd_m(self) -> float:
        """``fts.max_opd_m``, or c / (2 ``spectral.freq_step_ghz``) when unset."""
        if self.fts.max_opd_m is not None:
            return self.fts.max_opd_m
        return C_LIGHT_M_S / (2 * self.spectral.freq_step_ghz * 1e9)


CALIBRATION_SOLUTIONS = ("nominal", "true")
NEP_MODELS = ("fixed", "photon")


@dataclass(frozen=True)
class CalibrationConfig:
    solution: str = "nominal"


@dataclass(frozen=True)
class Config:
    simulation: SimulationConfig
    schedule: ScheduleConfig
    spacecraft: SpacecraftConfig
    instrument: InstrumentConfig
    sky: SkyConfig
    static_sky: StaticSkyConfig
    zodi: ZodiConfig
    ifg: IFGConfig
    maps: MapsConfig
    output: OutputConfig
    calibration: CalibrationConfig = field(default_factory=CalibrationConfig)
    source_path: str | None = field(default=None, compare=False)

    def __post_init__(self) -> None:
        validate(self)

    @property
    def timeline(self) -> Timeline:
        """IFG / Scan / Ring / cycle structure derived from several sections."""
        fts, sc = self.instrument.fts, self.schedule
        return Timeline(
            ifg_duration_s=fts.ifg_duration_s,
            ifgs_per_scan=round(
                self.spacecraft.attitude.spin_period_s / fts.ifg_duration_s
            ),
            scans_per_ring=sc.scans_per_ring,
            rings_per_cycle=sc.rings_per_cycle,
            recycling_scans=sc.recycling_scans,
        )

    def updated(self, **changes) -> "Config":
        """Copy with some values changed, given as nested dicts like the file::

            cfg.updated(ifg={"simulate": True}, instrument={"detectors": {"noise": False}})
        """
        return _updated(self, changes)

    def to_dict(self) -> dict:
        """Configuration as a plain dict (without ``source_path``)."""
        result = asdict(self)
        result.pop("source_path")
        return result

    def hash(self) -> str:
        """SHA-256 of the configuration content, independent of key order."""
        text = json.dumps(self.to_dict(), sort_keys=True)
        return hashlib.sha256(text.encode()).hexdigest()

    def provenance(self) -> dict:
        """Metadata identifying a run: config hash, code version, git commit.

        ``git_sha`` ends with ``-dirty`` when the checkout has uncommitted changes.
        """
        repo = Path(__file__).parents[1]
        try:
            if not (repo / ".git").exists():  # installed copy: no checkout to ask
                raise OSError
            git_sha = subprocess.run(
                ["git", "rev-parse", "HEAD"],
                capture_output=True,
                text=True,
                check=True,
                cwd=repo,
            ).stdout.strip()
            # tracked files only, as `git describe --dirty`
            dirty = subprocess.run(
                ["git", "diff", "--quiet", "HEAD"], check=False, cwd=repo
            )
            if dirty.returncode == 1:
                git_sha += "-dirty"
        except (OSError, subprocess.CalledProcessError):
            git_sha = "unknown"
        result = {
            "config_hash": self.hash(),
            "config_path": self.source_path,
            "fossil_sim_version": __version__,
            "git_sha": git_sha,
        }
        # the config names the filter files, their content is hashed here
        for kind in FILTER_KINDS:
            path = filter_curve_path(self, kind)
            if path is not None:
                result[f"filter_{kind}_sha256"] = file_sha256(path)
        return result


# DU kinds that take an external filter curve (instrument.spectral.filter_<kind>_path)
FILTER_KINDS = ("lf", "hf")


def filter_curve_path(config: "Config", kind: str) -> Path | None:
    """Path of the ``kind`` ("lf" or "hf") filter curve, or None.

    Relative paths are taken from the directory of the config file (the
    working directory for a config without a file).
    """
    value = getattr(config.instrument.spectral, f"filter_{kind}_path")
    if value is None:
        return None
    path = Path(value).expanduser()
    if not path.is_absolute() and config.source_path is not None:
        path = Path(config.source_path).parent / path
    return path


# sections of the earlier flat layout, now nested or merged (see CHANGELOG)
_FORMER_SECTIONS = {
    "timeline": "[schedule], [instrument.fts] (ifg_duration_s) and "
    "[spacecraft.attitude] (spin_period_s)",
    "operations": "[schedule]",
    "scanning": "[spacecraft.attitude]",
    "orbit": "[spacecraft.orbit]",
    "bbir": "[instrument.bbir]",
    "response": "[instrument.response]",
    "noise": "[instrument.detectors], [instrument.optics], [instrument.fts] "
    "and [schedule]",
}


def _build(cls, values: dict, path: str = "", **extra):
    """Build a (nested) section dataclass, turning lists into tuples.

    A field whose type is a dataclass is a sub-table, built from
    ``values[name]`` (an empty table when the file leaves it out).
    """
    known = {f.name: f for f in fields(cls) if f.name != "source_path"}
    unknown = set(values) - set(known)
    if unknown:
        where = f"[{path}]" if path else "the top level"
        raise ValueError(f"Unknown keys in {where}: {sorted(unknown)}")
    kwargs = {}
    for name, f in known.items():
        sub_path = f"{path}.{name}" if path else name
        if is_dataclass(f.type):
            kwargs[name] = _build(f.type, values.get(name, {}), sub_path)
        elif name in values:
            value = values[name]
            kwargs[name] = tuple(value) if isinstance(value, list) else value
    return cls(**kwargs, **extra)


def config_from_dict(values: dict, source_path: str | None = None) -> Config:
    """Build a validated :class:`Config` from a nested dict (as read from TOML)."""
    former = sorted(set(values) & set(_FORMER_SECTIONS))
    if former:
        moved = "; ".join(f"[{name}] -> {_FORMER_SECTIONS[name]}" for name in former)
        raise ValueError(
            f"Sections of the former layout: {moved} (see configs/baseline.toml)"
        )
    spacecraft = values.get("spacecraft", {})
    values = {
        **values,
        "spacecraft": {
            **spacecraft,
            "orbit": resolve_orbit_preset(spacecraft.get("orbit", {})),
        },
    }
    return _build(Config, values, source_path=source_path)


def _updated(obj, changes: dict):
    """``obj`` with ``changes`` applied, recursing into nested dataclasses."""
    kwargs = {}
    for name, value in changes.items():
        current = getattr(obj, name)
        if isinstance(value, dict) and is_dataclass(current):
            value = _updated(current, value)
        kwargs[name] = value
    return replace(obj, **kwargs)


def resolve_orbit_preset(orbit: dict) -> dict:
    """[spacecraft.orbit] values with the named preset filling the keys left out.

    >>> resolve_orbit_preset({"preset": "narrow_lissajous"})["lissajous_period_xy_days"]
    147.0
    """
    name = orbit.get("preset")
    if name is None:
        return dict(orbit)
    if name not in ORBIT_PRESETS:
        raise ValueError(
            f"spacecraft.orbit.preset must be one of {tuple(ORBIT_PRESETS)}"
        )
    return {**ORBIT_PRESETS[name], **orbit}


def load_config(path: str | Path) -> Config:
    """Read and validate a TOML configuration file."""
    with open(path, "rb") as f:
        return config_from_dict(tomllib.load(f), source_path=str(path))


def validate(config: Config) -> None:
    """Raise ``ValueError`` on inconsistent or out-of-range parameters."""
    sched, att = config.schedule, config.spacecraft.attitude
    inst = config.instrument
    fts, spec, opt, det = inst.fts, inst.spectral, inst.optics, inst.detectors
    bbir = inst.bbir
    if fts.ifg_duration_s <= 0:
        raise ValueError("instrument.fts.ifg_duration_s must be > 0")
    if spec.freq_step_ghz <= 0 or spec.freq_min_ghz >= spec.freq_max_ghz:
        raise ValueError(
            "instrument.spectral: freq_step_ghz > 0 and freq_min_ghz < freq_max_ghz"
        )
    ifgs_per_scan = att.spin_period_s / fts.ifg_duration_s
    if ifgs_per_scan < 1 or abs(ifgs_per_scan - round(ifgs_per_scan)) > 1e-9:
        raise ValueError(
            "spacecraft.attitude.spin_period_s must be a positive multiple of "
            "instrument.fts.ifg_duration_s (one Scan is one spin turn)"
        )
    for name in ("scans_per_ring", "rings_per_cycle"):
        if getattr(sched, name) < 1:
            raise ValueError(f"schedule.{name} must be >= 1")
    if sched.recycling_scans < 0:
        raise ValueError("schedule.recycling_scans must be >= 0")
    if config.simulation.duration_days <= 0:
        raise ValueError("simulation.duration_days must be > 0")
    if att.ring_stepping not in RING_STEPPING_RULES:
        raise ValueError(
            f"spacecraft.attitude.ring_stepping must be one of {RING_STEPPING_RULES}"
        )
    if att.ring_stepping != "fixed":
        worst_saa_deg = att.precession_amplitude_deg + SAA_STEPPING_MARGIN_DEG
        if worst_saa_deg > att.max_saa_deg:
            raise ValueError(
                f"Precession amplitude + stepping offset ({worst_saa_deg} deg) "
                f"exceeds max_saa_deg ({att.max_saa_deg} deg)"
            )
    pole_gap_deg = (
        abs(90.0 - att.spin_boresight_angle_deg) - att.precession_amplitude_deg
    )
    if pole_gap_deg > 0:
        warnings.warn(
            f"Ecliptic poles never observed: |90° − spin_boresight_angle_deg| exceeds "
            f"precession_amplitude_deg by {pole_gap_deg} deg",
            stacklevel=2,
        )
    if att.precession_amplitude_deg > 0 and att.precession_period_days <= 0:
        raise ValueError("spacecraft.attitude.precession_period_days must be > 0")
    bad_modes = set(sched.mode_pattern) | {sched.recycling_mode}
    if not sched.mode_pattern or not bad_modes <= set(MODES):
        raise ValueError(f"Modes must be in {MODES}, got {sorted(bad_modes)}")
    block_ifgs = sched.mode_switch_interval_s / fts.ifg_duration_s
    if block_ifgs < 1 or abs(block_ifgs - round(block_ifgs)) > 1e-9:
        raise ValueError(
            "schedule.mode_switch_interval_s must be a positive multiple of "
            "instrument.fts.ifg_duration_s"
        )
    if not 0 <= sched.mode_switch_dead_time_s < sched.mode_switch_interval_s:
        raise ValueError(
            "schedule.mode_switch_dead_time_s must be in [0, mode_switch_interval_s)"
        )
    if sched.recycling_data not in ("flagged", "off"):
        raise ValueError("schedule.recycling_data must be 'flagged' or 'off'")
    if not sched.recycling_noise_factor > 0:
        raise ValueError("schedule.recycling_noise_factor must be > 0")
    if fts.opd_per_mirror_position <= 0 or inst.max_opd_m <= 0:
        raise ValueError(
            "instrument.fts: max_opd_m and opd_per_mirror_position must be > 0"
        )
    if fts.samples_per_ifg < 2:
        raise ValueError("instrument.fts.samples_per_ifg must be >= 2")
    if not 0 < fts.modulation_efficiency <= 1:
        raise ValueError("instrument.fts.modulation_efficiency must be in (0, 1]")
    opd_step_m = 2 * inst.max_opd_m / (fts.samples_per_ifg - 1)
    if config.ifg.simulate and opd_step_m * spec.freq_max_ghz * 1e9 > 0.5 * C_LIGHT_M_S:
        raise ValueError(
            "instrument.fts.samples_per_ifg too few to sample "
            "instrument.spectral.freq_max_ghz"
        )
    _validate_filter_curves(config)
    _validate_generation_grid(config, opd_step_m)
    if config.ifg.apodization not in APODIZATIONS:
        raise ValueError(f"ifg.apodization must be one of {APODIZATIONS}")
    if not 0 < config.ifg.kaiser_beta <= 50:
        raise ValueError("ifg.kaiser_beta must be in (0, 50]")
    if not config.ifg.simulate and config.ifg.apodization != "none":
        warnings.warn(
            "ifg.apodization acts only in the IFG domain (ifg.simulate = true): "
            "ignored in the spectral domain",
            stacklevel=2,
        )
    if config.ifg.fit_basis not in FIT_BASES:
        raise ValueError(f"ifg.fit_basis must be one of {FIT_BASES}")
    if not config.ifg.simulate and config.ifg.fit_basis != "support":
        warnings.warn(
            "ifg.fit_basis acts only in the IFG domain (ifg.simulate = true): "
            "ignored in the spectral domain",
            stacklevel=2,
        )
    st = config.static_sky
    for model in st.models:
        if model.startswith(FORBIDDEN_STATIC_MODELS):
            raise ValueError(f"static_sky.models: '{model}' is not allowed (ADR 0002)")
    if st.sampling not in ("alm", "nearest"):
        raise ValueError("static_sky.sampling must be 'alm' or 'nearest'")
    if st.lmax < 1 or st.nside < 1:
        raise ValueError("static_sky: nside and lmax must be >= 1")
    if not 0 <= st.rank_epsilon < 1:  # also NaN
        raise ValueError("static_sky.rank_epsilon must be in [0, 1) (0 = off)")
    orbit = config.spacecraft.orbit
    if orbit.preset is not None and orbit.preset not in ORBIT_PRESETS:
        raise ValueError(
            f"spacecraft.orbit.preset must be one of {tuple(ORBIT_PRESETS)}"
        )
    if (
        min(
            orbit.lissajous_amplitude_x_km,
            orbit.lissajous_amplitude_y_km,
            orbit.lissajous_amplitude_z_km,
        )
        < 0
    ):
        raise ValueError("spacecraft.orbit: Lissajous amplitudes must be >= 0")
    if orbit.lissajous_period_xy_days <= 0 or orbit.lissajous_period_z_days <= 0:
        raise ValueError("spacecraft.orbit: Lissajous periods must be > 0")
    if config.zodi.gauss_quad_degree < 1:
        raise ValueError("zodi.gauss_quad_degree must be >= 1")
    if config.simulation.nthreads is not None and config.simulation.nthreads < 1:
        raise ValueError(
            "simulation.nthreads must be >= 1 (omit it: OMP_NUM_THREADS or 1)"
        )
    if not bbir.setpoints_k or len(bbir.port_offsets_k) != 2:
        raise ValueError(
            "instrument.bbir: setpoints_k non-empty, port_offsets_k of length 2"
        )
    if sched.recycling_scans == 0 and len(set(bbir.setpoints_k)) > 1:
        raise ValueError(
            "instrument.bbir.setpoints_k: set-point changes need Recycling windows "
            "(schedule.recycling_scans > 0), the transient is not modelled"
        )
    if bbir.hf_cavity_k != 0:
        raise ValueError(
            "instrument.bbir.hf_cavity_k: the HF cavity is not modelled yet, use 0"
        )
    if spec.freq_min_ghz < spec.band_min_ghz or spec.freq_max_ghz > spec.band_max_ghz:
        raise ValueError(
            "instrument.spectral: the frequency grid must lie inside the band"
        )
    if not spec.band_min_ghz < spec.dichroic_split_ghz < spec.band_max_ghz:
        raise ValueError(
            "instrument.spectral: dichroic_split_ghz must lie inside the band"
        )
    if opt.beam_fwhm_deg <= 0 or opt.aperture_diameter_m <= 0:
        raise ValueError(
            "instrument.optics: beam_fwhm_deg and aperture_diameter_m must be > 0"
        )
    if opt.beam_shape not in BEAM_SHAPES:
        raise ValueError(f"instrument.optics.beam_shape must be one of {BEAM_SHAPES}")
    if not opt.efficiency > 0:
        raise ValueError("instrument.optics.efficiency must be > 0")
    if len(opt.emissivity) != len(opt.temperature_k):
        raise ValueError(
            "instrument.optics: emissivity and temperature_k need equal lengths"
        )
    if any(not 0 <= e <= 1 for e in opt.emissivity) or any(
        not t > 0 for t in opt.temperature_k
    ):
        raise ValueError(
            "instrument.optics: emissivities in [0, 1] and temperatures > 0"
        )
    for nside in config.maps.nsides:
        if not hp.isnsideok(nside, nest=True):  # powers of 2 only
            raise ValueError(f"maps.nsides: {nside} is not a power of 2")
    # spectral resolution c / (2 x_max) must resolve the grid step
    if inst.max_opd_m * spec.freq_step_ghz * 1e9 < 0.5 * C_LIGHT_M_S * (1 - 1e-9):
        raise ValueError(
            "instrument.fts.max_opd_m too short for instrument.spectral.freq_step_ghz"
        )
    if min(det.nep_lf_w_sqrt_hz, det.nep_hf_w_sqrt_hz, det.absorptivity) <= 0:
        raise ValueError(
            "instrument.detectors: nep_lf/hf_w_sqrt_hz and absorptivity must be > 0"
        )
    if det.nep_model not in NEP_MODELS:
        raise ValueError(f"instrument.detectors.nep_model must be one of {NEP_MODELS}")
    fknees_hz = [det.fknee_lf_mhz * 1e-3, det.fknee_hf_mhz * 1e-3]
    if min(fknees_hz) < 0 or det.one_over_f_alpha <= 0 or det.one_over_f_fmin_hz <= 0:
        raise ValueError(
            "instrument.detectors: fknee_lf/hf_mhz >= 0, one_over_f_alpha and "
            "_fmin_hz > 0"
        )
    if max(fknees_hz) > 0:
        if not config.ifg.simulate:
            raise ValueError(
                "instrument.detectors: 1/f noise (fknee_*_mhz > 0) needs ifg.simulate"
            )
        sample_rate_hz = fts.samples_per_ifg / fts.ifg_duration_s
        if any(
            0 < f <= det.one_over_f_fmin_hz or f >= sample_rate_hz / 2
            for f in fknees_hz
        ):
            raise ValueError(
                "instrument.detectors: fknee_*_mhz must lie between "
                "one_over_f_fmin_hz and the Nyquist frequency of the IFG samples"
            )
    rc = inst.response
    if len(rc.gain) != 4 or len(rc.offset_emissivity) != 4:
        raise ValueError(
            "instrument.response: gain and offset_emissivity need one value per DU (4)"
        )
    if min(rc.gain) <= 0 or rc.gain_rms < 0 or rc.instrument_temperature_k <= 0:
        raise ValueError(
            "instrument.response: gain > 0, gain_rms >= 0 and "
            "instrument_temperature_k > 0"
        )
    if (
        min(rc.gain_drift_sigma, rc.gain_drift_fknee_mhz) < 0
        or rc.gain_drift_alpha <= 0
        or rc.gain_drift_fmin_hz <= 0
    ):
        raise ValueError(
            "instrument.response: gain_drift_sigma, _fknee_mhz >= 0; "
            "_alpha, _fmin_hz > 0"
        )
    fknee_hz = rc.gain_drift_fknee_mhz * 1e-3
    if fknee_hz > 0 and not (
        rc.gain_drift_fmin_hz < fknee_hz < 0.5 / fts.ifg_duration_s
    ):
        raise ValueError(
            "instrument.response.gain_drift_fknee_mhz must lie between "
            "gain_drift_fmin_hz and the Nyquist frequency of the IFGs"
        )
    if config.calibration.solution not in CALIBRATION_SOLUTIONS:
        raise ValueError(f"calibration.solution must be one of {CALIBRATION_SOLUTIONS}")
    Time(config.simulation.mission_start, scale="tdb")  # raises if malformed


def _is_multiple(value: float, step: float) -> bool:
    """``value`` is an integer multiple of ``step``, to rounding."""
    ratio = value / step
    return abs(ratio - round(ratio)) < 1e-9 * max(1.0, abs(ratio))


def uses_cubic_quadrature(ifg: IFGConfig) -> bool:
    """Cubic quadrature on a generation grid (the instrument grid keeps the sum)."""
    return (
        ifg.generation_quadrature == "cubic"
        and ifg.generation_freq_step_ghz is not None
    )


def cubic_stencil_range(lo_ghz: float, hi_ghz: float, step: float) -> tuple[int, int]:
    """Grid indices k (points k × step) that cubic interpolation over [lo, hi] uses.

    Each interval [k, k + 1] that meets [lo, hi] is interpolated from the
    points k − 1 … k + 2: from one point below the interval holding ``lo`` to
    one above the interval holding ``hi``. Where the grid stops earlier (k = 0,
    or above ``ifg.generation_freq_max_ghz``) the end intervals take a
    one-sided stencil, so only k_lo + 1 … k_hi − 1 are required.
    """
    k_lo = math.floor(lo_ghz / step + 1e-9) - 1
    k_hi = math.ceil(hi_ghz / step - 1e-9) + 1
    return k_lo, k_hi


def _validate_filter_curves(config: Config) -> None:
    """Filter curves: readable, valid, transmitting in the band of their DUs."""
    inst = config.instrument.spectral
    bands = {
        "lf": (inst.band_min_ghz, inst.dichroic_split_ghz),
        "hf": (inst.dichroic_split_ghz, inst.band_max_ghz),
    }
    for kind, (band_lo, band_hi) in bands.items():
        path = filter_curve_path(config, kind)
        if path is None:
            continue
        if not path.is_file():
            raise ValueError(f"instrument.spectral.filter_{kind}_path: no file {path}")
        try:
            curve = load_filter_curve(path)
        except ValueError as error:
            raise ValueError(
                f"instrument.spectral.filter_{kind}_path: {error}"
            ) from error
        support_lo, support_hi = curve.support_ghz()
        if support_hi <= band_lo or support_lo >= band_hi:
            raise ValueError(
                f"instrument.spectral.filter_{kind}_path: the filter does not transmit in "
                f"the {kind.upper()} band, {band_lo:g}–{band_hi:g} GHz"
            )


def _validate_generation_grid(config: Config, opd_step_m: float) -> None:
    """IFG generation grid and band edges (docs: Interferogram)."""
    ifg, inst = config.ifg, config.instrument.spectral
    step, max_ghz = ifg.generation_freq_step_ghz, ifg.generation_freq_max_ghz
    if (step is None) != (max_ghz is None):
        raise ValueError(
            "ifg: set both generation_freq_step_ghz and generation_freq_max_ghz, "
            "or neither"
        )
    if ifg.generation_quadrature not in GENERATION_QUADRATURES:
        raise ValueError(
            f"ifg.generation_quadrature must be one of {GENERATION_QUADRATURES}"
        )
    cubic = uses_cubic_quadrature(ifg)
    if step is not None:
        if step <= 0:
            raise ValueError("ifg.generation_freq_step_ghz must be > 0")
        # midpoint: every instrument bin centre is a generation frequency
        if not cubic and not (
            _is_multiple(inst.freq_step_ghz, step)
            and _is_multiple(inst.freq_min_ghz, step)
        ):
            raise ValueError(
                "ifg.generation_freq_step_ghz must divide instrument.spectral."
                "freq_step_ghz and freq_min_ghz"
            )
        if max_ghz < inst.freq_max_ghz:
            raise ValueError(
                "ifg.generation_freq_max_ghz must be >= instrument.spectral.freq_max_ghz"
            )
        if cubic:
            lo, hi = _transmitted_range_ghz(config)
            k_lo, k_hi = cubic_stencil_range(lo, hi, step)
            # grid points at or beyond both ends of the transmitted band (one
            # more on each side when available, for a centred stencil)
            if k_lo + 1 < 1 or (k_hi - 1) * step > max_ghz * (1 + 1e-12):
                raise ValueError(
                    "ifg.generation_quadrature = 'cubic': the grid must cover the "
                    f"transmitted band, {(k_lo + 1) * step:g}–{(k_hi - 1) * step:g} "
                    "GHz (lower generation_freq_step_ghz or raise "
                    "generation_freq_max_ghz)"
                )
        if ifg.simulate and opd_step_m * max_ghz * 1e9 > 0.5 * C_LIGHT_M_S:
            raise ValueError(
                "ifg.generation_freq_max_ghz above the Nyquist frequency of the "
                "OPD sampling, c / (2 OPD step)"
            )
    filters = inst.filter_lf_path is not None or inst.filter_hf_path is not None
    if not ifg.simulate and (
        step is not None or inst.band_edge_width_ghz > 0 or filters
    ):
        warnings.warn(
            "ifg.generation_freq_*, instrument.spectral.band_edge_width_ghz and the "
            "filter curves act only in the IFG domain (ifg.simulate = true): "
            "ignored in the spectral domain (the filter curves still enter the photon NEP)",
            stacklevel=3,
        )
    w = inst.band_edge_width_ghz
    lo, split, hi = inst.band_min_ghz, inst.dichroic_split_ghz, inst.band_max_ghz
    if not w >= 0 or w / 2 >= lo or w > split - lo or w > hi - split:
        raise ValueError(
            "instrument.spectral.band_edge_width_ghz must be >= 0, below 2 band_min_ghz "
            "(transmission above 0 GHz), with non-overlapping edges"
        )


def _transmitted_range_ghz(config: Config) -> tuple[float, float]:
    """Lowest and highest frequency any DU transmits (band edges or filter curves)."""
    inst = config.instrument.spectral
    w = inst.band_edge_width_ghz
    ranges = {
        "lf": (inst.band_min_ghz - w / 2, inst.dichroic_split_ghz + w / 2),
        "hf": (inst.dichroic_split_ghz - w / 2, inst.band_max_ghz + w / 2),
    }
    for kind in FILTER_KINDS:
        path = filter_curve_path(config, kind)
        if path is not None:
            ranges[kind] = load_filter_curve(path).support_ghz()
    return min(r[0] for r in ranges.values()), max(r[1] for r in ranges.values())
