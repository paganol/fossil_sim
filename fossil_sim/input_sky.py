"""Input sky.

v0.1.1: Isotropic backgrounds observed with the exact Boost (ADR 0002),

    I_obs(ν, n̂) = (ν / ν′)³ I_rest(ν′),   ν′ = ν γ (1 − β·n̂),

with β = (v_sun + v_orbit(t)) / c and n̂ the observed direction. The beam
acts on the anisotropic part only, through b₁ = exp(−σ²).

v0.1.3: zodiacal light from zodipy, seen from the spacecraft position.

v0.1.2: the Static sky, following the design of litebird_sim's
``SkyGenerator``: pysm3 maps per frequency -> alm, Gaussian beam, rotation to
the J2000 ecliptic, cached on disk, sampled along the Ring circles with
``ducc0.sht.synthesis_general``. Galactic models are defined in the
barycentric frame and receive the first-order orbital Doppler term; CMB
anisotropies and extragalactic models are defined in the CMB rest frame and
receive the solar + orbital one (ADR 0003).
"""

import hashlib
import json
import uuid
from collections.abc import Callable
from concurrent.futures import ThreadPoolExecutor
from dataclasses import replace
from pathlib import Path

import ducc0
import h5py
import healpy as hp
import numpy as np
from astropy import units as u
from astropy.coordinates import BarycentricMeanEcliptic, SkyCoord
from numpy.polynomial.chebyshev import chebvander

from .beam import beam_window
from .config import (
    EXTRAGALACTIC_STATIC_MODELS,
    Config,
    SkyConfig,
    StaticSkyConfig,
    resolve_nthreads,
)
from .constants import C_LIGHT_M_S
from .spectra import (
    blackbody_mjy_sr,
    cib_mjy_sr,
    extragalactic_co_mjy_sr,
    mu_distortion_mjy_sr,
    relativistic_sz_correction_mjy_sr,
    y_distortion_mjy_sr,
)

C_LIGHT_KM_S = C_LIGHT_M_S / 1e3


def isotropic_background_mjy_sr(freq_ghz: np.ndarray, sky: SkyConfig) -> np.ndarray:
    """Sum of the Isotropic backgrounds in the CMB rest frame, in MJy/sr."""
    t_cmb_k = sky.t_cmb_k
    total = np.zeros(np.shape(freq_ghz))
    if sky.include_cmb_blackbody:
        total += blackbody_mjy_sr(freq_ghz, t_cmb_k)
    if sky.y:
        total += y_distortion_mjy_sr(freq_ghz, sky.y, t_cmb_k)
        total += relativistic_sz_correction_mjy_sr(
            freq_ghz, sky.y, sky.y_electron_temperature_kev, t_cmb_k
        )
    if sky.mu:
        total += mu_distortion_mjy_sr(freq_ghz, sky.mu, t_cmb_k)
    if sky.cib_amplitude:
        total += cib_mjy_sr(
            freq_ghz,
            sky.cib_amplitude,
            sky.cib_spectral_index,
            sky.cib_temperature_k,
            sky.cib_reference_freq_ghz,
        )
    if sky.co_amplitude:
        total += extragalactic_co_mjy_sr(freq_ghz, sky.co_amplitude)
    return total


def solar_velocity_km_s(sky: SkyConfig) -> np.ndarray:
    """Velocity of the Sun with respect to the CMB, J2000 ecliptic, in km/s."""
    direction = SkyCoord(
        l=sky.solar_velocity_gal_lon_deg * u.deg,
        b=sky.solar_velocity_gal_lat_deg * u.deg,
        frame="galactic",
    ).transform_to(BarycentricMeanEcliptic(equinox="J2000"))
    return sky.solar_velocity_km_s * direction.cartesian.xyz.value


def dipole_beam_factor(beam_fwhm_deg: float, shape: str = "gaussian") -> float:
    """Beam window at ℓ = 1: exp(−σ²) (Gaussian) or (1 + cos α) / 2 (top-hat).

    >>> round(1 - dipole_beam_factor(1.6), 6)
    0.000141
    """
    return float(beam_window(beam_fwhm_deg, 1, shape)[1])


# Chebyshev nodes in the boost factor ν′/ν for the smooth Isotropic backgrounds:
# over |ν′/ν − 1| ≲ 1.3e-3 the error is ~(1.3e-3 x / 2)^n / n! relative, below
# rounding up to 2 THz (x ≈ 35)
BOOST_CHEBYSHEV_NODES = 12
# Wider ranges of ν′/ν (larger than any physical velocity) are evaluated directly
BOOST_CHEBYSHEV_MAX_HALF_WIDTH = 1.5e-3


def _boosted_spectra_mjy_sr(
    freq_ghz: np.ndarray, factor: np.ndarray, sky: SkyConfig
) -> np.ndarray:
    """(ν / ν′)³ I_rest(ν′) for each boost factor ν′ / ν, shape (n, n_freq).

    The smooth backgrounds are evaluated at BOOST_CHEBYSHEV_NODES factors
    spanning ``factor`` and interpolated (equal to the direct evaluation to
    rounding; ranges wider than BOOST_CHEBYSHEV_MAX_HALF_WIDTH are evaluated
    directly); extragalactic CO, a piecewise-linear template, is evaluated
    for each factor.
    """

    def direct(f, s):
        return isotropic_background_mjy_sr(freq_ghz[None, :] * f[:, None], s) / (
            f[:, None] ** 3
        )

    low, high = factor.min(), factor.max()
    n_nodes = BOOST_CHEBYSHEV_NODES
    centre, half_width = 0.5 * (high + low), 0.5 * (high - low)
    if (
        factor.size <= n_nodes
        or half_width == 0
        or half_width > BOOST_CHEBYSHEV_MAX_HALF_WIDTH
    ):
        return direct(factor, sky)
    k = np.arange(n_nodes)
    angle = np.pi * (k + 0.5) / n_nodes
    values = direct(centre + half_width * np.cos(angle), replace(sky, co_amplitude=0.0))
    coefficients = 2.0 / n_nodes * np.cos(np.outer(k, angle)) @ values
    coefficients[0] /= 2
    observed = chebvander((factor - centre) / half_width, n_nodes - 1) @ coefficients
    if sky.co_amplitude:
        observed += extragalactic_co_mjy_sr(
            freq_ghz[None, :] * factor[:, None], sky.co_amplitude
        ) / (factor[:, None] ** 3)
    return observed


def _same_params(a: dict, b: dict) -> bool:
    """Equal parameter dictionaries, values compared as arrays."""
    return a.keys() == b.keys() and all(np.array_equal(a[k], b[k]) for k in a)


def boosted_isotropic_background_mjy_sr(
    freq_ghz: np.ndarray,
    direction: np.ndarray,
    velocity_km_s: np.ndarray,
    sky: SkyConfig,
    beam_factor: float = 1.0,
) -> np.ndarray:
    """Observed Isotropic backgrounds along each direction.

    Parameters
    ----------
    freq_ghz : ndarray, shape (n_freq,)
    direction : ndarray, shape (n, 3)
        Observed directions (unit vectors).
    velocity_km_s : ndarray, shape (n, 3) or (3,)
        Observer velocity with respect to the CMB.
    sky : SkyConfig
    beam_factor : float
        Factor applied to the anisotropic part (b₁ of the beam, 1 = no beam).
        It multiplies all of ``observed − rest``, β² terms included (quadrupole
        should take b₂, the boost monopole no factor): error ~1e-10 relative.

    Returns
    -------
    ndarray, shape (n, n_freq), in MJy/sr
    """
    beta = np.broadcast_to(velocity_km_s, direction.shape) / C_LIGHT_KM_S
    gamma = 1.0 / np.sqrt(1.0 - np.sum(beta**2, axis=1))
    factor = gamma * (1.0 - np.sum(beta * direction, axis=1))  # ν′ / ν
    observed = _boosted_spectra_mjy_sr(freq_ghz, factor, sky)
    if beam_factor != 1.0:
        rest = isotropic_background_mjy_sr(freq_ghz, sky)[None, :]
        observed = rest + beam_factor * (observed - rest)
    return observed


# Relative accuracy of ducc0's synthesis at arbitrary positions
SYNTHESIS_EPSILON = 1e-9
# Half step in ln ν of the central difference giving dI/d ln ν from pysm3:
# for I ∝ ν^α the slope is off by α³ε²/6 · I (1.3e-4 I for α = 2)
DOPPLER_LOG_STEP = 1e-2

# (freq_ghz) -> (barycentric map, cosmological map), MJy/sr, Galactic coordinates
EmissionFunction = Callable[[float], tuple[np.ndarray, np.ndarray]]


def is_cosmological_model(model: str) -> bool:
    """CMB anisotropies (``c1``…``c7``) and extragalactic models: CMB rest frame.

    >>> [is_cosmological_model(m) for m in ("c1", "cib1", "tsz1", "d2", "s1")]
    [True, True, True, False, False]
    """
    cmb = model[0] == "c" and model[1:].isdigit()
    return cmb or model.startswith(EXTRAGALACTIC_STATIC_MODELS)


def pysm3_emission(models: tuple[str, ...], nside: int) -> EmissionFunction:
    """pysm3 total intensity of the barycentric (Galactic) and cosmological models."""
    import pysm3
    import pysm3.units as pysm_units

    def sky(names):
        if not names:
            return None
        return pysm3.Sky(nside=nside, preset_strings=list(names), output_unit="MJy/sr")

    barycentric = sky([m for m in models if not is_cosmological_model(m)])
    cosmological = sky([m for m in models if is_cosmological_model(m)])
    zero = np.zeros(hp.nside2npix(nside))

    def emission(freq_ghz: float) -> tuple[np.ndarray, np.ndarray]:
        freq = freq_ghz * pysm_units.GHz
        return tuple(
            zero if s is None else np.asarray(s.get_emission(freq)[0].value)
            for s in (barycentric, cosmological)
        )

    return emission


def static_sky_cache_key(
    config: StaticSkyConfig,
    freq_ghz: np.ndarray,
    fwhm_deg: float,
    beam_shape: str = "gaussian",
) -> str:
    """Hash of everything that determines the Static-sky cubes."""
    import pysm3

    content = {
        "format": 2,
        "models": list(config.models),
        "nside_eval": 2 * config.nside,
        "lmax": config.lmax,
        "fwhm_deg": fwhm_deg,
        "freq_ghz": [float(f) for f in freq_ghz],
        "doppler_log_step": DOPPLER_LOG_STEP if config.doppler else None,
        "pysm3": pysm3.__version__,
    }
    if beam_shape != "gaussian":  # Gaussian cubes keep their earlier key
        content["beam_shape"] = beam_shape
    return hashlib.sha256(json.dumps(content, sort_keys=True).encode()).hexdigest()


def build_static_sky_alm(
    config: StaticSkyConfig,
    freq_ghz: np.ndarray,
    fwhm_deg: float,
    emission: EmissionFunction | None = None,
    beam_shape: str = "gaussian",
) -> tuple[np.ndarray, np.ndarray | None]:
    """Static-sky alm cubes, MJy/sr, J2000 ecliptic.

    For each frequency: maps -> alm (3 iterations), monopole of the
    cosmological part removed, beam window of ``beam_shape``
    (:func:`fossil_sim.beam.beam_window`), rotation Galactic -> ecliptic.

    Returns
    -------
    alm : ndarray, shape (n_freq, 1, n_alm)
        Total intensity I.
    doppler_alm : ndarray, shape (2, n_freq, 1, n_alm), or None
        K = 3 I − dI/d ln ν of the barycentric and of the cosmological part
        (ADR 0003), with dI/d ln ν from pysm3 at ν e^{±ε}; None when
        ``config.doppler`` is false.
    """
    if emission is None:
        emission = pysm3_emission(config.models, 2 * config.nside)
    lmax = config.lmax
    beam = beam_window(fwhm_deg, lmax, beam_shape)
    rotator = hp.Rotator(coord=["G", "E"])

    def to_alm(barycentric_map, cosmological_map):
        alm = hp.map2alm(barycentric_map, lmax=lmax, iter=3)
        cosmological = hp.map2alm(cosmological_map, lmax=lmax, iter=3)
        cosmological[0] = 0.0  # a_00: the monopole belongs to the Isotropic backgrounds
        return [
            rotator.rotate_alm(hp.almxfl(a, beam), lmax=lmax)
            for a in (alm, cosmological)
        ]

    n_alm = hp.Alm.getsize(lmax)
    cube = np.empty((freq_ghz.size, 1, n_alm), dtype=np.complex128)
    doppler = (
        np.empty((2, freq_ghz.size, 1, n_alm), dtype=np.complex128)
        if config.doppler
        else None
    )
    eps = DOPPLER_LOG_STEP
    for i, freq in enumerate(freq_ghz):
        maps = emission(float(freq))
        barycentric, cosmological = to_alm(*maps)
        cube[i, 0] = barycentric + cosmological
        if doppler is not None:
            up = emission(float(freq) * np.exp(eps))
            down = emission(float(freq) * np.exp(-eps))
            k_maps = [3 * m - (u - d) / (2 * eps) for m, u, d in zip(maps, up, down)]
            doppler[:, i, 0] = to_alm(*k_maps)
    return cube, doppler


def compress_alm_cube(
    cube: np.ndarray, lmax: int, epsilon: float
) -> tuple[np.ndarray, np.ndarray]:
    """Low-rank factorization in frequency of an alm cube, (n_freq, n_alm).

    Returns real ``coefficients`` (n_freq, K) and alm ``basis`` (K, n_alm)
    with ``coefficients @ basis`` equal to ``cube`` within ``epsilon`` times
    the rms of each frequency map (map-space rms, through the alm norm with m >
    0 counted twice). From the SVD of the cube with each frequency normalized,
    real and imaginary parts as separate columns: the real coefficients keep
    the basis a valid alm of a real map, so that synthesis commutes with the sum.
    """
    m = np.concatenate([np.full(lmax + 1 - mm, mm) for mm in range(lmax + 1)])
    weight = np.where(m > 0, np.sqrt(2.0), 1.0)
    weighted = cube * weight
    x = np.concatenate([weighted.real, weighted.imag], axis=1)
    norms = np.linalg.norm(x, axis=1)
    norms[norms == 0] = 1.0
    u, s, vh = np.linalg.svd(x / norms[:, None], full_matrices=False)
    # relative residual of each frequency keeping k components: tail[:, k]
    tail = np.sqrt(np.cumsum(((u * s) ** 2)[:, ::-1], axis=1)[:, ::-1])
    above = np.flatnonzero(tail.max(axis=0) > epsilon)
    rank = max(1, above[-1] + 1 if above.size else 0)
    coefficients = norms[:, None] * u[:, :rank] * s[:rank]
    n_alm = cube.shape[1]
    basis = (vh[:rank, :n_alm] + 1j * vh[:rank, n_alm:]) / weight
    return coefficients, basis


class StaticSky:
    """Static sky cubes, loaded from (or written to) the cache, sampled per direction.

    With ``sampling = "alm"`` and ``rank_epsilon > 0`` each cube is
    synthesized through its low-rank factorization in frequency
    (:func:`compress_alm_cube`, accuracy ``rank_epsilon``), cached next to the
    cubes: a few tens of syntheses instead of one per frequency (about 37 for
    I and 49 + 1 for the Doppler K at 10⁻⁹ on the 690-frequency grid), and
    the cubes are not loaded at all once the factorization is cached. With
    ``rank_epsilon = 0``, one synthesis per frequency.

    Parameters
    ----------
    config : StaticSkyConfig
    freq_ghz : ndarray
        Frequency grid.
    fwhm_deg : float
        Beam width: FWHM (Gaussian) or full width (top-hat).
    emission : callable, optional
        Map generator, (barycentric, cosmological) per frequency (default:
        pysm3 with ``config.models``).
    nthreads : int, optional
        Concurrent syntheses (default: ``OMP_NUM_THREADS``, or 1 when unset).
    beam_shape : str, optional
        ``"gaussian"`` (default) or ``"top_hat"`` (:mod:`fossil_sim.beam`).
    """

    def __init__(
        self,
        config: StaticSkyConfig,
        freq_ghz: np.ndarray,
        fwhm_deg: float,
        emission: EmissionFunction | None = None,
        nthreads: int | None = None,
        beam_shape: str = "gaussian",
    ) -> None:
        self.config = config
        self.freq_ghz = np.asarray(freq_ghz)
        # one synthesis per thread: faster than ducc0's threads on short calls;
        # nthreads None: OMP_NUM_THREADS or 1 (fossil_sim.config.resolve_nthreads)
        self._pool = ThreadPoolExecutor(resolve_nthreads(nthreads))
        self.beam_shape = beam_shape
        key = static_sky_cache_key(config, self.freq_ghz, fwhm_deg, beam_shape)
        self.path = Path(config.cache_dir) / f"static_sky_{key[:16]}.h5"
        self.low_rank_path = self.path.with_name(
            f"{self.path.stem}_low_rank_{config.rank_epsilon:.0e}.h5"
        )
        self.alm = self.doppler_alm = None
        self.maps = self.doppler_maps = None
        # (coefficients, basis) of I, then of the two Doppler K cubes
        self.low_rank = None
        factorize = config.sampling == "alm" and config.rank_epsilon > 0
        if factorize and self._read_low_rank(key):
            return
        self._load_or_build(key, fwhm_deg, emission)
        if config.sampling == "nearest":
            self.maps = self._alm2map(self.alm)
            if self.doppler_alm is not None:
                self.doppler_maps = np.stack(
                    [self._alm2map(c) for c in self.doppler_alm]
                )
        if not factorize:
            return
        cubes = (
            [self.alm] if self.doppler_alm is None else [self.alm, *self.doppler_alm]
        )
        self.low_rank = [
            compress_alm_cube(c[:, 0], config.lmax, config.rank_epsilon) for c in cubes
        ]
        _write_atomically(
            self.low_rank_path,
            {
                f"{name}_{i}": array
                for i, part in enumerate(self.low_rank)
                for name, array in zip(("coefficients", "basis"), part, strict=True)
            },
            {"cache_key": key, "rank_epsilon": config.rank_epsilon},
        )

    def _load_or_build(self, key, fwhm_deg, emission) -> None:
        if self.path.exists():
            with h5py.File(self.path, "r") as f:
                if f.attrs["cache_key"] != key:
                    raise RuntimeError(f"Cache key mismatch in {self.path}")
                self.alm = f["alm"][()]
                self.doppler_alm = f["doppler_alm"][()] if "doppler_alm" in f else None
            return
        self.alm, self.doppler_alm = build_static_sky_alm(
            self.config, self.freq_ghz, fwhm_deg, emission, self.beam_shape
        )
        datasets = {"alm": self.alm, "freq_ghz": self.freq_ghz}
        if self.doppler_alm is not None:
            datasets["doppler_alm"] = self.doppler_alm
        _write_atomically(
            self.path,
            datasets,
            {"cache_key": key, "unit": "MJy/sr", "coord": "J2000 ecliptic"},
        )

    def _read_low_rank(self, key: str) -> bool:
        if not self.low_rank_path.exists():
            return False
        with h5py.File(self.low_rank_path, "r") as f:
            stored = f.attrs["rank_epsilon"]
            if f.attrs["cache_key"] != key or stored != self.config.rank_epsilon:
                return False
            parts = 3 if self.config.doppler else 1
            self.low_rank = [
                (f[f"coefficients_{i}"][()], f[f"basis_{i}"][()]) for i in range(parts)
            ]
        return True

    @property
    def ranks(self) -> list[int]:
        """Number of syntheses per cube (I, then the Doppler K cubes)."""
        if self.low_rank is None:
            return []
        return [basis.shape[0] for _, basis in self.low_rank]

    def _alm2map(self, cube: np.ndarray) -> np.ndarray:
        nside, lmax = self.config.nside, self.config.lmax
        return np.stack([hp.alm2map(a[0], nside, lmax=lmax) for a in cube])

    def _synthesize(self, part: int, direction: np.ndarray) -> np.ndarray:
        """Cube ``part`` (0: I, 1–2: Doppler K) along each direction, (n, n_freq)."""
        if self.low_rank is not None:
            coefficients, basis = self.low_rank[part]
            return self._synthesize_alm(basis, direction) @ coefficients.T
        if self.maps is not None:
            theta, phi = hp.vec2ang(direction)
            maps = self.maps if part == 0 else self.doppler_maps[part - 1]
            pixels = hp.ang2pix(self.config.nside, theta, phi)
            return maps[:, pixels].T.copy()
        cube = self.alm if part == 0 else self.doppler_alm[part - 1]
        return self._synthesize_alm(cube[:, 0], direction)

    def _synthesize_alm(self, alms: np.ndarray, direction: np.ndarray) -> np.ndarray:
        """Maps of the alm rows ``alms`` (m, n_alm) along each direction, (n, m)."""
        loc = np.column_stack(hp.vec2ang(direction))

        def synthesize(alm):
            return ducc0.sht.synthesis_general(
                alm=alm[None],
                spin=0,
                lmax=self.config.lmax,
                loc=loc,
                epsilon=SYNTHESIS_EPSILON,
                nthreads=1,
            )[0]

        return np.column_stack(list(self._pool.map(synthesize, alms)))

    def amplitudes(self, direction: np.ndarray) -> list[np.ndarray]:
        """Low-rank amplitudes of each cube (I, then the Doppler K), each (n, K).

        The cube is ``amplitudes @ spectra.T``, with ``spectra`` the
        coefficients in :attr:`low_rank` (n_freq, K). Requires ``sampling = "alm"``
        and ``rank_epsilon > 0``.
        """
        if self.low_rank is None:
            raise ValueError(
                "Low-rank amplitudes need sampling = 'alm' and rank_epsilon > 0"
            )
        return [self._synthesize_alm(basis, direction) for _, basis in self.low_rank]

    def sample(self, direction: np.ndarray) -> np.ndarray:
        """Static sky along each direction, shape (n, n_freq), MJy/sr."""
        return self._synthesize(0, direction)

    def sample_doppler(self, direction: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """K = 3 I − dI/d ln ν of the barycentric and cosmological parts, each (n, n_freq)."""
        if not self.config.doppler:
            raise ValueError("Static sky built with doppler = false")
        return self._synthesize(1, direction), self._synthesize(2, direction)


def _write_atomically(path: Path, datasets: dict, attrs: dict) -> None:
    """HDF5 file through a per-process temporary: concurrent writers do not collide."""
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f"{path.name}.{uuid.uuid4().hex}.tmp")
    with h5py.File(tmp, "w") as f:
        for name, data in datasets.items():
            f.create_dataset(name, data=data)
        f.attrs.update(attrs)
    tmp.replace(path)


def static_doppler_mjy_sr(
    k_mjy_sr: np.ndarray, direction: np.ndarray, velocity_km_s: np.ndarray
) -> np.ndarray:
    """First-order Doppler of a Static-sky part, ΔI = (β·n̂) K (ADR 0003).

    ``k_mjy_sr`` is K = 3 I − dI/d ln ν of that part (:meth:`StaticSky.sample_doppler`),
    ``velocity_km_s`` the observer velocity in its frame, (n, 3) or (3,).
    ``k_mjy_sr`` has n as first axis, (n, n_freq) or (n, ..., n_freq).
    """
    beta_dot_n = doppler_factor(direction, velocity_km_s)
    return beta_dot_n.reshape((-1,) + (1,) * (k_mjy_sr.ndim - 1)) * k_mjy_sr


def doppler_factor(direction: np.ndarray, velocity_km_s: np.ndarray) -> np.ndarray:
    """β·n̂ of the first-order Doppler term, (n,); ``velocity_km_s`` (n, 3) or (3,)."""
    velocity_km_s = np.broadcast_to(velocity_km_s, direction.shape)
    return np.sum(velocity_km_s * direction, axis=1) / C_LIGHT_KM_S


# Directions per block in the single-pass zodiacal light (~48 MB at 132 bins)
ZODI_BLOCK_DIRECTIONS = 16384


class ZodiacalLight:
    """Zodiacal light per IFG, from zodipy, evaluated Ring by Ring.

    The Scans of a Ring retrace the same circle and only the observer moves
    (about 0.4° in 9.2 h). The emission is evaluated on the ``ifgs_per_scan``
    directions of each Ring at its start and end (for the last Ring, the end
    of the Recycling window) and linearly interpolated in time for each IFG.
    The observer is the spacecraft position of :class:`~fossil_sim.orbit.L2Orbit`.
    No beam smoothing and no Doppler effect from the dust motion are applied.
    """

    def __init__(self, config: Config, orbit, freq_ghz: np.ndarray) -> None:
        import zodipy
        from zodipy.brightness import kelsall_brightness_at_step

        self.config = config
        self.orbit = orbit
        self.freq_ghz = np.asarray(freq_ghz)
        zc = config.zodi
        self.models = [
            zodipy.Model(
                f * u.GHz,
                name=zc.model,
                extrapolate=zc.extrapolate,
                gauss_quad_degree=zc.gauss_quad_degree,
            )
            for f in self.freq_ghz
        ]
        reference = self.models[0]
        self._single_pass = all(
            m._ipd_model.brightness_at_step_callable is kelsall_brightness_at_step
            and _same_params(
                m._interped_shared_params, reference._interped_shared_params
            )
            and all(p["albedo"] == 0 for p in m._interped_comp_params.values())
            for m in self.models
        )

    def _single_pass_mjy_sr(self, coords: SkyCoord, obspos_au: np.ndarray):
        """Thermal emission at all frequencies in one line-of-sight pass, (n, n_freq).

        Same quadrature as ``zodipy.Model._evaluate`` (zodipy 1.1, private
        API), for Kelsall-type models without scattering (planck18): number
        density and grain temperature, independent of frequency, are computed
        once instead of once per frequency, and B_ν(T) enters through one matrix
        product with the tabulated temperatures. Equal to
        :meth:`zodipy.Model.evaluate` to rounding (test_zodi).
        """
        from zodipy.blackbody import TEMPERATURES
        from zodipy.bodies import arrange_obstimes, get_interp_bodypos
        from zodipy.line_of_sight import get_line_of_sight_range
        from zodipy.number_density import update_partial_earth_pos

        reference = self.models[0]
        mjd = coords.obstime.mjd
        # zodipy spans obstime[0]..obstime[-1]; min..max (at least two hourly
        # nodes) also covers unsorted blocks and a single instant
        earth_au = get_interp_bodypos(
            body="earth",
            obstimes=mjd,
            interp_obstimes=arrange_obstimes(
                mjd.min(), max(mjd.max(), mjd.min() + 1 / 24)
            ),
            ephemeris=reference._ephemeris,
        )
        u_los = coords.transform_to(BarycentricMeanEcliptic).cartesian.xyz.value
        start, stop = get_line_of_sight_range(
            reference._ipd_model.comps.keys(), u_los, obspos_au
        )
        density_funcs = update_partial_earth_pos(
            reference._number_density_partials, earth_pos=earth_au
        )
        t_0 = reference._interped_shared_params["T_0"]
        delta = reference._interped_shared_params["delta"]
        b_nu = np.stack([m._b_nu_table[1] for m in self.models])  # (n_freq, n_temp)
        points, weights = np.polynomial.legendre.leggauss(
            self.config.zodi.gauss_quad_degree
        )
        n_pix = u_los.shape[1]
        pixels = np.arange(n_pix)
        result = np.zeros((self.freq_ghz.size, n_pix))
        for label in reference._ipd_model.comps:
            half_length = 0.5 * (stop[label] - start[label])
            middle = 0.5 * (stop[label] + start[label])
            # weight of each tabulated temperature along each line of sight:
            # linear interpolation of B_ν(T) as np.interp, summed over the quadrature
            temperature_weights = np.zeros((TEMPERATURES.size, n_pix))
            for r, w in zip(points, weights, strict=True):
                x_helio = (half_length * r + middle) * u_los + obspos_au
                r_helio = np.sqrt(np.sum(x_helio**2, axis=0))
                position = np.interp(
                    t_0 * r_helio**-delta, TEMPERATURES, np.arange(TEMPERATURES.size)
                )
                i = np.minimum(position.astype(np.int64), TEMPERATURES.size - 2)
                fraction = position - i
                step = w * half_length * density_funcs[label](x_helio)
                temperature_weights[i, pixels] += step * (1 - fraction)
                temperature_weights[i + 1, pixels] += step * fraction
            emissivity = np.array(
                [m._interped_comp_params[label]["emissivity"] for m in self.models]
            )
            result += emissivity[:, None] * (b_nu @ temperature_weights)
        return result.T

    def evaluate(
        self,
        direction: np.ndarray,
        time_s: np.ndarray,
        block_directions: int = ZODI_BLOCK_DIRECTIONS,
    ) -> np.ndarray:
        """Zodiacal light along directions at the given times, (n, n_freq), MJy/sr.

        The single-pass evaluation processes at most ``block_directions``
        directions at a time, using about (100 + 2 n_freq) × 8 bytes each.
        """
        from astropy.time import TimeDelta

        obstime = self.config.simulation.mission_start_time + TimeDelta(
            time_s, format="sec"
        )
        lon_rad = np.arctan2(direction[:, 1], direction[:, 0])
        lat_rad = np.arcsin(np.clip(direction[:, 2], -1.0, 1.0))
        coords = SkyCoord(
            lon_rad * u.rad,
            lat_rad * u.rad,
            frame=BarycentricMeanEcliptic(equinox="J2000"),
            obstime=obstime,
        )
        obspos = (self.orbit.heliocentric_position_km(time_s).T * u.km).to(u.AU)
        if self._single_pass:
            obspos_au = obspos.to_value(u.AU)
            blocks = np.array_split(
                np.arange(direction.shape[0]),
                max(1, -(-direction.shape[0] // block_directions)),
            )
            return np.concatenate(
                [self._single_pass_mjy_sr(coords[b], obspos_au[:, b]) for b in blocks]
            )
        result = np.empty((direction.shape[0], self.freq_ghz.size))
        for i, model in enumerate(self.models):
            # serial: zodipy's process pool is rebuilt at every call (one per
            # frequency and Ring, on few directions), its overhead dominates
            emission = model.evaluate(coords, obspos=obspos, nprocesses=1)
            result[:, i] = emission.to_value(u.MJy / u.sr)
        return result

    def for_cycle(
        self, cycle_id: int, ring_axes: np.ndarray, table: np.ndarray
    ) -> np.ndarray:
        """Zodiacal light of the IFGs of one cycle (``table`` rows), (n, n_freq)."""
        from .scanning import ring_circles

        tl = self.config.timeline
        n_rings, n_phase = ring_axes.shape[0], tl.ifgs_per_scan
        ring_duration_s = tl.scans_per_ring * tl.scan_duration_s
        start_s = cycle_id * tl.cycle_duration_s + np.arange(n_rings) * ring_duration_s
        end_s = start_s + ring_duration_s
        end_s[-1] = (cycle_id + 1) * tl.cycle_duration_s  # last Ring covers Recycling
        circles = ring_circles(self.config, ring_axes)  # (n_rings, n_phase, 3)
        directions = np.concatenate([circles, circles], axis=0).reshape(-1, 3)
        times_s = np.repeat(np.concatenate([start_s, end_s]), n_phase)
        values = self.evaluate(directions, times_s).reshape(2, n_rings, n_phase, -1)

        ring = table["ring_in_cycle"]
        phase = table["ifg_in_scan"]
        weight = (table["time_mid_s"] - start_s[ring]) / (end_s[ring] - start_s[ring])
        first, last = values[0, ring, phase], values[1, ring, phase]
        return first + weight[:, None] * (last - first)
