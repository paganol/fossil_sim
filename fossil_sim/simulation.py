"""Streaming driver: one Cooler cycle at a time, maps accumulated on the fly.

Cycles are independent (ADR 0001): with an MPI communicator, rank ``r``
processes cycles ``r, r + size, ...`` and maps and statistics are summed at
the end, giving results identical to a serial run.
"""

from dataclasses import dataclass, field
from pathlib import Path

import h5py
import numba
import numpy as np
from threadpoolctl import threadpool_limits

from .config import MODES, Config, uses_cubic_quadrature
from .ifg import (
    GenerationWeights,
    cubic_generation_weights,
    du_interferograms,
    du_interferograms_low_rank,
    midpoint_generation_weights,
    opd_samples_m,
    sample_weights,
    static_basis_interferograms,
)
from .input_sky import (
    StaticSky,
    ZodiacalLight,
    boosted_isotropic_background_mjy_sr,
    dipole_beam_factor,
    doppler_factor,
    solar_velocity_km_s,
    static_doppler_mjy_sr,
)
from .instrument import (
    DetectorUnit,
    detector_units,
    du_transmission,
    frequency_grid_ghz,
    generation_mask,
    sky_frequency_grid_ghz,
)
from .mapmaking import DIAGNOSTIC_OUTPUTS, HitMaps, SpectralMaps
from .noise import (
    SampleNoise,
    du_noise_mjy_sr,
    ifg_solvers,
    sky_estimate_noise_covariance,
)
from .operations import (
    FLAG_NAMES,
    FLAG_SAA_EXCEEDED,
    bbir_temperatures_k,
    cycle_timeline,
    mode_sky_ports,
    num_cycles,
    operation_flags,
)
from .orbit import L2Orbit
from .response import (
    calibration_solution,
    gain_drift,
    generation_response,
    true_response,
)
from .scanning import cycle_pointing, ring_circles, ring_spin_axes
from .signal import (
    bbir_spectra_mjy_sr,
    du_differential_spectra,
    port_spectra_mjy_sr,
    sky_estimate_mjy_sr,
)

# IFGs processed together when computing spectra (bounds the memory per step)
SIGNAL_BLOCK_IFGS = 8192
# with ifg.simulate: smaller blocks (sky windows and samples per IFG)
IFG_BLOCK_IFGS = 1024
# Static-sky grid points per IFG along the Ring circle (0.0625° at baseline),
# cubic interpolation to the samples (docs: Interferogram)
SKY_GRID_PER_IFG = 8

IFG_DTYPE = np.dtype(
    [
        ("time_start_s", np.float64),
        ("time_mid_s", np.float64),
        ("cycle_id", np.int32),
        ("ring_id", np.int32),  # -1 during the Recycling window
        ("scan_id", np.int32),
        ("ring_in_cycle", np.int32),  # last Ring during the Recycling window
        ("ifg_in_scan", np.int32),
        ("boresight", np.float64, 3),  # unit vector, J2000 ecliptic
        ("mode", np.int8),  # index into config.MODES
        ("flags", np.uint8),
        ("saa_rad", np.float32),
        ("bbir_port_temperature_k", np.float64, 2),
        ("bbir_hf_temperature_k", np.float64),
    ]
)


def build_ifg_table(config: Config, orbit: L2Orbit, cycle_id: int) -> np.ndarray:
    """Per-IFG record of one Cooler cycle (structured array, ``IFG_DTYPE``).

    The pointing is shared by all detector units; per-DU data (spectra,
    interferograms) are stored separately from v0.2 on.
    """
    timeline = cycle_timeline(config, cycle_id)
    pointing = cycle_pointing(config, orbit, timeline)
    mode, flags = operation_flags(config, timeline)
    flags[pointing.saa_rad > np.deg2rad(config.spacecraft.attitude.max_saa_deg)] |= (
        FLAG_SAA_EXCEEDED
    )
    port_k, hf_k = bbir_temperatures_k(config, timeline)

    table = np.empty(timeline.ifg_index.size, dtype=IFG_DTYPE)
    table["time_start_s"] = timeline.time_start_s
    table["time_mid_s"] = timeline.time_mid_s
    table["cycle_id"] = cycle_id
    table["ring_id"] = timeline.ring_id
    table["scan_id"] = timeline.scan_id
    table["ring_in_cycle"] = timeline.ring_in_cycle
    table["ifg_in_scan"] = timeline.ifg_in_scan
    table["boresight"] = pointing.boresight
    table["mode"] = mode
    table["flags"] = flags
    table["saa_rad"] = pointing.saa_rad
    table["bbir_port_temperature_k"] = port_k
    table["bbir_hf_temperature_k"] = hf_k
    if config.schedule.recycling_data == "off":
        table = table[~timeline.in_recycling]
    return table


@dataclass
class StaticCircles:
    """Static sky on the Ring circles of a cycle, low-rank in frequency.

    IFG domain with sky variation and a Static sky with a low-rank
    factorization (:meth:`StaticSky.amplitudes`): the sky along the circles
    is ``amplitudes @ spectra.T``, the Doppler parts scaled by β·n̂.
    """

    # (n_rings, n_points, K): amplitudes of I, then of the Doppler K cubes
    amplitudes: np.ndarray
    # (n_freq, K): basis spectra of all parts, side by side
    spectra: np.ndarray
    # K of each part: I, then barycentric and cosmological K (if any)
    sizes: list[int]
    # per DU: IFG terms of each basis spectrum (ifg.static_basis_interferograms)
    basis: dict[str, tuple[np.ndarray, np.ndarray]]


def generation_weights(
    config: Config,
    du: DetectorUnit,
    freq_ghz: np.ndarray,
    generation_freq_ghz: np.ndarray,
    opd_m: np.ndarray,
    bin_gain: np.ndarray,
    generation_gain: np.ndarray,
) -> GenerationWeights:
    """Quadrature of the IFG frequency integral of ``du`` (docs: Interferogram).

    ``ifg.generation_quadrature = "midpoint"``, or no generation grid (the
    instrument grid, IFGs on the fit basis): the sum at the points of the
    generation grid it transmits, transmission times ``generation_gain`` (the
    gain of the nearest bin at each point, :func:`generation_response`).
    ``"cubic"``: the spectrum interpolated by cubics on the grid and
    integrated exactly against the transmission and the gain, constant over
    each instrument bin of ``freq_ghz`` (``bin_gain`` on the DU bins).
    """
    transmission = du_transmission(config, du)
    mask = generation_mask(config, du, generation_freq_ghz)
    if not uses_cubic_quadrature(config.ifg):
        step = config.ifg.generation_freq_step_ghz
        return midpoint_generation_weights(
            generation_freq_ghz,
            du,
            opd_m,
            config.instrument.spectral.freq_step_ghz if step is None else step,
            gain=generation_gain,
            transmission=transmission(generation_freq_ghz),
        )
    bins_ghz = freq_ghz[du.band_mask(freq_ghz)]
    boundaries = (bins_ghz[1:] + bins_ghz[:-1]) / 2

    def factor(nu: np.ndarray) -> np.ndarray:
        gain = bin_gain[np.searchsorted(boundaries, nu)] if bins_ghz.size else 1.0
        return transmission(nu) * gain

    return cubic_generation_weights(
        generation_freq_ghz,
        mask,
        opd_m,
        factor,
        transmission.support_ghz(),
        np.concatenate([transmission.breaks_ghz(), boundaries]),
    )


class SignalModel:
    """Signal of each IFG as measured DU spectra, optionally with white noise.

    The DU spectra include the true DU response (gain, offset) of
    :mod:`fossil_sim.response`; the sky estimate uses the calibration
    solution. Spectral domain by default; with ``ifg.simulate`` the spectra
    are recovered from simulated interferograms, generated on
    :attr:`sky_freq_ghz` (:func:`~fossil_sim.instrument.generation_frequency_grid_ghz`)
    and fitted on the instrument bins :attr:`freq_ghz`.
    """

    def __init__(
        self, config: Config, orbit: L2Orbit, static_sky: StaticSky | None = None
    ) -> None:
        self.config = config
        self.orbit = orbit
        self.static_sky = static_sky
        self.freq_ghz = frequency_grid_ghz(config.instrument.spectral)
        # sky, Static sky, zodi and BBIR entering the instrument
        self.sky_freq_ghz = sky_frequency_grid_ghz(config)
        self.zodi = (
            ZodiacalLight(config, orbit, self.sky_freq_ghz)
            if config.zodi.enabled
            else None
        )
        self.dus = detector_units(config.instrument.spectral)
        self.response = true_response(config, self.freq_ghz, self.dus)
        self.calibration = calibration_solution(config, self.freq_ghz, self.dus)
        self.solar_velocity_km_s = solar_velocity_km_s(config.sky)
        self.beam_factor = (
            dipole_beam_factor(
                config.instrument.optics.beam_fwhm_deg,
                config.instrument.optics.beam_shape,
            )
            if config.sky.apply_beam_to_dipole
            else 1.0
        )
        if config.ifg.simulate:
            self.opd_m = opd_samples_m(config.instrument)
            self.sample_weights = sample_weights(
                config.instrument.fts.samples_per_ifg, SKY_GRID_PER_IFG
            )
            # least-squares solver of each DU, shared with the noise variance
            self.solvers = ifg_solvers(config, self.freq_ghz, self.dus)
            self.ifg_response = generation_response(
                config, self.freq_ghz, self.response, self.sky_freq_ghz, self.dus
            )
            # quadrature of the frequency integral of each DU (transmission,
            # gain, cosines): depends only on the configuration, reused by
            # every block
            self.generation_weights = {
                du.name: generation_weights(
                    config,
                    du,
                    self.freq_ghz,
                    self.sky_freq_ghz,
                    self.opd_m,
                    self.response.gain[du.name],
                    self.ifg_response.gain[du.name],
                )
                for du in self.dus
            }
        else:
            self.solvers = None

    def orbital_velocity_km_s(self, table: np.ndarray) -> np.ndarray:
        """Barycentric spacecraft velocity at the IFG centres, (n, 3).

        Zero when ``sky.include_orbital_velocity`` is false: no orbital dipole
        in the Isotropic backgrounds nor orbital Doppler in the Static sky.
        """
        if not self.config.sky.include_orbital_velocity:
            return np.zeros((len(table), 3))
        return self.orbit.position_velocity(table["time_mid_s"])[1]

    def zodi_for_cycle(self, cycle_id: int, table: np.ndarray) -> np.ndarray | None:
        """Zodiacal light of a whole cycle (evaluated Ring by Ring), or None if disabled."""
        if self.zodi is None:
            return None
        axes = ring_spin_axes(self.config, self.orbit, cycle_id)
        return self.zodi.for_cycle(cycle_id, axes, table)

    def static_circles(self, cycle_id: int) -> np.ndarray | None:
        """Static sky along the circle of each Ring of a cycle, shared by its Scans.

        Shape (n_parts, n_rings, n_points, n_freq): I, then the barycentric
        and cosmological K when ``static_sky.doppler``. IFG domain following
        the sky during the IFG: a fine grid of SKY_GRID_PER_IFG ×
        ifgs_per_scan points, point g at spin phase 2π g / n_points, for
        :meth:`sky_windows`. Otherwise (spectral domain, or IFG domain with
        the sky of the IFG centre): the IFG centres (n_points =
        ifgs_per_scan), for :meth:`sky_mjy_sr`. None without a Static sky.
        IFG domain following the sky with a Static sky that has a low-rank
        factorization: :class:`StaticCircles`, amplitudes on the fine grid.
        """
        ifg = self.config.ifg
        if self.static_sky is None:
            return None
        axes = ring_spin_axes(self.config, self.orbit, cycle_id)
        low_rank = getattr(self.static_sky, "low_rank", None) is not None
        if ifg.simulate and ifg.sky_variation and low_rank:
            circles = ring_circles(
                self.config, axes, SKY_GRID_PER_IFG, phase_offset=0.0
            )
            parts = self.static_sky.amplitudes(circles.reshape(-1, 3))
            spectra = np.hstack([c for c, _ in self.static_sky.low_rank])
            return StaticCircles(
                amplitudes=np.hstack(parts).reshape(*circles.shape[:2], -1),
                spectra=spectra,
                sizes=[p.shape[1] for p in parts],
                basis={
                    du.name: static_basis_interferograms(
                        self.sky_freq_ghz,
                        spectra,
                        du,
                        self.opd_m,
                        generation_weights=self.generation_weights[du.name],
                    )
                    for du in self.dus
                },
            )
        if ifg.simulate and ifg.sky_variation:
            circles = ring_circles(
                self.config, axes, SKY_GRID_PER_IFG, phase_offset=0.0
            )
        else:
            circles = ring_circles(self.config, axes)
        direction = circles.reshape(-1, 3)
        parts = [self.static_sky.sample(direction)]
        if self.config.static_sky.doppler:
            parts += self.static_sky.sample_doppler(direction)
        return np.stack(parts).reshape(len(parts), *circles.shape[:2], -1)

    def sky_mjy_sr(
        self,
        table: np.ndarray,
        zodi: np.ndarray | None = None,
        include_static: bool = True,
        circles: np.ndarray | None = None,
    ) -> np.ndarray:
        """Total sky along the boresight, (n, n_freq).

        Isotropic backgrounds (boosted) + Static sky (with first-order Doppler) +
        zodiacal light (precomputed for the block, see :meth:`zodi_for_cycle`).
        The Static sky is read from ``circles`` (:meth:`static_circles`, IFG
        centres) when given, else sampled along each boresight.
        """
        direction = table["boresight"]
        orbital_km_s = self.orbital_velocity_km_s(table)
        sky = boosted_isotropic_background_mjy_sr(
            self.sky_freq_ghz,
            direction,
            self.solar_velocity_km_s + orbital_km_s,
            self.config.sky,
            self.beam_factor,
        )
        if self.static_sky is not None and include_static:
            if circles is None:
                parts = [self.static_sky.sample(direction)]
                if self.config.static_sky.doppler:
                    parts += self.static_sky.sample_doppler(direction)
            else:
                parts = circles[
                    :,
                    table["ring_in_cycle"],
                    table["ifg_in_scan"],
                ]
            sky += parts[0]
            if len(parts) == 3:
                # Galactic part: barycentric frame; cosmological part: CMB frame
                k_barycentric, k_cosmological = parts[1], parts[2]
                sky += static_doppler_mjy_sr(k_barycentric, direction, orbital_km_s)
                sky += static_doppler_mjy_sr(
                    k_cosmological, direction, self.solar_velocity_km_s + orbital_km_s
                )
        if zodi is not None:
            sky += zodi
        return sky

    def sky_windows(
        self,
        table: np.ndarray,
        zodi: np.ndarray | None = None,
        circles: np.ndarray | None = None,
    ) -> np.ndarray:
        """Sky on the window of each IFG, (n, SKY_GRID_PER_IFG + 3, n_freq).

        The window is the grid of :func:`fossil_sim.ifg.sample_weights`. The
        Static sky comes from ``circles`` (:meth:`static_circles`); the other
        components, smooth on the 0.5° of an IFG, keep their value at the IFG
        centre, as does β·n̂ in the Static-sky Doppler. Without ``circles``, or
        with ``ifg.sky_variation`` false (circles at the IFG centres), the
        whole sky is that of the IFG centre.
        """
        n_window = SKY_GRID_PER_IFG + 3
        if isinstance(circles, StaticCircles):
            window = self.static_window(table, circles)
            static = window @ circles.spectra.T
            return self.sky_mjy_sr(table, zodi, include_static=False)[:, None] + static
        if circles is None or not self.config.ifg.sky_variation:
            sky = self.sky_mjy_sr(table, zodi, circles=circles)
            return np.broadcast_to(sky[:, None], (sky.shape[0], n_window, sky.shape[1]))
        index = (
            table["ifg_in_scan"][:, None] * SKY_GRID_PER_IFG - 1 + np.arange(n_window)
        ) % circles.shape[2]
        parts = circles[:, table["ring_in_cycle"][:, None], index]
        sky = self.sky_mjy_sr(table, zodi, include_static=False)[:, None] + parts[0]
        if parts.shape[0] == 3:
            direction = table["boresight"]
            orbital_km_s = self.orbital_velocity_km_s(table)
            sky += static_doppler_mjy_sr(parts[1], direction, orbital_km_s)
            sky += static_doppler_mjy_sr(
                parts[2], direction, self.solar_velocity_km_s + orbital_km_s
            )
        return sky

    def static_window(self, table: np.ndarray, circles: StaticCircles) -> np.ndarray:
        """Static-sky amplitudes on the window of each IFG, (n, n_window, K).

        The Doppler parts are scaled by β·n̂ at the IFG centre
        (orbital velocity for the barycentric part, solar + orbital for the
        cosmological one), as in :meth:`sky_windows`.
        """
        n_window = SKY_GRID_PER_IFG + 3
        index = (
            table["ifg_in_scan"][:, None] * SKY_GRID_PER_IFG - 1 + np.arange(n_window)
        ) % circles.amplitudes.shape[1]
        window = circles.amplitudes[table["ring_in_cycle"][:, None], index]
        if len(circles.sizes) == 3:
            direction = table["boresight"]
            orbital_km_s = self.orbital_velocity_km_s(table)
            k0, k1, _ = circles.sizes
            for part, velocity in (
                (slice(k0, k0 + k1), orbital_km_s),
                (slice(k0 + k1, None), self.solar_velocity_km_s + orbital_km_s),
            ):
                window[..., part] *= doppler_factor(direction, velocity)[:, None, None]
        return window

    def noise_for_cycle(
        self, cycle_id: int, table: np.ndarray
    ) -> dict[str, np.ndarray] | dict[str, SampleNoise] | None:
        """White noise of each DU over a whole cycle, or None if disabled.

        With ``ifg.simulate``: noise on the IFG samples, drawn when sliced
        (:class:`fossil_sim.noise.SampleNoise`).
        """
        if not self.config.instrument.detectors.noise:
            return None
        in_recycling = table["ring_id"] == -1
        if self.config.ifg.simulate:
            return {
                du.name: SampleNoise(self.config, du, i, cycle_id, in_recycling)
                for i, du in enumerate(self.dus)
            }
        return {
            du.name: du_noise_mjy_sr(
                self.config,
                du,
                i,
                cycle_id,
                in_recycling,
                int(du.band_mask(self.freq_ghz).sum()),
            )
            for i, du in enumerate(self.dus)
        }

    def gain_drift_for_cycle(
        self, cycle_id: int, table: np.ndarray
    ) -> dict[str, np.ndarray] | None:
        """Gain drift factor 1 + δg of each DU over a whole cycle, or None.

        See :func:`fossil_sim.response.gain_drift`.
        """
        drift = {
            du.name: gain_drift(self.config, i, cycle_id, len(table))
            for i, du in enumerate(self.dus)
        }
        return None if drift[self.dus[0].name] is None else drift

    def compute(
        self,
        table: np.ndarray,
        zodi: np.ndarray | None = None,
        noise: dict | None = None,
        circles: np.ndarray | None = None,
        drift: dict | None = None,
    ) -> tuple[dict[str, np.ndarray], np.ndarray, np.ndarray]:
        """Measured DU spectra, sky estimate and BBIR spectra for a block of IFGs.

        The DU spectra are g (s (I₁ − I₂) + o) + n (:mod:`fossil_sim.response`);
        ``noise`` (from :meth:`noise_for_cycle`, sliced to the block) is added
        to the DU spectra, or to the IFG samples with ``ifg.simulate``, hence
        propagated to the sky estimate, made from the spectra calibrated with
        :attr:`calibration`. ``circles`` comes from :meth:`static_circles`.
        ``drift`` (from :meth:`gain_drift_for_cycle`, sliced to the block)
        multiplies the signal and offset of each DU, before the noise.
        """
        bbir = bbir_spectra_mjy_sr(self.freq_ghz, table["bbir_port_temperature_k"])
        if self.config.ifg.simulate:
            sky_bbir = bbir_spectra_mjy_sr(
                self.sky_freq_ghz, table["bbir_port_temperature_k"]
            )
            if isinstance(circles, StaticCircles):
                du_spectra = self.ifg_du_spectra_low_rank(
                    table, zodi, circles, sky_bbir, noise, drift
                )
            else:
                du_spectra = self.ifg_du_spectra(
                    table,
                    self.sky_windows(table, zodi, circles),
                    sky_bbir,
                    noise,
                    drift,
                )
        else:
            sky = self.sky_mjy_sr(table, zodi, circles=circles)
            port1, port2 = port_spectra_mjy_sr(sky, bbir, table["mode"])
            du_spectra = self.response.apply(
                du_differential_spectra(self.freq_ghz, port1, port2, self.dus)
            )
            if drift is not None:
                du_spectra = {
                    name: s * drift[name][:, None] for name, s in du_spectra.items()
                }
            if noise is not None:
                du_spectra = {name: s + noise[name] for name, s in du_spectra.items()}
        estimate = sky_estimate_mjy_sr(
            self.freq_ghz,
            self.calibration.calibrate(du_spectra),
            self.dus,
            bbir,
            table["mode"],
        )
        return du_spectra, estimate, bbir

    def ifg_du_spectra(
        self,
        table: np.ndarray,
        sky_windows: np.ndarray,
        bbir: np.ndarray,
        noise: dict[str, np.ndarray] | None = None,
        drift: dict[str, np.ndarray] | None = None,
    ) -> dict[str, np.ndarray]:
        """DU differential spectra recovered from simulated interferograms.

        ``sky_windows`` and ``bbir`` are on :attr:`sky_freq_ghz`, the grid the
        IFGs are generated on; the spectra are fitted on the band bins of
        :attr:`freq_ghz`. ``noise`` holds the sample noise of each DU,
        (n_ifg, samples_per_ifg).
        """
        port1, port2 = port_spectra_mjy_sr(sky_windows, bbir[:, :, None], table["mode"])
        # Port spectra constant over the window: sky of the IFG centre (a
        # broadcast window) or both Ports on the BBIR
        port1_on_sky, port2_on_sky = mode_sky_ports(table["mode"])
        constant_window = (
            np.ones(len(table), dtype=bool)
            if sky_windows.strides[1] == 0
            else ~(port1_on_sky | port2_on_sky)
        )
        m = self.config.instrument.fts.modulation_efficiency
        result = {}
        for du in self.dus:
            ifgs = du_interferograms(
                self.sky_freq_ghz,
                port1,
                port2,
                du,
                self.opd_m,
                self.sample_weights,
                m,
                offset_mjy_sr=self.ifg_response.offset_mjy_sr[du.name],
                constant_window=constant_window,
                generation_weights=self.generation_weights[du.name],
            )
            result[du.name] = self._fit(du, ifgs, noise, drift)
        return result

    def ifg_du_spectra_low_rank(
        self,
        table: np.ndarray,
        zodi: np.ndarray | None,
        circles: StaticCircles,
        bbir: np.ndarray,
        noise: dict[str, np.ndarray] | None = None,
        drift: dict[str, np.ndarray] | None = None,
    ) -> dict[str, np.ndarray]:
        """As :meth:`ifg_du_spectra`, with the Static sky in its low-rank basis.

        The rest of the sky (Isotropic backgrounds, zodiacal light) and the
        BBIR keep their value at the IFG centre, as in :meth:`sky_windows`;
        the Static sky enters through the IFGs of its basis spectra
        (:func:`fossil_sim.ifg.du_interferograms_low_rank`).
        """
        sky = self.sky_mjy_sr(table, zodi, include_static=False)
        port1, port2 = port_spectra_mjy_sr(sky, bbir, table["mode"])
        port1_on_sky, port2_on_sky = mode_sky_ports(table["mode"])
        sky_sign = port1_on_sky.astype(float) - port2_on_sky
        sky_ports = port1_on_sky.astype(float) + port2_on_sky
        window = self.static_window(table, circles)
        m = self.config.instrument.fts.modulation_efficiency
        result = {}
        for du in self.dus:
            ifgs = du_interferograms_low_rank(
                self.sky_freq_ghz,
                port1,
                port2,
                window,
                sky_sign,
                sky_ports,
                circles.basis[du.name],
                du,
                self.opd_m,
                self.sample_weights,
                m,
                offset_mjy_sr=self.ifg_response.offset_mjy_sr[du.name],
                generation_weights=self.generation_weights[du.name],
            )
            result[du.name] = self._fit(du, ifgs, noise, drift)
        return result

    def _fit(
        self, du, ifgs: np.ndarray, noise: dict | None, drift: dict | None = None
    ) -> np.ndarray:
        """Apply the gain drift, add the sample noise of the DU, fit its spectra."""
        if drift is not None:
            ifgs *= drift[du.name][:, None]
        if noise is not None:
            ifgs += noise[du.name]
        return ifgs @ self.solvers[du.name].T

    def output_spectra(
        self, du_spectra: dict[str, np.ndarray]
    ) -> dict[str, np.ndarray]:
        """Full-band differential spectrum of each output (L, R), assembled from its DUs."""
        result = {}
        for output in DIAGNOSTIC_OUTPUTS:
            full = np.full(
                (next(iter(du_spectra.values())).shape[0], self.freq_ghz.size), np.nan
            )
            for du in self.dus:
                if du.name.endswith(output):
                    full[:, du.band_mask(self.freq_ghz)] = du_spectra[du.name]
            result[output] = full
        return result


def write_cycle_tod(
    path: Path, config: Config, model: SignalModel, table, du_spectra, drift=None
) -> None:
    """Write one Cooler cycle (IFG table + measured DU spectra) to HDF5.

    The spectra are uncalibrated (:mod:`fossil_sim.response`); the true gain
    and offset of each DU are stored under ``response/``, with the gain drift
    factor per IFG (``drift``, from :meth:`SignalModel.gain_drift_for_cycle`).
    """
    path.parent.mkdir(parents=True, exist_ok=True)
    with h5py.File(path, "w") as f:
        f.create_dataset("ifg_table", data=table)
        f.create_dataset("freq_ghz", data=model.freq_ghz)
        for du in model.dus:
            dataset = f.create_dataset(f"spectra/{du.name}", data=du_spectra[du.name])
            dataset.attrs["unit"] = "MJy/sr (uncalibrated: nominal response)"
            dataset.attrs["freq_ghz"] = model.freq_ghz[du.band_mask(model.freq_ghz)]
            f.create_dataset(
                f"response/gain/{du.name}", data=model.response.gain[du.name]
            )
            f.create_dataset(
                f"response/offset/{du.name}", data=model.response.offset_mjy_sr[du.name]
            )
            if drift is not None:
                f.create_dataset(f"response/gain_drift/{du.name}", data=drift[du.name])
        for key, value in config.provenance().items():
            f.attrs[key] = str(value)


@dataclass
class SimulationResult:
    """Accumulated products of a run."""

    hit_maps: HitMaps
    spectral_maps: SpectralMaps | None = None
    num_ifgs: int = 0
    num_valid_ifgs: int = 0
    flag_counts: dict[str, int] = field(default_factory=dict)  # IFGs with each bit set
    mode_counts: dict[str, int] = field(default_factory=dict)  # valid IFGs per Mode
    max_saa_deg: float = 0.0

    def lost_fraction(self) -> dict[str, float]:
        """Fraction of IFGs carrying each flag, plus the total of flagged IFGs."""
        fractions = {
            name: count / self.num_ifgs for name, count in self.flag_counts.items()
        }
        fractions["any"] = 1.0 - self.num_valid_ifgs / self.num_ifgs
        return fractions


def run_simulation(
    config: Config,
    num_of_cycles: int | None = None,
    comm=None,
    spectral: bool = True,
    output_dir: str | Path | None = None,
    static_sky: StaticSky | None = None,
) -> SimulationResult:
    """Run the mission (or its first ``num_of_cycles`` cycles) and accumulate maps.

    Parameters
    ----------
    config : Config
    num_of_cycles : int, optional
        Number of Cooler cycles to simulate; default: the whole mission.
    comm : mpi4py communicator, optional
        If given, cycles are distributed round-robin over ranks and the
        results are reduced on every rank.
    spectral : bool
        Compute the signal and the spectral maps (otherwise hit maps only).
    output_dir : path, optional
        Where per-cycle TOD files go when ``config.output.save_tod`` is true.
    static_sky : StaticSky, optional
        Pre-built Static sky; by default it is loaded from (or built into) the
        cache when ``config.static_sky.models`` is not empty. With MPI, rank 0
        builds it and the other ranks read the cache.

    numba and BLAS (numpy matrix products) use ``config.simulation.nthreads``
    threads during the run.
    """
    nthreads = config.simulation.resolved_nthreads
    # clamp only: numba's pool has as many threads as cores (fixed at import),
    # set_num_threads raises above that
    numba.set_num_threads(min(nthreads, numba.config.NUMBA_NUM_THREADS))
    with threadpool_limits(limits=nthreads):
        return _run_simulation(
            config, num_of_cycles, comm, spectral, output_dir, static_sky
        )


def _run_simulation(
    config: Config,
    num_of_cycles: int | None = None,
    comm=None,
    spectral: bool = True,
    output_dir: str | Path | None = None,
    static_sky: StaticSky | None = None,
) -> SimulationResult:
    if config.output.save_tod and (output_dir is None or not spectral):
        raise ValueError("save_tod needs spectral=True and an output_dir")
    if num_of_cycles is not None and not 1 <= num_of_cycles <= num_cycles(config):
        raise ValueError(f"num_of_cycles must be in [1, {num_cycles(config)}]")
    total_cycles = num_cycles(config) if num_of_cycles is None else num_of_cycles
    rank, size = (0, 1) if comm is None else (comm.rank, comm.size)
    orbit = L2Orbit(
        config.spacecraft.orbit,
        config.simulation.mission_start_time,
        total_cycles * config.timeline.cycle_duration_s,
    )
    if spectral and static_sky is None and config.static_sky.models:
        static_sky = _load_static_sky(config, comm)
    model = SignalModel(config, orbit, static_sky) if spectral else None
    result = SimulationResult(
        hit_maps=HitMaps(config.maps.nsides),
        spectral_maps=SpectralMaps(
            config.maps.nsides,
            model.freq_ghz,
            noise_covariance_per_ifg=sky_estimate_noise_covariance(
                config,
                model.freq_ghz,
                model.dus,
                model.solvers,
                gain=model.calibration.gain,
            )
            if config.instrument.detectors.noise
            else None,
        )
        if spectral
        else None,
    )
    flag_counts = np.zeros(len(FLAG_NAMES), dtype=np.int64)
    mode_counts = np.zeros(len(MODES), dtype=np.int64)
    num_ifgs = num_valid = 0
    max_saa_rad = 0.0

    for cycle_id in range(rank, total_cycles, size):
        table = build_ifg_table(config, orbit, cycle_id)
        valid = table[table["flags"] == 0]
        result.hit_maps.add(valid["boresight"], valid["mode"], valid["time_mid_s"])
        num_ifgs += table.size
        num_valid += valid.size
        flag_counts += [
            np.count_nonzero(table["flags"] & bit) for bit in FLAG_NAMES.values()
        ]
        mode_counts += np.bincount(valid["mode"], minlength=len(MODES))
        max_saa_rad = max(max_saa_rad, float(table["saa_rad"].max()))
        if model is not None:
            _process_signal(
                config, model, table, result.spectral_maps, cycle_id, output_dir
            )

    if comm is not None:
        from mpi4py import MPI

        summed = [*result.hit_maps.hits.values(), flag_counts, mode_counts]
        if result.spectral_maps is not None:
            sm = result.spectral_maps
            for maps in (sm.sky_sum, sm.sky_count, sm.raw_sum, sm.raw_count):
                summed += list(maps.values())
        for array in summed:
            comm.Allreduce(MPI.IN_PLACE, array, op=MPI.SUM)
        for array in result.hit_maps.first_hit_time_s.values():
            comm.Allreduce(MPI.IN_PLACE, array, op=MPI.MIN)
        num_ifgs = comm.allreduce(num_ifgs, op=MPI.SUM)
        num_valid = comm.allreduce(num_valid, op=MPI.SUM)
        max_saa_rad = comm.allreduce(max_saa_rad, op=MPI.MAX)

    result.num_ifgs, result.num_valid_ifgs = num_ifgs, num_valid
    result.flag_counts = dict(zip(FLAG_NAMES, flag_counts.tolist(), strict=True))
    result.mode_counts = dict(zip(MODES, mode_counts.tolist(), strict=True))
    result.max_saa_deg = float(np.rad2deg(max_saa_rad))
    return result


def _process_signal(config, model, table, spectral_maps, cycle_id, output_dir) -> None:
    """Signal and spectral maps of one cycle, in blocks of IFGs."""
    mode_names = np.asarray(MODES)
    tod_blocks = []
    # ponytail: zodi and noise span the whole cycle (~60 MB per DU at baseline),
    # so SIGNAL_BLOCK_IFGS bounds only the sky/BBIR arrays; draw them per block
    # if the frequency grid gets much finer
    zodi = model.zodi_for_cycle(cycle_id, table)
    noise = model.noise_for_cycle(cycle_id, table)
    drift = model.gain_drift_for_cycle(cycle_id, table)
    circles = model.static_circles(cycle_id)
    block_ifgs = IFG_BLOCK_IFGS if config.ifg.simulate else SIGNAL_BLOCK_IFGS
    for start in range(0, table.size, block_ifgs):
        chunk = slice(start, start + block_ifgs)
        block = table[chunk]
        block_zodi = None if zodi is None else zodi[chunk]
        block_noise = (
            None if noise is None else {name: n[chunk] for name, n in noise.items()}
        )
        block_drift = (
            None if drift is None else {name: g[chunk] for name, g in drift.items()}
        )
        du_spectra, estimate, _ = model.compute(
            block, block_zodi, block_noise, circles, block_drift
        )
        if config.output.save_tod:
            tod_blocks.append(du_spectra)
        valid = block["flags"] == 0
        outputs = model.output_spectra(du_spectra)
        spectral_maps.add(
            block["boresight"][valid],
            estimate[valid],
            {name: spectrum[valid] for name, spectrum in outputs.items()},
            mode_names[block["mode"][valid]],
        )
    if config.output.save_tod:
        du_spectra = {
            du.name: np.concatenate([b[du.name] for b in tod_blocks])
            for du in model.dus
        }
        path = Path(output_dir) / "tod" / f"cycle_{cycle_id:05d}.h5"
        write_cycle_tod(path, config, model, table, du_spectra, drift)


def _load_static_sky(config: Config, comm) -> StaticSky:
    """Build the Static sky on rank 0 (if not cached), then load it everywhere."""
    args = (
        config.static_sky,
        sky_frequency_grid_ghz(config),
        config.instrument.optics.beam_fwhm_deg,
    )
    kwargs = {
        "nthreads": config.simulation.resolved_nthreads,
        "beam_shape": config.instrument.optics.beam_shape,
    }
    if comm is None:
        return StaticSky(*args, **kwargs)
    if comm.rank == 0:
        StaticSky(*args, **kwargs)
    comm.Barrier()
    return StaticSky(*args, **kwargs)
