"""Frequency grid and detector units (DUs).

Each FTS output (L, R) is split by a dichroic into a low-frequency and a
high-frequency DU: LF-L, HF-L, LF-R, HF-R. The modulated signal of the L
output is +(I₁ − I₂), the one of the R output −(I₁ − I₂) (CONTEXT.md, "Mode").
"""

from dataclasses import dataclass

import numpy as np

from .beam import beam_solid_angle_sr
from .config import (
    Config,
    OpticsConfig,
    SpectralConfig,
    cubic_stencil_range,
    filter_curve_path,
    uses_cubic_quadrature,
)
from .filters import FilterCurve, load_filter_curve

# Tolerance, in bins, on (max - min) / step when counting the grid bins
GRID_TOLERANCE = 1e-9


@dataclass(frozen=True)
class DetectorUnit:
    name: str
    output_sign: int  # +1 for the L output, -1 for the R output
    band_min_ghz: float
    band_max_ghz: float

    def band_mask(self, freq_ghz: np.ndarray) -> np.ndarray:
        """Ideal top-hat band: True where ``band_min_ghz <= ν < band_max_ghz``."""
        return (freq_ghz >= self.band_min_ghz) & (freq_ghz < self.band_max_ghz)

    def transmission(self, freq_ghz: np.ndarray, edge_width_ghz: float) -> np.ndarray:
        """Band transmission in [0, 1], with cosine edges.

        Each edge at frequency e rises (or falls) as ½ (1 + sin(π t)),
        t = (ν − e) / ``edge_width_ghz``, over |t| <= ½: the same width in GHz
        at every edge, the transmission ½ at e. The two DUs of an output share
        the dichroic edge and sum to 1. ``edge_width_ghz = 0`` gives
        :meth:`band_mask`.
        """
        freq_ghz = np.asarray(freq_ghz, dtype=float)
        if edge_width_ghz == 0:
            return self.band_mask(freq_ghz).astype(float)
        return _edge(freq_ghz, self.band_min_ghz, edge_width_ghz) * _edge(
            -freq_ghz, -self.band_max_ghz, edge_width_ghz
        )

    def support_ghz(self, edge_width_ghz: float) -> tuple[float, float]:
        """Frequencies between which :meth:`transmission` can be non-zero."""
        return (
            self.band_min_ghz - edge_width_ghz / 2,
            self.band_max_ghz + edge_width_ghz / 2,
        )

    def transmission_breaks_ghz(self, edge_width_ghz: float) -> np.ndarray:
        """Frequencies where :meth:`transmission` is not smooth (edge ends)."""
        if edge_width_ghz == 0:
            return np.array([self.band_min_ghz, self.band_max_ghz])
        return np.array(
            [
                edge + sign * edge_width_ghz / 2
                for edge in (self.band_min_ghz, self.band_max_ghz)
                for sign in (-1, 1)
            ]
        )


@dataclass(frozen=True)
class Transmission:
    """Transmission T(ν) of a DU: its band with cosine edges, or a filter curve.

    Without ``curve`` the band of ``du`` with cosine edges ``edge_width_ghz``
    wide (:meth:`DetectorUnit.transmission`, 0 = top-hat); with ``curve`` the
    tabulated filter (:class:`fossil_sim.filters.FilterCurve`), which
    replaces the band model (the band of ``du`` still selects the bins of its
    spectrum).
    """

    du: DetectorUnit
    edge_width_ghz: float = 0.0
    curve: FilterCurve | None = None

    def __call__(self, freq_ghz: np.ndarray) -> np.ndarray:
        if self.curve is not None:
            return self.curve(freq_ghz)
        return self.du.transmission(freq_ghz, self.edge_width_ghz)

    @property
    def is_top_hat(self) -> bool:
        """The band mask: no transmission outside the band bins."""
        return self.curve is None and self.edge_width_ghz == 0

    def support_ghz(self) -> tuple[float, float]:
        """Frequencies between which T can be non-zero."""
        if self.curve is not None:
            return self.curve.support_ghz()
        return self.du.support_ghz(self.edge_width_ghz)

    def breaks_ghz(self) -> np.ndarray:
        """Frequencies where T is not smooth."""
        if self.curve is not None:
            return self.curve.breaks_ghz()
        return self.du.transmission_breaks_ghz(self.edge_width_ghz)


def du_transmission(config: Config, du: DetectorUnit) -> Transmission:
    """Transmission of ``du``: the LF or HF filter curve if configured, else its band.

    ``instrument.spectral.filter_lf_path`` / ``filter_hf_path`` (shared by the L and
    R DUs), else the band with ``instrument.spectral.band_edge_width_ghz`` edges.
    """
    path = filter_curve_path(config, du_kind(du))
    curve = None if path is None else load_filter_curve(path)
    return Transmission(du, config.instrument.spectral.band_edge_width_ghz, curve)


def du_kind(du: DetectorUnit) -> str:
    """``"lf"`` or ``"hf"``, from the DU name (LF-L, HF-L, LF-R, HF-R)."""
    return du.name.split("-")[0].lower()


def etendue_m2_sr(config: OpticsConfig) -> float:
    """Étendue AΩ of the telescope, m² sr: pupil area times beam solid angle.

    The solid angle is the one of ``beam_shape`` (:mod:`fossil_sim.beam`).

    The sky reaches the detectors through the smaller of the telescope and
    feedhorn étendues; the feedhorn one (nλ² ≈ 3 cm² sr, arXiv:2609.17618
    §4.3) is the larger, so the telescope sets it.

    >>> from fossil_sim.config import OpticsConfig
    >>> optics = OpticsConfig(beam_fwhm_deg=3.0, aperture_diameter_m=0.4, efficiency=1.0)
    >>> round(etendue_m2_sr(optics) * 1e4, 2)  # cm² sr, 3° top-hat
    2.71
    """
    area_m2 = np.pi * (config.aperture_diameter_m / 2) ** 2
    return float(area_m2 * beam_solid_angle_sr(config.beam_fwhm_deg, config.beam_shape))


def frequency_grid_ghz(config: SpectralConfig) -> np.ndarray:
    """Frequency bin centres ``min + k step`` below ``max`` (excluded).

    The bin count is an integer computed with a tolerance, so rounding in
    ``(max - min) / step`` adds no bin (``np.arange(1, 1.3, 0.1)`` has four).

    >>> from fossil_sim.config import SpectralConfig
    >>> grid = frequency_grid_ghz(SpectralConfig(60.0, 2000.0, 15.0, 50.0, 2000.0, 300.0))
    >>> grid[0], grid[-1], grid.size
    (np.float64(60.0), np.float64(1995.0), 130)
    """
    span = (config.freq_max_ghz - config.freq_min_ghz) / config.freq_step_ghz
    n_bins = int(np.ceil(span - GRID_TOLERANCE))
    return config.freq_min_ghz + config.freq_step_ghz * np.arange(n_bins)


def _edge(freq_ghz: np.ndarray, edge_ghz: float, width_ghz: float) -> np.ndarray:
    """Rising cosine edge at ``edge_ghz`` (pass negated values for a falling one)."""
    t = (freq_ghz - edge_ghz) / width_ghz
    return 0.5 * (1.0 + np.sin(np.pi * np.clip(t, -0.5, 0.5)))


def generation_frequency_grid_ghz(config: Config) -> np.ndarray:
    """Frequency grid the interferograms are generated on (docs: Interferogram).

    Without ``ifg.generation_freq_step_ghz`` it is the instrument grid
    (:func:`frequency_grid_ghz`). Otherwise the multiples k × step up to
    ``ifg.generation_freq_max_ghz`` that some DU uses
    (:func:`generation_mask`): where it transmits (``midpoint`` quadrature,
    each point standing for a band ``step`` wide, the instrument bin centres
    among the points), or the points the cubic interpolation of the
    transmitted band needs (``cubic``).
    """
    step = config.ifg.generation_freq_step_ghz
    if step is None:
        return frequency_grid_ghz(config.instrument.spectral)
    n = int(np.floor(config.ifg.generation_freq_max_ghz / step + GRID_TOLERANCE))
    freq_ghz = step * np.arange(1, n + 1)
    used = np.zeros(freq_ghz.size, dtype=bool)
    for du in detector_units(config.instrument.spectral):
        used |= generation_mask(config, du, freq_ghz)
    return freq_ghz[used]


def generation_mask(
    config: Config, du: DetectorUnit, freq_ghz: np.ndarray
) -> np.ndarray:
    """Points of the generation grid ``freq_ghz`` that the IFG of ``du`` uses.

    ``midpoint`` quadrature, or no generation grid: where the DU transmits
    (:func:`du_transmission`). ``cubic`` on a generation grid: the points
    k × step of :func:`fossil_sim.config.cubic_stencil_range` over the
    support of the transmission, one beyond each end of the transmitted band
    where the grid has it.
    """
    transmission = du_transmission(config, du)
    if not uses_cubic_quadrature(config.ifg):
        return transmission(freq_ghz) > 0
    step = config.ifg.generation_freq_step_ghz
    k_lo, k_hi = cubic_stencil_range(*transmission.support_ghz(), step)
    k = np.round(np.asarray(freq_ghz) / step)
    return (k >= k_lo) & (k <= k_hi)  # clipped to the grid (k >= 1, <= max)


def sky_frequency_grid_ghz(config: Config) -> np.ndarray:
    """Frequencies the sky is evaluated on: generation grid with ``ifg.simulate``."""
    if config.ifg.simulate:
        return generation_frequency_grid_ghz(config)
    return frequency_grid_ghz(config.instrument.spectral)


def detector_units(config: SpectralConfig) -> list[DetectorUnit]:
    """The four DUs, with ideal dichroic split."""
    low = (config.band_min_ghz, config.dichroic_split_ghz)
    high = (config.dichroic_split_ghz, config.band_max_ghz)
    return [
        DetectorUnit("LF-L", +1, *low),
        DetectorUnit("HF-L", +1, *high),
        DetectorUnit("LF-R", -1, *low),
        DetectorUnit("HF-R", -1, *high),
    ]
