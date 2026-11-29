"""Tabulated filter transmissions (external filter curves).

A filter curve is a text file of two columns, frequency in GHz (strictly
increasing, > 0) and transmission in [0, 1], ``#`` for comments. Between the
tabulated points the transmission is interpolated by monotone piecewise
cubics (PCHIP: C¹, no overshoot, so it stays in [0, 1] and does not ring at
steep edges); outside the table it is 0. A curve replaces the band model
(top-hat or cosine edges) of the DUs it is given for
(:class:`fossil_sim.instrument.Transmission`, docs: Interferogram).
"""

import hashlib
from dataclasses import dataclass, field
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy.interpolate import PchipInterpolator


@dataclass(frozen=True, eq=False)
class FilterCurve:
    """Transmission T(ν) interpolated by PCHIP between tabulated points, 0 outside."""

    freq_ghz: np.ndarray
    values: np.ndarray
    _interpolator: PchipInterpolator = field(init=False, repr=False)

    def __post_init__(self) -> None:
        freq = np.asarray(self.freq_ghz, dtype=float)
        values = np.asarray(self.values, dtype=float)
        if freq.ndim != 1 or freq.shape != values.shape or freq.size < 2:
            raise ValueError("filter curve: two columns of at least two points")
        if not np.all(np.isfinite(freq)) or not np.all(np.isfinite(values)):
            raise ValueError("filter curve: non-finite values")
        if freq[0] <= 0 or np.any(np.diff(freq) <= 0):
            raise ValueError("filter curve: frequencies must be > 0 and increasing")
        if np.any(values < 0) or np.any(values > 1):
            raise ValueError("filter curve: transmission must be in [0, 1]")
        if not np.any(values > 0):
            raise ValueError("filter curve: transmission is zero everywhere")
        freq.setflags(write=False)
        values.setflags(write=False)
        object.__setattr__(self, "freq_ghz", freq)
        object.__setattr__(self, "values", values)
        object.__setattr__(self, "_interpolator", PchipInterpolator(freq, values))

    def __call__(self, freq_ghz: np.ndarray) -> np.ndarray:
        nu = np.asarray(freq_ghz, dtype=float)
        inside = (nu >= self.freq_ghz[0]) & (nu <= self.freq_ghz[-1])
        out = np.zeros(nu.shape)
        out[inside] = self._interpolator(nu[inside])
        # PCHIP keeps the data range, up to rounding
        return np.clip(out, 0.0, 1.0)

    def support_ghz(self) -> tuple[float, float]:
        """Frequencies between which T can be non-zero.

        From the last zero point before the first non-zero one (or the first
        point) to the first zero point after the last non-zero one (or the
        last point): PCHIP is zero between two zero points.
        """
        nonzero = np.flatnonzero(self.values > 0)
        first, last = nonzero[0], nonzero[-1]
        return (
            float(self.freq_ghz[max(first - 1, 0)]),
            float(self.freq_ghz[min(last + 1, self.freq_ghz.size - 1)]),
        )

    def breaks_ghz(self) -> np.ndarray:
        """Frequencies where T is not smooth: the tabulated points in the support.

        PCHIP is one cubic per interval, C¹ at the points, and T jumps to 0 at
        the ends of the table when they are not zero.
        """
        lo, hi = self.support_ghz()
        return self.freq_ghz[(self.freq_ghz >= lo) & (self.freq_ghz <= hi)]


def load_filter_curve(path: str | Path) -> FilterCurve:
    """Filter curve from a two-column text file (frequency in GHz, transmission)."""
    resolved = Path(path).resolve()
    return _load(str(resolved), resolved.stat().st_mtime_ns)


@lru_cache(maxsize=16)
def _load(path: str, mtime_ns: int) -> FilterCurve:
    """Cached by path and modification time: a rewritten file is read again."""
    data = np.loadtxt(path, comments="#", ndmin=2)
    if data.shape[1] != 2:
        raise ValueError(f"filter curve {path}: expected two columns")
    return FilterCurve(data[:, 0], data[:, 1])


def file_sha256(path: str | Path) -> str:
    """SHA-256 of a file, for the provenance of the runs that use it."""
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()
