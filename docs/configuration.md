# Configuration

A simulation is fully defined by a TOML file, read into frozen dataclasses by
{func}`fossil_sim.config.load_config` and validated on load. Every numerical
parameter lives there, with a comment giving its source; values still to be
fixed are marked "TBD — placeholder". The configuration hash and the git commit
identify a run ({meth}`fossil_sim.config.Config.provenance`).

The sections follow one rule: what the mission does (`[schedule]`,
`[spacecraft.*]`), what the instrument is (`[instrument.*]`), what the sky is
(`[sky]`, `[static_sky]`, `[zodi]`), and how we simulate and analyse (`[ifg]`,
`[calibration]`, `[maps]`, `[output]`).

| Section | Content |
|---|---|
| `[simulation]` | master seed, start of science operations, mission duration, threads of ducc0, numba and BLAS (default `OMP_NUM_THREADS`, or 1) |
| `[schedule]` | Scans per Ring, Rings per cycle; Recycling Scans, data, Mode and noise factor; Mode pattern, block length and switch dead time |
| `[spacecraft.orbit]` | named orbit preset, L2 distance and Lissajous amplitudes, periods and phases (radial, along-track, out-of-ecliptic) |
| `[spacecraft.attitude]` | spin period (one Scan), spin–boresight angle, Ring-stepping rule, Precession, maximum SAA |
| `[instrument.fts]` | IFG duration, samples per IFG, OPD per mirror displacement, modulation efficiency, maximum OPD (default c / (2 × bin width)) |
| `[instrument.spectral]` | frequency grid, band, dichroic split, band-edge width (IFG domain), external LF/HF filter curves (IFG domain, {doc}`concepts/interferogram`) |
| `[instrument.optics]` | beam width and shape (Gaussian or top-hat), aperture (étendue, {doc}`concepts/noise`), optical efficiency, emission of the optics |
| `[instrument.detectors]` | noise on/off, absorptivity, NEP model and fixed NEPs, 1/f noise (IFG domain) |
| `[instrument.bbir]` | set-point schedule, per-Port offsets, HF cavity |
| `[instrument.response]` | true DU gain (per DU, per-bin fluctuation, drift in time) and offset (emissivity, instrument temperature) |
| `[sky]` | Isotropic backgrounds, solar velocity, orbital velocity on/off, beam on the dipole |
| `[static_sky]` | pysm3 models, resolution, cache, sampling, Doppler, low-rank threshold |
| `[zodi]` | zodipy model, extrapolation, quadrature |
| `[ifg]` | measurement model and estimator: IFG-domain simulation, sky variation during the IFG, generation grid and its quadrature, apodization and basis of the spectrum fit |
| `[calibration]` | calibration solution used for the sky estimate |
| `[maps]` | HEALPix resolutions |
| `[output]` | per-cycle TOD files |

The IFG / Scan / Ring / cycle structure is not a section: `config.timeline`
derives it from `[instrument.fts]` (IFG duration), `[spacecraft.attitude]`
(IFGs per Scan = spin period / IFG duration) and `[schedule]`.

In code, {meth}`fossil_sim.config.Config.updated` returns a validated copy with
some values changed, given as nested dicts like the file:

```python
cfg = config.updated(ifg={"simulate": True},
                     instrument={"detectors": {"noise": False}})
```

## Baseline

```{literalinclude} ../configs/baseline.toml
:language: toml
```
