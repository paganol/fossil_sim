# Configuration

A simulation is fully defined by a TOML file, read into frozen dataclasses by
{func}`fossil_sim.config.load_config` and validated on load. Every numerical
parameter lives there, with a comment giving its source; values still to be
fixed are marked "TBD — placeholder". The configuration hash and the git commit
identify a run ({meth}`fossil_sim.config.Config.provenance`).

| Section | Content |
|---|---|
| `[simulation]` | master seed, start of science operations, mission duration, threads of ducc0, numba and BLAS (default `OMP_NUM_THREADS`, or 1) |
| `[timeline]` | IFG duration, IFGs per Scan, Scans per Ring, Rings per cycle, Recycling Scans |
| `[scanning]` | spin–boresight angle, Ring-stepping rule, Precession, maximum SAA |
| `[orbit]` | named orbit preset, L2 distance and Lissajous amplitudes, periods and phases (radial, along-track, out-of-ecliptic) |
| `[operations]` | Mode pattern, mode-switch dead time, Recycling data and Mode |
| `[bbir]` | set-point schedule, per-Port offsets, HF cavity |
| `[maps]` | HEALPix resolutions |
| `[instrument]` | frequency grid, band, dichroic split, band-edge width (IFG domain), external LF/HF filter curves (IFG domain, {doc}`concepts/interferogram`), beam width and shape (Gaussian or top-hat), aperture (étendue, {doc}`concepts/noise`) |
| `[sky]` | Isotropic backgrounds, solar velocity, orbital velocity on/off, beam on the dipole |
| `[static_sky]` | pysm3 models, resolution, cache, sampling, Doppler, low-rank threshold |
| `[zodi]` | zodipy model, extrapolation, quadrature |
| `[noise]` | NEPs, efficiencies, Recycling noise factor, 1/f noise (IFG domain) |
| `[response]` | true DU gain (per DU, per-bin fluctuation, drift in time) and offset (emissivity, instrument temperature) |
| `[calibration]` | calibration solution used for the sky estimate |
| `[output]` | per-cycle TOD files |
| `[ifg]` | OPD range, samples per IFG, OPD per mirror displacement, IFG-domain simulation, generation grid and its quadrature, apodization and basis of the spectrum fit |

## Baseline

```{literalinclude} ../configs/baseline.toml
:language: toml
```
