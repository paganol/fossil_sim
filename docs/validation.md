# Validation

Every module has unit tests (`test/`) and doctests; CI runs them on Python
3.12 together with the notebooks. The checks below are those that validate the
physics and the mission design.

## Timeline and scanning

- Scan of 1440 s and 720 IFGs, 0.5° per IFG, 3.2 samples per 1.6° beam; the
  23 Scans of a Ring retrace the same circle.
- Ring steps equal to one third of the actual solar motion over each cycle
  (0.46–0.49°, about 1.44° per cycle), near perihelion and aphelion.
- Maximum Solar Aspect Angle below 0.36° (`equal_per_cycle`) and 0.72°
  (`anchor_ring_start`) over the mission; the `fixed` rule drifts above 10°
  within a year.
- Full sky at nside 64 within 183 days, for B10 and B01 separately
  (half-Ring Mode blocks).
- Time lost: 20.69 % in Recycling windows, 0.72 % in mode switches
  (half-Ring Mode blocks, 300 s dead time).
- With zero Recycling duration, Mode switches and unfinished dead times are
  flagged continuously across Cooler-cycle boundaries; no-switch patterns
  remain unflagged. Local indices survive 129 Rings and 32769 IFGs per Scan.

## Orbit and frames

- Analytic velocity equal to the numerical derivative of the position to
  1 mm s⁻¹; L2 distance and speed within physical ranges.
- ICRS → ecliptic rotation equal to healpy's `C → E` rotation; solar dipole
  direction equal to healpy's `G → E` rotation.

## Sky and signal

- Boosted blackbody equal to $B_\nu(T_0 / \gamma(1 - \boldsymbol\beta\cdot\hat{\mathbf n}))$ to $10^{-12}$.
- Rest-frame spectra equal to bisou_sky to $10^{-6}$ (optional test).
- Mode table and output signs; exact sky reconstruction in B10 and B01.
- Kinematic dipole recovered from the spectral maps within 2 %.
- Static sky (synthetic emission): Galactic monopole kept, extragalactic
  monopole removed, Galactic → ecliptic rotation and beam $b_1$ exact to
  $10^{-6}$; cache reused and keyed by content; nearest-pixel sampling
  consistent with the exact alm sampling; first-order Doppler
  $K = (3 - \alpha)\,I$ for power laws on the baseline 15 GHz grid from
  50 GHz, edges included, to $3\times10^{-4}$; orbital velocity applied to the
  Galactic part, solar + orbital to the cosmological part.
- Zodiacal light: Ring-by-Ring interpolation equal to the direct zodipy
  evaluation to $2\times10^{-5}$ (mid-Ring and Recycling IFGs); brighter on
  the ecliptic than at the pole, rising with frequency.
- Static sky with real pysm3 models: dust dominates at THz on the Galactic
  plane (optional test).
- Ideal-FTS interferogram round trip exact; L + R constant.
- Single-bin spectra in either DU band give the same noiseless result in
  the IFG and spectral domains; standalone interferograms use the supplied
  bin width for both synthesis and recovery.
- IFG-domain simulation: without sky change and noise equal to the spectral
  domain to $10^{-9}$; the Ring-circle grid with cubic interpolation equal to
  the Static sky at each sample direction to $10^{-4}$ of a beam-size source,
  and the IFG equal to a sample-by-sample evaluation to $3\times10^{-3}$ of
  the sky-change effect; a sky linear in time during the IFG cancels; sample
  noise recovers the spectral noise level to 3 % (the least-squares factor of
  every band bin within 1 % of nominal), and its realization does not depend
  on how the cycle is split in blocks.
- IFG-domain sky variance equals the propagated covariance of independent
  sample noise for 268 and 512 samples, at modulation efficiencies 1 and
  1/4, including the HF bins near Nyquist.
- 1/f sample noise (`ducc0.misc.OofaNoise`): power spectrum within 10 % of
  the model for α = 1 and 2; realization independent of the slicing and of
  the order of the blocks; spectral variance after the fit equal to the
  variance maps to 5 % (f_knee = 2 Hz: LF bins up to × 2.2), spectra of
  successive IFGs uncorrelated to 4 %; white realization unchanged with
  f_knee = 0.
- Apodization (IFG domain): every window has A(0) = 1, its solver rows
  annihilate a constant, the apodized spectrum of a smooth input is exactly
  that input through the line shape ℓ at the bin spacing (to 10⁻⁹, no
  (−1)^k residual), and a flat spectrum keeps its level away from the
  band edges (to 10⁻³; triangular: 1.2 %, its 1/ν² sidelobes reaching
  past the band), while the edge bins come out low; without apodization the
  solver is the plain least squares. Norton–Beer medium: sidelobe −22 % →
  below 2 %, FWHM 1.3 times wider, neighbouring bins correlated (ρ > 0.5),
  noise per bin lower and equal to the solver propagation (Monte Carlo, 3 %);
  triangular: sinc² line shape, FWHM 1.772 c / (2 x_max) to 1 %, no
  negative sidelobe, first sidelobe +4.7 %; Kaiser: FWHM growing and
  sidelobes, noise per bin falling monotonically with β (β = 6: 29.2 GHz,
  0.65 %). The window and β reach the solver of every DU and the variance
  maps.
- Noise covariance between bins: symmetric, its diagonal equal to the
  variance maps (spectral domain, IFG domain, apodized with 1/f noise), zero
  between LF and HF bins and divided by ĝ_k ĝ_l; the full covariance of an
  apodized fit with 1/f noise equal to a Monte Carlo of 40000 IFGs (every
  correlation within 0.03); neighbouring bins correlated by 0.57 with
  Norton–Beer medium. End to end (IFG domain, one short cycle): the map
  residuals whitened with the covariance of each pixel have unit variance
  to 3 % and neighbouring-bin correlation below 0.03.
- Gain drift: reproducible and keyed by cycle and DU, white rms to 2 %, power
  spectrum within 10 % of the model for α = 1 and 2; it multiplies the signal
  and offset of each DU but not the noise, in the spectral and IFG domains
  (to 10⁻⁹); TOD spectra of a drifting cycle equal the steady ones times the
  stored drift.
- Noise: per-IFG level equal to the PIXIE formula; realizations reproducible
  and keyed by cycle; Recycling IFGs × `recycling_noise_factor`; (noisy −
  noiseless) sky map normalized by the variance map has unit standard
  deviation to 2 %.

## Spectral maps over six months

`examples/spectral_maps.py` with the former baseline (30–200–2000 GHz bands,
great circles, WMAP orbit; 127 Cooler cycles, 184 days,
Static sky `c1 d2 s1 a1 f1` + zodi + noise; about 25 min per run, serial):

- 7.96 M IFGs, 6.30 M valid (20.80 % lost); maximum Solar Aspect Angle 0.35°.
- Sky coverage 100 % at nside 64 (median 92 hits per pixel), 86.5 % at nside
  128 (median 23): the Ring step (~0.48°) is close to the nside 128 pixel size,
  so full coverage at nside 128 needs the whole year.
- (noisy − noiseless) / √variance has standard deviation between 0.991 and
  1.005 in every frequency bin at nside 64 (0.995–1.004 at nside 128): the
  noise integrates down as 1/√hits over the mission.

## Cross-checks

- Pointing equal to litebird_sim's quaternion composition to better than
  1 nrad, with and without Precession (optional test).
- MPI run with 3 ranks identical to the serial run (`scripts/mpi_check.py`).
