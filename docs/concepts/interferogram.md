# Interferogram

An ideal-FTS interferogram model ({mod}`fossil_sim.ifg`). By default the
simulation works in the spectral domain; with `ifg.simulate = true` it builds
the samples of every interferogram and recovers the spectrum from them
(below). Instrumental systematics (mirror trajectory, time constants, phase
errors, arm imbalance) are planned on top of the IFG-domain simulation.

## Model

On a frequency grid $\nu_k$ with spacing $\Delta\nu$, the signal of a DU with
output sign $s$ and band mask $w_k$ at optical path difference $x$ is

$$
P(x) = \sum_k w_k\left[I_1(\nu_k) + I_2(\nu_k) + s\,\big(I_1(\nu_k) - I_2(\nu_k)\big)\cos\frac{2\pi\nu_k x}{c}\right]\Delta\nu,
$$

in MJy sr⁻¹ GHz (optical efficiency and étendue not included); this sum on
the instrument grid is the default, and with a generation grid it becomes a
quadrature of the integral over $\nu$ (below). The mirror
position is $\delta = x / \kappa$, with $\kappa$ = `opd_per_mirror_position`;
the form $\cos(4\pi\nu\delta/c)$ of the mission document corresponds to
$\kappa = 2$ (a placeholder until the FTS design fixes it).

## Resolution and sampling

A symmetric scan $-x_\mathrm{max} \le x \le x_\mathrm{max}$ resolves
frequencies separated by

$$
\Delta\nu = \frac{c}{2\,x_\mathrm{max}},
$$

so 15 GHz bins need $x_\mathrm{max} = c/(2 \times 15\ \mathrm{GHz})$ =
9.993 mm, the baseline value. With $x_\mathrm{max}$ matched to the bins the
cosines of the bin centres are a discrete Fourier basis of the samples (a
real DFT of odd length $N - 1$, the end samples coinciding periodically): the
full basis up to Nyquist is orthogonal under the trapezoidal weights and
equals the FFT of the samples. The least squares does not need it (it is
exact on its basis for any $x_\mathrm{max} \ge c/2\Delta\nu$), and the
earlier 10 mm, a resolution of 14.99 GHz, gave the same spectra to within
about 10 % of their errors ($10^{-4}$–$10^{-2}$ of the largest bin), the same
noise and neighbour correlation (0.003). Sampling the highest frequency
$\nu_\mathrm{max}$ without aliasing requires an OPD step

$$
\Delta x \le \frac{c}{2\,\nu_\mathrm{max}} = 75\ \mu\mathrm{m}\ \text{at 2 THz};
$$

the baseline uses 512 samples, a step of 39.1 µm.

## Spectrum recovery

The differential spectrum is recovered by linear least squares on the model

$$
P(x_j) = a_0 + \Delta\nu \sum_{k \in \mathrm{band}} a_k \cos\frac{2\pi\nu_k x_j}{c},
$$

where $a_0$ absorbs the unmodulated term and $a_k = s\,(I_1 - I_2)(\nu_k)$.
With the grid matched to the scan ($x_\mathrm{max} = c / 2\Delta\nu$) the
cosines are close to orthogonal and the recovery is exact for a noiseless,
band-limited input.

The interferogram and recovery functions accept an optional `freq_step_ghz`
bin width. It defaults to the spacing between the first two grid frequencies;
for a single bin it must be supplied explicitly. The simulation always passes
`instrument.spectral.freq_step_ghz`, so single-bin configurations are supported in both
the spectral and IFG domains.

### Apodization

Without apodization each bin sees the spectrum through the line shape of the
finite scan, a sinc of FWHM $1.21\,c/2x_\mathrm{max}$ (18 GHz at baseline)
with a first sidelobe of −22 %. On the fit basis this is invisible (the
recovery is exact), but structure off the basis rings over the whole band:
a sharp band edge, an unresolved line, the sky changing during the IFG.
`ifg.apodization` applies a window $A(x)$, $A(0) = 1$, to the scan
({func}`fossil_sim.ifg.differential_spectrum_solver`): the plain fit is
followed by the line shape of $A$ at the bin spacing $c/(2x_\mathrm{max})$,

$$
R_A = T_A\,D^+_{1:}, \qquad T_A[k, j] = \ell_A(k - j), \qquad
\ell_A(m) = \int_0^1 A(u)\cos(\pi m u)\,\mathrm du
$$

({func}`fossil_sim.ifg.apodization_line_shape`), with $D$ the design matrix
of the plain fit: each bin is the spectrum seen through the line shape of
$A$, the Fourier transform of the apodized IFG, and $\sum_m \ell_A(m) =
A(0) = 1$. The rows still annihilate a constant, so the 1/f factor
({doc}`noise`) applies unchanged. Weighting the samples by $A$ before the
projection, $D^+_{1:}\,\mathrm{diag}(A)$ with the constant removed (the
first implementation), is not the same on the sampled grid: its cosines are
not exactly orthogonal (both endpoints sampled, $c/(2x_\mathrm{max})$ =
14.99 GHz), and the first bin of each band leaked into every bin with sign
$(-1)^k$, a residual of about $2\times10^{-3}$ of a smooth spectrum. The choices
are the Norton–Beer weak, medium and strong functions {cite}`norton1976`,
$A = \sum_i c_i (1 - u^2)^i$, Hann, $\cos^2(\pi u/2)$, triangular,
$1 - u$, and Kaiser, $I_0\bigl(\beta\sqrt{1 - u^2}\bigr)/I_0(\beta)$ with
$\beta$ = `ifg.kaiser_beta` (default 6), with $u = |x|/x_\mathrm{max}$. On the 15 GHz-harmonic grid of the tests (bin at 1005 GHz):

| `apodization` | FWHM | first sidelobe | σ per bin | ρ(k, k+1) | ρ(k, k+2) |
|---|---|---|---|---|---|
| `none` | 18.1 GHz | −22 % | 1 | 0.00 | 0.00 |
| `norton_beer_weak` | 21.7 GHz | 5.8 % | 0.74 | 0.40 | 0.03 |
| `norton_beer_medium` | 25.3 GHz | 1.4 % | 0.66 | 0.57 | 0.08 |
| `norton_beer_strong` | 29.0 GHz | 0.4 % | 0.61 | 0.67 | 0.18 |
| `hann` | 30.0 GHz | 2.7 % | 0.61 | 0.67 | 0.17 |
| `triangular` | 26.6 GHz | +4.7 % | 0.58 | 0.61 | 0.15 |
| `kaiser`, β = 4 | 24.9 GHz | 3.2 % | 0.68 | 0.54 | 0.06 |
| `kaiser`, β = 6 | 29.3 GHz | 0.65 % | 0.61 | 0.67 | 0.18 |
| `kaiser`, β = 8 | 33.3 GHz | 0.12 % | 0.56 | 0.74 | 0.29 |

The triangular line shape is $\mathrm{sinc}^2$, the classical FWHM of
$1.772\,c/(2x_\mathrm{max})$ (26.6 GHz): its
sidelobes are never negative, but the first is higher than with Norton–Beer
medium at a similar width, and they decay only as $1/\nu^2$. Their area
beyond the edges of the fitted band is missing, so a flat spectrum comes out
about 1 % low in mid-band and 5 % low a few bins from the edges.

The Kaiser window is a one-parameter family: $\beta = 0$ is no apodization,
and a larger $\beta$ widens the line shape, lowers the sidelobes and the
noise per bin, and correlates more bins. It makes the trade-off continuous,
for scanning it; at a given width Norton–Beer, optimized for this line
shape, has the lower sidelobes ($\beta = 4$ against medium, $\beta = 6$
against strong).

The noise per bin falls only because the bins become correlated: at equal
resolution apodization costs sensitivity. The variance maps carry the
diagonal; the full covariance between bins is in the outputs too
({doc}`noise`). $A(0) = 1$ keeps the level of a smooth
spectrum (within $10^{-3}$ away from the edges), but the line shape of the
last bins of each DU reaches past the fitted band: for a flat spectrum the
outermost bin is recovered 15–25 % low, and the nominal calibration does
not correct it.

Effect on the systematics of the generation grid (3 GHz grid, midpoint sum, 600 science
IFGs at $|b| < 2°$ in the first Cooler cycle, no noise; sky estimate, the
mean of L and R; obtained with the first implementation, samples weighted
before the projection, to be recomputed):

- **Sky change during the IFG, top-hat bands.** The modulated part falls
  10–40 times inside the HF band with Norton–Beer medium or Hann (Hann:
  $7\times10^{-4} \to 2\times10^{-5}$ MJy/sr at 1500 GHz) and 3–5 times in
  the 1995 GHz bin (0.15 → 0.03–0.05 MJy/sr); the 1980 GHz bin stays at
  0.05 MJy/sr, its wider line shape now catching the 2000 GHz step.
- **Sky change, cosine edges** (former `band_edge_fraction = 0.1`: edges of 3, 20 and 200 GHz). Already small
  ($\le 4\times10^{-3}$ MJy/sr), and apodization leaves it unchanged except
  next to the dichroic (195–210 GHz, about 3 times lower).
- **Unmodulated leakage in one DU.** The even part of the sky change grows
  as $t^2$, largest at the ends of the scan, where $A$ is small: the leakage
  falls 3.5 times (Norton–Beer medium) to 6 times (Hann) with either edge;
  it cancels in the sky estimate anyway.
- **Static sky, top-hat bands.** Without apodization the 2000 GHz step rings
  hundreds of GHz into the band (0.14 MJy/sr at 1500 GHz, 0.6 at 1800, 3.2 at
  1950, rms of the error on the bin-centre sky); Norton–Beer medium brings it
  to 0.08, 0.14 and 0.24 MJy/sr. In mid-band, away from any edge, the wider
  line shape instead raises the error from 0.01–0.05 to about 0.08 MJy/sr,
  a local smoothing of the dust curvature that a model can include.
- **Static sky, cosine edges.** Apodization changes little; the error is
  dominated by an offset of about +0.1 MJy/sr, nearly constant over the HF
  bins and the same with any apodization (not understood yet).

Apodization is therefore useful against sharp spectral structure (a sharp
filter edge, lines); with smooth filter edges its gain is small, and it
costs resolution, bin correlations and the edge bins. The default is
`"none"`.

## Generation grid and band edges

The fit above is exact only because, by default, the interferogram is built
on the same frequencies as the fit, one value per bin: a discrete input on the
fit basis. The sky is continuous, and an instrument with resolution
$c / 2x_\mathrm{max}$ sees each bin through its line shape, with leakage
between bins and from outside the band. With
`ifg.generation_freq_step_ghz` and `ifg.generation_freq_max_ghz` the
interferogram is generated on a finer, wider grid
({func}`fossil_sim.instrument.generation_frequency_grid_ghz`): the multiples
$k\,\delta\nu$ up to the maximum that some DU uses, on which the integral
over $\nu$ is a quadrature (below). The fit stays on the instrument bins.
Both keys are off in the baseline (the generation grid is the instrument
grid); with the default cubic quadrature a typical choice is
$\delta\nu$ = 15 GHz (5 GHz for a margin) up to 3825 GHz, below the Nyquist
frequency of the OPD sampling ($c / 2\Delta x$ = 3832.5 GHz at baseline),
checked by the configuration. The midpoint sum needed far finer grids
(3 GHz or less).

### Quadrature of the frequency integral

The detected signal is an integral over frequency,
$P(x) = m \int f(\nu)\,[\dots]\,d\nu$, which the generation grid turns into
a quadrature, chosen with `ifg.generation_quadrature` (it acts only with a
generation grid; on the instrument grid the IFG stays the sum above, exact
on the fit basis):

- `"cubic"` (default), below;
- `"midpoint"` (the only quadrature before): the sum $\delta\nu \sum_k f_k\,[\dots]_k$ at the
  grid points, each standing for a band $\delta\nu$ wide. With top-hat
  bands the cells of the points at the band edges overhang the edge by
  $\delta\nu/2$ (the point at the lower edge counts fully, the one at the
  upper edge not at all), so the error falls only as $\delta\nu$, and it
  depends on where the edges fall on the grid. Each point stands for a band
  $\delta\nu$ wide, so $\Delta\nu$ in $P(x)$ becomes $\delta\nu$; the step
  must divide the bin width and the first bin, so that the bin centres are
  among the grid points, and the grid holds only the points where some DU
  transmits.

The cubic quadrature is product (Filon-type) integration
({func}`fossil_sim.ifg.cubic_generation_weights`). Between two grid points
the spectrum is the cubic through the four nearest points (local Lagrange
interpolation), $S(\nu) \approx \sum_k \varphi_k(\nu) S_k$, and the
weights $\int f \varphi_k\,d\nu$ and
$\int f \varphi_k \cos(2\pi\nu x_j/c)\,d\nu$ are integrated exactly
(composite Gauss–Legendre on panels bounded by the grid points, the ends of
the cosine edges and the gain steps between bins, each panel at most 1/16
of the shortest modulation period, $c / x_\mathrm{max}$ = 30 GHz). The
transmission, its edges and the gain (constant over each instrument bin)
are inside the weights, so the only error is the interpolation of the sky
spectrum, of order $\delta\nu^4 S^{(4)}$: the sky models must be smooth on
the scale of the step (true of the pysm3 continua; Galactic CO lines are
excluded from the Static sky anyway). The grid reaches one point beyond each
end of the transmitted band
({func}`fossil_sim.instrument.generation_mask`; where it cannot, at the
bottom of the grid or at `generation_freq_max_ghz`, the end interval is
interpolated one-sided), so the sky and the cache include those points; the
bin centres need not be grid points, so any step is allowed.

Fitted bins of a dust spectrum (modified blackbody, $\beta$ = 1.55,
$T$ = 19.6 K) through the top-hat HF band (200–2000 GHz) of the tests, largest error
relative to the largest value (`test/test_generation_quadrature.py`):
midpoint $2.7\times10^{-2}$ at 1 GHz and $1.4\times10^{-2}$ at 0.5 GHz;
cubic $1.8\times10^{-8}$ at 15 GHz and $2.3\times10^{-10}$ at 5 GHz (the
ratio $81 = 3^4$). The cubic quadrature on a 15 GHz grid thus outdoes the
midpoint sum on a 0.5 GHz one by about $10^6$, with 30 times fewer points:
the sky, its cache and the IFG synthesis cost about as much as on the
instrument grid. It is not the instrument grid itself (no generation grid
set), on which the spectrum is a comb on the fit basis: the cubic quadrature
models a continuous spectrum, with the leakage of the line shape.

The sky entering the instrument (Isotropic backgrounds, Static sky, zodiacal
light, BBIR) is evaluated on the generation grid, so the Static-sky cache is
built on it. The cache key includes the frequencies: a new generation grid
(or switching `ifg.simulate` on with one set) needs a new cache, about
$3 \times 16$ bytes per frequency and $a_{\ell m}$ ($I$ and the two Doppler
$K$ cubes), 2.4 GB for 690 frequencies at $\ell_\mathrm{max}$ = 383 against
0.5 GB for the 130 bins. Build it once before parallel runs with
`scripts/build_static_sky.py config.toml`, where pysm3 can download its
templates (on clusters, a node with network access).

Cost, baseline with `sky_variation = true` on CINECA Galileo100, one thread
per MPI rank: the 690-frequency cache takes 13 min to build (3 min for the 132
bins); a Cooler cycle takes about 60 s, with a peak of 5.2 GB per rank
(2.6–4.2 GB on the instrument grid). A full-mission run (882 cycles) on 48
ranks then takes about 20 min. Each sample interpolates the sky from four
window points, so the modulated term is computed only on those, by groups of
samples, and once per IFG when the window is constant (sky of the IFG centre,
or both Ports on the BBIR).

When the Static sky has its low-rank factorization ({doc}`static_sky`,
`sampling = "alm"`), the IFGs avoid the sky windows on the generation grid
altogether. The model is linear in the Port spectra, so each Port that sees
the sky is split into the rest of the sky (Isotropic backgrounds, zodiacal
light, at the IFG centre) and the Static sky $\sum_k a_k U_k(\nu)$, with the
amplitudes $a_k$ on the window (Doppler parts scaled by
$\boldsymbol\beta\cdot\hat{\mathbf n}$). The IFG of each basis spectrum
$U_k$ is computed once per cycle and DU
({func}`fossil_sim.ifg.static_basis_interferograms`), and the Static-sky term
of every IFG is their combination with the interpolated amplitudes
({func}`fossil_sim.ifg.du_interferograms_low_rank`): a cost per sample
proportional to $K \approx 87$ instead of the about 640 band frequencies, with
no approximation beyond the factorization. Measured with cosine edges
(former `band_edge_fraction = 0.1`: edges of 3, 20 and 200 GHz) and noise on the 690-frequency grid: a cycle on a
single rank went from 63 s to 44 s with the low-rank synthesis, then to 17 s
with the basis IFGs; the full-mission run on 48 ranks from 32 min to 24 min,
then to 10 min (peak 7.9 → 5.8 GB per rank), maps equal to
$10^{-5}\sigma$ in every pixel. Without the factorization (`rank_epsilon = 0`,
or nearest-pixel sampling) the sky windows are built on the generation grid
as before.

The DU response maps each generation frequency to its nearest
bin: the gain of the bin, and the offset $\varepsilon B_\nu(T_\mathrm{inst})$
at the generation frequency. With the cubic quadrature the gain is instead
inside the weights, as a function constant over each bin, and only the
offset, smooth, is interpolated with the sky.

The band mask $w$ becomes a transmission with cosine edges
({meth}`fossil_sim.instrument.DetectorUnit.transmission`): at each edge $e$
(band limits and dichroic split) it varies as $\tfrac12(1 + \sin\pi t)$,
$t = (\nu - e) / w$, over $|t| \le \tfrac12$, with $w$ =
`instrument.spectral.band_edge_width_ghz` the same width in GHz at every edge (0 =
top-hat, the baseline; e.g. 30 GHz, a placeholder until the filter
specifications; below $2\,\nu_\mathrm{min}$ so the transmission stays above
0 GHz). The two DUs of an output share the dichroic edge and sum to 1.
The width is in GHz, not a fraction of the edge frequency, because what
matters is the width against the resolution $c/2x_\mathrm{max}$ (15 GHz):
a transition narrower than about two bins rings like a top-hat. A fixed
fraction gave edges far too sharp at the bottom and very wide at the top
(10 %: 3, 20 and 200 GHz at 30, 200 and 2000 GHz), so the LF DU gained
almost nothing from it. Band edges and the generation grid act only in
the IFG domain; the spectral domain keeps one value per bin and top-hat bands.

The size of these effects, measured on the Isotropic backgrounds alone (no
Static sky, no zodiacal light, no noise), in science IFGs of the first cycle,
generation grid of 3 GHz up to 3825 GHz with the midpoint sum
(`test/test_generation_grid.py`),
relative to the largest value of each bin:

- top-hat bands: the recovered bins differ from the bin values of the spectral
  domain by the average of the spectrum over each bin, $10^{-5}$–$10^{-3}$ up
  to 1.5 THz and about $10^{-2}$ on the Wien tail of the CMB near 1.9 THz. The
  bin at 1995 GHz, cut by the top-hat at 2000 GHz, loses about 20 % of its
  power;
- cosine edges (former `band_edge_fraction = 0.1`: edges of 3, 20 and 200 GHz) instead of top-hat: up to 3 % on the bins next to
  the 2000 GHz edge, and on every other bin, through the unapodized least
  squares, $2\times10^{-5}$–$4\times10^{-3}$, decreasing away from the edges
  ($5\times10^{-4}$ MJy/sr at 1 THz). Measured with the band-only fit basis,
  before the fit basis was widened to the transmission support (below).

With cosine edges the DU transmits beyond its band, by half an edge width. With a fit basis of the band bins only,
that signal has no cosine of its own and the least squares spreads it over
the band as a $(-1)^k$ ripple; the fit basis therefore covers every bin whose
cell meets the support of the transmission
({func}`fossil_sim.ifg.fit_frequencies_ghz`, step 5 below), and only the band
bins are kept (`ifg.fit_basis = "support"`, the default). On a dust
spectrum through the HF DU (cubic quadrature,
15 GHz grid, no noise, former `band_edge_fraction = 0.1`: edges of 3, 20 and 200 GHz), the error at mid band (650–1550 GHz), relative to the
largest bin, falls from $9\times10^{-4}$ to $7\times10^{-5}$, and on the last bin
from $9\times10^{-4}$ to $1.4\times10^{-4}$, with the same noise to $10^{-3}$.
Extending the basis further (or to all the cosines up to Nyquist, a full
cosine transform) does not improve it. `ifg.fit_basis` selects the basis:
`"support"` (default), `"band"` (the band bins only, as before), or
`"nyquist"`, every bin up to the Nyquist frequency of the OPD sampling. With
$x_\mathrm{max} = c/2\Delta\nu$ the latter is the FFT of the samples (the
real DFT of length $N - 1$ of the resolution section), as in FFT-based
pipelines such as FIRAS's and SPIRE's: a cross-check, not more accurate
(mid band $1.1\times10^{-4}$ against $7\times10^{-5}$ in the case above,
noise 0.05–0.1 % higher). With top-hat bands the support is the
band and nothing changes; there the error is the ringing of the sharp edges
(1–2 % inside the band, about 20 % on the bin at 1995 GHz), the same for any
fit basis: only apodization or smooth edges reduce it.

These are effects of the instrument model, not of the sky: the Static sky
adds structure (dust, synchrotron) but no new mechanism.

### External filter curves

A measured or designed filter can replace this band model. In the
configuration,

```toml
[instrument.spectral]
filter_lf_path = "filters/lf.txt"   # LF-L and LF-R
filter_hf_path = "filters/hf.txt"   # HF-L and HF-R
```

name text files of two columns, frequency in GHz and transmission, with `#`
for comments:

```text
# HF filter
# GHz    transmission
180.0    0.000
190.0    0.000
195.0    0.120
200.0    0.480
205.0    0.850
210.0    0.970
...
1990.0   0.960
2000.0   0.500
2010.0   0.050
2020.0   0.000
```

- Relative paths are taken from the directory of the configuration file
  (absolute paths and `~` work too). Either key may be set alone: a DU
  without a curve keeps the band of `band_min_ghz`, `dichroic_split_ghz`,
  `band_max_ghz` and `band_edge_width_ghz`.
- Checked on load: at least two points, frequencies $> 0$ and strictly
  increasing, transmission in [0, 1] and finite, not zero everywhere, and
  transmitting somewhere in the band of its DUs (LF
  `band_min_ghz`–`dichroic_split_ghz`, HF `dichroic_split_ghz`–`band_max_ghz`).
- Between the tabulated points the transmission is interpolated by PCHIP,
  monotone piecewise cubics: $C^1$, with no overshoot, so it stays in [0, 1]
  and does not ring at steep edges; outside the table it is 0. Start and end
  the table with zero points: a non-zero first or last value makes the
  transmission jump to 0 there, a sharp edge that rings like a top-hat
  (above).
- The curve replaces the band model of its DUs, but the band of each DU still
  selects the bins of its spectrum: the curve sets how much signal arrives,
  not which bins come out.
- Every node that needs the transmission evaluates the interpolant: the
  generation-grid points of the midpoint sum, the Gauss–Legendre nodes of the
  cubic quadrature (whose panels break at the tabulated points, each a cubic
  piece, so the integral stays exact), the photon-NEP integral, and the
  support that sets the fit basis (from the last zero point before the
  transmitted band to the first after it).
- IFG domain only: with `ifg.simulate = false` the curves are ignored with a
  warning, except in the photon NEP ({doc}`noise`), which uses the
  transmission in both domains.
- The configuration hash covers the paths only, so the files are hashed into
  the provenance of the run (`filter_lf_sha256`, `filter_hf_sha256`).

Tabulating the 30 GHz cosine edges every 0.1 GHz reproduces
`band_edge_width_ghz = 30` to $10^{-6}$ (`test/test_filters.py`).

From Python a curve can also be built from arrays, without a file
({class}`fossil_sim.filters.FilterCurve`,
{class}`fossil_sim.instrument.Transmission`):

```python
from fossil_sim.filters import FilterCurve
from fossil_sim.instrument import Transmission

curve = FilterCurve(freq_ghz, values)
transmission = Transmission(du, curve=curve)
transmission(nu_ghz), transmission.support_ghz(), transmission.breaks_ghz()
```

A simulation run takes the curves from the configuration files only, so that
the run stays reproducible.

## IFG-domain simulation

With `ifg.simulate = true` each IFG of each DU is built sample by sample, white
noise $\mathrm{NEP}/\sqrt{2\,\delta t}$ is added to the samples
({doc}`noise`) and the differential spectrum is recovered by the least squares
above; the rest of the chain (sky estimate, maps, flags) is unchanged. The
samples are equispaced in time, sample $j$ at $(j + \tfrac12)\,\delta t$, with
the OPD linear in time between the first and last sample, at $-x_\mathrm{max}$
and $+x_\mathrm{max}$; the mirror turns around in the half sample at each end
of the IFG (a placeholder mirror trajectory).

### Sky during the IFG

In 2 s the boresight moves by 0.5° along the Ring circle, a third of the
beam. With `ifg.sky_variation = true` the Static sky follows the boresight
during the IFG. The Scans of a Ring retrace the same circle, so along a Ring
the Static sky is a function of the spin phase only, band-limited by the beam.
It is synthesized once per Ring on a grid of 8 points per IFG (0.0625°, 5760
per circle) for $I$ and the two Doppler $K$ cubes, and each sample takes the
cubic (Lagrange) interpolation of its four neighbours. The interpolation error
is below $10^{-4}$ of a beam-size source; the synthesis is cheaper than the
per-IFG sampling of the spectral domain, and a cycle costs about 17 s instead
of 15 s. The Isotropic backgrounds, the zodiacal light and $\boldsymbol\beta\cdot\hat{\mathbf n}$
in the Doppler term, smooth on 0.5°, keep their value at the IFG centre. With
`sky_variation = false` the whole sky is that of the IFG centre: without noise
the result then equals the spectral domain to numerical precision.

A precession within the Ring would break the circle symmetry; the general
alternative is the interpolator of ducc0 (`totalconvolve.Interpolator`), as in
litebird_sim.

### What the sky change does

A symmetric scan rejects any part of the signal odd in time about the IFG
centre: a sky changing linearly during the IFG gives the same spectrum as the
sky at the centre. The even part does not cancel, and it enters through both
terms of the interferogram.

**Unmodulated term.** $\sum_k f_k (I_1 + I_2)\,\Delta\nu$, the sky integrated
over the whole band, varies during the IFG and leaks into the cosine
amplitudes of every bin. In the spectrum of one DU this is the larger part (in
the Galactic plane, about 0.1 MJy/sr in every HF bin of the former baseline,
30–200–2000 GHz). A
beam-size source crossed at the IFG centre changes the recovered spectrum of a
DU by a few per cent of its amplitude, most on the bins where the source is
faint compared with the band total. The leakage has the same sign in the L
and R outputs, while the sky estimate takes $s\,\tilde d$ (step 7), so it
cancels in the mean of the two outputs and does not reach the maps.

**Modulated term.** A sky changing during the scan changes the amplitude of
the fringes along the OPD; in frequency this is a convolution of the
spectrum with a narrow kernel. Inside a band where the spectrum is smooth it
moves little power, but a sharp band edge is a step in the measured spectrum,
which the convolution smears asymmetrically onto the bins next to it. This
part survives in the sky estimate. It is largest at the top of the HF band,
where the band ends on the bright dust spectrum. In the Galactic plane, for
the former baseline (30–200–2000 GHz) with top-hat bands, it grows by about 4 times per bin towards
the 2000 GHz edge: 0.0014 MJy/sr at 1500 GHz, 0.015 at 1950 GHz, 0.31 at
1995 GHz. In the full-mission maps with photon noise (nside 64) it reaches
650σ per pixel in the 1995 GHz bin. It is not numerical: generating each
sample from the exact sky in its direction gives the same values as the
interpolated windows.

Smooth band edges remove most of it. On the 3 GHz generation grid (midpoint
sum), the same
IFGs give 0.20 MJy/sr at 1995 GHz with top-hat bands and 0.0003 MJy/sr with
cosine edges (former `band_edge_fraction = 0.1`: edges of 3, 20 and 200 GHz); with cosine edges only about
0.005 MJy/sr remains, spread over the transition (1900–2100 GHz), and the
bins inside the band improve 10–60 times. The full-mission maps confirm it
(former baseline with photon noise, nside 64, rms over the sky of the difference
with and without sky change, in units of the noise per pixel): with cosine
edges the HF bins away from the edges go from 3σ to 0.05–0.1σ and the
1995 GHz bin from 650σ to 1.3σ, while the bins inside the transitions keep
a smaller effect (up to 8σ at 1905–1950 GHz, 1.9σ at 195 GHz, dominated by
the Galactic plane); the noise is unchanged. Studies of the sky change during
the IFG therefore need the generation grid with realistic band edges; the
baseline (top-hat on the instrument grid) is the worst case. For the
instrument, the shape of the filter at the top of the band matters: a sharp
cut-off turns the Galactic sky change during the IFG into a systematic error
in the highest channels.

## From samples to maps

This section follows one block of IFGs through the IFG-domain chain
({meth}`fossil_sim.simulation.SignalModel.compute`), from the sky to the
binned maps. The spectral domain (`ifg.simulate = false`) skips steps 3–5:
it writes $d = g\,[s(I_1 - I_2) + o] + n$ directly, with Gaussian noise per
bin, and shares steps 6–8.

### 0. Set-up, once per run

Everything that depends only on the configuration is built once in the
constructor of {class}`~fossil_sim.simulation.SignalModel`:

- the OPD samples $x_j = -x_\mathrm{max} + 2x_\mathrm{max}\,j/(N-1)$,
  $j = 0, \dots, N-1$ ({func}`fossil_sim.ifg.opd_samples_m`);
- two frequency grids: the generation grid $\nu_k$, on which the sky and the
  IFGs are computed, and the instrument grid $\nu_b$ (bins of width
  $\Delta\nu$), on which the spectrum is fitted. They coincide unless the
  generation grid is set (above);
- for each DU, the quadrature of the frequency integral on the generation
  frequencies it uses ({class}`fossil_sim.ifg.GenerationWeights`, above):
  the weights $u_k = \int f \varphi_k\,d\nu$ and
  $Q_{jk} = \int f \varphi_k \cos(2\pi\nu x_j/c)\,d\nu$, with $f$ the band
  factor below; for the midpoint sum, with $f$ and the cosine taken at
  $\nu_k$, $u_k = \delta\nu\,f_k$ and $Q_{jk} = \delta\nu\,f_k M_{jk}$, with
  the modulation matrix
  ({func}`fossil_sim.ifg.modulation_matrix`)

  $$
  M_{jk} = \cos\frac{2\pi\nu_k x_j}{c};
  $$

- the interpolation weights $W_{jw}$ from the sky window to the samples
  ({func}`fossil_sim.ifg.sample_weights`), below;
- the least-squares solver $R$ of each DU (step 5);
- the true DU response on the generation grid
  ({func}`fossil_sim.response.generation_response`): gain $g_k$ and offset
  $o_k$, and the band factor $f_k = T_k\,g_k$, with $T_k$ the transmission.

### 1. Sky on the window of each IFG

Each IFG $i$ of the table ({func}`fossil_sim.simulation.build_ifg_table`)
carries the boresight at its centre, its Mode, the BBIR Port temperatures and
its flags. The Static sky is taken on a window of $G + 3 = 11$ points of the
Ring grid ($G = 8$ points per IFG, plus one before and two after),
$S_{iw}(\nu_k)$, $w = 0, \dots, G + 2$
({meth}`~fossil_sim.simulation.SignalModel.sky_windows`); the other
components are those of the IFG centre. Sample $j$ sits at the window
coordinate $u_j = (j + \tfrac12)\,G/N$ and sees

$$
S_i(t_j, \nu_k) = \sum_w W_{jw}\, S_{iw}(\nu_k), \qquad \sum_w W_{jw} = 1,
$$

with $W_{jw}$ the cubic Lagrange weights of the four grid points around
$u_j$ (four non-zero entries per row, so a constant sky passes exactly).

### 2. Port spectra

Each Port sees the sky when its BSM points to the sky, otherwise the BBIR
blackbody at the Port temperature
({func}`fossil_sim.signal.port_spectra_mjy_sr`):

| Mode | $I_1$ | $I_2$ |
|------|-------|-------|
| B10  | $S$ | $B_\nu(T_2)$ |
| B01  | $B_\nu(T_1)$ | $S$ |
| B11  | $S$ | $S$ |
| B00  | $B_\nu(T_1)$ | $B_\nu(T_2)$ |

### 3. Interferogram

For a DU with output sign $s$ ($+1$ for L, $-1$ for R) the samples are
({func}`fossil_sim.ifg.du_interferograms`)

$$
P_{ij} = m \sum_w W_{jw}\left[\sum_k u_k\,(I_1 + I_2)_{iwk}
+ s \sum_k Q_{jk} \big((I_1 - I_2)_{iwk} + s\,o_k\big)\right],
$$

with $m$ the modulation efficiency ({doc}`noise`); for the midpoint sum
$u_k = \delta\nu f_k$ and $Q_{jk} = \delta\nu f_k M_{jk}$, $\delta\nu$ the
spacing of the generation grid. The unmodulated term $(I_1 + I_2)$ gives a
level that changes only with the sky; the modulated term is the
band-weighted difference projected on the cosines. The gain multiplies both
terms, the offset $o = \varepsilon B_\nu(T_\mathrm{inst})$ only the modulated
one, so the cosine amplitudes are $g\,[s(I_1 - I_2) + o]$.

The model is linear in the Port spectra, which the code exploits twice. When
the window is constant (sky of the IFG centre, or both Ports on the BBIR),
$\sum_w W_{jw} D_w = D \sum_w W_{jw}$ and one product per IFG suffices. With
the low-rank Static sky $S(\hat{\mathbf n}, \nu) = \sum_\kappa
a_\kappa(\hat{\mathbf n})\,U_\kappa(\nu)$, the basis IFGs

$$
B_{j\kappa} = \sum_k Q_{jk}\, U_\kappa(\nu_k), \qquad
b_\kappa = \sum_k u_k\, U_\kappa(\nu_k)
$$

are computed once per cycle ({func}`fossil_sim.ifg.static_basis_interferograms`)
and only the amplitudes $a_\kappa$ are interpolated on the window
({func}`fossil_sim.ifg.du_interferograms_low_rank`).

### 4. Sample noise

Independent Gaussian noise $n_{ij} \sim \mathcal N(0, \sigma_s^2)$ is added to
every sample ({func}`fossil_sim.noise.sample_noise_sigma`), with

$$
\sigma_s = \sigma_\nu\,\Delta\nu\,m\,\sqrt{N/2},
$$

$\sigma_\nu$ the per-bin noise of the spectral domain ({doc}`noise`): the
least-squares amplitude of a cosine sampled $N$ times has variance
$2\sigma_s^2/N$, so both domains give the same noise per bin.

### 5. Least-squares spectrum

On the fit bins $\nu_b$ of the DU (instrument grid: the band bins, and with
cosine edges every bin whose cell meets the support of the transmission,
{func}`fossil_sim.ifg.fit_frequencies_ghz`), the design matrix, its
pseudo-inverse and the solver are
({func}`fossil_sim.ifg.differential_spectrum_solver`)

$$
D = \Big[\,\mathbf 1 \;\Big|\; \cos\frac{2\pi\nu_b x_j}{c}\,\Big]_{N \times (1 + n_\mathrm{band})},
\qquad
D^+ = (D^\mathsf{T}D)^{-1}D^\mathsf{T},
\qquad
R = \frac{D^+_{1:}}{m\,\Delta\nu_\mathrm{inst}},
\qquad
d_i = R\,(P_i + n_i),
$$

where the first row of the pseudo-inverse, $D^+_0$ (the constant, which
absorbs the unmodulated term), is dropped, and of the other rows only those
of the band bins are kept (with apodization, after the line shape below,
which acts on all the fit bins). Only cosines enter: the scan is
symmetric and the FTS ideal, with no phase. With the generation grid
equal to the instrument grid the input lies on the fit basis and, noise
aside, $d = g\,[s(I_1 - I_2) + o]$ exactly; on a finer grid $d$ is a weighted
bin average, with leakage and out-of-band signal (above).

With `ifg.apodization` set (above), the plain fit is followed by the line
shape of the window $A$ at the bin spacing:

$$
R = \frac{T_A\,D^+_{1:}}{m\,\Delta\nu_\mathrm{inst}}, \qquad
T_A[k, j] = \int_0^1 A(u)\cos\bigl(\pi (k - j) u\bigr)\,\mathrm du.
$$

The rows of $R$ still annihilate a constant, but each bin is now the spectrum
seen through the line shape of $A$, so $d = g\,[s(I_1 - I_2) + o]$ holds
only for a spectrum smooth on the scale of that line shape, and neighbouring
bins are correlated. In both cases $R$ depends only on the configuration and
is shared with the noise propagation (step 8).

### 6. Calibration

The calibration solution $(\hat g, \hat o)$ inverts the response
({meth}`fossil_sim.response.DUResponse.calibrate`):

$$
\tilde d = d/\hat g - \hat o \;\approx\; s\,(I_1 - I_2).
$$

### 7. Sky estimate per IFG

Only science Modes (one Port on the sky) give an estimate, with the BBIR
temperature taken as known ({func}`fossil_sim.signal.sky_estimate_mjy_sr`).
In B10 $\tilde d = s(S - B_2)$, in B01 $\tilde d = s(B_1 - S)$, so

$$
\hat S = B_\mathrm{other} + \sigma\, s\, \tilde d, \qquad
\sigma = \begin{cases} +1 & \text{B10} \\ -1 & \text{B01} \end{cases},
$$

with $B_\mathrm{other}$ the BBIR of the Port not on the sky. Each bin is the
mean over the DUs that cover it (L and R):

$$
\hat S_i(\nu_b) = \frac{1}{N_\mathrm{DU}} \sum_\mathrm{DU}
\big[B_\mathrm{other} + \sigma\, s\, \tilde d_\mathrm{DU}\big].
$$

### 8. Maps

Valid (`flags == 0`) science IFGs are binned with uniform weights in the
HEALPix pixel of the boresight at the IFG centre, $p_i$
({class}`fossil_sim.mapmaking.SpectralMaps`, {doc}`mapmaking`):

$$
m_p(\nu) = \frac{1}{N_p}\sum_{i \in p} \hat S_i(\nu).
$$

The white-noise variance map propagates the sample noise through the actual
solver ({func}`fossil_sim.noise.sky_estimate_noise_variance`):

$$
\sigma_{\hat S}^2(\nu_b) = \frac{1}{N_\mathrm{DU}^2}\sum_\mathrm{DU}
\frac{\sigma_s^2 \sum_j R_{bj}^2}{\hat g_b^2},
\qquad
\mathrm{Var}[m_p(\nu_b)] = \frac{\sigma_{\hat S}^2(\nu_b)}{N_p}.
$$

The same sum with $R_{bj}R_{b'j}$ and $\hat g_b \hat g_{b'}$ gives the
covariance between bins, $\mathrm{Cov}[m_p(\nu_b), m_p(\nu_{b'})]$
({func}`fossil_sim.noise.sky_estimate_noise_covariance`).

The raw maps average the uncalibrated $d$ per output (L, R) and Mode (B10,
B01), a diagnostic product with opposite sky sign in the two Modes.

Two consequences of this chain: the pixel is that of the IFG centre, while the
samples see the sky along 0.5° of scan, so the smearing along the scan is in
the data but not in the pointing; and there is no destriping or GLS map-maker,
the pixel mean being the maximum-likelihood map only for white noise without
drifts.
