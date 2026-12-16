# Noise

Detector noise white in the IFG becomes, after the Fourier transform, a noise
flat in power across the synthesized bins. An IFG of duration $t$ has $N$
samples of $\delta t = t / N$, each with noise $\mathrm{NEP}/\sqrt{2\,\delta t}$,
and the DU power is ({mod}`fossil_sim.ifg`)

$$
P(x) = A\Omega\,\alpha\,f_\mathrm{opt}\,m \sum_\nu \left[I_1 + I_2 + s\,(I_1 - I_2)\cos(2\pi\nu x / c)\right]\Delta\nu .
$$

The least-squares amplitude of each cosine has variance
$2\sigma^2/N = \mathrm{NEP}^2/t$, so each bin of width $\Delta\nu$ gets
independent Gaussian noise of standard deviation

$$
\delta S_\nu = \frac{\mathrm{NEP}}{\sqrt{t}\, A\Omega\, \Delta\nu\, \alpha\, f_\mathrm{opt}\, m},
$$

with $A\Omega$ the étendue, $\alpha$ the detector absorptivity and
$f_\mathrm{opt}$ the optical efficiency (no apodization). The étendue is the
telescope one, the pupil area times the solid angle of the beam,
$A\Omega = \pi (D/2)^2\, \Omega_b$ with $D$ =
`instrument.optics.aperture_diameter_m` ({func}`fossil_sim.instrument.etendue_m2_sr`)
and $\Omega_b = 2\pi\sigma^2$ for the Gaussian, $2\pi(1 - \cos\alpha)$ for the
top-hat of half-width $\alpha$ (`instrument.optics.beam_shape`,
{func}`fossil_sim.beam.beam_solid_angle_sr`): 2.71 cm² sr for $D$ = 0.40 m
(projected M1) and the 3° top-hat of the baseline, 1.11 cm² sr for a 1.6°
Gaussian. At equal
width the Gaussian has $1/\ln 2 \simeq 1.44$ times the solid angle. The feedhorns
accept $A\Omega = n\lambda^2 \approx 3$ cm² sr (arXiv:2609.17618, §4.3); the
sky reaches the detectors through the smaller of the two (here by ~10 %), and the excess of
the feedhorns sees beyond the beam (spillover, not modelled). A Monte Carlo test
(NEP → IFG samples → least-squares spectrum) checks this to 3 %. PIXIE
{cite}`kogut2011` writes $\sqrt{2t}$ instead of $\sqrt{t}$: its noise is the
modulus of the complex Fourier coefficient, which for a cosine of amplitude
$a$ is $a/2$.

$m$ (`instrument.fts.modulation_efficiency`) is a provisional parameter, to be removed once
the convention is fixed with the instrument team: the amplitude of the
modulated difference in the DU power. It is 1 when one DU sees the full
difference (the convention used so far), $1/4$ for a single-polarization
bolometer of a Martin-Puplett FTS (PIXIE, Kogut et al., arXiv:2405.20403v2, eq. 1), $1/2$ for a DU summing
two of them (Coulon et al. 2026, Eq. 11–12); the NEP must refer to the same
detector.

The noise is added to the differential spectrum $d(\nu)$ of each DU, so that
it propagates to the sky estimate (with `ifg.simulate = true` it is drawn on the
IFG samples instead, $\mathrm{NEP}/\sqrt{2\,\delta t}$, and reaches $d(\nu)$
through the fit, {doc}`interferogram`); IFGs of the Recycling window get
`recycling_noise_factor` times this level. The baseline computes the NEP of
each DU from its loading (`nep_model = "photon"`, below); with
`nep_model = "fixed"` it is given per band. The NEP_total of the M8 proposal
(Table 2.3: 4.8×10⁻¹⁶ LF, 1.3×10⁻¹⁴ W/√Hz HF) is not a photon NEP of the
FOSSIL DUs: the HF value is about 70 times the photon noise of the CMB
loading, and the FOSSIL sensitivity curve (arXiv:2609.17618, Fig. 1) excludes
it. The Step2 values (Table 4.1: 4.6 and 3.8×10⁻¹⁶) are of the right order.

The formula for $\delta S_\nu$ assumes orthogonal cosines. With
`ifg.simulate = true`, the variance maps instead propagate the sample noise
through the actual least-squares solver $L$:
$\operatorname{Var}(d_k) = \sigma_\mathrm{sample}^2 \sum_j L_{kj}^2$.
This includes the fitted constant and the finite OPD sampling; near Nyquist
the bin variances can differ substantially from the nominal formula. The
spectral-domain noise model retains independent bins with the nominal
variance.

## Covariance between bins

The fit can correlate the frequency bins of a DU. For stationary sample
noise of power spectrum $\sigma_\mathrm{sample}^2 S(f)$ the covariance of the
fitted bins is

$$
C_{kl} = \sigma_\mathrm{sample}^2 \int S(f)\,\hat L_k(f)\,\hat L_l^*(f)\,df,
$$

with $\hat L_k$ the transform of the row $k$ of the solver
({func}`fossil_sim.noise.fit_noise_covariance`): $\sigma_\mathrm{sample}^2 L L^T$
for white noise. The sky estimate, the mean of the DUs covering each bin,
has $C = \sum_\mathrm{DU} C_\mathrm{DU} / (n_k n_l)$, divided by
$\hat g_k \hat g_l$ with a calibration gain
({func}`fossil_sim.noise.sky_estimate_noise_covariance`); the variance maps
are its diagonal. The DUs have independent noise, so LF and HF bins are
uncorrelated. On the baseline the correlation of neighbouring bins is at
most 2.2 % without apodization, between the lowest LF bins (50 and 65 GHz),
decreasing as $1/\nu$ (1.3 % at 110 GHz): the grid starts at 50 GHz, not at
a multiple of the 15 GHz step, so the cosines are not exactly orthogonal on
the OPD samples (below 0.5 % on the former 30 GHz grid). It is at most 2.8 %
with 1/f noise of $f_\mathrm{knee}$ = 2 Hz, and 0.57 with Norton–Beer medium
apodization. Every valid IFG has the same $C$, so a pixel seen $N_p$ times
has $C/N_p$ ({doc}`mapmaking`). Correlations between IFGs are neglected
(below 1 % with 1/f noise, see below).

With the baseline (photon noise, bands 50–300–2000 GHz of
arXiv:2609.17618, $m = 1/2$) the NEP is 1.61×10⁻¹⁶ (LF) and
1.34×10⁻¹⁶ W/√Hz (HF), and $\delta S_\nu \simeq 1.1\times10^{4}$ and
$9.3\times10^{3}$ Jy/sr per IFG and DU. The LF DU is the noisier one because
the 300 GHz split puts the CMB peak in its band (with the former 200 GHz
split of the M8 proposal the order was reversed: 1.15×10⁻¹⁶ LF,
1.76×10⁻¹⁶ W/√Hz HF).

## Photon noise from the optical loading

With `nep_model = "photon"` the NEP of each DU is not given but computed from
its optical loading, following Coulon, Aghanim & Maffei (2026,
arXiv:2609.17829, Sect. 4), the model behind the FOSSIL sensitivity curves
(FOSSIL Collaboration 2026, arXiv:2609.17618, Fig. 1)
({func}`fossil_sim.noise.photon_nep_w_sqrt_hz`). The spectral power on the
DU is the unmodulated term of its interferogram, all frequencies adding
incoherently (an upper bound on the photon noise),

$$
P_\nu = m\,\alpha\,A\Omega\,w(\nu)\left[f_\mathrm{opt}\,(I_\mathrm{sky} + I_\mathrm{BBIR}) + \sum_k \varepsilon_k B_\nu(T_k)\right],
$$

with $w$ the DU transmission, $I_\mathrm{sky}$ the Isotropic backgrounds (no
Galactic or zodiacal emission), $I_\mathrm{BBIR}$ the BBIR at the mean set
point and the optical elements as grey bodies (`instrument.optics.emissivity`,
`temperature_k`) whose emission reaches the detectors unattenuated.
Shot and wave noise give

$$
\mathrm{NEP}^2 = \int \left[2h\nu P_\nu + \frac{2 c^2}{\nu^2 A\Omega} P_\nu^2\right] d\nu
$$

over the band of the DU. For a Martin-Puplett FTS with DUs absorbing both
polarisations $m = 1/2$ (Coulon et al., Eq. 11–12):
$P = \tfrac12\left[(I_1 + I_2) \pm (I_1 - I_2)\cos\right]$. With this $m$,
$\delta S_\nu$ above, averaged over the L and R outputs and over the mission,
is Coulon's sensitivity per channel,
$\sqrt2\,\mathrm{NEP}/(\sqrt{t_\mathrm{obs}}\,A\Omega\,\Delta\nu\,\eta\,T_\mathrm{tot})$
(Eq. 17–18). Their reference (Table 2: $\eta = 0.5$, $A\Omega = 3$ cm² sr,
one optical element at 1 % and 4.5 K, $t_\mathrm{obs}$ = 2.8 yr), with sky
and reference at the CMB temperature, gives NEP = 1.7 (1.35)×10⁻¹⁶ W/√Hz and
1.14 (0.91) Jy/sr in the 50–300 (300–2000) GHz band, which the tests
reproduce to 1 % with the aperture set to give their étendue.
`configs/step2.toml` uses these values with the telescope étendue,
2.71 cm² sr: NEP = 1.61 (1.34)×10⁻¹⁶ W/√Hz and 1.20 (0.99) Jy/sr. The step of the
FOSSIL curve just above 300 GHz is not reproduced: it needs frequency-dependent
efficiencies, not yet modelled.

## 1/f noise

With `ifg.simulate = true` the sample noise can have a 1/f component,
generated as in litebird_sim with `ducc0.misc.OofaNoise`
{cite}`plaszczynski2005`: the white stream of a Cooler cycle, its IFGs back
to back, is filtered to the power spectrum

$$
P(f) = \sigma^2 \left(\frac{f^2 + f_\mathrm{knee}^2}{f^2 + f_\mathrm{min}^2}\right)^{\alpha/2},
$$

with $\sigma$ the white level above (unchanged), $f_\mathrm{knee}$ per band
(`fknee_lf_mhz`, `fknee_hf_mhz`; 0 = white noise, the default),
`one_over_f_alpha` and `one_over_f_fmin_hz`. At $f_\mathrm{knee}$ the power is
$2^{\alpha/2}\sigma^2$, not $2\sigma^2$. The stream restarts at every Cooler
cycle (ADR 0001), from the filter at rest, and the Recycling factor scales
the filtered noise of its IFGs.

The mirror modulation moves a bin at optical frequency $\nu$ to the
electrical frequency $f = \nu\, v_\mathrm{OPD} / c$, with
$v_\mathrm{OPD} = 2 x_\mathrm{max} / t_\mathrm{IFG}$: 1 Hz at 30 GHz and
67 Hz at 2000 GHz in the baseline. The fit sees the noise through the
transform of its rows, which vanishes at $f = 0$ (the fitted constant)
and, for the symmetric scan, is small for a linear drift: the noise below the
IFG rate does not reach the spectrum, and the spectra of successive IFGs stay
uncorrelated (below 4 % at lags of 1–100 IFGs for $f_\mathrm{knee}$ = 2 Hz,
`test/test_noise.py`). The 1/f noise therefore leaves no stripes in the maps;
it raises the noise of the bins whose electrical frequency is near or below
$f_\mathrm{knee}$. With $\alpha = 1$, $f_\mathrm{knee}$ = 2 Hz multiplies
the variance of the LF bins at 30, 60 and 120 GHz by 2.2, 1.4 and 1.1;
$f_\mathrm{knee}$ = 50 mHz changes nothing at 1 %. The variance maps include
this, $\operatorname{Var}(d_k) = \sigma^2 \int P(f)/\sigma^2\,|\hat L_k(f)|^2\,df$
({func}`fossil_sim.noise.one_over_f_variance_factor`). Slow drifts that do
leave stripes are multiplicative: the gain drift of {doc}`instrument`.

Each realization is drawn from a `numpy.random.SeedSequence` keyed by
(master seed, component, cycle, DU), never by MPI rank (ADR 0001): a run gives
the same noise for any number of ranks.
