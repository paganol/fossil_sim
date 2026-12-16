# Orbit

The spacecraft position is needed for the anti-Sun direction (scanning
strategy, Solar Aspect Angle) and its velocity for the kinematic dipole
({doc}`boost`). The model, implemented in {class}`fossil_sim.orbit.L2Orbit`,
follows litebird_sim: an approximate L2 point plus a Lissajous orbit.

## Ephemerides

The barycentric position $\mathbf r_\oplus(t)$ and velocity
$\mathbf v_\oplus(t)$ of the Earth and the position of the Sun
$\mathbf r_\odot(t)$ are computed with astropy (built-in ERFA ephemerides) on
an hourly grid, rotated from ICRS to the J2000 mean ecliptic with a fixed
matrix, and interpolated with cubic splines.

## Approximate L2

L2 is placed on the line from the barycentre through the Earth, at distance
$d_{L2}$ beyond the Earth:

$$
\mathbf r_{L2} = s\,\mathbf r_\oplus, \qquad s = 1 + \frac{d_{L2}}{|\mathbf r_\oplus|}.
$$

Differentiating, with $\hat{\mathbf r} = \mathbf r_\oplus / |\mathbf r_\oplus|$
and $v_r = \mathbf v_\oplus \cdot \hat{\mathbf r}$,

$$
\mathbf v_{L2} = s\,\mathbf v_\oplus - (s - 1)\, v_r\, \hat{\mathbf r}:
$$

the radial velocity is unchanged and the tangential one is scaled by $s$.

## Lissajous orbit

Around L2 the spacecraft follows, in the local frame of the radial
direction $\hat{\mathbf r}$ (from the Sun), the along-track direction
$\hat{\mathbf t} = \hat{\mathbf z} \times \hat{\mathbf r}$ and the ecliptic
pole $\hat{\mathbf z}$ ({func}`fossil_sim.orbit.lissajous_offsets`),

$$
\Delta\mathbf r = x\,\hat{\mathbf r} + y\,\hat{\mathbf t} + z\,\hat{\mathbf z},
\qquad
\begin{aligned}
x &= -A_x \cos(\omega_{xy} t + \phi_{xy}), \\
y &= A_y \sin(\omega_{xy} t + \phi_{xy}), \\
z &= A_z \sin(\omega_z t + \phi_z),
\end{aligned}
$$

with $\omega = 2\pi / P$ and $t$ from `mission_start`: an in-plane ellipse,
radial and along-track, and an out-of-ecliptic oscillation of a slightly
different period. In the linearised dynamics around L2 the two in-plane
amplitudes are tied, $A_y \simeq 3.2\,A_x$ (Richardson 1980). Its exact
velocity is

$$
\Delta\mathbf v = \dot x\,\hat{\mathbf r} + x\,\dot{\hat{\mathbf r}}
+ \dot y\,\hat{\mathbf t} + y\,\dot{\hat{\mathbf t}} + \dot z\,\hat{\mathbf z},
\qquad
\dot{\hat{\mathbf t}} = \hat{\mathbf z} \times \dot{\hat{\mathbf r}}, \quad
\dot{\hat{\mathbf r}} = \frac{\mathbf v_\oplus - v_r\,\hat{\mathbf r}}{|\mathbf r_\oplus|}.
$$

The distance from the Sun–Earth line is $\sqrt{y^2 + z^2}$: the spacecraft
is in the Earth penumbra when it falls below about $13.4\times10^3$ km.

### Presets

`[spacecraft.orbit] preset` names one of the orbits of
{data}`fossil_sim.config.ORBIT_PRESETS`; any key set in the file overrides
the preset value.

| Preset | $A_x$ | $A_y$ | $A_z$ [10³ km] | $P_{xy}$, $P_z$ [d] | $\phi_{xy}$, $\phi_z$ |
|---|---|---|---|---|---|
| `wmap_lissajous` | 0 | 244.45 | 137.39 | 180.7, 184.0 | 90°, −47.944° |
| `narrow_lissajous` | 56.25 | 180 | 150 | 147, 183 | 0°, 45° |
| `planck_lissajous` | 125 | 400 | 150 | 147, 183 | 0°, 45° |

`wmap_lissajous` is the WMAP orbit (Cavaluzzi, Fink & Coyle 2008) of
litebird_sim, without a radial term. `narrow_lissajous` is the
small-amplitude orbit proposed by the mission team: its distance from the
Sun–Earth line stays above $20.8\times10^3$ km over four years (closest on
day 72), so the mission is free of eclipses; $A_z$ and the phases are read
off the team's eclipse-clearance plot. `planck_lissajous` widens it to the
Planck-like $A_y \simeq 400\times10^3$ km, the other values being
placeholders. `baseline.toml` and `step2.toml` use `narrow_lissajous`.

## Anti-Sun direction

The anti-Sun direction seen from the spacecraft uses the true position of the
Sun, which differs from the barycentre by up to about 0.01 AU:

$$
\hat{\mathbf n}_{\bar\odot}(t) = \frac{\mathbf r_\mathrm{sc}(t) - \mathbf r_\odot(t)}{|\mathbf r_\mathrm{sc}(t) - \mathbf r_\odot(t)|},
\qquad \mathbf r_\mathrm{sc} = \mathbf r_{L2} + \Delta\mathbf r.
$$

Its ecliptic longitude $\lambda_{\bar\odot}(t)$ drives the scanning strategy;
it advances by about 0.986° per day, between 0.953° (July) and 1.019°
(January) because of the eccentricity of the Earth orbit.
