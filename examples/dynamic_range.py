"""Peak-to-peak optical power on the detectors, per Scan circle and over the sky.

Noiseless power absorbed by one LF and one HF detector unit (DU), with one Port
on the sky and the other on the BBIR (first set point), ideal instrument::

    P(x) = m α f_opt AΩ ∫ w(ν) [I_sky + I_BBIR ± (I_sky − I_BBIR) cos(2π ν x / c)] dν

One Scan per Ring is evaluated (the Scans of a Ring retrace the same circle),
with the sky constant during each IFG. Planets are not in the simulated sky:
Jupiter and Mars, on axis, are estimated separately.

Usage::

    uv run python examples/dynamic_range.py [config.toml] [output_dir] [days]
"""

import sys
from pathlib import Path

import healpy as hp
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from fossil_sim.config import load_config
from fossil_sim.constants import C_LIGHT_M_S, MJY_SR_IN_SI
from fossil_sim.ifg import opd_samples_m
from fossil_sim.input_sky import StaticSky
from fossil_sim.instrument import (
    detector_units,
    du_transmission,
    etendue_m2_sr,
    frequency_grid_ghz,
)
from fossil_sim.noise import du_nep_w_sqrt_hz
from fossil_sim.orbit import L2Orbit
from fossil_sim.simulation import SignalModel, build_ifg_table
from fossil_sim.spectra import blackbody_mjy_sr

REPO = Path(__file__).parents[1]
SUBSTEPS = 30  # points per bin of the band average (0.5 GHz at baseline)
# Approximate solid angle (sr) and brightness temperature (K) at quadrature,
# where the boresight (~90° from the Sun) meets the planets
PLANETS = {"Jupiter": (2.6e-8, 150.0), "Mars": (1.7e-9, 200.0)}
QUANTITIES = {
    "sky": "mean level from the sky",
    "plus": "IFG samples, + output",
    "minus": "IFG samples, − output",
}


def main(config_path: Path, output_dir: Path, days: float) -> None:
    config = load_config(config_path)
    inst, tl = config.instrument, config.timeline
    num_of_cycles = int(np.ceil(days * 86400 / tl.cycle_duration_s))
    output_dir.mkdir(parents=True, exist_ok=True)

    freq_ghz = frequency_grid_ghz(inst.spectral)
    step_ghz = inst.spectral.freq_step_ghz
    # MJy/sr → absorbed pW/GHz at one DU
    efficiency = (
        inst.fts.modulation_efficiency
        * inst.detectors.absorptivity
        * inst.optics.efficiency
    )
    to_pw_ghz = efficiency * etendue_m2_sr(inst.optics) * MJY_SR_IN_SI * 1e9 * 1e12
    offsets_ghz = ((np.arange(SUBSTEPS) + 0.5) / SUBSTEPS - 0.5) * step_ghz
    fine_ghz = (freq_ghz[:, None] + offsets_ghz).ravel()
    # The L and R DUs of a band differ only by the output sign
    dus = {
        du.name.split("-")[0]: du
        for du in detector_units(inst.spectral)
        if du.output_sign > 0
    }
    weights = {
        band: to_pw_ghz
        * step_ghz
        * du_transmission(config, du)(fine_ghz).reshape(-1, SUBSTEPS).mean(axis=1)
        for band, du in dus.items()
    }
    # The samples can straddle zero path difference: add the exact peak
    opd_m = np.append(opd_samples_m(inst), 0.0)
    cosine = np.cos(2 * np.pi * np.outer(freq_ghz * 1e9, opd_m) / C_LIGHT_M_S)
    bbir = blackbody_mjy_sr(freq_ghz, inst.bbir.setpoints_k[0])

    orbit = L2Orbit(
        config.spacecraft.orbit,
        config.simulation.mission_start_time,
        (num_of_cycles + 1) * tl.cycle_duration_s,
    )
    static_sky = (
        StaticSky(
            config.static_sky,
            freq_ghz,
            inst.optics.beam_fwhm_deg,
            beam_shape=inst.optics.beam_shape,
        )
        if config.static_sky.models
        else None
    )
    model = SignalModel(config, orbit, static_sky)

    # Minimum and maximum of each circle, pW: (band, quantity) → (n_circles, 2)
    extrema = {(band, q): [] for band in dus for q in QUANTITIES}
    brightest = {band: (-np.inf, None) for band in dus}
    for cycle_id in range(num_of_cycles):
        table = build_ifg_table(config, orbit, cycle_id)
        first_scans = np.concatenate(
            [
                np.flatnonzero(table["ring_in_cycle"] == ring)[: tl.ifgs_per_scan]
                for ring in range(tl.rings_per_cycle)
            ]
        )
        table = table[first_scans]
        sky = model.sky_mjy_sr(table, model.zodi_for_cycle(cycle_id, table))
        for band, w in weights.items():
            mean = sky @ w
            baseline = (mean + bbir @ w)[:, None]
            modulated = ((sky - bbir) * w) @ cosine
            values = {
                "sky": mean[:, None],
                "plus": baseline + modulated,
                "minus": baseline - modulated,
            }
            for q, power in values.items():
                power = power.reshape(tl.rings_per_cycle, -1)
                extrema[band, q].append(np.c_[power.min(axis=1), power.max(axis=1)])
            k = mean.argmax()
            if mean[k] > brightest[band][0]:
                brightest[band] = mean[k], table["boresight"][k].copy()
    extrema = {key: np.concatenate(value) for key, value in extrema.items()}

    lines = [
        "# FOSSIL dynamic range",
        "",
        (
            f"Config: `{config_path}` (hash `{config.hash()[:12]}`, "
            f"git `{config.provenance()['git_sha'][:10]}`)"
        ),
        "",
        (
            f"{num_of_cycles * tl.rings_per_cycle} Scan circles in "
            f"{num_of_cycles * tl.cycle_duration_s / 86400:.1f} d. Power absorbed per DU, "
            f"pW; AΩ = {etendue_m2_sr(inst.optics) * 1e4:.2f} cm² sr, "
            f"m α f_opt = {efficiency:g}, BBIR at {inst.bbir.setpoints_k[0]} K."
        ),
        "",
        (
            "| band | quantity | min | max | p-p sky | p-p circle: min "
            "| median | 95 % | max |"
        ),
        "|---|---|---|---|---|---|---|---|---|",
    ]
    for (band, q), values in extrema.items():
        low, high = values[:, 0].min(), values[:, 1].max()
        ptp = np.ptp(values, axis=1)
        numbers = [low, high, high - low, *np.percentile(ptp, [0, 50, 95, 100])]
        lines.append(
            f"| {band} | {QUANTITIES[q]} | "
            + " | ".join(f"{x:.3f}" for x in numbers)
            + " |"
        )
    lines.append("")

    sample_s = inst.fts.ifg_duration_s / inst.fts.samples_per_ifg
    area_m2 = np.pi * (inst.optics.aperture_diameter_m / 2) ** 2
    to_galactic = hp.Rotator(coord=["E", "G"])
    for band, du in dus.items():
        lon, lat = hp.vec2ang(to_galactic(brightest[band][1]), lonlat=True)
        sigma_pw = du_nep_w_sqrt_hz(config, du) / np.sqrt(2 * sample_s) * 1e12
        ptp = extrema[band, "plus"][:, 1].max() - extrema[band, "plus"][:, 0].min()
        lines += [
            f"- {band}: brightest at (l, b) = ({lon[0]:.1f}°, {lat[0]:.1f}°)",
            (
                f"- {band}: noise per IFG sample {sigma_pw:.3g} pW, p-p sky (+ output) "
                f"/ noise = {ptp / sigma_pw:.3g} ({np.log2(ptp / sigma_pw):.1f} bits)"
            ),
        ]
        # Point source on axis: the weights without the beam solid angle
        w = weights[band] * area_m2 / etendue_m2_sr(inst.optics)
        for planet, (solid_angle_sr, temperature_k) in PLANETS.items():
            power = solid_angle_sr * blackbody_mjy_sr(freq_ghz, temperature_k) @ w
            lines.append(f"- {band}: {planet} on axis, mean level {power:.3g} pW")

    fig, axes = plt.subplots(1, len(dus), figsize=(12, 4), layout="constrained")
    for ax, band in zip(axes, dus, strict=True):
        for q, label in QUANTITIES.items():
            ax.plot(np.ptp(extrema[band, q], axis=1), label=label)
        ax.set(xlabel="Ring", ylabel="peak-to-peak power [pW]", title=band)
        ax.set_yscale("log")
    fig.legend(*axes[0].get_legend_handles_labels(), loc="outside upper center", ncol=3)
    fig.savefig(output_dir / "peak_to_peak.png", dpi=90)
    plt.close(fig)
    lines += ["", "![](peak_to_peak.png)"]

    report = output_dir / "report.md"
    report.write_text("\n".join(lines) + "\n")
    print(report.read_text())


if __name__ == "__main__":
    config_path = (
        Path(sys.argv[1]) if len(sys.argv) > 1 else REPO / "configs" / "baseline.toml"
    )
    output_dir = (
        Path(sys.argv[2]) if len(sys.argv) > 2 else REPO / "output" / "dynamic_range"
    )
    days = float(sys.argv[3]) if len(sys.argv) > 3 else 365.0
    main(config_path, output_dir, days)
