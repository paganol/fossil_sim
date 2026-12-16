"""External filter curves: PCHIP interpolation, configuration, use in the IFG domain."""

import os

import numpy as np
import pytest

from fossil_sim.config import config_from_dict, filter_curve_path
from fossil_sim.filters import FilterCurve, load_filter_curve
from fossil_sim.instrument import detector_units, du_transmission
from fossil_sim.noise import ifg_solvers, photon_nep_w_sqrt_hz
from fossil_sim.simulation import SignalModel


def write_curve(path, freq_ghz, values, header="# GHz transmission\n"):
    path.write_text(
        header + "".join(f"{f:.6f} {v:.12f}\n" for f, v in zip(freq_ghz, values))
    )
    return path


def cosine_edge_curves(tmp_path, config, width_ghz=30.0, step_ghz=0.1):
    """Filter files tabulating the cosine-edge transmission of the LF and HF DUs."""
    lf, hf = detector_units(config.instrument.spectral)[:2]
    paths = {}
    for kind, du in (("lf", lf), ("hf", hf)):
        lo, hi = du.support_ghz(width_ghz)
        nu = np.arange(lo - 1.0, hi + 1.0 + step_ghz / 2, step_ghz)
        paths[kind] = write_curve(
            tmp_path / f"{kind}.txt", nu, du.transmission(nu, width_ghz)
        )
    return paths


def with_filters(config, lf=None, hf=None, **ifg):
    return config.updated(
        instrument={
            "spectral": {
                "filter_lf_path": None if lf is None else str(lf),
                "filter_hf_path": None if hf is None else str(hf),
            }
        },
        ifg=ifg,
    )


def test_pchip_curve_stays_in_range_and_is_zero_outside():
    # a steep edge: PCHIP neither overshoots nor rings
    freq = np.array([100.0, 110.0, 111.0, 112.0, 200.0, 201.0, 210.0])
    values = np.array([0.0, 0.0, 0.9, 1.0, 1.0, 0.0, 0.0])
    curve = FilterCurve(freq, values)
    nu = np.linspace(50.0, 260.0, 20001)
    t = curve(nu)
    assert t.min() >= 0.0 and t.max() <= 1.0
    np.testing.assert_array_equal(t[(nu < 100.0) | (nu > 210.0)], 0.0)
    np.testing.assert_allclose(curve(freq), values, atol=1e-15)
    # between two zero points PCHIP is zero: the support starts at the last one
    assert curve.support_ghz() == (110.0, 201.0)
    np.testing.assert_array_equal(curve.breaks_ghz(), freq[1:6])


@pytest.mark.parametrize(
    "freq, values, match",
    [
        ([1.0, 2.0], [0.5], "two columns"),
        ([2.0, 1.0], [0.5, 0.5], "increasing"),
        ([0.0, 1.0], [0.5, 0.5], "increasing"),
        ([1.0, 2.0], [0.5, 1.2], r"\[0, 1\]"),
        ([1.0, 2.0], [0.0, 0.0], "zero everywhere"),
        ([1.0, 2.0], [np.nan, 0.5], "non-finite"),
    ],
)
def test_invalid_curves_are_rejected(freq, values, match):
    with pytest.raises(ValueError, match=match):
        FilterCurve(np.array(freq), np.array(values))


def test_file_is_reread_when_rewritten(tmp_path):
    path = write_curve(tmp_path / "f.txt", [10.0, 20.0, 30.0], [0.0, 1.0, 0.0])
    assert load_filter_curve(path)(np.array([20.0]))[0] == 1.0
    write_curve(path, [10.0, 20.0, 30.0], [0.0, 0.5, 0.0])
    os.utime(path, ns=(1, 1))  # a different modification time, whatever the clock
    assert load_filter_curve(path)(np.array([20.0]))[0] == 0.5


def test_config_paths_validation_and_provenance(config, tmp_path):
    paths = cosine_edge_curves(tmp_path, config)
    values = config.to_dict()
    values["ifg"]["simulate"] = True
    values["instrument"]["spectral"]["filter_hf_path"] = "hf.txt"
    # relative to the directory of the config file
    cfg = config_from_dict(values, source_path=str(tmp_path / "run.toml"))
    assert filter_curve_path(cfg, "hf") == tmp_path / "hf.txt"
    assert filter_curve_path(cfg, "lf") is None
    assert "filter_hf_sha256" in cfg.provenance()
    hf = detector_units(cfg.instrument.spectral)[1]
    transmission = du_transmission(cfg, hf)
    assert transmission.curve is not None and not transmission.is_top_hat
    # missing file, file outside the band, spectral domain
    values["instrument"]["spectral"]["filter_hf_path"] = "missing.txt"
    with pytest.raises(ValueError, match="no file"):
        config_from_dict(values, source_path=str(tmp_path / "run.toml"))
    values["instrument"]["spectral"]["filter_hf_path"] = str(paths["lf"])  # 15–215 GHz
    values["instrument"]["spectral"]["filter_lf_path"] = str(
        write_curve(tmp_path / "far.txt", [2500.0, 2600.0], [1.0, 1.0])
    )
    with pytest.raises(ValueError, match="does not transmit in the LF band"):
        config_from_dict(values)
    values["instrument"]["spectral"]["filter_lf_path"] = str(paths["lf"])
    values["instrument"]["spectral"]["filter_hf_path"] = str(paths["hf"])
    values["ifg"]["simulate"] = False
    with pytest.warns(UserWarning, match="filter curves act only in the IFG domain"):
        config_from_dict(values)


def test_tabulated_cosine_edges_reproduce_the_band_model(config, tmp_path):
    """Filter files sampling the 30 GHz cosine edges every 0.1 GHz give the
    quadrature weights, fit bases and photon NEP of band_edge_width_ghz = 30."""
    paths = cosine_edge_curves(tmp_path, config)
    ifg = {
        "simulate": True,
        "sky_variation": False,
        "generation_freq_step_ghz": 15.0,
        "generation_freq_max_ghz": 3825.0,
    }
    banded = with_filters(config, **ifg).updated(
        instrument={"spectral": {"band_edge_width_ghz": 30.0}}
    )
    filtered = with_filters(config, paths["lf"], paths["hf"], **ifg)
    model_band, model_filter = SignalModel(banded, None), SignalModel(filtered, None)
    freq_ghz = model_band.freq_ghz
    solvers_band = ifg_solvers(banded, freq_ghz, model_band.dus)
    solvers_filter = ifg_solvers(filtered, freq_ghz, model_filter.dus)

    def dust(nu):
        return (nu / 545.0) ** 1.53 / (np.expm1(0.048 * nu / 19.6) + 1e-30)

    for du in model_band.dus:
        integrals = []
        for model in (model_band, model_filter):
            weights = model.generation_weights[du.name]
            nodes = model.sky_freq_ghz[weights.band]
            integrals.append(
                (weights.unmodulated @ dust(nodes), weights.modulated @ dust(nodes))
            )
        (u_band, m_band), (u_filter, m_filter) = integrals
        assert u_filter == pytest.approx(u_band, rel=1e-6)
        np.testing.assert_allclose(m_filter, m_band, rtol=0, atol=1e-6 * u_band)
        np.testing.assert_allclose(
            solvers_band[du.name], solvers_filter[du.name], rtol=0, atol=1e-12
        )
        assert photon_nep_w_sqrt_hz(filtered, du) == pytest.approx(
            photon_nep_w_sqrt_hz(banded, du), rel=1e-3
        )


def test_filter_replaces_the_band_in_the_simulated_spectra(config, tmp_path):
    """A filter that halves the HF transmission halves the recovered HF bins."""
    hf = detector_units(config.instrument.spectral)[1]
    lo, hi = hf.support_ghz(30.0)
    nu = np.arange(lo - 1.0, hi + 1.05, 0.1)
    half = write_curve(tmp_path / "half.txt", nu, 0.5 * hf.transmission(nu, 30.0))
    full = write_curve(tmp_path / "full.txt", nu, hf.transmission(nu, 30.0))
    ifg = {
        "simulate": True,
        "sky_variation": False,
        "generation_freq_step_ghz": 15.0,
        "generation_freq_max_ghz": 3825.0,
    }
    models = [
        SignalModel(with_filters(config, hf=p, **ifg), None) for p in (full, half)
    ]
    weights = [m.generation_weights[hf.name] for m in models]
    np.testing.assert_allclose(
        weights[1].modulated,
        0.5 * weights[0].modulated,
        rtol=0,
        atol=1e-11,  # 12-digit file
    )
