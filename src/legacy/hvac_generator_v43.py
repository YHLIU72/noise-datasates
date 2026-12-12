"""Frequency-domain microphone-chain model for the automotive HVAC v4.3 data.

The model starts from v4.2 clean source components and its shared room background.
It applies typical B&K 4190 free-field/random-incidence responses, 4190+2669
equivalent self-noise, an ideal 24-bit ADC floor and a Welch-like spectral kernel.
It does not synthesize a waveform and does not create measured or calibrated data.

Examples (PowerShell):
  python hvac_generator_v43.py <v4.2-folder> <preview-folder> --preview
  python hvac_generator_v43.py <v4.2-folder> <full-folder> --full --with-preview
"""
from __future__ import annotations

import argparse
import csv
from dataclasses import asdict
import hashlib
import json
import math
import os
from pathlib import Path
import sys
import tempfile

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.ndimage import convolve1d
from scipy.optimize import brentq


HERE = Path(__file__).resolve().parent
FALLBACK_MODEL_DIR = Path(r"C:\Users\26586\Documents\ChatGPT\噪声数据生成方案\noise-datasates")
for _candidate in (HERE, FALLBACK_MODEL_DIR):
    if (_candidate / "hvac_generator_v4.py").is_file() and str(_candidate) not in sys.path:
        sys.path.insert(0, str(_candidate))
import hvac_generator_v4 as v41  # noqa: E402
import hvac_generator_v42 as v42  # noqa: E402


VERSION = "4.3"
SEED_DEFAULT = 20261207
SEED_OBSERVATION_STREAM = 530
SENSITIVITY_V_PER_PA = 0.050 * 10.0 ** (-0.2 / 20.0)
ADC_SAMPLE_RATE_HZ = 48000.0
ADC_PEAK_RANGE_V = 5.0
ADC_BITS = 24
RECORD_DURATION_S = 3.0
WELCH_SEGMENT_SAMPLES = 12000
WELCH_OVERLAP = 0.5
WELCH_EFFECTIVE_AVERAGES = 22.0
WELCH_POWER_KERNEL = np.array([1.0 / 6.0, 2.0 / 3.0, 1.0 / 6.0])
GAMMA_CORRELATION_KERNEL = np.array([0.25, 0.50, 0.25])
PREF2 = (20e-6) ** 2
PREF = 20e-6

# Typical-response chart readings, relative to the 250 Hz reference. These are
# approximate digitizations of handbook figures 4.7 and 4.10, not serial-specific
# calibration files. The 0 degree curve is for the protected microphone grid.
RESPONSE_HZ = np.array([
    20, 31.5, 63, 100, 200, 250, 500, 800, 1000, 1600, 2000, 2500,
    3150, 4000, 5000, 6300, 8000, 10000, 12500, 16000, 20000,
], dtype=float)
FREE_FIELD_DB = np.array([
    0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.02,
    0.04, 0.07, 0.10, 0.13, 0.16, 0.20, 0.23, 0.27, 0.40, 0.75, 0.85,
], dtype=float)
RANDOM_INCIDENCE_DB = np.array([
    0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00,
    -0.05, -0.15, -0.45, -0.90, -1.40, -2.00, -2.70, -3.50, -4.25,
    -5.00, -5.50,
], dtype=float)
LOW_FREQUENCY_CUTOFF_HZ = 1.5
REFERENCE_SPL_DB_LIN = 17.0
REFERENCE_SPL_DBA = 15.0

# Approximate readings of the 4190 + 2669 one-third-octave self-noise curve
# (handbook Fig. 4.16), dB SPL per band. A two-point tilt/scale below enforces
# the handbook Table 4.4 20 Hz-20 kHz Lin/A integrated reference levels.
NOISE_BAND_HZ = 1000.0 * 10.0 ** (np.arange(-17, 14, dtype=float) / 10.0)
NOISE_CHART_DB = np.array([
    6.0, 4.5, 3.2, 1.5, 0.0, -1.2, -2.0, -2.5, -2.8, -3.0, -3.2,
    -3.2, -3.0, -2.5, -1.5, -0.5, 0.5, 1.3, 2.2, 3.1, 3.8, 4.5,
    5.0, 5.4, 5.7, 5.8, 5.8, 5.5, 4.9, 3.8, 2.5,
], dtype=float)


def _db(power: np.ndarray | float) -> np.ndarray:
    x = np.asarray(power, dtype=float)
    out = np.full(x.shape, -np.inf, dtype=float)
    positive = x > 0
    out[positive] = 10.0 * np.log10(x[positive] / PREF2)
    return out


def _interp_log_frequency(freq_hz: np.ndarray, anchors_hz: np.ndarray,
                          values: np.ndarray) -> np.ndarray:
    return np.interp(np.log10(freq_hz), np.log10(anchors_hz), values,
                     left=values[0], right=values[-1])


def _response_curves(freq_hz: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    ff = _interp_log_frequency(freq_hz, RESPONSE_HZ, FREE_FIELD_DB)
    random = _interp_log_frequency(freq_hz, RESPONSE_HZ, RANDOM_INCIDENCE_DB)
    # First-order acoustic/electrical low-frequency roll-off. Normalize both
    # curves to the 250 Hz sensitivity reference used for the typical plots.
    fc = LOW_FREQUENCY_CUTOFF_HZ
    lf_db = 20.0 * np.log10(freq_hz / np.sqrt(freq_hz**2 + fc**2))
    lf_at_ref = 20.0 * np.log10(250.0 / math.sqrt(250.0**2 + fc**2))
    ff = ff + lf_db - lf_at_ref
    ff -= float(_interp_log_frequency(np.array([250.0]), RESPONSE_HZ, FREE_FIELD_DB)[0])
    random -= float(_interp_log_frequency(np.array([250.0]), RESPONSE_HZ,
                                           RANDOM_INCIDENCE_DB)[0])
    return ff, random


def _one_third_octave_edges() -> np.ndarray:
    edge_ratio = 10.0 ** (1.0 / 20.0)
    return np.r_[NOISE_BAND_HZ[0] / edge_ratio,
                 NOISE_BAND_HZ * edge_ratio]


def _calibrated_self_noise() -> tuple[np.ndarray, np.ndarray, dict]:
    """Return the 20 Hz-20 kHz reference grid and calibrated Pa^2/Hz density."""
    freq = np.arange(20.0, 20000.1, 4.0)
    width = np.full(freq.size, 4.0)
    width[[0, -1]] = 2.0
    edges = _one_third_octave_edges()
    band_width = np.diff(edges)
    band_power = PREF2 * 10.0 ** (NOISE_CHART_DB / 10.0)
    density_by_band = band_power / band_width
    band_index = np.searchsorted(edges, freq, side="right") - 1
    band_index = np.clip(band_index, 0, len(NOISE_BAND_HZ) - 1)
    raw_density = density_by_band[band_index]
    a_power = v41.a_gain(freq)
    target_ratio = 10.0 ** ((REFERENCE_SPL_DBA - REFERENCE_SPL_DB_LIN) / 10.0)

    def ratio_at_tilt(db_per_decade: float) -> float:
        tilted = raw_density * 10.0 ** (db_per_decade * np.log10(freq / 1000.0) / 10.0)
        return float(np.sum(tilted * width * a_power) / np.sum(tilted * width))

    trial_tilts = np.linspace(-40.0, 40.0, 321)
    trial_errors = np.array([ratio_at_tilt(value) - target_ratio for value in trial_tilts])
    brackets = [(trial_tilts[i], trial_tilts[i + 1])
                for i in range(len(trial_tilts) - 1)
                if trial_errors[i] == 0 or trial_errors[i] * trial_errors[i + 1] < 0]
    if not brackets:
        raise ArithmeticError("cannot match the manufacturer Lin/A self-noise references")
    lo, hi = min(brackets, key=lambda pair: abs((pair[0] + pair[1]) / 2.0))
    tilt = brentq(lambda value: ratio_at_tilt(value) - target_ratio, lo, hi)
    tilted = raw_density * 10.0 ** (tilt * np.log10(freq / 1000.0) / 10.0)
    target_z_power = PREF2 * 10.0 ** (REFERENCE_SPL_DB_LIN / 10.0)
    scale = target_z_power / float(np.sum(tilted * width))
    density = tilted * scale
    z_db = float(_db(np.sum(density * width)))
    a_db = float(_db(np.sum(density * width * a_power)))
    details = {
        "chart_reading_status": "approximate visual digitization of handbook Figure 4.16",
        "reference_integral_range_Hz": [20, 20000],
        "reference_Lin_dB_SPL": REFERENCE_SPL_DB_LIN,
        "reference_A_dB_SPL": REFERENCE_SPL_DBA,
        "achieved_Lin_dB_SPL": z_db,
        "achieved_A_dB_SPL": a_db,
        "chart_shape_power_tilt_dB_per_decade": float(tilt),
        "chart_shape_global_power_scale": float(scale),
        "frequency_cell_width_Hz": "4 Hz interior; 2 Hz at 20 Hz and 20 kHz boundaries",
        "band_levels_dB_SPL": NOISE_CHART_DB.tolist(),
        "band_centers_Hz": NOISE_BAND_HZ.tolist(),
    }
    if abs(z_db - REFERENCE_SPL_DB_LIN) > 1.0 or abs(a_db - REFERENCE_SPL_DBA) > 1.0:
        raise ArithmeticError("self-noise integral differs from Table 4.4 by more than 1 dB")
    return freq, density, details


def _write_curve_tables(folder: Path, nb_hz: np.ndarray,
                        ff_db: np.ndarray, random_db: np.ndarray,
                        noise_freq: np.ndarray, noise_density: np.ndarray,
                        noise_meta: dict) -> None:
    with (folder / "instrument_curves_4190.csv").open("w", encoding="utf-8-sig", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["frequency_Hz", "free_field_0deg_typical_dB", "random_incidence_typical_dB"])
        writer.writerows(zip(nb_hz, ff_db, random_db))
    with (folder / "self_noise_4190_2669.csv").open("w", encoding="utf-8-sig", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["frequency_Hz", "equivalent_input_noise_density_Pa2_per_Hz",
                         "equivalent_input_noise_power_Pa2_per_cell", "level_dB_SPL_per_cell"])
        width = np.full(noise_freq.size, 4.0)
        width[[0, -1]] = 2.0
        for f, density, bw in zip(noise_freq, noise_density, width):
            writer.writerow([float(f), float(density), float(density * bw),
                             float(_db(density * bw))])
    with (folder / "self_noise_chart_approximation.csv").open("w", encoding="utf-8-sig", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["one_third_octave_center_Hz", "chart_reading_dB_SPL_per_band"])
        writer.writerows(zip(NOISE_BAND_HZ, NOISE_CHART_DB))


def _kernel(values: np.ndarray, edge_mode: str) -> np.ndarray:
    return convolve1d(values, WELCH_POWER_KERNEL, axis=-1, mode=edge_mode)


def _random_gain(n: int, seed_parts: list[int]) -> np.ndarray:
    rng = np.random.default_rng(np.random.SeedSequence(seed_parts))
    raw = rng.gamma(WELCH_EFFECTIVE_AVERAGES,
                    1.0 / WELCH_EFFECTIVE_AVERAGES, size=n)
    gain = convolve1d(raw, GAMMA_CORRELATION_KERNEL, mode="nearest")
    gain /= gain.mean()
    return gain


def _adc_quantization_power_v2(freq_hz: np.ndarray, cell_width_hz: np.ndarray) -> np.ndarray:
    full_scale_pp = 2.0 * ADC_PEAK_RANGE_V
    lsb = full_scale_pp / (2**ADC_BITS)
    quantization_variance = lsb**2 / 12.0
    one_sided_psd_v2_hz = quantization_variance / (ADC_SAMPLE_RATE_HZ / 2.0)
    return np.full(freq_hz.shape, one_sided_psd_v2_hz) * cell_width_hz


def _cell_widths(freq_hz: np.ndarray, df: float = 4.0) -> np.ndarray:
    widths = np.full(len(freq_hz), float(df))
    widths[[0, -1]] = df / 2.0
    return widths


def _measure_record(components_p2: np.ndarray, background_p2: np.ndarray,
                    freq_hz: np.ndarray, self_noise_density: np.ndarray,
                    ff_db: np.ndarray, random_db: np.ndarray, seed_parts: list[int],
                    include_device: bool = True, include_background: bool = True,
                    include_mic_noise: bool = True, include_adc: bool = True,
                    apply_spectral_scatter: bool = True) -> dict:
    """Apply the signal chain and return voltage, equivalent pressure and source terms."""
    widths = _cell_widths(freq_hz)
    sensitivity2 = SENSITIVITY_V_PER_PA**2
    ff_power = 10.0 ** (ff_db / 10.0)
    random_power = 10.0 ** (random_db / 10.0)

    source_v2 = np.zeros_like(components_p2, dtype=float)
    if include_device:
        source_v2 = components_p2 * ff_power[None, :] * sensitivity2
    # Component 2 (blade orders), 4 (mechanical), 5 (electromagnetic) and 6
    # (rotational) remain order-associated. Other device terms are broadband.
    tonal_indices = (2, 4, 5, 6)
    diffuse_indices = (0, 1, 3, 7)
    processed_device = np.zeros_like(source_v2)
    processed_device[list(diffuse_indices)] = _kernel(source_v2[list(diffuse_indices)], "nearest")
    processed_device[list(tonal_indices)] = _kernel(source_v2[list(tonal_indices)], "constant")

    bg_v2 = (background_p2 * random_power * sensitivity2
             if include_background else np.zeros_like(background_p2, dtype=float))
    bg_v2 = _kernel(bg_v2, "nearest")
    mic_noise_v2 = (self_noise_density * widths * sensitivity2
                    if include_mic_noise else np.zeros_like(background_p2, dtype=float))
    mic_noise_v2 = _kernel(mic_noise_v2, "nearest")
    adc_v2 = (_adc_quantization_power_v2(freq_hz, widths)
              if include_adc else np.zeros_like(background_p2, dtype=float))
    adc_v2 = _kernel(adc_v2, "nearest")

    diffuse_sum = processed_device[list(diffuse_indices)].sum(axis=0) + bg_v2 + mic_noise_v2 + adc_v2
    gain = (_random_gain(len(freq_hz), seed_parts) if apply_spectral_scatter
            else np.ones(len(freq_hz)))
    processed_device[list(diffuse_indices)] *= gain[None, :]
    bg_v2 *= gain
    mic_noise_v2 *= gain
    adc_v2 *= gain

    device_v2 = processed_device.sum(axis=0)
    total_v2 = device_v2 + bg_v2 + mic_noise_v2 + adc_v2
    output_equivalent_p2 = total_v2 / sensitivity2
    report_total_p2 = total_v2 / (sensitivity2 * ff_power)
    device_report = processed_device / (sensitivity2 * ff_power[None, :])
    background_report = bg_v2 / (sensitivity2 * ff_power)
    mic_noise_report = mic_noise_v2 / (sensitivity2 * ff_power)
    adc_report = adc_v2 / (sensitivity2 * ff_power)
    if not np.allclose(report_total_p2,
                       device_report.sum(axis=0) + background_report + mic_noise_report + adc_report,
                       rtol=2e-12, atol=1e-24):
        raise ArithmeticError("reported source contributions do not close to the total spectrum")
    return {
        "mic_voltage_v2_nb": total_v2,
        "mic_equiv_p2_nb": output_equivalent_p2,
        "report_p2_nb": report_total_p2,
        "device_component_report_p2_nb": device_report,
        "device_report_p2_nb": device_report.sum(axis=0),
        "background_report_p2_nb": background_report,
        "mic_noise_report_p2_nb": mic_noise_report,
        "adc_report_p2_nb": adc_report,
        "instrument_report_p2_nb": mic_noise_report + adc_report,
        "spectral_gain": gain,
        "diffuse_pre_gain_v2": diffuse_sum,
    }


def _project(grid: v41.Grid, p2: np.ndarray) -> dict:
    return v42._project(grid, np.asarray(p2, dtype=float))


def _row_arrays(result: dict, grid: v41.Grid) -> dict:
    report = _project(grid, result["report_p2_nb"])
    device = _project(grid, result["device_report_p2_nb"])
    instrument = _project(grid, result["instrument_report_p2_nb"])
    # Windowed octave bands are the reportable bands within 20 Hz-10 kHz.
    device_bands = device["bands_window_Z"]
    instrument_bands = instrument["bands_window_Z"]
    delta = np.full(device_bands.shape, -np.inf)
    valid = (device_bands > 0) & (instrument_bands > 0)
    delta[valid] = 10.0 * np.log10(device_bands[valid] / instrument_bands[valid])
    closure_z = abs(float(report["nb_Z"].sum()) - float(report["total_Z"])) / max(float(report["total_Z"]), 1e-300)
    closure_a = abs(float(report["nb_A"].sum()) - float(report["total_A"])) / max(float(report["total_A"]), 1e-300)
    octave_z = float(report["bands_window_Z"].sum() + report["below25_Z"])
    octave_a = float(report["bands_window_A"].sum() + report["below25_A"])
    closure_oct_z = abs(octave_z - float(report["total_Z"])) / max(float(report["total_Z"]), 1e-300)
    closure_oct_a = abs(octave_a - float(report["total_A"])) / max(float(report["total_A"]), 1e-300)
    closure = max(closure_z, closure_a, closure_oct_z, closure_oct_a)
    if closure > 1e-10:
        raise ArithmeticError(f"narrowband/overall or octave/overall closure failed: {closure}")
    return {
        "mic_voltage_v2_nb": result["mic_voltage_v2_nb"].astype("f4"),
        "mic_equiv_p2_nb": result["mic_equiv_p2_nb"].astype("f4"),
        "report_p2_nb": result["report_p2_nb"].astype("f4"),
        "device_component_report_p2_nb": result["device_component_report_p2_nb"].astype("f4"),
        "device_report_p2_nb": result["device_report_p2_nb"].astype("f4"),
        "background_report_p2_nb": result["background_report_p2_nb"].astype("f4"),
        "mic_noise_report_p2_nb": result["mic_noise_report_p2_nb"].astype("f4"),
        "adc_report_p2_nb": result["adc_report_p2_nb"].astype("f4"),
        "instrument_report_p2_nb": result["instrument_report_p2_nb"].astype("f4"),
        "spec_nb_Z_db": _db(report["nb_Z"]).astype("f4"),
        "spec_nb_A_db": _db(report["nb_A"]).astype("f4"),
        "spec_oct_window_Z_db": _db(report["bands_window_Z"]).astype("f4"),
        "spec_oct_window_A_db": _db(report["bands_window_A"]).astype("f4"),
        "spec_oct_full_Z_db": _db(report["bands_full_Z"]).astype("f4"),
        "spec_oct_full_A_db": _db(report["bands_full_A"]).astype("f4"),
        "device_oct_window_Z_db": _db(device_bands).astype("f4"),
        "instrument_oct_window_Z_db": _db(instrument_bands).astype("f4"),
        "device_to_instrument_delta_oct_Z_db": delta.astype("f4"),
        "oaspl_20_10000_db_ZA": np.array([_db(report["total_Z"]), _db(report["total_A"])], dtype="f4"),
        "level_closure_relative_ZA_and_octave": np.array(
            [closure_z, closure_a, closure_oct_z, closure_oct_a], dtype="f8"),
    }


def _load_source_metadata(source: Path) -> tuple[dict, np.ndarray, np.ndarray]:
    manifest = json.loads((source / "manifest.json").read_text(encoding="utf-8"))
    if manifest.get("version") != "4.2" or manifest.get("data_kind") != "frequency_domain_synthetic":
        raise ValueError("Input must be a v4.2 frequency-domain synthetic database")
    with np.load(source / "axes.npz", allow_pickle=False) as axes:
        freq = axes["nb_Hz"].astype(float)
    with np.load(source / "background.npz", allow_pickle=False) as data:
        background = data["background_p2_nb"].astype(float)
    if freq.shape != (2496,) or not np.array_equal(freq, np.arange(20, 10001, 4)):
        raise ValueError("Input frequency axis is not the required 2,496-point 4 Hz grid")
    if background.shape != freq.shape or np.any(background < 0):
        raise ValueError("Shared v4.2 background spectrum has invalid shape or values")
    return manifest, freq, background


def _instrument_metadata(noise_meta: dict, code_path: Path) -> dict:
    return {
        "microphone": "Brüel & Kjær Type 4190, typical response",
        "preamplifier": "Brüel & Kjær Type 2669, typical loaded attenuation -0.2 dB",
        "effective_sensitivity_V_per_Pa": SENSITIVITY_V_PER_PA,
        "nominal_microphone_sensitivity_mV_per_Pa": 50.0,
        "loaded_sensitivity_attenuation_dB": -0.2,
        "measurement_point_m": [1.0, 0.0, 0.0],
        "microphone_orientation": "0 degree free-field response facing the HVAC assembly",
        "device_response": "typical 0 degree free-field curve, approximate chart digitization",
        "background_response": "typical random-incidence curve, approximate chart digitization",
        "free_field_low_frequency_cutoff_Hz": LOW_FREQUENCY_CUTOFF_HZ,
        "self_noise": noise_meta,
        "adc": {
            "sample_rate_Hz": ADC_SAMPLE_RATE_HZ,
            "input_peak_range_V": [-ADC_PEAK_RANGE_V, ADC_PEAK_RANGE_V],
            "resolution_bits": ADC_BITS,
            "model": "ideal uniform quantizer; no analog noise, distortion, clipping or dither",
            "quantization_noise_variance_V2": ((2 * ADC_PEAK_RANGE_V / 2**ADC_BITS) ** 2) / 12.0,
        },
        "welch_approximation": {
            "record_duration_s": RECORD_DURATION_S,
            "segment_samples": WELCH_SEGMENT_SAMPLES,
            "segment_duration_s": WELCH_SEGMENT_SAMPLES / ADC_SAMPLE_RATE_HZ,
            "overlap_fraction": WELCH_OVERLAP,
            "frequency_resolution_Hz": ADC_SAMPLE_RATE_HZ / WELCH_SEGMENT_SAMPLES,
            "effective_averages": WELCH_EFFECTIVE_AVERAGES,
            "power_spreading_kernel": WELCH_POWER_KERNEL.tolist(),
            "broadband_gain_correlation_kernel": GAMMA_CORRELATION_KERNEL.tolist(),
            "limitation": "frequency-domain approximation; no time waveform, leakage phase or clipping model",
        },
        "references": {
            "4190_product": "https://www.hbkworld.com/en/products/transducers/acoustic/microphone-cartridges/free-field/4190",
            "4190_handbook_chapter_4": "https://www.bksv.com/media/doc/be1373.pdf",
            "2669_product_data": "https://www.bksv.com/media/doc/bp1422.pdf",
            "automotive_HVAC_measurement_paper": "https://www.fan2025.org/archives/fan2015/papers/fp-pdf-92-MINARD.pdf",
            "welch_method": "https://docs.scipy.org/doc/scipy/reference/generated/scipy.signal.welch.html",
        },
        "code_sha256": hashlib.sha256(code_path.read_bytes()).hexdigest(),
    }


def _write_manifest(folder: Path, source_manifest: dict, freq: np.ndarray,
                    noise_meta: dict, seed: int, full: bool, code_path: Path,
                    models: list | None = None, diagnostics: dict | None = None) -> dict:
    instrument = _instrument_metadata(noise_meta, code_path)
    result = {
        "version": VERSION,
        "provenance": "frequency_domain_synthetic_microphone_chain_from_v4.2",
        "data_kind": "frequency_domain_synthetic_microphone_chain",
        "experimental_data": False,
        "measurement_data": False,
        "calibration_status": "typical manufacturer specifications and chart readings; not calibrated to a serial-numbered microphone, ADC, test room or target HVAC assembly",
        "output_scope": "simulated rear 1 m measurement point; not a real microphone recording",
        "source_database_version": source_manifest["version"],
        "source_database_provenance": source_manifest.get("provenance"),
        "seed": int(seed),
        "random_seed_streams": {"record_observation": SEED_OBSERVATION_STREAM},
        "grid": {"df_Hz": 4, "points": int(freq.size), "range_Hz": [20, 10000],
                 "frequency_cell_widths_Hz": "4 Hz interior; 2 Hz at 20 Hz and 10 kHz integration boundaries",
                 "spectrum_units": {"mic_voltage_v2_nb": "V^2 per frequency cell",
                                    "mic_equiv_p2_nb": "Pa^2 per frequency cell before free-field correction",
                                    "report_p2_nb": "Pa^2 per frequency cell after free-field correction"},
                 "level_reference_Pa": 20e-6},
        "instrument_chain": instrument,
        "source_components": source_manifest["source_components"],
        "mode_names": source_manifest["mode_names"],
        "operating_fields": source_manifest["operating_fields"],
        "geometry_fields": source_manifest["geometry_fields"],
        "models": models if models is not None else [],
        "summary": {"requested": source_manifest["summary"]["accepted"] if full else None,
                    "accepted": source_manifest["summary"]["accepted"] if full else 0,
                    "units": len(source_manifest["models"]) if full else 0,
                    "conditions_per_unit": 84 if full else 0},
    }
    if diagnostics is not None:
        result["diagnostics"] = diagnostics
    (folder / "manifest.json").write_text(json.dumps(result, indent=2, allow_nan=False), encoding="utf-8")
    return result


def _read_record(source: Path, uid: int, key: tuple[int, ...]) -> tuple[dict, np.ndarray, np.ndarray, dict]:
    with np.load(source / f"unit_{uid:03d}.npz", allow_pickle=False) as unit:
        keys = unit["sample_keys"]
        hits = np.flatnonzero(np.all(keys == np.asarray(key, dtype=keys.dtype), axis=1))
        if len(hits) != 1:
            raise KeyError(f"Could not identify unique v4.2 record key {key}")
        row = int(hits[0])
        components = unit["component_p2_nb"][row].astype(float)
        operating = unit["operating"][row].astype(float)
        source_observed = unit["observed_p2_nb"][row].astype(float)
        source_a_db = unit["spec_nb_dba"][row].astype(float)
        return ({"sample_key": key, "operating": operating, "source_a_db": source_a_db},
                components, source_observed, {"source_a_db": source_a_db})


def _save_preview_plots(source: Path, destination: Path, source_manifest: dict,
                        freq: np.ndarray, background: np.ndarray,
                        noise_density_full: np.ndarray, seed: int) -> dict:
    grid = v41.Grid(4)
    ff_db, random_db = _response_curves(freq)
    noise_density = noise_density_full[:len(freq)]
    cases = [
        ((0, 0, 0, 1), "face_1000"),
        ((0, 0, 3, 1), "face_2600"),
        ((0, 0, 6, 1), "face_4200"),
        ((0, 3, 3, 1), "defrost_2600"),
    ]
    figures = destination / "figures"
    figures.mkdir(parents=True, exist_ok=True)
    preview_meta = []
    for key, label in cases:
        uid, mode, speed_idx, pressure_idx = key
        record_meta, components, source_observed, source_fields = _read_record(source, uid, key)
        rep_count = 3 if label == "face_2600" else 1
        records = []
        for replicate in range(1, rep_count + 1):
            result = _measure_record(
                components, background, freq, noise_density, ff_db, random_db,
                [seed, SEED_OBSERVATION_STREAM, uid, mode, speed_idx, pressure_idx, replicate],
            )
            records.append((result, _row_arrays(result, grid)))
        best, best_row = records[0]
        fig, (ax, low) = plt.subplots(2, 1, figsize=(11.2, 8.2), constrained_layout=True,
                                     gridspec_kw={"height_ratios": [1.2, 1.0]})
        ax.plot(freq, source_fields["source_a_db"], color="#555555", lw=0.95,
                label="v4.2 observed A-weighted")
        ax.plot(freq, best_row["spec_nb_A_db"], color="#0072B2", lw=0.95,
                label="v4.3 simulated acquisition, corrected A-weighted")
        ax.set_xscale("log")
        ax.set_xlim(20, 10000)
        octave_ticks = np.array([31.5, 63, 125, 250, 500, 1000, 2000, 4000, 8000])
        ax.set_xticks(octave_ticks)
        ax.set_xticklabels([str(x) if x < 1000 else f"{int(x/1000)}k" for x in octave_ticks])
        ax.set_ylabel("dB(A) re 20 µPa per frequency cell")
        ax.set_title("A-weighted spectrum, 4 Hz frequency spacing")
        ax.grid(True, which="both", alpha=0.23)
        ax.legend(fontsize=8)

        low_mask = (freq >= 20) & (freq <= 250)
        device_db = _db(best["device_report_p2_nb"])
        background_db = _db(best["background_report_p2_nb"])
        micnoise_db = _db(best["mic_noise_report_p2_nb"])
        adc_db = _db(best["adc_report_p2_nb"])
        low.plot(freq[low_mask], device_db[low_mask], color="#0072B2", lw=0.9,
                 label="HVAC assembly")
        low.plot(freq[low_mask], background_db[low_mask], color="#D55E00", lw=0.9,
                 label="room background")
        low.plot(freq[low_mask], micnoise_db[low_mask], color="#009E73", lw=0.9,
                 label="4190 + 2669 self-noise")
        low.plot(freq[low_mask], adc_db[low_mask], color="#CC79A7", lw=0.8, ls=":",
                 label="24-bit ADC floor")
        colors = ["#332288", "#AA4499", "#44AA99"]
        for index, (result, row) in enumerate(records):
            low.plot(freq[low_mask], row["spec_nb_Z_db"][low_mask], color=colors[index],
                     lw=0.95, ls="--" if rep_count > 1 else "-",
                     label=f"independent observation {index + 1}" if rep_count > 1 else "v4.3 total Z-weighted")
        low.set_xlim(20, 250)
        low.set_xlabel("Frequency (Hz), 4 Hz spacing")
        low.set_ylabel("dB re 20 µPa per frequency cell (Z-weighted)")
        low.set_title("20–250 Hz detail: source contributions and observation variation")
        low.grid(True, alpha=0.25)
        low.legend(fontsize=7.4, ncol=2)
        op = record_meta["operating"]
        fig.suptitle(f"v4.3 microphone-chain preview | unit 000 | {label} | rpm={op[0]:.1f} | Q={op[2]:.5f} m³/s")
        fig.savefig(figures / f"v43_{label}.png", dpi=180)
        plt.close(fig)
        preview_meta.append({
            "sample_key": list(key), "condition": label,
            "rpm": float(op[0]), "Pin_Pa_gauge": float(op[1]), "Q_m3s": float(op[2]),
            "v42_source_kind": "observed_p2_nb with v4.2 background and record scatter",
            "v43_replicates": rep_count,
            "v43_total_level_dB_ZA": best_row["oaspl_20_10000_db_ZA"].astype(float).tolist(),
            "figure": f"figures/v43_{label}.png",
        })
    (destination / "preview_cases.json").write_text(json.dumps(preview_meta, indent=2), encoding="utf-8")
    return {"preview_cases": preview_meta, "figure_count": len(cases)}


def _run_diagnostics(source: Path, freq: np.ndarray, background: np.ndarray,
                     noise_freq: np.ndarray, noise_density_full: np.ndarray,
                     noise_meta: dict, seed: int) -> dict:
    if freq.size != 2496 or not np.array_equal(np.diff(freq), np.full(freq.size - 1, 4.0)):
        raise ArithmeticError("4 Hz grid diagnostic failed")
    # Hann-like power kernel: an interior 1 kHz tone must conserve its energy.
    tone = np.zeros(freq.size)
    tone_index = int(np.flatnonzero(freq == 1000)[0])
    tone[tone_index] = 1.0
    spread_tone = _kernel(tone, "constant")
    tone_relative_error = abs(float(spread_tone.sum()) - 1.0)
    if tone_relative_error > 1e-14 or int(np.argmax(spread_tone)) != tone_index:
        raise ArithmeticError("1 kHz window-spreading kernel failed energy check")

    ff_db, random_db = _response_curves(freq)
    metadata, components, _, _ = _read_record(source, 0, (0, 0, 0, 1))
    noise_nb = noise_density_full[:len(freq)]
    seed_parts = [seed, SEED_OBSERVATION_STREAM, 0, 0, 0, 1, 1]
    none = _measure_record(components, background, freq, noise_nb, ff_db, random_db,
                           seed_parts, False, False, False, False)
    isolated = {}
    for name, flags in {
        "device_only": (True, False, False, False),
        "background_only": (False, True, False, False),
        "microphone_self_noise_only": (False, False, True, False),
        "adc_only": (False, False, False, True),
    }.items():
        row = _measure_record(components, background, freq, noise_nb, ff_db, random_db,
                              seed_parts, *flags)
        isolated[name] = float(np.sum(row["report_p2_nb"]))
        if not np.isfinite(isolated[name]) or isolated[name] <= 0:
            raise ArithmeticError(f"isolated {name} chain produced no energy")
    if float(np.sum(none["report_p2_nb"])) != 0:
        raise ArithmeticError("turning off all input terms did not yield a zero spectrum")

    # The source BPF peak should follow blade count times actual shaft rate.
    keys, operating, source_parts = [], [], []
    with np.load(source / "unit_000.npz", allow_pickle=False) as part:
        keys = part["sample_keys"]
        operating = part["operating"]
        source_parts = part["component_p2_nb"]
    blade_count = float(source_manifest_geometry(source, 0)[2])
    bpf_checks = []
    for speed_idx in range(7):
        hit = np.flatnonzero((keys[:, 1] == 0) & (keys[:, 2] == speed_idx) & (keys[:, 3] == 1))
        if len(hit) != 1:
            raise ArithmeticError("could not locate all seven BPF diagnostic operating points")
        idx = int(hit[0])
        expected = blade_count * float(operating[idx, 0]) / 60.0
        select = (freq >= 0.8 * expected) & (freq <= 1.2 * expected)
        local = freq[select][int(np.argmax(source_parts[idx, 2, select]))]
        error = abs(float(local) - expected)
        bpf_checks.append({"rpm": float(operating[idx, 0]), "expected_BPF_Hz": expected,
                           "source_peak_Hz": float(local), "absolute_error_Hz": error})
        if error > max(12.0, 0.03 * expected):
            raise ArithmeticError(f"blade-pass peak does not track rpm: {bpf_checks[-1]}")

    return {
        "grid_points": int(freq.size), "frequency_spacing_Hz": 4,
        "tone_1kHz_kernel_relative_energy_error": tone_relative_error,
        "isolated_input_integrated_report_pressure_squared_Pa2": isolated,
        "BPF_tracking_unit000_face_mid_pressure": bpf_checks,
        "self_noise_reference_integrals": {
            "Lin_dB_SPL": noise_meta["achieved_Lin_dB_SPL"],
            "A_dB_SPL": noise_meta["achieved_A_dB_SPL"],
            "maximum_error_from_reference_dB": max(
                abs(noise_meta["achieved_Lin_dB_SPL"] - REFERENCE_SPL_DB_LIN),
                abs(noise_meta["achieved_A_dB_SPL"] - REFERENCE_SPL_DBA)),
        },
        "data_checks": "full run additionally checks every sample key and level closure",
    }


def source_manifest_geometry(source: Path, uid: int) -> list[float]:
    manifest = json.loads((source / "manifest.json").read_text(encoding="utf-8"))
    return manifest["models"][uid]["geometry"]


def run(source: Path, destination: Path, full: bool, preview: bool, seed: int) -> dict:
    source = source.resolve()
    destination = destination.resolve()
    if not source.is_dir():
        raise FileNotFoundError(f"v4.2 input directory not found: {source}")
    if destination.exists():
        raise FileExistsError(f"Choose a new output directory; destination already exists: {destination}")
    source_manifest, freq, background = _load_source_metadata(source)
    noise_freq, noise_density_full, noise_meta = _calibrated_self_noise()
    noise_nb = noise_density_full[:len(freq)]
    ff_db, random_db = _response_curves(freq)
    diagnostics = _run_diagnostics(source, freq, background, noise_freq,
                                   noise_density_full, noise_meta, seed)
    destination.parent.mkdir(parents=True, exist_ok=True)
    temp_root = Path(tempfile.mkdtemp(prefix="hvac_v43_build_", dir=destination.parent))
    try:
        np.savez_compressed(temp_root / "axes.npz", nb_Hz=freq.astype("i4"),
                            nominal_oct_Hz=np.asarray(v41.OCT_NOMINAL),
                            exact_oct_Hz=v41.Grid(4).band_center,
                            oct_edges_Hz=v41.Grid(4).band_edge)
        _write_curve_tables(temp_root, freq, ff_db, random_db,
                            noise_freq, noise_density_full, noise_meta)
        with np.load(source / "axes.npz", allow_pickle=False) as in_axes:
            pass
        np.savez_compressed(temp_root / "background_input_v42.npz",
                            nb_Hz=freq.astype("i4"), background_p2_nb=background.astype("f4"))

        if full:
            models_out = []
            accepted = 0
            max_closure = 0.0
            for model in source_manifest["models"]:
                uid = int(model["unit"])
                source_file = model.get("file")
                if not source_file:
                    models_out.append({**model, "file": None, "accepted": 0})
                    continue
                out_rows = []
                with np.load(source / source_file, allow_pickle=False) as unit:
                    keys = unit["sample_keys"].copy()
                    operating = unit["operating"].copy()
                    components = unit["component_p2_nb"]
                    if keys.shape[0] != 84 or components.shape != (84, 8, 2496):
                        raise ValueError(f"Unexpected input shape in {source_file}")
                    if not np.all(keys[:, 0] == uid):
                        raise ValueError(f"Unit IDs mismatch in {source_file}")
                    if not np.array_equal(unit["operating"].shape, (84, len(source_manifest["operating_fields"]))):
                        raise ValueError(f"Unexpected operating-point shape in {source_file}")
                    for row_index, (key, op) in enumerate(zip(keys, operating)):
                        seed_parts = [seed, SEED_OBSERVATION_STREAM, uid,
                                      int(key[1]), int(key[2]), int(key[3]), 0]
                        result = _measure_record(components[row_index].astype(float), background,
                                                 freq, noise_nb, ff_db, random_db, seed_parts)
                        arrays = _row_arrays(result, v41.Grid(4))
                        out_rows.append(arrays)
                        max_closure = max(max_closure,
                                          float(np.max(arrays["level_closure_relative_ZA_and_octave"])))
                    output_part = temp_root / f"unit_{uid:03d}.npz"
                    np.savez_compressed(
                        output_part,
                        sample_keys=keys.astype("i4"), operating=operating,
                        **{name: np.stack([row[name] for row in out_rows])
                           for name in out_rows[0]},
                    )
                    with np.load(output_part, allow_pickle=False) as saved:
                        if not np.array_equal(saved["sample_keys"], keys):
                            raise ArithmeticError(f"Output sample keys changed in {output_part.name}")
                        if not np.array_equal(saved["operating"], operating):
                            raise ArithmeticError(f"Operating points changed in {output_part.name}")
                accepted += len(keys)
                models_out.append({"unit": uid, "split": model["split"],
                                   "geometry": model["geometry"],
                                   "file": f"unit_{uid:03d}.npz", "accepted": int(len(keys)),
                                   "rejected": model.get("rejected", [])})
                if uid % 5 == 0 or uid == 59:
                    print(f"generated v4.3 unit {uid:03d}/059", flush=True)
            expected = int(source_manifest["summary"]["accepted"])
            if accepted != expected or accepted != 5040:
                raise ArithmeticError(f"Expected {expected} source records, processed {accepted}")
            summary_diagnostics = {**diagnostics,
                                   "source_key_count": expected,
                                   "output_key_count": accepted,
                                   "keys_preserved_unit_by_unit": True,
                                   "max_relative_ZA_and_octave_closure": max_closure}
            _write_manifest(temp_root, source_manifest, freq, noise_meta, seed, True,
                            Path(__file__).resolve(), models_out, summary_diagnostics)
        else:
            summary_diagnostics = {**diagnostics,
                                   "preview_only": True,
                                   "source_key_count": 4,
                                   "output_key_count": 0}
            _write_manifest(temp_root, source_manifest, freq, noise_meta, seed, False,
                            Path(__file__).resolve(), [], summary_diagnostics)

        if preview:
            preview_meta = _save_preview_plots(source, temp_root, source_manifest,
                                               freq, background, noise_density_full, seed)
            summary_diagnostics["preview"] = preview_meta
            manifest_path = temp_root / "manifest.json"
            current = json.loads(manifest_path.read_text(encoding="utf-8"))
            current["diagnostics"] = summary_diagnostics
            manifest_path.write_text(json.dumps(current, indent=2, allow_nan=False), encoding="utf-8")
        (temp_root / "diagnostics.json").write_text(
            json.dumps(summary_diagnostics, indent=2, allow_nan=False), encoding="utf-8")
        (temp_root / "README.txt").write_text(
            "v4.3 frequency-domain synthetic microphone-chain output.\n"
            "This is not a real recording or a calibrated measurement of a physical HVAC assembly.\n"
            "See manifest.json for instrument assumptions, references, source provenance and field meanings.\n"
            "Spectra are stored in unit_000.npz through unit_059.npz in the full build.\n"
            "Use numpy.load(file, allow_pickle=False); sample_keys retain the v4.2 source keys.\n",
            encoding="utf-8")
        temp_root.rename(destination)
    except Exception:
        # Keep failed work visible for diagnosis rather than deleting user data.
        failed = destination.parent / (destination.name + ".failed")
        if not failed.exists():
            temp_root.rename(failed)
        raise
    return {"output": str(destination), "mode": "full" if full else "preview",
            "records": 5040 if full else 0, "figures": 4 if preview else 0,
            "diagnostics": summary_diagnostics}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="existing v4.2 full database directory")
    parser.add_argument("destination", type=Path, help="new, empty output directory")
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--preview", action="store_true", help="generate the four unit-000 comparison plots")
    mode.add_argument("--full", action="store_true", help="generate all 5,040 records")
    parser.add_argument("--with-preview", action="store_true",
                        help="also generate the four comparison plots (use with --full)")
    parser.add_argument("--seed", type=int, default=SEED_DEFAULT)
    args = parser.parse_args()
    result = run(args.source, args.destination, args.full,
                 args.preview or args.with_preview, args.seed)
    print(json.dumps(result, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
