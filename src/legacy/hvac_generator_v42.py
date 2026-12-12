"""Frequency-domain HVAC spectrum generator v4.2.

Build a measured-spectrum-like synthetic database without time-domain recording.
The v4.1 physical source model is reused. Device texture, background sound and
record-to-record observation scatter are added as separate, reproducible layers.

Examples:
  python hvac_generator_v42.py v4_2_preview --preview
  python hvac_generator_v42.py v42_reference_full --full
"""
from __future__ import annotations

import argparse
from collections import Counter
from dataclasses import asdict, replace
import hashlib
import json
from pathlib import Path
import tempfile

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.ndimage import gaussian_filter1d

import hvac_generator_v4 as v41


VERSION = "4.2"
SEED_BACKGROUND = 40
SEED_STRUCTURE = 30
SEED_OBSERVATION = 50
OBSERVATION_EFFECTIVE_AVERAGES = 12.0


def initial_parameters():
    """Use the v4.1 source budget with its global roughness disabled."""
    return replace(v41.Params(), spectral_roughness_db=0.0,
                   tonal_level_jitter_db=0.5, effective_averages=0.0,
                   scatter_fraction=0.93, rpm_jitter=2.0)


def _normalized_field(rng, size, short_sigma, broad_sigma):
    short = gaussian_filter1d(rng.normal(size=size), short_sigma, mode="reflect")
    broad = gaussian_filter1d(rng.normal(size=size), broad_sigma, mode="reflect")
    field = .75*short/max(short.std(), 1e-12)+.25*broad/max(broad.std(), 1e-12)
    return field/max(field.std(), 1e-12)


def _gain_from_db_field(db_field, power, mask):
    result = np.ones_like(power, dtype=float)
    if not np.any(mask) or power[mask].sum() <= 0:
        return result
    gain = 10**(db_field[mask]/10.)
    gain /= np.sum(power[mask]*gain)/np.sum(power[mask])
    result[mask] = gain
    return result


def _texture_fields(freq_hz, rng, fixed_field=None):
    n = len(freq_hz)
    low = _normalized_field(rng, n, 2.0, 6.0)  # 8 and 24 Hz at 4 Hz spacing
    mid = _normalized_field(rng, n, 1.5, 6.0)  # fine grit and broad clusters
    low_sd = np.interp(freq_hz, [20., 100., 250., 10000.], [2., 2., 1., 1.])
    mid_sd = np.where(freq_hz < 250., 1., 1.2)
    record_db = np.where(freq_hz < 250., low*low_sd, mid*mid_sd)
    if fixed_field is not None:
        record_db = record_db + .35*fixed_field
    return record_db


def _structure_texture(n, rng):
    # A low-amplitude, unit-specific spectral fingerprint shared by its 84 conditions.
    return .35*_normalized_field(rng, n, 12., 80.)


def _recenter_vortex(component, q, q_reference, center_hz, grid):
    energy = float(component.sum())
    if energy <= 0 or q_reference <= 0:
        return component
    ratio = np.clip(q/q_reference, .64, 1.56)
    center = center_hz*np.sqrt(ratio)
    sigma = max(8., .18*center)
    shape = np.exp(-.5*((grid.nb-center)/sigma)**2)
    if shape.sum() <= 0:
        return component
    return energy*shape/shape.sum()


def _soften_blade_lines(component, grid):
    energy = float(component.sum())
    if energy <= 0:
        return component
    spread = gaussian_filter1d(component.astype(float), 4.0, mode="nearest")
    if spread.sum() <= 0:
        return component
    # Keep some coherent centre while moving the rest into adjacent 4 Hz bins.
    result = .20*component + .80*spread*(energy/spread.sum())
    return result*(energy/result.sum())


def _device_spectrum(unit, mode, op, grid, params, rng, fixed_texture,
                     q_reference, vortex_center):
    raw = v41.spectrum(unit, mode, op, grid, params, rng)
    components = raw["component_p2_nb"].astype(float)
    components[2] = _soften_blade_lines(components[2], grid)
    components[7] = _recenter_vortex(components[7], float(op[2]), q_reference,
                                     vortex_center, grid)
    field = _texture_fields(grid.nb, rng, fixed_texture)
    low = (grid.nb >= 20.) & (grid.nb < 250.)
    high = grid.nb >= 250.
    diffuse_indices = (0, 1, 3, 7)
    for index in diffuse_indices:
        power = components[index]
        gain = _gain_from_db_field(field, power, low)
        gain *= _gain_from_db_field(field, power*gain, high)
        components[index] = power*gain
    return components


def _band_power(power, freq, low, high):
    return float(power[(freq >= low) & (freq < high)].sum())


def _background_from_reference(grid, ref_low, ref_high, seed):
    if ref_low <= 0 or ref_high <= 0:
        raise ValueError("background reference bands must have positive device power")
    freq = grid.nb.astype(float)
    low_mask = (freq >= 20.) & (freq < 100.)
    high_mask = (freq >= 2000.) & (freq < 10000.)
    # Smooth low-frequency rolloff plus a weak, flat high-frequency floor.
    low_shape = np.where(low_mask, (np.maximum(freq, 20.)/20.)**-.7, 0.)
    high_shape = high_mask.astype(float)
    widths = np.full(len(freq), float(grid.df))
    widths[0] = widths[-1] = 2.
    low_energy = ref_low*10**(-6/10.)
    high_energy = ref_high*10**(-20/10.)
    low_power = low_shape*widths
    high_power = high_shape*widths
    if low_power.sum() <= 0 or high_power.sum() <= 0:
        raise ValueError("frequency grid does not cover the configured background bands")
    background = low_energy*low_power/low_power.sum()+high_energy*high_power/high_power.sum()
    # A fixed seed identifies this reusable indoor bench scene without adding tonal hum.
    return background.astype(np.float32), seed


def _to_cells(grid, narrow_power):
    widths_per_bin = np.bincount(grid.nb_index, weights=grid.width[grid.window],
                                 minlength=len(grid.nb))
    return narrow_power[grid.nb_index]*grid.width[grid.window]/widths_per_bin[grid.nb_index]


def _project(grid, narrow_power):
    cells = np.zeros_like(grid.width)
    cells[grid.window] = _to_cells(grid, narrow_power)
    return grid.project(cells)


def _measurement(power, background, grid, rng, effective_averages):
    tonal = power[[2, 4, 5, 6]].sum(axis=0)
    diffuse = power[[0, 1, 3, 7]].sum(axis=0) + background
    raw_gain = rng.gamma(effective_averages, 1/effective_averages, size=len(grid.nb))
    gain = gaussian_filter1d(raw_gain, 1.2, mode="reflect")
    gain /= gain.mean()
    observed = diffuse*gain+tonal
    return observed, diffuse


def _row_result(components, background, observed, grid):
    clean = components.sum(axis=0)
    clean_z = _project(grid, clean)
    obs_z = _project(grid, observed)
    clean_a = clean_z["nb_A"]
    if not np.isclose(clean_a.sum(), clean_z["total_A"], rtol=2e-12, atol=1e-28):
        raise ArithmeticError("clean A-weighted narrowband closure failure")
    return {
        "component_p2_nb": components.astype("f4"),
        "clean_p2_nb": clean.astype("f4"),
        "clean_p2_nb_A": clean_a.astype("f4"),
        "background_p2_nb": background.astype("f4"),
        "observed_p2_nb": observed.astype("f4"),
        "spec_nb_db": v41.levels(obs_z["nb_Z"]).astype("f4"),
        "spec_nb_dba": v41.levels(obs_z["nb_A"]).astype("f4"),
        "spec_oct_full_db": v41.levels(obs_z["bands_full_Z"]).astype("f4"),
        "spec_oct_full_dba": v41.levels(obs_z["bands_full_A"]).astype("f4"),
        "spec_oct_window_db": v41.levels(obs_z["bands_window_Z"]).astype("f4"),
        "spec_oct_window_dba": v41.levels(obs_z["bands_window_A"]).astype("f4"),
        "below_first_band_Pa2": np.array([obs_z["below25_Z"], obs_z["below25_A"]]),
        "oaspl_20_10000": np.array([v41.levels(obs_z["total_Z"]), v41.levels(obs_z["total_A"])]),
        "oaspl_clean_20_10000": np.array([v41.levels(clean_z["total_Z"]),
                                          v41.levels(clean_a.sum())]),
    }


def _make_reference_background(units, grid, params, seed):
    lows, highs = [], []
    reference_units = {group*12 + offset for group in range(5) for offset in (0, 1)}
    for uid, (geometry, split) in enumerate(units):
        if split != "train" or uid not in reference_units:
            continue
        if uid % 10 == 0:
            print(f"calibrating synthetic background from training unit {uid:03d}", flush=True)
        unit = v41.Unit(geometry, grid, params)
        mode = 0  # Use the face outlet as the repeatable low-speed calibration condition.
        for pressure_index, fraction in enumerate((0., .5, 1.)):
            rpm = v41.SPEEDS[0]
            cap = min(120., .26*params.rho*(np.pi*geometry[0]*.001*rpm/60)**2/2)
            pin = -min(cap, cap*fraction)
            try:
                op = v41.operating_point(geometry, mode, rpm, pin, params)
            except v41.NoOperatingPoint:
                continue
            rng = np.random.default_rng(np.random.SeedSequence([seed, 1, uid, mode, pressure_index]))
            rows = v41.spectrum(unit, mode, op, grid, params, rng)
            p2 = rows["component_p2_nb"].astype(float).sum(axis=0)
            lows.append(_band_power(p2, grid.nb, 20., 100.))
            highs.append(_band_power(p2, grid.nb, 2000., 10000.))
    if not lows or not highs:
        raise RuntimeError("could not derive a training-group background reference")
    background, _ = _background_from_reference(grid, float(np.median(lows)),
                                               float(np.median(highs)), SEED_BACKGROUND)
    return background, dict(
        calibration_subset="10 balanced training structures, lowest speed, face mode, all pressure levels",
        calibration_units=sorted(reference_units),
        low_band_Hz=[20, 100], low_background_below_device_dB=6.,
        high_band_Hz=[2000, 10000], high_background_below_device_dB=20.,
        low_reference_device_median_Pa2=float(np.median(lows)),
        high_reference_device_median_Pa2=float(np.median(highs)),
        background_seed=SEED_BACKGROUND)


def _flow_reference(geometry, mode, rpm, params):
    cap = min(120., .26*params.rho*(np.pi*geometry[0]*.001*rpm/60)**2/2)
    try:
        return float(v41.operating_point(geometry, mode, rpm, -.5*cap, params)[2])
    except v41.NoOperatingPoint:
        return 0.


def _condition(geometry, unit, uid, split, mode, speed_index, pressure_index,
               grid, params, seed, background, fixed_texture, replicate=0,
               q_reference_override=None):
    nominal = v41.SPEEDS[speed_index]
    rng_op = np.random.default_rng(np.random.SeedSequence([seed, 1, uid, mode, speed_index]))
    rpm = nominal + rng_op.uniform(-params.rpm_jitter, params.rpm_jitter)
    cap = min(120., .26*params.rho*(np.pi*geometry[0]*.001*rpm/60)**2/2)
    fraction = (0., .5, 1.)[pressure_index]
    pin = -min(cap, cap*fraction*(1+rng_op.uniform(-params.pressure_jitter_fraction,
                                                    params.pressure_jitter_fraction)))
    op = v41.operating_point(geometry, mode, rpm, pin, params)
    q_reference = (q_reference_override if q_reference_override is not None
                   else _flow_reference(geometry, mode, rpm, params))
    vortex_center = params.vortex_strouhal*np.pi*unit.D*(rpm/60)/(geometry[1]*.001)
    physical_rng = np.random.default_rng(np.random.SeedSequence([seed, 2, uid, mode, speed_index,
                                                                  pressure_index]))
    components = _device_spectrum(unit, mode, op, grid, params, physical_rng,
                                  fixed_texture, q_reference, vortex_center)
    observation_rng = np.random.default_rng(np.random.SeedSequence([seed, SEED_OBSERVATION,
                                                                     uid, mode, speed_index,
                                                                     pressure_index, replicate]))
    observed, diffuse = _measurement(components, background, grid, observation_rng,
                                     OBSERVATION_EFFECTIVE_AVERAGES)
    return op, _row_result(components, background, observed, grid), diffuse


def _manifest_params(params):
    return dict(low_texture_db_at_20_to_100_hz=2.0,
                low_texture_db_at_250_hz=1.0,
                mid_high_texture_db=1.2,
                unit_texture_db=0.35,
                gamma_effective_averages=OBSERVATION_EFFECTIVE_AVERAGES,
                blade_order_scatter_fraction=0.93,
                blade_order_smoothing_sigma_bins=4.0,
                blade_order_original_fraction=0.20,
                background_low_offset_dB=-6.0,
                background_high_offset_dB=-20.0)


def run(destination, full, seed=2026):
    destination = Path(destination)
    if destination.exists():
        raise FileExistsError(f"Choose a new output directory: {destination}")
    destination.parent.mkdir(parents=True, exist_ok=True)
    params = initial_parameters()
    params.validate()
    grid = v41.Grid(4)
    units = v41.design(seed)
    if not full:
        units = units[:1]
    background, background_meta = _make_reference_background(units if full else v41.design(seed),
                                                             grid, params, seed)
    print("synthetic background calibration complete", flush=True)
    counts = Counter()
    maximum_flow_residual = 0.
    maximum_closure = 0.
    with tempfile.TemporaryDirectory(dir=destination.parent, prefix="hvac_v42_build_") as tmp:
        folder = Path(tmp)/"database"
        folder.mkdir()
        models = []
        np.savez_compressed(folder/"axes.npz", nb_Hz=grid.nb,
                            nominal_oct_Hz=v41.OCT_NOMINAL,
                            exact_oct_Hz=grid.band_center, oct_edges_Hz=grid.band_edge)
        np.savez_compressed(folder/"background.npz", nb_Hz=grid.nb,
                            background_p2_nb=background)
        for uid, (geometry, split) in enumerate(units):
            if uid % 5 == 0 or uid == len(units)-1:
                print(f"generating v4.2 units {uid:03d}/{len(units)-1:03d}", flush=True)
            unit = v41.Unit(geometry, grid, params)
            texture_rng = np.random.default_rng(np.random.SeedSequence([seed, SEED_STRUCTURE, uid]))
            fixed_texture = _structure_texture(len(grid.nb), texture_rng)
            flow_references = {}
            for mode in range(4):
                for speed_index, nominal in enumerate(v41.SPEEDS):
                    rpm_rng = np.random.default_rng(np.random.SeedSequence([seed, 1, uid, mode, speed_index]))
                    actual_rpm = nominal + rpm_rng.uniform(-params.rpm_jitter, params.rpm_jitter)
                    flow_references[mode, speed_index] = _flow_reference(geometry, mode, actual_rpm, params)
            spectral, operating, keys, rejected = [], [], [], []
            for mode in range(4):
                for speed_index in range(len(v41.SPEEDS)):
                    for pressure_index in range(3):
                        key = [uid, mode, speed_index, pressure_index]
                        try:
                            op, row, _ = _condition(geometry, unit, uid, split, mode,
                                                    speed_index, pressure_index, grid,
                                                    params, seed, background, fixed_texture,
                                                    q_reference_override=flow_references[mode, speed_index])
                        except v41.NoOperatingPoint as exc:
                            rejected.append(dict(key=key, reason=str(exc)))
                            counts["rejected"] += 1
                            continue
                        spectral.append(row)
                        operating.append(op)
                        keys.append(key)
                        counts[split] += 1
                        maximum_flow_residual = max(maximum_flow_residual, abs(op[9]))
                        closure = row["spec_oct_window_dba"]
                        db_power = v41.PREF2*10**(closure.astype(float)/10)
                        total = v41.PREF2*10**(row["oaspl_20_10000"][1]/10)
                        maximum_closure = max(maximum_closure,
                            abs(db_power.sum()+row["below_first_band_Pa2"][1]-total)/total)
            filename = f"unit_{uid:03d}.npz" if keys else None
            if filename:
                np.savez_compressed(folder/filename, sample_keys=np.asarray(keys, dtype="i4"),
                                    operating=np.asarray(operating),
                                    **{name: np.stack([row[name] for row in spectral])
                                       for name in spectral[0]})
            models.append(dict(unit=uid, split=split, geometry=geometry.tolist(), file=filename,
                                accepted=len(keys), rejected=rejected))
        manifest = dict(version=VERSION, provenance="synthetic_frequency_domain_with_background",
                        data_kind="frequency_domain_synthetic", experimental_data=False,
                        calibration_status="synthetic priors; not calibrated to a target assembly",
                        code_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                        base_model="hvac_generator_v4.py v4.1 eight-source spectrum",
                        seed=seed, scipy=v41.scipy.__version__, numpy=np.__version__,
                        parameters=asdict(params), observation_model=_manifest_params(params),
                        background=background_meta,
                        random_seed_streams=dict(structure=SEED_STRUCTURE,
                                                 background=SEED_BACKGROUND,
                                                 observation=SEED_OBSERVATION),
                        grid=dict(df_Hz=4, points=int(len(grid.nb)), range_Hz=[20, 10000],
                                  narrowband_power_units="Pa^2 per frequency cell",
                                  level_reference_Pa=20e-6),
                        geometry_fields=v41.NAMES, operating_fields=v41.OP_NAMES,
                        source_components=v41.COMPONENTS, mode_names=v41.MODES,
                        speed_levels_rpm=v41.SPEEDS, pressure_fractions=(0, .5, 1),
                        background_file="background.npz", models=models,
                        summary=dict(requested=len(units)*84,
                                     accepted=sum(counts[k] for k in ("train", "validation", "test")),
                                     rejected=counts["rejected"],
                                     by_split={k: counts[k] for k in ("train", "validation", "test")},
                                     max_abs_flow_residual_Pa=float(maximum_flow_residual),
                                     max_relative_A_band_closure=float(maximum_closure)))
        (folder/"manifest.json").write_text(json.dumps(manifest, indent=2, allow_nan=False),
                                              encoding="utf-8")
        folder.rename(destination)
    return manifest["summary"]


def _save_preview(destination, seed):
    params = initial_parameters()
    grid = v41.Grid(4)
    units = v41.design(seed)
    with np.load(Path(destination)/"background.npz", allow_pickle=False) as saved_background:
        background = saved_background["background_p2_nb"].astype(float)
    unit_specs = [(0, 0, 3, 1, "face_2600"), (0, 0, 0, 1, "face_1000"),
                  (0, 0, 6, 1, "face_4200"), (0, 3, 3, 1, "defrost_2600")]
    plot_dir = Path(destination).parent/"figures"
    plot_dir.mkdir(parents=True, exist_ok=True)
    preview_rows = []
    for uid, mode, speed_index, pressure_index, label in unit_specs:
        geometry, split = units[uid]
        unit = v41.Unit(geometry, grid, params)
        fixed_rng = np.random.default_rng(np.random.SeedSequence([seed, SEED_STRUCTURE, uid]))
        fixed_texture = _structure_texture(len(grid.nb), fixed_rng)
        nominal = v41.SPEEDS[speed_index]
        rpm_rng = np.random.default_rng(np.random.SeedSequence([seed, 1, uid, mode, speed_index]))
        actual_rpm = nominal + rpm_rng.uniform(-params.rpm_jitter, params.rpm_jitter)
        q_reference = _flow_reference(geometry, mode, actual_rpm, params)
        op, row, _ = _condition(geometry, unit, uid, split, mode, speed_index,
                                pressure_index, grid, params, seed, background, fixed_texture,
                                q_reference_override=q_reference)
        legacy = v41.spectrum(unit, mode, op, grid, v41.Params(),
                              np.random.default_rng(np.random.SeedSequence([seed, 2, uid, mode,
                                                                            speed_index, pressure_index])))
        replicates = []
        for replicate in range(3):
            _, sampled, _ = _condition(geometry, unit, uid, split, mode, speed_index,
                                       pressure_index, grid, params, seed, background,
                                       fixed_texture, replicate+1, q_reference)
            replicates.append(sampled["spec_nb_db"])
        fig, (ax, low) = plt.subplots(2, 1, figsize=(11, 8), constrained_layout=True)
        ax.plot(grid.nb, legacy["spec_nb_dba"], lw=1, alpha=.75, label="v4.1 A-weighted")
        ax.plot(grid.nb, v41.levels(row["clean_p2_nb_A"]),
                lw=1, label="v4.2 device only A-weighted")
        ax.plot(grid.nb, row["spec_nb_dba"], lw=.9, label="v4.2 with background A-weighted")
        ax.set_xscale("log")
        ax.set_xlim(20, 10000)
        ax.set_xticks((31.5, 63, 125, 250, 500, 1000, 2000, 4000, 8000))
        ax.get_xaxis().set_major_formatter(plt.ScalarFormatter())
        ax.set_ylabel("Level (dB re 20 µPa per 4 Hz cell)")
        ax.set_xlabel("Frequency (Hz), logarithmic axis with octave ticks")
        ax.grid(True, which="both", alpha=.22)
        ax.legend(fontsize=8)
        for rep_index, curve in enumerate(replicates, start=1):
            low.plot(grid.nb, curve, lw=.8, label=f"Observation {rep_index}")
        low.set_xlim(20, 250)
        low.set_ylabel("Z-weighted level (dB re 20 µPa per 4 Hz cell)")
        low.set_xlabel("Frequency (Hz), 4 Hz spacing")
        low.grid(True, alpha=.25)
        low.legend(fontsize=8, ncol=3)
        fig.suptitle(f"v4.2 preview, unit {uid:03d}, {label}, rpm={op[0]:.0f}, Q={op[2]:.4f} m³/s")
        fig.savefig(plot_dir/f"v42_{label}.png", dpi=170)
        plt.close(fig)
        preview_rows.append(dict(unit=uid, mode=mode, speed_index=speed_index,
                                 pressure_index=pressure_index, condition=label,
                                 rpm=float(op[0]), Pin_Pa=float(op[1]), Q_m3s=float(op[2]),
                                 v42_observations=[c.tolist() for c in replicates]))
    (Path(destination)/"preview.json").write_text(json.dumps(preview_rows, indent=2), encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination", type=Path)
    parser.add_argument("--full", action="store_true", help="generate all 60 units and 5,040 conditions")
    parser.add_argument("--preview", action="store_true", help="generate the four requested plots")
    parser.add_argument("--seed", type=int, default=2026)
    args = parser.parse_args()
    summary = run(args.destination, args.full, args.seed)
    if args.preview:
        _save_preview(args.destination, args.seed)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
