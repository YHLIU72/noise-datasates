"""Reproduce the audit of the supplied v3 Markdown (Python 3 + NumPy).

python audit_v3.py ORIGINAL.md --json audit.json
The default full run uses a private temp directory for the original generator's NPZ.
Use --quick to run the spectral operators and two controlled operating points only.
"""

import argparse
import ast
import hashlib
import html
import json
from pathlib import Path
import re
import tempfile
import time

import numpy as np


DIGEST = "784fad5f5ee7129acebd964b29e1cb221238107366a1470d9d1e70ef551ff813"


def read_model(path, observer):
    raw = path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != DIGEST:
        raise ValueError("This reproducer executes only the exact reviewed Markdown (SHA-256).")
    md = raw.decode("utf-8-sig").splitlines()
    start = md.index("**import numpy as np**")
    lines = []
    for line in md[start:]:
        if not line:
            continue
        if not (line.startswith("**") and line.endswith("**")):
            raise ValueError("Unexpected Markdown at a code line")
        line = html.unescape(line[2:-2])
        lines.append(re.sub(r"\\([\\*_~])", r"\1", line))
    tree = ast.parse("\n".join(lines))
    names = [n.name for n in tree.body if isinstance(n, ast.FunctionDef)]
    runner = next(n for n in tree.body if getattr(n, "name", None) == "generate_frozen_plan_a_spectrum")
    assert isinstance(runner.body[-1], ast.Return)
    if observer is not None:
        runner.body.insert(-1, ast.parse("observe(locals())").body[0])
    env = {"__name__": "reviewed_v3", "observe": observer}
    exec(compile(ast.fix_missing_locations(tree), "reviewed_v3.py", "exec"), env)
    return env, {"source_sha256": DIGEST, "markdown_lines": len(md), "decoded_code_lines": len(lines),
                 "functions": names, "numpy": np.__version__}


def benchmark(path):
    env, source = read_model(path, None)
    with tempfile.TemporaryDirectory(prefix="hvac_benchmark_") as td:
        output = Path(td) / "unmodified.npz"
        start = time.perf_counter()
        env["build_frozen_plan_a_1m_db"](save_path=str(output))
        seconds = time.perf_counter()-start
        with np.load(output,allow_pickle=False) as d:
            return dict(**source,wall_seconds_with_npz=round(seconds,2),samples=len(d["unit_ids"]),
                        compressed_MiB=round(output.stat().st_size/2**20,2))


def check(path, full):
    rows = []

    def observe(v):
        q, phi, dp = v["Q_m3s"], v["phi"], v["dp_internal"]
        psi = (0.08 / v["tongue_gap"]) ** 0.13 - v["slip_loss"] - v["uneven_loss"]
        psi -= 16.5 * (phi - v["phi_bep"]) ** 2
        psi -= 4.2 * max(0, -v["pitch_dev"]) * (phi / v["phi_bep"]) ** 2
        psi -= 0.18 * np.exp(-((phi - 0.04) / 0.035) ** 2)
        dp_cont = 0.5 * v["rho0"] * v["u_tip"] ** 2 * psi
        system = (22 * (v["H_evap"] / 48) * (1.5 / v["fin_pitch"]) ** 1.6 * v["u_evap"] ** 1.75
                  + 0.5 * v["rho0"] * v["mode_turn_zeta"] * v["u_out"] ** 2 - v["P_in"])
        i = int(np.searchsorted(v["q_grid"], q).clip(1, len(v["q_grid"]) - 1))
        fan_slope = (v["dp_fan"][i] - v["dp_fan"][i-1]) / (v["q_grid"][i] - v["q_grid"][i-1])
        clean = np.sum(v["p2_broad_clean"] + v["p2_tonal_clean"])
        duplicate = np.sum(v["p2_haystack_only"] + v["p2_em_only"])
        obs = v["p2_total_lin"]
        bands = obs @ operators.T
        full_db = 10 * np.log10(obs.sum())
        clean_source = v["W_tonal_base"] * (v["unit_ac"]["w_bpf1"].sum() + v["unit_ac"]["w_bpf2"].sum())
        tone_balance = (v["W_tonal_aero_bins"].sum() + v["W_haystack_bins"].sum()) / clean_source - 1
        rows.append(dict(root=bool(len(v["crossings"])), roots=len(v["crossings"]), residual_Pa=float(dp_cont-system),
                         dp_floor=bool(dp == 12.0), fan_slope_positive=bool(fan_slope > 0),
                         shaft_Hz=float(v["f_shaft"]), Q_m3h=float(q * 3600), Pshaft_W=float(v["shaft_power_W"]),
                         OASPL_A=float(v["oaspl_dba"]), band_sum_minus_total_dB=float(10*np.log10(bands.sum())-full_db),
                         four_labels_minus_two_dB=float(10*np.log10((clean+duplicate)/clean)),
                         tone_source_relative_error=float(tone_balance), dP_fan_Pa=float(dp), P_in_Pa=float(v["P_in"]),
                         clean_A_minus_observed_A_dB=float(10*np.log10(np.sum((v["p2_broad_clean"]+v["p2_tonal_clean"])
                                                                                * 10**(v["a_weight_db"]/10))) - v["oaspl_dba"])))

    env, result = read_model(path, observe)
    f, bands, aw, operators = env["build_acoustic_operators"]()
    weights = operators.sum(axis=0)
    result["operator"] = dict(nb=len(f), nominal_bands=len(bands), A1000_dB=float(aw[f==1000][0]),
                              lowest_weight=float(weights.min()), highest_weight=float(weights.max()),
                              bins_weight_below_0p999999=int((weights < 1 - 1e-6).sum()),
                              bins_weight_above_1p000001=int((weights > 1 + 1e-6).sum()),
                              top_band_width_covered_fraction=float(operators[-1].sum()*4/(10000*(10**0.05-10**-0.05))),
                              white_spectrum_band_sum_minus_nb_dB=float(10*np.log10(weights.mean())))
    g, train, _, const = env["sample_plan_a_structures"]()
    ac = env["precompute_unit_vibroacoustics"](g[0], const, f)
    for pin in (0, -2000):
        env["generate_frozen_plan_a_spectrum"](g[0], const, ac, 0, 1000, pin, f, aw, operators, np.random.default_rng(2026))
    result["probe_unit_0_mode_0_rpm_1000"] = rows.copy()
    rows.clear()
    if not full:
        return result
    # All source lines, RNG order and serialized fields remain as supplied after Markdown decoding.
    with tempfile.TemporaryDirectory(prefix="hvac_audit_") as td:
        npz_path = Path(td) / "original.npz"
        t0 = time.perf_counter()
        env["build_frozen_plan_a_1m_db"](save_path=str(npz_path))
        elapsed = time.perf_counter() - t0
        with np.load(npz_path, allow_pickle=False) as db:
            ops = db["operating_points"]
            ids = db["unit_ids"]
            train_mask = db["is_train_sample"]
            nb, nbdba, totals = db["spec_nb_db"], db["spec_nb_dba"], db["oaspl"]
            def total_from(levels):
                return 10*np.log10(np.sum(10**(levels.astype(float)/10), axis=1))
            result["stock_output"] = dict(samples=len(ops), units=len(np.unique(ids)), train=int(train_mask.sum()),
                test=int((~train_mask).sum()), train_test_units_in_common=len(set(ids[train_mask]) & set(ids[~train_mask])),
                elapsed_s_with_probes_and_compression=round(elapsed, 2), file_MiB=round(npz_path.stat().st_size/2**20, 2),
                all_numeric_arrays_finite=all(np.isfinite(db[k]).all() for k in db if db[k].dtype.kind in "fiub"),
                max_nb_to_Z_error_dB=float(np.max(abs(total_from(nb)-totals[:, 0]))),
                max_nb_to_A_error_dB=float(np.max(abs(total_from(nbdba)-totals[:, 1]))))
    result["default_grid"] = dict(no_root=sum(not r["root"] for r in rows),
                                  multiple_downcrossings=sum(r["roots"]>1 for r in rows),
                                  dp_floor=sum(r["dp_floor"] for r in rows),
                                  positive_fan_slope=sum(r["fan_slope_positive"] for r in rows),
                                  above_nominal_120Pa=sum(r["P_in_Pa"] < -120 for r in rows),
                                  fundamental_below_20Hz=sum(r["shaft_Hz"]<20 for r in rows))
    for key in ("residual_Pa","Q_m3h","dP_fan_Pa","Pshaft_W","OASPL_A","band_sum_minus_total_dB",
                "four_labels_minus_two_dB","clean_A_minus_observed_A_dB","tone_source_relative_error"):
        values = np.array([r[key] for r in rows])
        result["default_grid"][key+"_min_median_max"] = np.quantile(values,[0,.5,1]).tolist()
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("--quick", action="store_true")
    parser.add_argument("--benchmark-only", action="store_true",help="time the decoded original without audit callbacks")
    parser.add_argument("--json", type=Path)
    args = parser.parse_args()
    answer = benchmark(args.source) if args.benchmark_only else check(args.source, not args.quick)
    payload = json.dumps(answer, ensure_ascii=False, indent=2)
    if args.json:
        with args.json.open("x", encoding="utf-8") as out:
            out.write(payload + "\n")
    print(payload)
