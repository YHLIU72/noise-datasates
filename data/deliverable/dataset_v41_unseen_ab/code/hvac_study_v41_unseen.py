#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Generate V4.1 synthetic noise data for two held-out HVAC assemblies."""
import argparse
import json
import os

import numpy as np
import pandas as pd

import hvac_generator_v41 as G4
import hvac_study_v41_bbd as BBD


NEW_DESIGNS = (
    dict(
        design_label="HVAC-NEW-A",
        impeller_id="I14",
        base_id="B10",
        D2_mm=160.0,
        blade_count=38,
        impeller_inner_diameter_mm=124.8,
        b2_mm=63.0,
        beta2_deg=155.0,
        tongue_gap_mm=8.0,
        evap_thk_mm=42.0,
    ),
    dict(
        design_label="HVAC-NEW-B",
        impeller_id="I15",
        base_id="B11",
        D2_mm=160.0,
        blade_count=38,
        impeller_inner_diameter_mm=129.6,
        b2_mm=67.0,
        beta2_deg=160.0,
        tongue_gap_mm=11.2,
        evap_thk_mm=55.0,
    ),
)


class UnseenHVACStudy(BBD.V4BBDStudy):
    def sample_designs(self):
        rng = self.rng
        designs, hidden = [], []
        for spec in NEW_DESIGNS:
            d = {
                "design_id": f"{spec['impeller_id']}_{spec['base_id']}",
                "impeller_id": spec["impeller_id"],
                "base_id": spec["base_id"],
                "split": "unseen",
                **BBD.FIXED,
            }
            d.update(spec)
            d["D1_D2"] = d["impeller_inner_diameter_mm"] / d["D2_mm"]
            d["tongue_gap_ratio"] = d["tongue_gap_mm"] / d["D2_mm"]
            d["blade_irreg_u"] = 0.0
            d["Z_u"] = 0.0
            d["lining_u"] = 0.0
            d["blade_spacing_irreg"] = 0.0
            d["blade_chord_mm"] = d["blade_chord_ratio"] * d["D2_mm"] * (1 - d["D1_D2"]) / 2
            d["blade_solidity"] = (
                d["blade_count"] * d["blade_chord_mm"]
                / (np.pi * d["D2_mm"] * (1 + d["D1_D2"]) / 2)
            )
            d["lining_coverage"] = 0.0
            d["whistle_suscept"] = float(rng.uniform(0, 1))
            designs.append(d)
            hidden.append(self._make_hidden(d, rng))

        reference = {
            "design_id": "I13_B5",
            "impeller_id": "I13",
            "base_id": "B5",
            **BBD.FIXED,
            "b2_mm": 65.0,
            "D1_D2": 0.79,
            "beta2_deg": 157.0,
            "tongue_gap_ratio": 0.06,
            "evap_thk_mm": 47.5,
            "blade_irreg_u": 0.0,
            "Z_u": 0.0,
            "lining_u": 0.0,
            "blade_spacing_irreg": 0.0,
        }
        reference["blade_chord_mm"] = (
            reference["blade_chord_ratio"] * reference["D2_mm"]
            * (1 - reference["D1_D2"]) / 2
        )
        reference["blade_solidity"] = (
            reference["blade_count"] * reference["blade_chord_mm"]
            / (np.pi * reference["D2_mm"] * (1 + reference["D1_D2"]) / 2)
        )
        reference["lining_coverage"] = 0.0
        reference["whistle_suscept"] = float(rng.uniform(0, 1))
        reference_hidden = self._make_hidden(reference, rng)
        reference_unit = self.make_unit(reference, reference_hidden, "motor_reference")
        if G4.HVACNoiseGenerator.calibrate_motor(
            self, reference, reference_hidden, reference_unit
        ) is None:
            raise RuntimeError("Reference motor calibration failed")
        motor_keys = (
            "rpm_top", "motor_Ke_nom", "motor_R20_nom", "motor_I_limit_A",
            "motor_P_limit_W", "motor_Vloss_V",
        )
        self.platform_motor = {key: reference[key] for key in motor_keys}
        self.cfg.n_designs = len(designs)
        return designs, hidden


def run(out, seed=20261213, df=4.0, tone_trim=6.0, kv=0.50, kl=0.35):
    cfg = G4.GenConfig(
        wake_k_velocity=kv,
        wake_k_loading=kl,
        n_designs=len(NEW_DESIGNS),
        seed=seed,
        df=df,
        out_dir=out,
        save_clean=False,
        p_second_unit=0.0,
        p_second_lab=0.0,
        p_replicate=0.0,
        p_anomaly=0.0,
        p_label_error=0.0,
    )
    study = UnseenHVACStudy(cfg, tone_trim=tone_trim)
    study.generate()
    BBD.postprocess(out)

    designs = pd.read_csv(os.path.join(out, "designs.csv"))
    runs = pd.read_csv(os.path.join(out, "runs.csv"))
    with open(os.path.join(out, "split.json"), "w", encoding="utf-8") as target:
        json.dump(
            {
                "unseen": {
                    "designs": designs.design_id.tolist(),
                    "run_ids": runs.run_id.tolist(),
                }
            },
            target,
            ensure_ascii=False,
        )

    metadata_path = os.path.join(out, "metadata.json")
    with open(metadata_path, encoding="utf-8") as source:
        metadata = json.load(source)
    metadata.update(
        model_version="v4.1-reduced-order+unseen-designs",
        design="Two user-specified held-out assemblies; 30 conditions each",
        validation_role="unseen-structure validation",
        design_labels={
            f'{d["impeller_id"]}_{d["base_id"]}': d["design_label"]
            for d in NEW_DESIGNS
        },
        unprovided_parameters_policy=(
            "All dimensions and motor parameters not listed in the input table "
            "use the V4.1 BBD baseline FIXED values and calibrated reference motor."
        ),
    )
    with open(metadata_path, "w", encoding="utf-8") as target:
        json.dump(metadata, target, ensure_ascii=False, indent=2)
    print(f"postprocess done -> {out}; physics_synthetic, not measured data")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", default=r"data\v41\v41_unseen_hvac_new_ab")
    parser.add_argument("--seed", type=int, default=20261213)
    parser.add_argument("--df", type=float, default=4.0)
    parser.add_argument("--tone_trim", type=float, default=6.0)
    parser.add_argument("--kv", type=float, default=0.50)
    parser.add_argument("--kl", type=float, default=0.35)
    args = parser.parse_args()
    run(args.out, args.seed, args.df, args.tone_trim, args.kv, args.kl)
