"""Numerical, sensitivity and screening checks. Inputs: a full v4.0 run and metadata/grigg_fig5b.csv."""
import argparse
from collections import Counter
import csv
from dataclasses import replace
import json
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src" / "legacy"))
import hvac_generator_v4 as v  # noqa: E402


def saved_checks(folder):
    manifest=json.loads((folder/"manifest.json").read_text(encoding="utf-8"))
    cfg=v.Params(**manifest["parameters"])
    cfg.validate()
    errors=Counter()
    groups=Counter()
    all_keys=set()
    for model in manifest["models"]:
        groups[model["split"]]+=1
        if not model["file"]:
            continue
        with np.load(folder/model["file"],allow_pickle=False) as d:
            keys=[tuple(map(int,k)) for k in d["sample_keys"]]
            assert len(keys)==len(set(keys)) and not (all_keys & set(keys))
            assert all(k[0]==model["unit"] for k in keys)
            all_keys.update(keys)
            c=d["component_p2_nb"].astype(float)
            assert np.isfinite(c).all() and (c>=0).all()
            t=d["oaspl_20_10000"]
            assert np.isfinite(t).all()
            errors["parts_vs_clean_Z_dB"]=max(errors["parts_vs_clean_Z_dB"],
                np.max(abs(v.levels(c.sum(axis=(1,2)))-d["oaspl_clean_20_10000"][:,0])))
            for idx,(s,nb,bs) in enumerate((("Z","spec_nb_db","spec_oct_window_db"),
                                             ("A","spec_nb_dba","spec_oct_window_dba"))):
                from_nb=10*np.log10((10**(d[nb].astype(float)/10)).sum(axis=1))
                from_bands=v.levels(v.PREF2*(10**(d[bs]/10)).sum(axis=1)+d["below_first_band_Pa2"][:,idx])
                errors[s+"_stored_nb_dB"]=max(errors[s+"_stored_nb_dB"],np.max(abs(from_nb-t[:,idx])))
                errors[s+"_stored_band_dB"]=max(errors[s+"_stored_band_dB"],np.max(abs(from_bands-t[:,idx])))
    assert len(all_keys)==manifest["summary"]["accepted"]
    return dict(manifest=manifest["summary"],unique_keys=len(all_keys),structure_counts=dict(groups),
                max_stored_errors_dB={k:float(vv) for k,vv in errors.items()})


def result(g,p,grid,rpm=2600,mode=0,pin=-60):
    op=v.operating_point(g,mode,rpm,pin,p)
    s=v.spectrum(v.Unit(g,grid,p),mode,op,grid,p,np.random.default_rng(2))
    return np.array([op[2]*3600,s["oaspl_clean_20_10000"][1]])


def sensitivity():
    base=np.array([150,67.5,41,.045,.09,51.5,1.55])
    delta=np.array([1.5,1.25,2,.0045,.004,1.35,.035])
    p,grid=v.Params(),v.Grid()
    nominal=result(base,p,grid)
    changes={}
    for j,k in enumerate(v.NAMES):
        lo,hi=base.copy(),base.copy()
        lo[j]-=delta[j]
        hi[j]+=delta[j]
        changes[k]=dict(low=float(lo[j]),high=float(hi[j]),high_minus_low_Q_m3h_and_LpA_dB=
                        (result(hi,p,grid)-result(lo,p,grid)).tolist())
    rng=np.random.default_rng(404)
    results=[]
    for _ in range(128):
        par=replace(p,psi0=p.psi0*rng.uniform(.9,1.1),core_linear=p.core_linear*rng.uniform(.8,1.2),
                    core_quadratic=p.core_quadratic*rng.uniform(.8,1.2),
                    aero_eff=p.aero_eff*np.exp(rng.normal(0,np.log(1.25))),coherence=rng.uniform(.4,.8))
        results.append(result(base,par,grid))
    return dict(geometry=base.tolist(),condition="face, 2600 rpm, Pin=-60 Pa",nominal_Q_m3h_LpA=nominal.tolist(),
                finite_contrasts=changes,illustrative_parameter_MC_n=128,seed=404,
                Q_m3h_LpA_percentiles_05_50_95=np.percentile(results,[5,50,95],axis=0).tolist())


def compare_curve(curve):
    with curve.open(encoding="utf-8-sig",newline="") as f:
        rows=list(csv.DictReader(f))
    speeds=np.array([float(r["rpm"]) for r in rows])
    observed=np.array([float(r["LpA_dB_digitized"]) for r in rows])
    assert speeds.tolist()==list(range(1000,4001,500))
    grid,p=v.Grid(),v.Params()
    curves=[]
    for g,split in v.design(2026):
        unit=v.Unit(g,grid,p)
        values=[]
        for rpm in speeds:
            op=v.operating_point(g,2,rpm,0,p)
            vals=v.spectrum(unit,2,op,grid,p,np.random.default_rng(2))
            values.append(vals["oaspl_clean_20_10000"][1])
        curves.append(np.array(values)-values[0])
    measured=observed-observed[0]
    q=np.percentile(curves,[5,50,95],axis=0)
    residual=q[1]-measured
    return dict(purpose="provisional relative trend; geometry, inlet pressure, recirculation mapping, bandwidth and room unmatched",
                model="60 default synthetic structures, foot, 0 Pa, virtual rear 1 m, 20-10000 Hz, no parameter fit",
                reference_doi="10.3390/app11219811",n_physical_units=1,anchor_rpm=1000,
                rpm=speeds.tolist(),digitized_A_dB=observed.tolist(),observed_change_dB=measured.tolist(),
                predicted_change_dB_q05_q50_q95=q.tolist(),median_error_by_speed_dB=residual.tolist(),
                mean_abs_change_error_excluding_anchor_dB=float(abs(residual[1:]).mean()),
                max_abs_change_error_excluding_anchor_dB=float(abs(residual[1:]).max()))


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("database_folder",type=Path)
    ap.add_argument("result_json",type=Path)
    args=ap.parse_args()
    res=dict(operators=v.regressions(),saved_full_database=saved_checks(args.database_folder),
             sensitivity=sensitivity(),external_trend=compare_curve(Path(__file__).with_name("grigg_fig5b.csv")))
    with args.result_json.open("x",encoding="utf-8") as f:
        json.dump(res,f,indent=2,allow_nan=False)
    print(json.dumps(res,indent=2))
