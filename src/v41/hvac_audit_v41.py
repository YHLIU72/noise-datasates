"""Audit exported BBD dataset; no external data needed."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from hvac_generator_v41 import a_weight_db

def audit(folder):
    p=Path(folder)
    r=pd.read_csv(p/'runs.csv'); t=pd.read_csv(p/'runs_truth_hidden.csv')
    d=pd.read_csv(p/'designs.csv'); f=np.load(p/'freq_Hz.npy')
    s=np.load(p/'spectra_measured_dB.npy',mmap_mode='r')
    assert len(r)==len(t)==len(s)
    assert np.array_equal(r.run_id.to_numpy(),np.arange(len(r)))
    assert not r.duplicated(['design_id','cond_id']).any()
    assert r.data_origin.eq('physics_synthetic').all()
    assert d.motor_Ke_nom.nunique()==d.motor_R20_nom.nunique()==1
    assert r.lab.eq('LabA').all()
    assert (t.W_source_screen_W<t.P_shaft_W).all()
    assert (t.Q_true_m3h/3600*t.dP_true_Pa<=t.P_shaft_W).all()
    assert (t.P_shaft_W<=t.P_el_true_W*(1+1e-9)).all()
    err=[]
    for i in range(0,len(r),128):
        L=s[i:i+128].astype(float)
        assert np.isfinite(L).all()
        calc=10*np.log10(np.sum(10**((L+a_weight_db(f))/10),axis=1))
        err.extend(calc-r.OASPL_dBA.iloc[i:i+128].to_numpy())
    assert np.max(np.abs(err))<1e-3
    counts=r.groupby('design_id').size()
    print('rows:',len(r),'designs:',len(d),'conditions per design:',sorted(counts.unique().tolist()),'uniform:',counts.nunique()==1)
    print('OASPL reconstruction max abs error dB:',np.max(np.abs(err)))
    print('max acoustic/shaft ratio:',(t.W_source_screen_W/t.P_shaft_W).max())
    print('detected fraction:',r.BPF_tone_detected.mean())
    z=r.merge(t,on='run_id').merge(d[['design_id','b2_mm','D1_D2','beta2_deg','tongue_gap_ratio','evap_thk_mm']],on='design_id')
    z=z[(z.cond_group=='C1_VENT_REC_COLD')&(z.blower_level==8)]
    print('reference condition statistics:')
    print(z[['rpm_meas','Q_meas_m3h','dP_fan_total_meas_Pa','OASPL_dBA','BPF_prominence_dB','BPF_source_Lw_dB','wake_correction_dB']].agg(['min','median','max']).to_string())
    print('reference tone estimation error (detected only):')
    print((z.BPF_tone_SPL_dB-z.BPF_tone_expected_SPL_dB).describe().to_string())
    print('reference Pearson (descriptive only):')
    print(z[['b2_mm','D1_D2','beta2_deg','tongue_gap_ratio','evap_thk_mm','OASPL_dBA','BPF_prominence_dB','BPF_source_Lw_dB']].corr().iloc[:5,-3:].to_string())
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('folder');audit(ap.parse_args().folder)
