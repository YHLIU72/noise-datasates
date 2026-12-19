"""Fair grouped V7 baseline (review P0-05), extended from Appendix D.

Use the V7 main library only.  Adds deterministic-band bands target and
tone/wideband/order-aligned diagnostics for line targets.  Diagnostic only:
ML results must never be used to tune physical closure coefficients.
"""
from pathlib import Path
import argparse, json, sys, warnings
import numpy as np
import pandas as pd
_ROOT = Path(__file__).resolve().parents[1]
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))
from src.v51.configs.platform import CONDITIONS
from sklearn.compose import TransformedTargetRegressor
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
from sklearn.neural_network import MLPRegressor
from sklearn.linear_model import Ridge
from sklearn.ensemble import RandomForestRegressor, ExtraTreesRegressor
from sklearn.decomposition import PCA
from sklearn.model_selection import GroupShuffleSplit
from sklearn.exceptions import ConvergenceWarning

DESIGN=['b2_mm','D1_D2','beta2_deg','tongue_gap_ratio','evap_thk_mm']
OBS=['rpm_meas','Q_meas_m3h','dP_fan_total_meas_Pa','dP_fan_static_meas_Pa','I_meas_A','V_motor_meas_V','P_elec_W','T_amb_C']
BANDS=['25','31.5','40','50','63','80','100','125','160','200','250','315','400','500','630','800','1000','1250','1600','2000','2500','3150','4000','5000','6300','8000']
BANDS_DET=BANDS[:20]  # nominal 25..2000 Hz; upper edge 2244.9 Hz < 2500 Hz


def nominal_voltage_by_cond():
    """Public nominal control voltage by cond_id (V51 DOE), rounded as the command."""
    out = {int(c['cond_id']): round(float(c['V_set']), 3) for c in CONDITIONS}
    if len(out) != 30:
        raise ValueError('expected 30 nominal conditions')
    return out


def features(R,D,task,nominal_command_voltage=False):
    if D.design_id.duplicated().any(): raise ValueError('duplicate design IDs')
    M=R.join(D.set_index('design_id')[DESIGN],on='design_id',validate='m:1')
    if not M['mode'].isin(['VENT','FOOT','DEF']).all() or not M['intake'].isin(['REC','FRE']).all(): raise ValueError('unknown condition category')
    # reference one-hot, no arbitrary ordering of categorical mode
    M=M.assign(FOOT=(M['mode']=='FOOT').astype(float),DEF=(M['mode']=='DEF').astype(float),FRE=(M['intake']=='FRE').astype(float))
    if nominal_command_voltage:
        nom = nominal_voltage_by_cond()
        v = M['cond_id'].astype(int).map(nom).astype(float)
        if v.isna().any(): raise ValueError('unmapped cond_id for nominal command voltage')
        M = M.assign(V_supply_command_V=v)
    cols=DESIGN+['blend_door','blower_level','V_supply_command_V','FOOT','DEF','FRE']+(OBS if task=='T1' else [])
    X=M[cols].to_numpy(float)
    if not np.isfinite(X).all(): raise ValueError('nonfinite feature')
    return X,cols


def y2d(y):
    y=np.asarray(y,float); return y[:,None] if y.ndim==1 else y


def target_rank_diagnostics(Ytr, seed=2026):
    """Effective rank / participation ratio and PCA oracle reconstruction on a test set."""
    Ytr = y2d(Ytr)
    if Ytr.shape[1] == 1:
        return {'n_targets': 1, 'r_eff': 1.0, 'r_PR': 1.0,
                'pca_cumvar': {'1': 1.0}, 'pca_oracle_mae_dB': {}}
    xs = StandardScaler().fit_transform(Ytr)
    s = np.linalg.svd(xs - xs.mean(axis=0), compute_uv=False)
    e = s ** 2
    denom = float(np.sum(e ** 2))
    r_eff = float((np.sum(e) ** 2) / denom) if denom > 0 else 0.0
    cum = np.cumsum(e) / max(float(np.sum(e)), 1e-300)
    out = {'n_targets': int(Ytr.shape[1]), 'r_eff': r_eff, 'r_PR': r_eff,
           'pca_cumvar': {}}
    for k in (8, 16, 32, 64, 90, 99):
        if k >= len(cum):
            out['pca_cumvar'][str(k)] = 1.0
        else:
            out['pca_cumvar'][str(k)] = float(cum[k - 1])
    return out


def pca_oracle_scores(Ytr, Yte):
    """Oracle reconstruction error (dB MAE) at fixed PCA dimensions K."""
    Ytr = y2d(Ytr); Yte = y2d(Yte)
    if Ytr.shape[1] == 1:
        return {}
    ys = StandardScaler().fit(Ytr)
    Ztr = ys.transform(Ytr); Zte = ys.transform(Yte)
    out = {}
    for k in (8, 16, 32, 64, 128):
        kk = int(min(k, Ztr.shape[0], Ztr.shape[1]))
        p = PCA(n_components=kk, random_state=2026)
        p.fit(Ztr)
        rec = ys.inverse_transform(p.inverse_transform(p.transform(Zte)))
        out[str(k)] = {'effective_k': kk,
                       'explained_variance_train': float(p.explained_variance_ratio_.sum()),
                       'oracle_test_mae_dB': float(np.mean(np.abs(rec - Yte)))}
    return out


def groups_for(R,policy):
    if policy=='fixed':
        yield 'fixed',*(np.flatnonzero(R.split.astype(str)==k) for k in ['train','val','test'])
        return
    if policy in ('impeller','base','condition'):
        key={'impeller':'impeller_id','base':'base_id','condition':'cond_group'}[policy]
        for value in sorted(R[key].astype(str).unique()):
            te=np.flatnonzero(R[key].astype(str)==value); pool=np.flatnonzero(R[key].astype(str)!=value)
            # held-out dimension also used to tune within training pool
            i,j=next(GroupShuffleSplit(n_splits=1,test_size=.22,random_state=2026).split(pool,groups=R.iloc[pool][key]))
            yield f'{policy}_{value}',pool[i],pool[j],te
        return
    if policy=='joint':
        for wheel in ('I01','I07','I13'):
            for base in ('B3','B5','B8'):
                wm=R.impeller_id.astype(str)==wheel; bm=R.base_id.astype(str)==base
                te=np.flatnonzero(wm&bm); pool=np.flatnonzero(~wm&~bm)
                if not len(te): continue
                i,j=next(GroupShuffleSplit(n_splits=1,test_size=.22,random_state=2026).split(pool,groups=R.iloc[pool].impeller_id))
                yield f'joint_{wheel}_{base}',pool[i],pool[j],te
        return
    raise ValueError(policy)


def check_split(R,tr,va,te,policy):
    if min(len(tr),len(va),len(te))==0 or len(set(tr)&set(va)) or len(set(tr)&set(te)) or len(set(va)&set(te)): raise ValueError('empty or overlapping split')
    # For condition holdout, assembly reuse is intentional: this is NOT structural generalization.
    if policy!='condition':
        for key in ('design_id','assembly_hash'):
            g=[set(R.iloc[k][key].astype(str)) for k in (tr,va,te)]
            if g[0]&g[1] or g[0]&g[2] or g[1]&g[2]: raise ValueError('group leakage: '+key)


def regressor(kind,param,seed):
    if kind=='ridge': base=make_pipeline(StandardScaler(),Ridge(alpha=float(param)))
    elif kind=='mlp': base=make_pipeline(StandardScaler(),MLPRegressor(hidden_layer_sizes=tuple(param),activation='relu',solver='adam',alpha=1e-4,learning_rate_init=1e-3,max_iter=1500,early_stopping=False,random_state=seed))
    elif kind=='rf': base=RandomForestRegressor(n_estimators=160,min_samples_leaf=int(param),n_jobs=2,random_state=seed)
    elif kind=='extra': base=ExtraTreesRegressor(n_estimators=160,min_samples_leaf=int(param),n_jobs=2,random_state=seed)
    else: raise ValueError(kind)
    return TransformedTargetRegressor(regressor=base,transformer=StandardScaler())


def fit_predict(kind,param,X,Y,tr,te,seed,pca_dim=None):
    ytr=Y[tr]; pca=None
    if pca_dim is not None:
        k=min(pca_dim,len(tr)-1,Y.shape[1]); pca=PCA(n_components=k,random_state=seed); ytr=pca.fit_transform(ytr)
    m=regressor(kind,param,seed)
    with warnings.catch_warnings(record=True) as warns:
        warnings.simplefilter('always',ConvergenceWarning)
        m.fit(X[tr],ytr[:,0] if ytr.shape[1]==1 else ytr)
    pred=y2d(m.predict(X[te])); est=m.regressor_[-1] if hasattr(m.regressor_,'steps') else m.regressor_
    diag={'convergence_warnings':sum(issubclass(w.category,ConvergenceWarning) for w in warns),'n_iter':np.asarray(est.n_iter_).tolist() if getattr(est,'n_iter_',None) is not None else None}
    if pca is not None:
        pred=pca.inverse_transform(pred)
        oracle=pca.inverse_transform(pca.transform(Y[te]))
        diag.update(pca_dim=int(pca.n_components_),pca_train_explained_variance=float(pca.explained_variance_ratio_.sum()),pca_oracle_test_mae_dB=float(np.mean(abs(oracle-Y[te]))))
    if not np.isfinite(pred).all(): raise ValueError('nonfinite prediction')
    return pred,diag


def metrics(Y,P,R,f=None):
    E=np.abs(Y-P); row=E.mean(axis=1)
    out={'mae_dB':float(E.mean()),'rmse_dB':float(np.sqrt(np.mean((Y-P)**2))),'design_macro_mae_dB':float(pd.DataFrame({'d':R.design_id.to_numpy(),'e':row}).groupby('d').e.mean().mean())}
    if f is not None:
        def dbsum(L):
            v=L.max(axis=1); return v+10*np.log10(np.sum(10**((L-v[:,None])/10),axis=1))
        out['reconstructed_oaspl_mae_dB']=float(np.mean(abs(dbsum(Y)-dbsum(P))))
        # This metric is explicitly CONDITIONAL on observed rpm (not a blind T2 predictor).
        # Include all valid W1 windows; peak error only among observed positive detector rows.
        errors=[]; peak=[]; hit=[]; off_sum=0.; off_n=0
        for i,r in enumerate(R.itertuples(index=False)):
            fb=38*float(r.rpm_meas)/60
            centers=fb*np.arange(1,7); off=np.ones(len(f),bool)
            for c in centers: off &= abs(f-c)>max(8,.015*c)
            off_sum+=E[i,off].sum(); off_n+=off.sum()
            lo,hi=.985*fb,1.015*fb
            if lo<f[0]-2 or hi>f[-1]+2: continue
            w=np.maximum(0,np.minimum(f+2,hi)-np.maximum(f-2,lo))/4
            a=float(w@10**(Y[i]/10)); b=float(w@10**(P[i]/10))
            errors.append(abs(10*np.log10(max(a,1e-300)/max(b,1e-300))))
            detected=str(getattr(r,'BPF_tone_detected','')).lower() in ('true','1','1.0')
            win=(f>=.95*fb)&(f<=1.05*fb)
            if detected and win.any():
                yt=f[win][Y[i,win].argmax()]; yp=f[win][P[i,win].argmax()]
                peak.append(abs(yt-yp)); hit.append(abs(yt-yp)<=4)
        # fixed-Hz overall error is E.mean(); add tone-window vs wideband and
        # order-aligned errors around harmonics 1..6 using observed rpm.
        tone_mae = []; wide_mae = []; order_mae = {k: [] for k in range(1, 7)}
        for i, r in enumerate(R.itertuples(index=False)):
            fb = 38 * float(r.rpm_meas) / 60.0
            tone = np.zeros(len(f), bool)
            for k in range(1, 7):
                w = np.abs(f - k * fb) <= max(8.0, 0.015 * k * fb)
                tone |= w
                if w.any():
                    order_mae[k].append(float(np.mean(E[i, w])))
            wide = ~tone
            if tone.any():
                tone_mae.append(float(np.mean(E[i, tone])))
            if wide.any():
                wide_mae.append(float(np.mean(E[i, wide])))
        out.update(off_tone_mae_dB=float(off_sum/off_n) if off_n else None,
                   tone_window_mae_dB=float(np.mean(tone_mae)) if tone_mae else None,
                   wideband_nontone_mae_dB=float(np.mean(wide_mae)) if wide_mae else None,
                   order_aligned_mae_dB={str(k): (float(np.mean(v)) if v else None) for k, v in order_mae.items()},
                   w1_conditional_mae_dB=float(np.mean(errors)) if errors else None,
                   w1_count=len(errors),
                   peak_conditional_median_Hz=float(np.median(peak)) if peak else None,
                   peak_within_one_bin_fraction=float(np.mean(hit)) if hit else None,
                   peak_detected_count=len(peak))
    return out


def run(R,X,Y,policy,seeds,f=None,models_include=None):
    Y=y2d(Y); output=[]
    if not np.isfinite(Y).all(): raise ValueError('target has missing values; define censoring protocol first')
    models={'ridge':[.1,1.,10.],'mlp':[(64,64),(128,128,128),(256,256)],'rf':[1,3,5],'extra':[1,3,5]}
    if Y.shape[1]>1: models.update({'pca_ridge':[.1,1.,10.],'pca_mlp':[(64,64),(128,128)]})
    if models_include is not None:
        unknown=[m for m in models_include if m not in models]
        if unknown: raise ValueError('unknown/inapplicable models for this target: '+str(unknown))
        models={k:v for k,v in models.items() if k in models_include}
    for fold,tr,va,te in groups_for(R,policy):
        check_split(R,tr,va,te,policy)
        rank_diag = target_rank_diagnostics(Y[tr])
        oracle = pca_oracle_scores(Y[tr], Y[te]) if Y.shape[1] > 1 else {}
        for name,params in models.items():
            k=name.removeprefix('pca_'); dims=([8,16] if Y.shape[1]<=26 else [16,32,64]) if name.startswith('pca_') else [None]
            candidates=[]
            for param in params:
                for dim in dims:
                    v=[]; d=[]
                    for seed in seeds:
                        p,diag=fit_predict(k,param,X,Y,tr,va,seed,dim)
                        v.append(float(np.mean(abs(p-Y[va])))); d.append(diag)
                    candidates.append((float(np.mean(v)),param,dim,d))
            val,param,dim,train_diag=min(candidates,key=lambda z:z[0])
            # Locked hyperparameters; refit on TRAIN+VAL only, then evaluate once on test.
            for seed in seeds:
                p,diag=fit_predict(k,param,X,Y,np.r_[tr,va],te,seed,dim)
                output.append(dict(fold=fold,model=name,seed=seed,param=param,pca_dim=dim,val_mae_dB=val,n_train=len(tr),n_val=len(va),n_test=len(te),test_metrics=metrics(Y[te],p,R.iloc[te],f),fit_diagnostic=diag,target_rank_diagnostics=rank_diag,pca_oracle_test=oracle,selection_diagnostics=[dict(val_mae_dB=c[0],param=c[1],pca_dim=c[2],fit_diagnostic=c[3]) for c in candidates]))
    return output


def main():
    p=argparse.ArgumentParser(); p.add_argument('--lib',type=Path,required=True); p.add_argument('--out',type=Path,required=True); p.add_argument('--task',choices=['T1','T2'],default='T2'); p.add_argument('--target',choices=['det_level','full_level','bands','bands_det','line'],default='det_level'); p.add_argument('--policy',choices=['fixed','impeller','base','joint','condition'],default='fixed'); p.add_argument('--seeds',type=int,nargs='+',default=[2026,2027,2028]); p.add_argument('--models',nargs='+',default=None,help='optional subset of model names (e.g. for 621-output line pilots without tree models)'); p.add_argument('--nominal-command-voltage',action='store_true',dest='nominal_command_voltage',help='replace per-run jittered V_supply_command_V with nominal V_set by cond_id (public V51 CONDITIONS); use for leakage-free T2 audit'); a=p.parse_args()
    if a.out.exists(): raise FileExistsError(a.out)
    R=pd.read_csv(a.lib/'runs.csv'); D=pd.read_csv(a.lib/'designs.csv'); X,cols=features(R,D,a.task,a.nominal_command_voltage); f=None
    if a.target=='line':
        fr=np.load(a.lib/'freq_Hz.npy'); S=np.load(a.lib/'spectra_observed_dB.npy',mmap_mode='r'); mask=np.load(a.lib/'validity_mask.npy',mmap_mode='r'); sel=(fr>=20)&(fr<=2500)
        if S.shape!=(len(R),len(fr)) or mask.shape!=S.shape or not np.all((mask[:,sel]&7)==1): raise ValueError('spectrum/mask mismatch')
        Y=np.asarray(S[:,sel],float); f=fr[sel]
    elif a.target=='bands': Y=R[[f'TO_IEC_{x}Hz' for x in BANDS]].to_numpy(float)
    elif a.target=='bands_det': Y=R[[f'TO_IEC_{x}Hz' for x in BANDS_DET]].to_numpy(float)
    else: Y=R[['OASPL_deterministic_dBA' if a.target=='det_level' else 'OASPL_dBA']].to_numpy(float)
    result=run(R,X,Y,a.policy,a.seeds,f,models_include=(set(a.models) if a.models else None))
    a.out.parent.mkdir(parents=True,exist_ok=True)
    a.out.write_text(json.dumps({'task':a.task,'target':a.target,'policy':a.policy,'features':cols,'command_voltage_policy':('nominal_by_cond_id' if a.nominal_command_voltage else 'v_supply_command_as_written_legacy'),'command_voltage_source':('src.v51.configs.platform.CONDITIONS[cond_id].V_set rounded to 3 decimals' if a.nominal_command_voltage else 'runs.csv V_supply_command_V (V7.0 legacy: includes per-run latent voltage jitter)'),'models_included':(a.models if a.models else 'ALL_APPLICABLE'),'seeds':a.seeds,'note':'synthetic candidate diagnostic only; bands/bands_det are observed IEC band levels; line is observed 20-2500 Hz 4 Hz levels; conditional peak/W1 metrics use observed rpm; no physics tuning','rows':result},ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')

if __name__=='__main__': main()
