#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""HVAC NPZ database audit. No training of proposed neural networks; no input mutations."""
import argparse
import hashlib
import io
import itertools
import json
import math
import sys
import traceback
import zipfile
from pathlib import Path, PurePosixPath

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.ndimage import median_filter
from scipy.spatial.distance import cdist, jensenshannon
from sklearn.decomposition import PCA
from sklearn.linear_model import Ridge
from sklearn.preprocessing import StandardScaler

P02 = (20e-6)**2
F = np.arange(20., 10000.1, 4.)
J = len(F)
EDGES = np.r_[F[0], (F[1:] + F[:-1])/2, F[-1]]
WIDTH = np.diff(EDGES)
OPS = ['rpm','Pin_Pa','Q_m3s','dp_fan_total_Pa','dp_core_Pa','dp_other_incl_exit_Pa','Pshaft_W','eta_total','phi','residual_Pa','dR_dQ_Pa_s_m3']
GEO = ['D_imp_mm','B_imp_mm','Z_blade','uneven_mod_rad','tongue_gap_over_D','H_evap_mm','fin_pitch_mm']
KEYS = ['unit','mode','speed_bin','pressure_bin']
MODES = ['face','face_foot','foot','defrost']
REQUIRED = ['sample_keys','operating']
OPTIONAL = {'mic_voltage_v2_nb':(J,), 'mic_equiv_p2_nb':(J,), 'report_p2_nb':(J,), 'device_component_report_p2_nb':(8,J), 'device_report_p2_nb':(J,), 'background_report_p2_nb':(J,), 'mic_noise_report_p2_nb':(J,), 'adc_report_p2_nb':(J,), 'instrument_report_p2_nb':(J,), 'spec_nb_Z_db':(J,), 'spec_nb_A_db':(J,), 'spec_oct_window_Z_db':(27,), 'spec_oct_window_A_db':(27,), 'spec_oct_full_Z_db':(27,), 'spec_oct_full_A_db':(27,), 'device_oct_window_Z_db':(27,), 'instrument_oct_window_Z_db':(27,), 'device_to_instrument_delta_oct_Z_db':(27,), 'oaspl_20_10000_db_ZA':(2,), 'level_closure_relative_ZA_and_octave':(4,)}


def db(e):
    return 10*np.log10(np.maximum(np.asarray(e), 1e-30)/P02)


def aw(f):
    f2 = np.asarray(f)**2
    r = 12194.217**2 * f2**2 / ((f2+20.598997**2)*np.sqrt((f2+107.65265**2)*(f2+737.86223**2))*(f2+12194.217**2))
    f0=1000.**2
    r0=12194.217**2*f0**2/((f0+20.598997**2)*np.sqrt((f0+107.65265**2)*(f0+737.86223**2))*(f0+12194.217**2))
    return 20*np.log10(r/r0)


AWEIGHT = 10**(aw(F)/10)


def bands(centers):
    c = np.asarray(centers, dtype=float)
    lo, hi = c*10**(-.05), c*10**(.05)
    w = np.maximum(0., np.minimum(hi[:,None],EDGES[None,1:])-np.maximum(lo[:,None],EDGES[None,:-1]))/WIDTH
    return w, lo, hi


def metrics(e, w):
    e=np.asarray(e,dtype=float)
    return {'spec_nb_Z_db':db(e),'spec_nb_A_db':db(e*AWEIGHT),
            'spec_oct_window_Z_db':db(e@w.T),'spec_oct_window_A_db':db((e*AWEIGHT)@w.T),
            'oaspl_20_10000_db_ZA':np.column_stack([db(e.sum(1)),db(e@AWEIGHT)])}


def as_id(x):
    s=str(x)
    if s.startswith('unit_'): s=s[5:]
    try: return str(int(s))
    except (ValueError,TypeError): return s


def names(x, default):
    if x is None: return default
    if not isinstance(x,list) or not all(isinstance(a,str) for a in x):
        raise ValueError('manifest field list must contain strings; inspect manifest / adjust adapter')
    if len(set(x)) != len(x): raise ValueError('duplicate manifest field name')
    return x


class Source:
    def __init__(self, path):
        self.path=Path(path); self.z=None
        if self.path.is_dir():
            self.items=[p.relative_to(self.path).as_posix() for p in self.path.rglob('*') if p.is_file()]
        elif zipfile.is_zipfile(self.path):
            self.z=zipfile.ZipFile(self.path); self.items=[n for n in self.z.namelist() if not n.endswith('/')]
        else: raise ValueError('input must be an NPZ directory or ZIP archive')
        if len(self.items)!=len(set(self.items)): raise ValueError('duplicate ZIP member names')
        m=[n for n in self.items if PurePosixPath(n).name=='manifest.json']
        if len(m)!=1: raise ValueError(f'expected exactly one manifest.json, found {len(m)}')
        self.manifest_path=m[0]
        self.manifest=json.loads(self.read(m[0]).decode('utf-8-sig'))
    def read(self,n):
        return self.z.read(n) if self.z else (self.path/n).read_bytes()
    def resolve(self,n):
        n=str(n).replace('\\','/')
        rel=str(PurePosixPath(self.manifest_path).parent/n)
        for candidate in [rel,n]:
            if candidate in self.items: return candidate
        hits=[p for p in self.items if PurePosixPath(p).name==PurePosixPath(n).name]
        if len(hits)!=1: raise ValueError(f'file {n}: {len(hits)} basename matches')
        return hits[0]
    def close(self):
        if self.z: self.z.close()


class Audit:
    def __init__(self,out,args):
        self.out=Path(out); self.out.mkdir(parents=True,exist_ok=True)
        self.fig=self.out/'figures'; self.fig.mkdir(exist_ok=True)
        self.args=args; self.issues=[]; self.tables={}; self.sections=[]
    def issue(self,level,check,detail):
        self.issues.append(dict(level=level,check=check,detail=str(detail)))
    def table(self,name,rows):
        df=rows if isinstance(rows,pd.DataFrame) else pd.DataFrame(rows)
        self.tables[name]=df; df.to_csv(self.out/(name+'.csv'),index=False,encoding='utf-8-sig'); return df
    def plot(self,name):
        plt.tight_layout(); plt.savefig(self.fig/(name+'.png'),dpi=160,bbox_inches='tight'); plt.close()
    def note(self,title,text): self.sections.append((title,text))
    def report(self):
        self.table('00_issues',pd.DataFrame(self.issues,columns=['level','check','detail']))
        counts=pd.Series([x['level'] for x in self.issues],dtype=str).value_counts().to_dict()
        lines=['# HVAC 数据库研究适用性审查','',f'输入：`{self.args.input}`','',
               f'诊断计数：BLOCK={counts.get("BLOCK",0)}；WARN={counts.get("WARN",0)}；INFO={counts.get("INFO",0)}。',
               'BLOCK 表示不能直接按当前方案开展完整研究；WARN 为需人工核实的问题；INFO 为记录。',
               '本程序不能认证数据是否来自实际麦克风测量，也不能证明创新性、预测精度或声源因果关系。','']
        if counts.get('BLOCK',0): lines+=['**结论：存在阻断项，先核查 00_issues.csv。**','']
        else: lines+=['**结论：未发现已实施硬检查的阻断项；研究适用性仍须结合后面的证据判断。**','']
        for title,body in self.sections: lines += ['## '+title,'',body,'']
        lines+=['## 问题列表','']
        for row in self.issues[:80]: lines.append(f'- [{row["level"]}] {row["check"]}: {row["detail"]}')
        if len(self.issues)>80: lines.append('- 其余详见 00_issues.csv。')
        lines+=['','## 输出文件','']+[f'- [{n}.csv]({n}.csv)' for n in sorted(self.tables)]
        lines+=['','## 图表','']+[f'![{p.stem}](figures/{p.name})' for p in sorted(self.fig.glob('*.png'))]
        (self.out/'REPORT.md').write_text('\n'.join(lines),encoding='utf-8')
        (self.out/'run_config.json').write_text(json.dumps(vars(self.args),ensure_ascii=False,indent=2),encoding='utf-8')


def geometry(model, fields):
    g=model.get('geometry')
    if isinstance(g,dict): return [float(g[k]) for k in GEO]
    if not isinstance(g,list) or len(g)!=len(fields): raise ValueError('geometry missing or incorrect length')
    return [float(g[fields.index(k)]) for k in GEO]


def load(a):
    s=Source(a.args.input)
    manifest=s.manifest
    try:
        (a.out/'manifest_snapshot.json').write_bytes(s.read(s.manifest_path))
        source_tags=' '.join(str(manifest.get(k,'')) for k in ['source','data_source','data_type','provenance','description']).lower()
        if any(x in source_tags for x in ['synthetic','simulation','simulated','合成','仿真']): a.issue('WARN','provenance_marker','Manifest contains a synthetic/simulation marker; verify source records and do not report as measured without evidence')
        a.note('数据来源与口径','输入清单已原样保存为 manifest_snapshot.json。原字段说明明确为合成库；如果新数据为实测，需另有原始记录、仪器校准、采样/窗函数、测点及样机记录。程序仅检验数组及其关系，不能以谱形或闭合误差认证来源。')
        op=names(manifest.get('operating_fields'),OPS); gf=names(manifest.get('geometry_fields'),GEO)
        if not all(x in op for x in OPS[:3]) or not all(x in gf for x in GEO): raise ValueError('required operating/geometry fields missing')
        modes=manifest.get('mode_names',MODES)
        if not isinstance(modes,list) or len(modes)!=4: raise ValueError('expected exactly four mode names')
        if list(modes)!=MODES: a.issue('WARN','mode_names',f'actual order/names {modes}; mode codes interpreted as manifest order')
        grid=manifest.get('grid',{})
        # The file contract explicitly supplies this fixed grid. Check recognized metadata keys, never silently change it.
        if isinstance(grid,dict):
            for key,expected in {'f_min_hz':20,'f_max_hz':10000,'df_hz':4,'fmin_hz':20,'fmax_hz':10000,'fmin':20,'fmax':10000,'df':4,'n_freq':2496,'n_bins':2496,'n_points':2496}.items():
                if key in grid and isinstance(grid[key],(int,float)) and not np.isclose(grid[key],expected): raise ValueError(f'grid {key}={grid[key]} conflicts with fixed grid {expected}')
        a.note('频率轴与积分假设','按字段说明固定使用 20–10000 Hz、4 Hz 间隔，首末格宽2 Hz。主谱字段为 Pa²/频率格，不再乘4 Hz。仅对已识别的清单频轴键自动检查；其他键或采集参数需人工核对。A计权按格中心近似计算。27个频带假设采用精确中心频率1000×10^(k/10)，k=-16…10（标称25 Hz至10 kHz），边界频带截断，不与full字段直接比较。若实测采用其他中心频率或滤波器，应调整计算定义。')
        models=manifest.get('models',[])
        if not isinstance(models,list) or not models: raise ValueError('manifest.models must be a nonempty list')
        rows=[]; spectra=[]; checks=[]; schemas=[]; files=set(); unit_ids=[]; bad=[]; hashes=[]
        w,_,_=bands(1000*10**(np.arange(-16,11)/10))
        for model in models:
            uid=as_id(model.get('unit','?')); unit_ids.append(uid)
            try:
                name=s.resolve(model['file'])
                if name in files: raise ValueError('same NPZ referenced twice')
                files.add(name)
                g=np.asarray(geometry(model,gf)); split=str(model.get('split','')).lower().strip(); split={'val':'validation','valid':'validation'}.get(split,split)
                if not np.isfinite(g).all() or np.any(g[[0,1,2,4,5,6]]<=0) or not np.isclose(g[2],round(g[2])) or g[3]<0: raise ValueError('invalid geometry')
                with np.load(io.BytesIO(s.read(name)),allow_pickle=False) as d:
                    for k in REQUIRED:
                        if k not in d: raise ValueError('missing '+k)
                    key=d['sample_keys']; operating=d['operating']
                    if key.ndim!=2 or key.shape[1]!=4 or not np.issubdtype(key.dtype,np.integer): raise ValueError('sample_keys must be integer N x 4')
                    n=len(key)
                    if operating.shape!=(n,len(op)): raise ValueError('operating shape inconsistent with manifest')
                    if any(as_id(x)!=uid for x in key[:,0]): raise ValueError('sample_keys unit differs from manifest unit')
                    for k in d.files:
                        try:
                            ar=d[k]; schemas.append({'unit':uid,'field':k,'shape':str(ar.shape),'dtype':str(ar.dtype),'nonfinite':int((~np.isfinite(ar)).sum()) if np.issubdtype(ar.dtype,np.number) else np.nan})
                            if k in OPTIONAL and ar.shape!=(n,*OPTIONAL[k]): a.issue('WARN','optional_shape',f'{uid}/{k}: {ar.shape} != {(n,*OPTIONAL[k])}')
                        except Exception as ex: a.issue('WARN','array_read',f'{uid}/{k}: {ex}')
                    if 'report_p2_nb' in d:
                        e=np.asarray(d['report_p2_nb'],dtype=float)
                    elif 'spec_nb_Z_db' in d:
                        e=P02*10**(np.asarray(d['spec_nb_Z_db'],dtype=float)/10)
                        a.issue('WARN','spectrum_fallback',f'{uid}: reconstructed Pa²/bin from dB; cannot independently verify narrowband conversion')
                    else: raise ValueError('no report_p2_nb or spec_nb_Z_db')
                    if e.shape!=(n,J): raise ValueError(f'expected spectrum shape {(n,J)}, got {e.shape}')
                    df=pd.DataFrame(operating,columns=op)
                    for k in OPS:
                        if k not in df: df[k]=np.nan
                    df=df[OPS].copy()
                    for i,k in enumerate(KEYS[1:],start=1): df[k]=key[:,i]
                    df['unit']=uid; df['split']=split; df['file']=name; df['row_in_file']=np.arange(n)
                    for k,v in zip(GEO,g): df[k]=v
                    valid=np.isfinite(e).all(1)&(e>=0).all(1)&(e.sum(1)>0)&np.isfinite(df[OPS[:3]].to_numpy()).all(1)&(df.rpm>0)&(df.Q_m3s>0)&df['mode'].between(0,len(modes)-1)&df.speed_bin.between(0,6)&df.pressure_bin.between(0,2)
                    df['valid']=valid
                    if (~valid).sum(): a.issue('BLOCK','invalid_rows',f'{uid}: {int((~valid).sum())}/{n}; excluded only from exploratory metrics')
                    expected=set(itertools.product(range(len(modes)),range(7),range(3)))
                    got=set(map(tuple,key[:,1:]))
                    if got!=expected or len(key)!=len(expected): a.issue('BLOCK','grid_coverage',f'{uid}: missing {len(expected-got)}, extra {len(got-expected)}, records {n}, expected {len(expected)}')
                    if model.get('accepted') is not None and isinstance(model['accepted'],(int,float)) and model['accepted']!=n: a.issue('WARN','manifest_accepted',f'{uid}: {model["accepted"]} != {n}')
                    if valid.any():
                        idx=np.flatnonzero(valid); mm=metrics(e[idx],w)
                        for k,v in mm.items():
                            if k not in d or d[k].shape!=(n,*v.shape[1:]): continue
                            original=np.asarray(d[k][idx],dtype=float); dif=original-v; finite=np.isfinite(dif); ad=np.abs(dif[finite])
                            if not ad.size: a.issue('WARN','label_nonfinite',f'{uid}/{k}: no finite comparable label values')
                            if ad.size:
                                checks.append({'unit':uid,'field':k,'kind':'dB_difference','count':ad.size,'nonfinite':int((~finite).sum()),'mae':float(ad.mean()),'p95':float(np.quantile(ad,.95)),'max':float(ad.max())})
                        if all(k in d and d[k].shape==(n,J) for k in ['device_report_p2_nb','background_report_p2_nb','instrument_report_p2_nb']):
                            total=sum(np.asarray(d[k][idx],float) for k in ['device_report_p2_nb','background_report_p2_nb','instrument_report_p2_nb'])
                            diff=np.abs((total-e[idx]).sum(1))/e[idx].sum(1)
                            absdiff=np.abs(total-e[idx]).sum(1)/e[idx].sum(1)
                            if np.isfinite(absdiff).all(): checks.append({'unit':uid,'field':'optional_component_sum','kind':'relative_L1','count':len(idx),'nonfinite':0,'mae':float(absdiff.mean()),'p95':float(np.quantile(absdiff,.95)),'max':float(absdiff.max())})
                    for i in range(n): hashes.append(hashlib.sha256(np.ascontiguousarray(e[i],dtype='<f8').tobytes()).hexdigest())
                    rows.append(df); spectra.append(e)
            except Exception as ex:
                a.issue('BLOCK','unit_read',f'{uid}: {type(ex).__name__}: {ex}'); bad.append(uid)
        if len(set(unit_ids))!=len(unit_ids): a.issue('BLOCK','manifest_duplicate_unit','Duplicate unit IDs')
        orphan=[p for p in s.items if p.lower().endswith('.npz') and p not in files]
        if orphan: a.issue('WARN','orphan_npz',str(orphan[:20])+f' (total {len(orphan)})')
        a.table('01_array_inventory',schemas); c=a.table('02_acoustic_consistency',checks)
        if len(c):
            for k,t in c.groupby('field'):
                if k=='optional_component_sum':
                    if t['max'].max()>.01: a.issue('WARN','component_closure',f'{k}: max relative L1={t["max"].max():.4g}; only relevant if components intended additive')
                    continue
                tol=a.args.closure_tol if 'oct' not in k else a.args.oct_tol
                if (t['max']>tol).any() or (t.nonfinite>0).any():
                    a.issue('WARN','label_mismatch',f'{k}: max abs difference {t["max"].max():.3f} dB, screening tolerance {tol}; verify bin/window/weighting/floor conventions before training')
        if not rows: raise ValueError('no readable units')
        df=pd.concat(rows,ignore_index=True); e=np.concatenate(spectra); df['spectrum_hash']=hashes
        dup=df.duplicated(KEYS,keep=False)
        if dup.any(): a.issue('BLOCK','duplicate_condition',f'{dup.sum()} rows with duplicate sample keys; true replicates need explicit replicate_id')
        hd=df.duplicated('spectrum_hash',keep=False)&df.valid
        if hd.any(): a.issue('WARN','duplicate_spectra',f'{hd.sum()} valid rows with bit-identical spectra; inspect possible copy or repeated source')
        a.table('03_duplicate_rows',df.loc[dup|hd,KEYS+['split','file','row_in_file','spectrum_hash']])
        if len(set(unit_ids))!=a.args.expected_units: a.issue('WARN','unit_count',f'manifest units {len(set(unit_ids))}, design target {a.args.expected_units}')
        if len(df)!=a.args.expected_units*84: a.issue('WARN','record_count',f'loaded {len(df)}, design target {a.args.expected_units*84}')
        return df,e,w
    finally: s.close()


def prepare(a,df,e,w):
    # Explicitly exclude invalid rows; duplicated keys block modeling rather than silently choose one.
    valid=df.valid.to_numpy(bool)
    clean=df.loc[valid].copy().reset_index(drop=True); y=e[valid]
    if not len(clean): raise ValueError('no valid rows')
    mm=metrics(y,w); clean['OA_Z']=mm['oaspl_20_10000_db_ZA'][:,0]; clean['OA_A']=mm['oaspl_20_10000_db_ZA'][:,1]
    clean['zero_bin_fraction']=(y==0).mean(1)
    if (clean.zero_bin_fraction>0).any(): a.issue('WARN','zero_bins',f'{int((clean.zero_bin_fraction>0).sum())} spectra contain zero bins; dB floor is numerical only, review censoring and noise floor')
    D=clean.D_imp_mm/1000; B=clean.B_imp_mm/1000; N=clean.rpm/60; U=np.pi*D*N; UQ=clean.Q_m3s/(np.pi*D*B)
    clean['U']=U; clean['UQ']=UQ; clean['fr']=N; clean['BPF']=N*clean.Z_blade; clean['phi_b']=UQ/U; clean['UQ_over_g']=UQ/(D*clean.tongue_gap_over_D); clean['UQ_over_D']=UQ/D
    clean['pressure_proxy']=2*clean.Pin_Pa/(a.args.rho*U**2); clean['B_over_D']=B/D; clean['H_over_D']=clean.H_evap_mm/clean.D_imp_mm; clean['fin_over_D']=clean.fin_pitch_mm/clean.D_imp_mm
    clean['p_hydraulic_W']=clean.Q_m3s*clean.dp_fan_total_Pa
    with np.errstate(divide='ignore',invalid='ignore'): clean['eta_recomputed']=clean.p_hydraulic_W/clean.Pshaft_W
    a.table('04_samples',clean.drop(columns='spectrum_hash'))
    units=clean.groupby('unit',sort=True).first().reset_index()
    units['n_valid']=units.unit.map(clean.groupby('unit').size())
    a.table('05_units',units[['unit','split','n_valid']+GEO]); a.table('06_coverage',clean.groupby(['unit','mode','speed_bin','pressure_bin']).size().rename('n').reset_index())
    a.table('07_feature_summary',clean[GEO+OPS+['U','UQ','BPF','phi_b','OA_Z','OA_A']].describe().T.reset_index(names='field'))
    a.table('08_geometry_summary',units[GEO].describe().T.reset_index(names='field'))
    a.table('09_geometry_correlations',units[GEO].corr(method='spearman').reset_index(names='field'))
    a.table('10_operating_correlations',clean[OPS+['U','UQ','phi_b','OA_Z','OA_A']].corr(method='spearman').reset_index(names='field'))
    anomalies=[]
    for _,t in clean.groupby(['mode','speed_bin','pressure_bin']):
        if len(t)<8:continue
        for k in ['OA_Z','OA_A','rpm','Q_m3s','Pin_Pa']:
            v=t[k].to_numpy();med=np.median(v);mad=np.median(np.abs(v-med))
            if mad<=0:continue
            r=.67448975*(v-med)/mad
            for j in np.flatnonzero(np.abs(r)>4):
                row=t.iloc[j]; anomalies.append(dict(unit=row.unit,mode=row['mode'],speed_bin=row.speed_bin,pressure_bin=row.pressure_bin,field=k,value=v[j],group_median=med,robust_z=r[j]))
    a.table('10b_outlier_screen',pd.DataFrame(anomalies,columns=['unit','mode','speed_bin','pressure_bin','field','value','group_median','robust_z']))
    a.note('异常值筛查','10b_outlier_screen.csv 是按相同模式/转速档/压力档跨总成的MAD筛查（|robust z|>4），不是删值规则。几何差异本身可能产生合法异常值；MAD=0的组不做该项筛查。')
    # Feature range anomalies are not automatic evidence of invalid measurements.
    for k in ['eta_total','eta_recomputed']:
        x=clean[k]; n=int(((x<0)|(x>1.05)|np.isinf(x)).sum())
        if n: a.issue('WARN','efficiency_range',f'{k}: {n} outside [0,1.05]; verify measurement and definitions')
    if (clean.Pshaft_W<=0).any(): a.issue('WARN','shaft_power','Nonpositive recorded shaft power; verify units/availability')
    if (clean.dp_fan_total_Pa<=0).any(): a.issue('WARN','fan_pressure','Nonpositive recorded fan total pressure rise; verify sign convention')
    ok=np.isfinite(clean.eta_total)&np.isfinite(clean.eta_recomputed)
    if ok.any():
        d=np.abs(clean.loc[ok,'eta_total']-clean.loc[ok,'eta_recomputed'])
        a.table('11_efficiency_check',pd.DataFrame({'unit':clean.loc[ok,'unit'],'row_in_file':clean.loc[ok,'row_in_file'],'eta_reported':clean.loc[ok,'eta_total'],'eta_recomputed':clean.loc[ok,'eta_recomputed'],'abs_error':d}))
        if (d>.05).any(): a.issue('WARN','efficiency_identity',f'{(d>.05).sum()} records differ by >0.05 (absolute); not a universal instrument tolerance')
    plt.figure(figsize=(10,4)); counts=units.groupby('Z_blade').size(); plt.bar(counts.index.astype(str),counts.values); plt.xlabel('Blade count');plt.ylabel('Unique units');a.plot('01_blade_count')
    plt.figure(figsize=(8,4)); clean.boxplot(column='OA_A',by='speed_bin',grid=False);plt.suptitle('');plt.title('A-weighted overall level by speed bin');plt.ylabel('dB(A)');a.plot('02_OA_by_speed')
    fig,ax=plt.subplots(figsize=(9,5)); L=db(y); q=np.quantile(L,[.1,.5,.9],axis=0);ax.fill_between(F,q[0],q[2],alpha=.25,label='P10–P90');ax.plot(F,q[1],label='Median');ax.set(xscale='log',xlabel='Frequency (Hz)',ylabel='Level (dB/bin)',title='All valid spectra (QC only)');ax.legend();a.plot('03_spectrum_envelope')
    gdup=units.duplicated(GEO,keep=False)
    if gdup.any(): a.issue('WARN','identical_geometry',f'{gdup.sum()} units with exactly identical seven geometry fields; verify specimen/platform groups; do not claim distinct designs without evidence')
    a.note('数据库完整性与结构样本',f'有效工况 {len(clean)} / {len(df)}，有效总成 ID {len(units)}，精确不同七维几何向量 {len(units[GEO].drop_duplicates())}。这些是数据层级计数，不等同于独立实测样机数。全库图表仅用于质量审计，不用于选择模型。')
    return clean,y,units


def splits(a,df,units):
    if df.duplicated(KEYS).any(): a.issue('BLOCK','split_blocked','duplicate condition keys prevent unambiguous research split'); return False
    if df.groupby('unit').split.nunique().max()>1: a.issue('BLOCK','split_leakage','unit appears in multiple split labels');return False
    unique=set(units.split)
    if unique=={''}:
        if len(units)<6: a.issue('BLOCK','split_small','need at least 6 units for exploratory grouped split');return False
        ids=np.random.default_rng(a.args.seed).permutation(units.unit.to_numpy()); nv=max(1,round(len(ids)/6)); nt=nv
        mp={u:'train' for u in ids}; mp.update({u:'validation' for u in ids[-(nv+nt):-nt]});mp.update({u:'test' for u in ids[-nt:]})
        df['split']=df.unit.map(mp);units['split']=units.unit.map(mp);a.issue('INFO','split_created','no manifest split; generated deterministic grouped split, saved without editing inputs')
    elif unique!={'train','validation','test'}:
        a.issue('BLOCK','split_invalid',f'found {sorted(unique)}; correct manifest or supply all blank splits for deterministic grouped split');return False
    a.table('12_split_assignments',units[['unit','split','n_valid']+GEO]); a.table('13_split_counts',df.groupby('split').agg(records=('unit','size'),units=('unit','nunique')).reset_index())
    x=units.groupby(GEO,dropna=False).split.nunique()
    if (x>1).any(): a.issue('WARN','geometry_overlap','identical seven-parameter vectors cross splits; check true independent specimen/platform groups')
    for h,t in df.groupby('spectrum_hash'):
        if t.split.nunique()>1:
            a.issue('BLOCK','spectrum_leakage','bit-identical spectra cross splits; modeling diagnostics skipped until provenance/duplication resolved');return False
    tr=units[units.split=='train']; va=units[units.split=='validation']; te=units[units.split=='test']
    if min(len(tr),len(va),len(te))<1 or len(tr)<2: a.issue('BLOCK','split_small','insufficient train/validation/test units');return False
    scaler=StandardScaler().fit(tr[GEO]); a.table('14_geometry_coverage',pd.DataFrame([dict(field=k,train_min=tr[k].min(),train_max=tr[k].max(),validation_outside=int(((va[k]<tr[k].min())|(va[k]>tr[k].max())).sum()),test_outside=int(((te[k]<tr[k].min())|(te[k]>tr[k].max())).sum())) for k in GEO]))
    oth=units[units.split!='train'].copy(); oth['nearest_train_distance']=cdist(scaler.transform(oth[GEO]),scaler.transform(tr[GEO])).min(1)
    a.table('15_geometry_distance',oth[['unit','split','nearest_train_distance']]); a.table('16_blade_split',pd.crosstab(units.Z_blade,units.split).reset_index())
    a.note('数据划分与泛化条件',f'训练 {len(tr)} 台、验证 {len(va)} 台、测试 {len(te)} 台。仅训练/验证数据参与后续探索；最终测试谱不参与模型、峰族、坐标或超参数选择。几何距离为训练集标准化欧氏距离，并不是可靠性保证。若多个样机属于同一平台，应另做平台级留出。')
    return True


def peak_audit(a,df,y):
    # Candidate family selection is never based on held-out test spectra.
    idx=np.flatnonzero(df.split.eq('train').to_numpy()); result=[]
    for i in idx:
        r=df.iloc[i]; N=r.fr; Z=int(r.Z_blade); L=db(y[i]/WIDTH) # density-equivalent level, not dB/bin
        candidates={k:f'{k}x_rot' for k in range(1,5)}
        for m in range(1,4):
            for off in [0,-2,-1,1,2]:
                k=m*Z+off
                label=f'{m}x_BPF'+(f'{off:+d}x_rot' if off else '')
                candidates.setdefault(k,label)
        centers={k:k*N for k in candidates}
        windows={k:max(2*4.,k*a.args.rpm_uncertainty/60) for k in candidates}
        for k,f0 in centers.items():
            tol=windows[k]; lo=f0-tol; hi=f0+tol
            rec=dict(unit=r.unit,mode=r['mode'],speed_bin=r.speed_bin,pressure_bin=r.pressure_bin,rpm=r.rpm,family=candidates[k],order=k,expected_hz=f0,tolerance_hz=tol,observable=lo>=F[0] and hi<=F[-1],overlap=False,detected=False,peak_hz=np.nan,peak_order=np.nan,peak_bpf_ratio=np.nan,offset_hz=np.nan,prominence_db=np.nan,window_level_db=np.nan,excess_level_db=np.nan)
            if not rec['observable']: result.append(rec);continue
            inside=np.abs(F-f0)<=tol
            overlap=any(kk!=k and abs(ff-f0)<=tol+windows[kk] for kk,ff in centers.items())
            rec['overlap']=overlap
            bg=(np.abs(F-f0)>=2*tol)&(np.abs(F-f0)<=5*tol)
            for kk,ff in centers.items(): bg &= np.abs(F-ff)>windows[kk]
            if inside.any(): rec['window_level_db']=float(db(y[i,inside].sum()))
            if overlap or bg.sum()<4 or not inside.any(): result.append(rec);continue
            inds=np.flatnonzero(inside); j=inds[np.argmax(L[inds])]; b=float(np.median(L[bg])); prom=float(L[j]-b)
            excess=np.maximum(y[i,inside]-P02*10**(b/10)*WIDTH[inside],0).sum()
            rec.update(peak_hz=F[j],peak_order=F[j]/N,peak_bpf_ratio=F[j]/(Z*N),offset_hz=F[j]-f0,prominence_db=prom,detected=prom>=a.args.peak_prominence,excess_level_db=float(db(excess)) if excess>0 else np.nan)
            result.append(rec)
    p=a.table('17_peak_records',result)
    if p.empty:return
    rows=[]
    for family,t in p.groupby('family'):
        eligible=t.prominence_db.notna(); d=t.loc[t.detected]
        rows.append(dict(family=family,n_total=len(t),n_observable=int(t.observable.sum()),n_overlap=int(t.overlap.sum()),n_eligible=int(eligible.sum()),n_detected=len(d),hit_rate=len(d)/eligible.sum() if eligible.any() else np.nan,median_prominence_db=t.prominence_db.median(),median_abs_offset_hz=d.offset_hz.abs().median(),p90_abs_offset_hz=d.offset_hz.abs().quantile(.9),n_detected_units=d.unit.nunique(),frequency_sd_hz=d.peak_hz.std(),order_sd=d.peak_order.std(),bpf_ratio_sd=d.peak_bpf_ratio.std()))
    sm=a.table('18_peak_summary',rows)
    traj=[]
    for key,t in p.groupby(['unit','mode','pressure_bin','family']):
        t=t.sort_values('speed_bin'); prev=None
        for row in t.itertuples(index=False):
            if prev is not None and row.speed_bin==prev.speed_bin+1 and row.detected and prev.detected:
                traj.append(dict(zip(['unit','mode','pressure_bin','family'],key),speed_bin_from=prev.speed_bin,speed_bin_to=row.speed_bin,rpm_from=prev.rpm,rpm_to=row.rpm,delta_window_db=row.window_level_db-prev.window_level_db,delta_excess_db=row.excess_level_db-prev.excess_level_db))
            prev=row
    tt=a.table('19_peak_trajectories',pd.DataFrame(traj,columns=['unit','mode','pressure_bin','family','speed_bin_from','speed_bin_to','rpm_from','rpm_to','delta_window_db','delta_excess_db']))
    b=p[(p.family=='1x_BPF') & p.detected]
    if not b.empty:
        fig,ax=plt.subplots(1,2,figsize=(11,4)); ax[0].scatter(b.rpm,b.peak_hz,s=5,alpha=.35);ax[0].scatter(b.rpm,b.expected_hz,s=3,alpha=.15,label='Expected');ax[0].set(xlabel='RPM',ylabel='Detected peak (Hz)',title='BPF in frequency');ax[0].legend();ax[1].scatter(b.rpm,b.peak_bpf_ratio,s=5,alpha=.35);ax[1].axhline(1,color='black',ls='--');ax[1].set(xlabel='RPM',ylabel='f / BPF',title='BPF normalized coordinate');a.plot('04_bpf_alignment')
    order=sm.sort_values('hit_rate',ascending=False);plt.figure(figsize=(10,5));plt.bar(order.family,order.hit_rate);plt.xticks(rotation=65,ha='right');plt.ylim(0,1);plt.ylabel('Detected / eligible');plt.title('Candidate peak screen (train only)');a.plot('05_peak_hit_rate')
    q=sm[sm.family=='1x_BPF']
    msg='无可用一倍叶频记录。' if q.empty else f'一倍叶频：可评估 {int(q.iloc[0].n_eligible)} 条，检测 {int(q.iloc[0].n_detected)} 条，命中率 {q.iloc[0].hit_rate:.1%}（分母为非重叠、窗口内且背景格足够的记录）。'
    a.note('模型二：阶次先验与轨迹监督',msg+f' 共获得 {len(tt)} 对相邻转速档且两端均检测到峰的轨迹记录。窗口半宽 max(8 Hz, 阶次×转速误差/60)，默认转速误差 {a.args.rpm_uncertainty} r/min，局部峰显著性阈值 {a.args.peak_prominence} dB；重叠、频带外与背景不足样本不作峰值检测。候选窗口内找峰存在选择偏差，命中率只是先验筛查，不能证明独立声源或真实轨迹；应结合瀑布图人工确认。')
    # Representative training group, deterministic choice based on coverage only.
    groups=df.loc[idx].groupby(['unit','mode','pressure_bin'],sort=True)
    for k,t in groups:
        if len(t)<4:continue
        t=t.sort_values('rpm'); L=db(y[t.index.to_numpy()]/WIDTH); fig,ax=plt.subplots(figsize=(10,4.5)); im=ax.pcolormesh(F,t.rpm,L,shading='auto',cmap='viridis');
        for m in range(1,4):ax.plot(m*t.BPF,t.rpm,'w--',lw=1)
        ax.set(xlim=(20,10000),xlabel='Frequency (Hz)',ylabel='RPM',title=f'Train unit {k[0]}, mode {k[1]}, pressure {k[2]} (7 discrete speeds)');fig.colorbar(im,ax=ax,label='Density level (dB re p0²/Hz)');a.plot('06_rpm_frequency_map');break


def integrate_grid(e,edges):
    return np.diff(np.interp(edges,EDGES,np.r_[0,np.cumsum(e)]))


def distance(ps):
    pairs=list(itertools.combinations(range(len(ps)),2))
    return float(np.mean([jensenshannon(ps[i],ps[j],base=2)**2 for i,j in pairs]))


def flow_audit(a,df,y):
    # Screen broadband alignment. Median filtering in PSD dB is a shape proxy, not source separation.
    rows=[]; train=df[df.split=='train']
    for key,t in train.groupby(['unit','mode','pressure_bin'],sort=True):
        t=t.sort_values('rpm')
        if len(t)<4 or t.speed_bin.nunique()<4:continue
        yy=y[t.index.to_numpy()]; l=db(yy/WIDTH); bb=P02*10**(median_filter(l,size=(1,21),mode='nearest')/10)*WIDTH
        for scale_name in ['UQ_over_g','UQ_over_D','BPF','fr']:
            s=t[scale_name].to_numpy(); s=s/np.median(s)
            lo=max(300., EDGES[0]*max(1.,1/s.min())); hi=min(8000.,EDGES[-1]/max(1.,s.max()))
            if hi<=lo*2:continue
            grid=np.geomspace(lo,hi,129); p=[];q=[]; retained=[]; kept_fixed=[]
            for i in range(len(t)):
                v=integrate_grid(bb[i],grid); z=integrate_grid(bb[i],grid*s[i]);
                if v.sum()<=0 or z.sum()<=0:break
                p.append(v/v.sum());q.append(z/z.sum());retained.append(z.sum()/bb[i].sum());kept_fixed.append(v.sum()/bb[i].sum())
            if len(p)!=len(t):continue
            d0=distance(p);d1=distance(q)
            rows.append(dict(unit=key[0],mode=key[1],pressure_bin=key[2],scale=scale_name,n=len(t),ref_low_hz=lo,ref_high_hz=hi,scale_ratio=s.max()/s.min(),js_fixed=d0,js_mapped=d1,improvement=d0-d1,mapped_retained_fraction_mean=np.mean(retained),fixed_retained_fraction_mean=np.mean(kept_fixed)))
    rr=a.table('20_coordinate_groups',pd.DataFrame(rows,columns=['unit','mode','pressure_bin','scale','n','ref_low_hz','ref_high_hz','scale_ratio','js_fixed','js_mapped','improvement','mapped_retained_fraction_mean','fixed_retained_fraction_mean']))
    if rr.empty:
        a.note('候选流动尺度','没有满足条件的成组工况，不能评估。');return
    unit=rr.groupby(['scale','unit']).improvement.mean().reset_index()
    a.table('21_coordinate_by_unit',unit)
    summary=unit.groupby('scale').improvement.agg(['count','median','mean']).reset_index();summary['fraction_units_improved']=summary.scale.map(unit.assign(pos=unit.improvement>0).groupby('scale').pos.mean());a.table('22_coordinate_summary',summary)
    fig,ax=plt.subplots(figsize=(8,4)); vals=[g.improvement.to_numpy() for _,g in unit.groupby('scale')]; labels=[k for k,_ in unit.groupby('scale')];ax.boxplot(vals);ax.set_xticks(range(1,len(labels)+1),labels);ax.axhline(0,color='gray',ls='--');ax.set(ylabel='JS fixed - JS mapped',title='Broadband coordinate screen (train unit means)');a.plot('07_flow_coordinate')
    a.note('候选流动尺度','用21格中值滤波提取近似连续谱（不是声源分离），以组内尺度中位数为参考，采用累计线性谱量插值进行保积分重分箱；比较公共参考频段内128个对数频带的平均成对JS散度。正差值表示变换后更接近。原/变换频段保留能量分别记录，频带内容会随坐标变化，比较仅为筛查。UQ/g、UQ/D为代理尺度；BPF、fr为对照。同一总成内g与D固定，归一化后的UQ/g与UQ/D完全等价；BPF与fr同理。此项组内筛查不能区分这些尺度的几何作用，跨结构几何缩放需进一步验证。若跨训练总成结果不稳定，不应强行保留流动尺度分支；后续须用验证集及独立物理依据确认。')


def scores(pred,truth,w):
    p=metrics(pred,w);t=metrics(truth,w)
    out={}
    for k,n in [('spec_nb_Z_db','NB'),('spec_oct_window_Z_db','OCT_Z'),('spec_oct_window_A_db','OCT_A')]:
        d=p[k]-t[k];out[n+'_MAE']=float(np.abs(d).mean());out[n+'_RMSE']=float(np.sqrt(np.mean(d*d)))
    for i,n in enumerate(['OA_Z','OA_A']):
        d=p['oaspl_20_10000_db_ZA'][:,i]-t['oaspl_20_10000_db_ZA'][:,i];out[n+'_MAE']=float(np.abs(d).mean());out[n+'_RMSE']=float(np.sqrt(np.mean(d*d)))
    return out


def reconstruct(z,level):
    v=z*np.log(10)/10;v-=v.max(1,keepdims=True);p=np.exp(v);p/=p.sum(1,keepdims=True)
    return p*(P02*10**(level[:,None]/10))


def features(df):
    x=df[GEO+OPS[:3]+['U','phi_b','pressure_proxy','B_over_D','H_over_D','fin_over_D']].to_numpy(float)
    return np.column_stack([x,np.eye(4)[df['mode'].to_numpy(int)]])


def pca_audit(a,df,y,w):
    tr=np.flatnonzero(df.split.eq('train'));va=np.flatnonzero(df.split.eq('validation'))
    if len(tr)<16 or not len(va): a.issue('WARN','pca_small','insufficient training rows');return
    # PCA on normalized log bin mass, not raw dB nor PSD. Flooring only for numerical stability.
    yt=y[tr]; yv=y[va]; lt=db(yt.sum(1)); lv=db(yv.sum(1)); zt=db(yt)-lt[:,None];zv=db(yv)-lv[:,None]
    ks=[k for k in [8,16,32,64,128] if k<=min(len(tr)-1,J) and k<=a.args.max_pca]
    if not ks: return
    pca=PCA(n_components=max(ks),svd_solver='randomized',random_state=a.args.seed).fit(zt)
    ct=pca.transform(zt); cv=pca.transform(zv); x=features(df); scaler=StandardScaler().fit(x[tr]); xt=scaler.transform(x[tr]);xv=scaler.transform(x[va]);
    if not np.isfinite(x).all():raise ValueError('non-finite derived features')
    lpred=Ridge(alpha=10).fit(xt,lt).predict(xv); rows=[];unitrows=[]; best=None;best_score=np.inf
    for k in ks:
        oracle=reconstruct(cv[:,:k]@pca.components_[:k]+pca.mean_,lv)
        reg=Ridge(alpha=10).fit(xt,ct[:,:k]);pred=reconstruct(reg.predict(xv)@pca.components_[:k]+pca.mean_,lpred)
        for tag,pr in [('oracle',oracle),('ridge',pred)]:
            rows.append(dict(kind=tag,rank=k,explained_variance=float(pca.explained_variance_ratio_[:k].sum()),**scores(pr,yv,w)))
            for u,ss in df.iloc[va].groupby('unit'):
                mask=df.iloc[va].unit.to_numpy()==u;unitrows.append(dict(kind=tag,rank=k,unit=u,**scores(pr[mask],yv[mask],w)))
        val_score=np.mean([d['NB_MAE'] for d in unitrows if d['rank']==k and d['kind']=='ridge'])
        if val_score<best_score:best_score=val_score;best=(k,pred.copy())
    rr=a.table('23_pca_baseline',rows);a.table('24_pca_by_unit',unitrows)
    fig,ax=plt.subplots(figsize=(7,4))
    for tag,g in rr.groupby('kind'):ax.plot(g['rank'],g.NB_MAE,'o-',label=tag)
    ax.set(xlabel='PCA components',ylabel='Validation NB MAE (dB)',title='Representation vs prediction');ax.legend();a.plot('08_pca_baseline')
    a.note('模型一：低维谱形与基础回归',f'训练集拟合谱形PCA，验证集对比8–{max(ks)}维（实际rank见表）。oracle使用验证样本真实PCA系数和总Z级，仅检验表示重构能力，不能当作预测性能或严格误差下限；Ridge仅由输入预测系数与总级，是低成本跨总成基线。当前验证集按总成平均NB MAE选择rank={best[0]}，MAE={best_score:.3f} dB；未训练所提网络。')
    # Extra strict joint holdout feasibility + one lightweight validation-only split.
    jrows=[]
    for sb in sorted(df.speed_bin.unique()):
        ti=tr[df.iloc[tr].speed_bin.to_numpy()!=sb]; vi=va[df.iloc[va].speed_bin.to_numpy()==sb]
        jrows.append(dict(held_speed_bin=sb,train_records=len(ti),validation_records=len(vi),train_units=df.iloc[ti].unit.nunique(),validation_units=df.iloc[vi].unit.nunique(),train_rpm_min=df.iloc[ti].rpm.min(),train_rpm_max=df.iloc[ti].rpm.max()))
    a.table('25_joint_split_feasibility',jrows)
    calibration(a,df,va,yv,best[1],w)


def calibration(a,df,va,truth,pred,w):
    # A fixed nested maximin support design, never uses labels to choose support.
    rows=[]; plan=[]
    vdf=df.iloc[va].reset_index(drop=True); bands_covered=w.sum(0)>0
    for uid,t in vdf.groupby('unit',sort=True):
        if len(t)<20:continue
        ids=t.index.to_numpy(); fx=np.column_stack([t.speed_bin.to_numpy()/6,t.pressure_bin.to_numpy()/2,np.eye(4)[t['mode'].to_numpy(int)]])
        # choose first nearest centroid, then farthest from selected points; tie by sorted row index
        selected=[int(np.argmin(np.linalg.norm(fx-fx.mean(0),axis=1)))];d=cdist(fx,fx)
        while len(selected)<12:
            z=d[:,selected].min(1);z[selected]=-1;selected.append(int(np.argmax(z)))
        support=ids[selected];query=np.setdiff1d(ids,support)
        if not len(query):continue
        for j,s in enumerate(support):plan.append(dict(unit=uid,role='support_pool',rank=j+1,mode=vdf.loc[s,'mode'],speed_bin=vdf.loc[s,'speed_bin'],pressure_bin=vdf.loc[s,'pressure_bin']))
        for s in query:plan.append(dict(unit=uid,role='fixed_query',rank=np.nan,mode=vdf.loc[s,'mode'],speed_bin=vdf.loc[s,'speed_bin'],pressure_bin=vdf.loc[s,'pressure_bin']))
        for k in [0,1,3,5,8,12]:
            sp=support[:k]; p=pred[query].copy()
            if k:
                # Simple scalar dB bias; no learning on fixed query.
                bias=float(np.mean(db(truth[sp].sum(1))-db(pred[sp].sum(1))));p*=10**(bias/10)
            rows.append(dict(unit=uid,k=k,query_count=len(query),**scores(p,truth[query],w)))
    a.table('26_calibration_plan',pd.DataFrame(plan,columns=['unit','role','rank','mode','speed_bin','pressure_bin']))
    rr=a.table('27_calibration_baseline',pd.DataFrame(rows))
    if not rr.empty:
        fig,ax=plt.subplots(figsize=(7,4));
        for k in ['OA_Z_MAE','OA_A_MAE','NB_MAE']:
            v=rr.groupby('k')[k].mean();ax.plot(v.index,v.values,'o-',label=k)
        ax.set(xlabel='Support conditions',ylabel='Mean per-unit MAE (dB)',title='Validation few-shot scalar correction');ax.legend();a.plot('09_few_shot_baseline')
    a.note('少样本校准基础','使用验证总成模拟新样机，固定12个候选支持工况（基于转速档、压力档、模式的maximin覆盖），其余固定查询集，所有K共用查询集。仅以K个支持谱计算总Z级平均偏差，做统一全谱倍率校准；这是简单工程基线，不是拟提出的FSCA。最终测试总成不参与本次筛选。')


def speed_scaling(a,df,y,w):
    rows=[]
    for key,t in df[df.split=='train'].groupby(['unit','mode','pressure_bin']):
        if len(t)<4:continue
        x=np.log10(t.U.to_numpy()); z=t.OA_Z.to_numpy();v=x-x.mean();den=v@v
        if den<=0:continue
        m=(v@(z-z.mean()))/den/10; fit=z.mean()+10*m*v;ss=((z-z.mean())**2).sum();r2=1-((z-fit)**2).sum()/ss if ss>0 else np.nan
        rows.append(dict(unit=key[0],mode=key[1],pressure_bin=key[2],effective_exponent=m,r2=r2,n=len(t),rmse_db=np.sqrt(np.mean((z-fit)**2))))
    rr=a.table('28_speed_scaling',pd.DataFrame(rows,columns=['unit','mode','pressure_bin','effective_exponent','r2','n','rmse_db']))
    if not rr.empty:
        fig,ax=plt.subplots(figsize=(7,4));ax.hist(rr.effective_exponent,bins=25);ax.set(xlabel='Effective speed exponent',ylabel='Groups',title='Within-path power-law fit (train only)');a.plot('10_speed_exponents')
    a.note('幅值物理先验','沿同一总成、模式和压力档的观测路径，拟合 OA_Z=b+10m log10(U)，记录有效指数、R²和残差。它同时含有流量、传播及其他状态的影响，不能解释为纯气动声源指数或强制全工况单调。')


def main():
    parser=argparse.ArgumentParser(description='HVAC research readiness audit (NPZ + manifest)')
    parser.add_argument('--input',required=True,help='database ZIP or extracted directory')
    parser.add_argument('--output',required=True,help='new empty report folder')
    parser.add_argument('--expected-units',type=int,default=60)
    parser.add_argument('--seed',type=int,default=42)
    parser.add_argument('--rho',type=float,default=1.20,help='air density kg/m³; proxy default only')
    parser.add_argument('--closure-tol',type=float,default=.10,help='screening tolerance dB for NB/OA')
    parser.add_argument('--oct-tol',type=float,default=.50,help='screening tolerance dB for octave approximation')
    parser.add_argument('--peak-prominence',type=float,default=6.)
    parser.add_argument('--rpm-uncertainty',type=float,default=2.,help='assumed screening allowance rpm, not calibrated uncertainty')
    parser.add_argument('--max-pca',type=int,default=128)
    parser.add_argument('--quality-only',action='store_true')
    args=parser.parse_args()
    if args.rho<=0 or args.max_pca<8 or args.expected_units<1 or min(args.closure_tol,args.oct_tol,args.peak_prominence,args.rpm_uncertainty)<0:parser.error('invalid configuration')
    inp=Path(args.input).resolve();out=Path(args.output).resolve()
    if inp==out or (out.exists() and (not out.is_dir() or any(out.iterdir()))): parser.error('output must be new/empty, separate from input')
    a=Audit(out,args); code=0
    try:
        print('[1/4] Read and validate arrays',flush=True); df,e,w=load(a)
        print('[2/4] Profile and inspect groups',flush=True);df,y,units=prepare(a,df,e,w); ready=splits(a,df,units)
        if ready and not args.quality_only and not any(i['level']=='BLOCK' for i in a.issues):
            print('[3/4] Research diagnostics (train/validation only)',flush=True)
            for name,fn in [('peaks',lambda:peak_audit(a,df,y)),('coordinates',lambda:flow_audit(a,df,y)),('speed_scaling',lambda:speed_scaling(a,df,y,w)),('PCA_and_calibration',lambda:pca_audit(a,df,y,w))]:
                try: print('  '+name,flush=True);fn()
                except Exception as ex:
                    a.issue('WARN','diagnostic_failed',f'{name}: {type(ex).__name__}: {ex}'); (a.out/(name+'_error.txt')).write_text(traceback.format_exc(),encoding='utf-8')
        else:a.note('研究诊断状态','因阻断项、无有效分组或 --quality-only，跳过模型相关诊断。')
    except Exception as ex:
        a.issue('BLOCK','run_failed',f'{type(ex).__name__}: {ex}');(a.out/'error.txt').write_text(traceback.format_exc(),encoding='utf-8')
    finally:
        print('[4/4] Write report',flush=True);a.report();code=2 if any(i['level']=='BLOCK' for i in a.issues) else 0
        print(f'Report: {a.out / "REPORT.md"} (exit {code})',flush=True)
    return code

if __name__=='__main__':sys.exit(main())
