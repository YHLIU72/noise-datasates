"""Validate reduced geometry extracted from CAD. Does not infer air domains from solids.
Input JSON contract is documented in the review. All geometry SI in one frame.
"""
import argparse, json, math
from pathlib import Path
import numpy as np


def positive(v, label):
    if not np.isfinite(float(v)) or float(v)<=0: raise ValueError(label)
    return float(v)


def vec(v,label):
    a=np.asarray(v,float)
    if a.shape!=(3,) or not np.isfinite(a).all(): raise ValueError(label)
    return a


def validate(g):
    if g.get('units')!='SI' or not g.get('coordinate_frame'): raise ValueError('units/frame required')
    nodes=g['nodes']; ports=g['ports']; edges=g['edges']
    def index(rows):
        out={x['id']:x for x in rows}
        if len(out)!=len(rows) or any(not k for k in out): raise ValueError('duplicate or empty ID')
        return out
    N=index(nodes); P=index(ports); E=index(edges)
    if not N or not P: raise ValueError('empty fluid network')
    status={'cad_measured','cad_derived','reference_prior','unresolved'}
    def provenance(x):
        if x.get('status') not in status or not x.get('source_id'): raise ValueError('missing provenance for '+x['id'])
    for n in nodes:
        provenance(n)
        if n['kind'] not in ('cavity','duct_junction','external'): raise ValueError('unknown node type')
        if n['kind']=='cavity':
            if n['status']=='unresolved': raise ValueError('unresolved cavity cannot be solved')
            positive(n['air_volume_m3'],'air volume'); positive(n['wetted_area_m2'],'wetted area')
            if n.get('volume_definition')!='fluid_domain': raise ValueError('do not use solid volume or bounding box')
    for p in ports:
        provenance(p)
        if p['node_id'] not in N: raise ValueError('unknown port node')
        if p['status']=='unresolved': raise ValueError('unresolved port cannot be solved')
        vec(p['center_m'],'port center'); normal=vec(p['normal'],'port normal')
        if not np.isclose(np.linalg.norm(normal),1.,atol=1e-6): raise ValueError('unit normal required')
        positive(p['area_m2'],'port area'); positive(p['perimeter_m'],'port perimeter')
    seen=set()
    for e in edges:
        provenance(e)
        a,b=e['from_port'],e['to_port']
        if a not in P or b not in P or a==b or P[a]['node_id']==P[b]['node_id']: raise ValueError('invalid connectivity')
        if a in seen or b in seen: raise ValueError('reused port; use explicit junction and distinct faces')
        seen.update([a,b]); positive(e['length_m'],'length')
        if e['status']=='unresolved': raise ValueError('unresolved edge cannot be solved')
        s=np.asarray(e['section_s_m'],float); A=np.asarray(e['section_A_m2'],float); per=np.asarray(e['section_P_m'],float)
        if s.ndim!=1 or len(s)<2 or s.shape!=A.shape or s.shape!=per.shape or not all(np.isfinite(x).all() for x in (s,A,per)) or np.any(np.diff(s)<=0) or np.any(A<=0) or np.any(per<=0): raise ValueError('invalid section series')
        if not np.isclose(s[0],0.,atol=1e-8) or not np.isclose(s[-1],e['length_m'],rtol=1e-6,atol=1e-8): raise ValueError('section reference length mismatch')
        if not np.isclose(A[0],P[a]['area_m2'],rtol=.02) or not np.isclose(A[-1],P[b]['area_m2'],rtol=.02): raise ValueError('area mismatch at port; define contraction edge explicitly')
    if seen!=set(P): raise ValueError('unconnected ports; closed/leak boundary requires explicit model before solving')
    return {'nodes':len(N),'ports':len(P),'edges':len(E),'prior_objects':[x['id'] for x in nodes+ports+edges if x['status']=='reference_prior'],'status':'SCHEMA_PASS_NOT_GEOMETRIC_VALIDATION'}


if __name__=='__main__':
    p=argparse.ArgumentParser(); p.add_argument('graph',type=Path); a=p.parse_args()
    print(json.dumps(validate(json.loads(a.graph.read_text(encoding='utf-8'))),ensure_ascii=False,indent=2))
