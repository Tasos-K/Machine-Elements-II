"""Time scaling with a fresh flat-ground reference at fixed optimized geometry."""
import json
import os
from pathlib import Path
import shutil
import subprocess
import numpy as np
from geometry import HERE,T0,simulate,admissible,check,worst,save
from export_v10 import export_v10
from export_lift import export_lift
from lift import START, G, evaluate_lift, planar

# Search the first admissible speed range, then refine periods to 1 ms.
BOUND_KEYS = ('power','rpm','power_rms','rpm_rms')
STEP_MS = 20
MAX_MS = 6000

def read(name):
    return json.loads((HERE/name).read_text(encoding="utf-8-sig"))

def matlab(command):
    exe=os.environ.get('MATLAB_EXE') or shutil.which('matlab')
    if not exe and os.name=='nt':
        p=Path('C:/Program Files/MATLAB/R2026b/bin/matlab.exe')
        if p.is_file(): exe=str(p)
    if not exe:
        raise RuntimeError('Set MATLAB_EXE to the MATLAB executable. A new geometry requires MATLAB.')
    flags=['-wait'] if os.name=='nt' else []
    subprocess.run([exe,*flags,'-batch',command],cwd=HERE,check=True)

def vector(x):
    return '['+' '.join(format(float(v),'.17g') for v in x)+']'

def reference(x,fresh=False):
    """Only reuse a successful run of crawling_reference for THIS geometry."""
    name='crawling_updated.json'
    def matches():
        if not (HERE/name).exists():return False
        r=read(name)
        return (r.get('valid') and np.allclose(x,r['geometry'],rtol=0,atol=1e-12)
                and r['period']==1 and all(k in r and 0<max(r[k])<np.inf for k in BOUND_KEYS))
    if fresh or not matches():matlab('crawling_reference('+vector(x)+');')
    if not matches():raise ValueError('crawling_reference returned no valid result for the chosen design.')
    return read(name)

def allowed(row,limits):
    return admissible(row) and all(max(row[k]) <= v+1e-8 for k,v in limits.items())

def times(c,x,base,limits):
    """Return two verified cases: shortest found, then preserving stage-one torque.
    No monotonicity of contact feasibility is assumed over the full interval.
    On stairs joint velocity scales exactly with 1/T at fixed geometry.
    Ramp trim is solved anew at each T.
    """
    cap={k:v for k,v in limits.items() if k!='torque'}
    lower=350
    if c>=3:lower=max(lower,int(1000*base['period']*max(base['rpm'])/cap['rpm']))
    original=round(1000*base['period'])
    cache={}
    def test(ms,fine=False):
        if (ms,True) in cache: return cache[ms,True]
        if (ms,fine) not in cache:
            try:row=simulate(c,x,ms/1000,None if fine else 144)
            except ValueError:row=None
            cache[ms,fine]=row
        return cache[ms,fine]
    def works(ms,lim,fine=False):
        r=test(ms,fine)
        return r is not None and allowed(r,lim)
    def first(start,lim):
        # Include the V10 period even if it is in a narrow feasible interval.
        scan=sorted(set(range(start,MAX_MS+1,STEP_MS))|{original,MAX_MS})
        prev=start-1
        for point in scan:
            hi=point
            if hi<start:continue
            if works(hi,lim):
                lo=prev
                while hi-lo>1:
                    mid=(lo+hi)//2
                    if works(mid,lim):hi=mid
                    else:lo=mid
                # A coarse grid can both miss load peaks and miss contact loss.
                # Re-test the whole bracket on the dense grid if necessary.
                for ms in range(hi,point+1):
                    if works(ms,lim,True):return ms
            prev=point
        raise RuntimeError('No verified period for case '+str(c)+' with limits '+str(lim))
    t=first(lower,cap)
    keep=first(t,limits)
    print('Case',c,'fast / torque-preserving [s]',t/1000,keep/1000,flush=True)
    return test(t,True),test(keep,True)

def lift_times(x,limits,h0=START):
    """Scan every ms above the exact lower bound from non-negative normal load.
    Keep the individual planar minimum and the minimum satisfying both models.
    """
    hf=float(x[4])
    lower=int(np.ceil(1000*np.sqrt((10/np.sqrt(3))*(hf-h0)/G)))
    cap={k:limits[k] for k in BOUND_KEYS}
    first_planar=first_fast=None
    for ms in range(lower,MAX_MS+1):
        t=ms/1000
        n=int(np.ceil(t*4000))
        p=planar(*x[:2],h0,hf,t,np.linspace(0,1,n+1))
        if p['minFz']<0 or any(max(p[k])>v for k,v in cap.items()):continue
        if first_planar is None:first_planar=p
        r=evaluate_lift(x,t,n,h0)
        if not allowed(r,cap): continue
        if first_fast is None:first_fast=r
        if allowed(r,limits):
            return first_planar,first_fast,r
    raise RuntimeError('No verified 4-foot lift in search interval')

def stage_two(mode='equal',fresh=False,both=False):
    s=read(mode+'.json')
    x=np.array(s['x'])
    rows=check(x)
    ref=reference(x,fresh)
    primary={k:max(ref[k]) for k in BOUND_KEYS}
    flat={k:max(rows[0][k]) for k in primary}
    limits={k:min(v,flat[k]) if both else v for k,v in primary.items()}
    limits['torque']=worst(rows)
    print('Post-optimization limits (peak and RMS):',primary,flush=True)
    rapid,keep=[rows[0]],[rows[0]]
    for c in (2,3,4):
        a,b=times(c,x,rows[c-1],limits)
        rapid.append(a)
        keep.append(b)
    plane,quick,steady=lift_times(x,limits)
    print('Lift (s) planar / both / both with torque cap:',plane['period'],quick['period'],steady['period'])
    rapid.append(quick)
    keep.append(steady)
    selected=keep
    T=[r['period'] for r in selected]
    trims=[r['trim'] for r in selected[:2]]
    final=check(x,T)
    for r in final[1:]:
        assert allowed(r,limits)
    result=dict(mode=mode,x=x.tolist(),T=T,trims=trims,reference=ref,flatV10=flat,
                limits=limits,enforceBoth=both,preserveTorque=True,
                nominal=rows,fast=rapid,preserved=keep,rows=final,
                maxTorque=worst(final),original=read('initial.json')['maxTorque'])
    result['improvementPercent']=100*(1-result['maxTorque']/result['original'])
    result['liftPlanarMin']=plane['period']
    result['liftPlanarOnly']=plane
    result['liftPreviousMs']=simulate(5,x,round(steady['period']-.001,3))
    if .10<x[4]:
        try:
            a,b,c=lift_times(x,limits,h0=.10)
            result['liftAlternative']=dict(h0=.10,planar=a,fast=b,kept=c)
        except (ValueError,RuntimeError):
            result['liftAlternative']=None
    export_v10(x,T[:4],trims)
    export_v10(x,[r['period'] for r in rapid[:4]],[r['trim'] for r in rapid[:2]],fast=True)
    export_lift(x,START,x[4],T[4])
    export_lift(x,START,x[4],quick['period'],fast=True)
    save('result.json',result)
    return result

def verify(result,dt=.001):
    x,T,trims=vector(result['x']),vector(result['T'][:4]),vector(result['trims'])
    matlab(f'verify_v10({x},{T},{dt:.12g},{trims});')
    return read('v10_check.json')
