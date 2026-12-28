"""Time scaling with a fresh flat-ground reference at fixed optimized geometry."""
import json
import os
from pathlib import Path
import shutil
import subprocess
import numpy as np
from geometry import HERE,T0,simulate,admissible,check,worst,save
from export_v10 import export_v10

# Search the first admissible speed range, then refine periods to 1 ms.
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
                and r['period']==1 and all(0<max(r[k])<np.inf for k in ('rpm','power')))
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

def stage_two(mode='equal',fresh=False,both=False):
    s=read(mode+'.json')
    x=np.array(s['x'])
    rows=check(x)
    ref=reference(x,fresh)
    primary={k:max(ref[k]) for k in ('power','rpm')}
    flat={k:max(rows[0][k]) for k in primary}
    limits={k:min(v,flat[k]) if both else v for k,v in primary.items()}
    limits['torque']=worst(rows)
    print('Post-optimization reference (W, rpm):',primary,flush=True)
    rapid,keep=[rows[0]],[rows[0]]
    for c in (2,3,4):
        a,b=times(c,x,rows[c-1],limits)
        rapid.append(a)
        keep.append(b)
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
    export_v10(x,T,trims)
    export_v10(x,[r['period'] for r in rapid],[r['trim'] for r in rapid[:2]],fast=True)
    save('result.json',result)
    return result

def verify(result,dt=.001):
    x,T,trims=[vector(result[k]) for k in ('x','T','trims')]
    matlab(f'verify_v10({x},{T},{dt:.12g},{trims});')
    return read('v10_check.json')
