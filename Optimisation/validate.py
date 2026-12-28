"""Independent peak and RMS checks on MATLAB's uniform grid and denser event replay."""
from pathlib import Path
from tempfile import NamedTemporaryFile
import numpy as np
from model import CYCLES,HERE,TRIM0,X0,T0,summary
from geometry import simulate,admissible,save
from periods import read,allowed,matlab,vector,BOUND_KEYS
from export_v10 import _render
from export_lift import _render_lift
from lift import START

METRICS=('torque','torque_rms',*BOUND_KEYS)

def compare(name,final=None):
    rows=read(name)
    assert [z['caseId'] for z in rows]==[1,2,3,4]
    delta=[]
    for z in rows:
        c=z['caseId']
        x=z['geometry']
        t=z['period']
        if final is not None:
            np.testing.assert_allclose(x,final['x'],atol=1e-12,rtol=0.)
            np.testing.assert_allclose(z['trims'],final['trims'],atol=1e-12,rtol=0.)
            assert abs(t-final['T'][c-1])<1e-12
            assert z['minFz']>=-1e-6 and z['frictionGap']<=2e-5
            if c>1:
                for k in final['limits']:
                    if k!='torque' or final['preserveTorque']:
                        assert max(z[k])<=final['limits'][k]+1e-6
        u=np.minimum(np.arange(z['samples'])*z['dt']/t,CYCLES[c])
        trim=z.get('trims',[None,None])[c-1] if c<=2 else None
        p=summary(c,x,t,u,trim=trim)
        d={k:float(np.max(np.abs(np.array(z[k])-p[k]))) for k in METRICS}
        print(name,c,d,flush=True)
        for k in d:
            np.testing.assert_allclose(z[k],p[k],rtol=1e-6,atol=1e-6)
        delta.append(d)
    return delta

def baseline():
    """Generate the 5 ms MATLAB reference once and publish only a verified file."""
    target=HERE/'validation_initial.json'
    if target.is_file() and all(all(k in row for k in METRICS) for row in read(target.name)):
        return compare(target.name)
    print('Creating validation_initial.json with MATLAB (V10, 5 ms)...',flush=True)
    with NamedTemporaryFile(dir=HERE,prefix='initial_',suffix='.tmp',delete=False) as f:
        pending=Path(f.name)
    try:
        matlab(f"verify_v10({vector(X0)},{vector(T0)},0.005,{vector(TRIM0)},'{pending.name}');")
        delta=compare(pending.name)
        pending.replace(target)
        return delta
    finally:
        pending.unlink(missing_ok=True)

def check_lift(r):
    """Compare MATLAB's differentiated loop with the projection formulas."""
    x=r['x']
    row=r['rows'][4]
    T=row['period']
    args=[x[0],x[1],START,x[4],T]
    name='lift_check.json'
    matlab("lift_check("+','.join(format(t,'.17g') for t in args)+");lift_v10([],false);")
    m=read(name)
    np.testing.assert_allclose(m['geometry'],args[:4],rtol=0.,atol=1e-12)
    assert abs(m['period']-T)<1e-12
    baseline=simulate(5,x,T,m['samples']-1)['planar']
    delta={}
    for k in (*METRICS,'minFz','maxFz'):
        np.testing.assert_allclose(m[k],baseline[k],rtol=1e-8,atol=1e-9)
        delta[k]=float(np.max(np.abs(np.asarray(m[k])-baseline[k])))
    v=read('lift_v10_check.json')
    assert abs(v['h0']-START)<1e-12 and abs(v['period']-T)<1e-12
    np.testing.assert_allclose(v['geometry'],x,rtol=0.,atol=1e-12)
    full=simulate(5,x,T,v['samples']-1)['v10']
    errors={}
    for k in (*METRICS,'minFz'):
        np.testing.assert_allclose(v[k],full[k],rtol=1e-8,atol=1e-8)
        errors[k]=float(np.max(np.abs(np.asarray(v[k])-full[k])))
    for measurement in (v,m):
        for key,bound in r['limits'].items():
            assert max(measurement[key])<=bound+1e-6
    print('MATLAB lift verification:',delta,errors,flush=True)
    return dict(planar=delta,v10=errors)

def validate(r,matlab_check=False):
    x=r['x']
    assert read('crawling_updated.json')['geometry']==x
    assert all(r['limits'][k]<=max(r['reference'][k]) for k in BOUND_KEYS)
    assert (HERE/'Project_optimized.m').read_bytes()==_render(x,r['T'][:4],r['trims']).encode('utf-8')
    rapid=_render(x,[z['period'] for z in r['fast'][:4]],[z['trim'] for z in r['fast'][:2]])
    assert (HERE/'Project_fast.m').read_bytes()==rapid.encode('utf-8')

    for label,filename in [('preserved','vaggelis_optimized.m'),('fast','vaggelis_fast.m')]:
        duration=r[label][4]['period']
        assert (HERE/filename).read_text(encoding='utf-8')==_render_lift(x,START,x[4],duration)
    data={'x':x,'T':r['T'],'baseline':baseline()}
    if matlab_check:
        data['matlab']=compare('v10_check.json',r)
        data['lift_matlab']=check_lift(r)
    for k in ('preserved','fast'):
        out=[]
        for row in r[k]:
            c,t=row['case'],row['period']
            z=simulate(c,x,t,round(t*4000))
            print(k,c,'dt 0.25 ms:',*[round(max(z[n]),6) for n in METRICS],flush=True)
            assert admissible(z)
            if c>1:
                assert allowed(z,{j:r['limits'][j] for j in BOUND_KEYS})
            out.append(z)
        data[k]=out
    # Compare against the nominal geometry evaluated at the same resolution.
    nominal=[simulate(i+1,x,t,round(4000*t)) for i,t in enumerate([1.,1.25,2.4,2.4,.60])]
    data['nominal']=nominal
    assert max(max(z['torque']) for z in data['preserved'])<=max(max(z['torque']) for z in nominal)+1e-6
    save('validation.json',data)
    return data

if __name__=='__main__':
    validate(read('result.json'),True)
