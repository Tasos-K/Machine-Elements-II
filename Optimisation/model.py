"""V10 dynamics and constraints. All lengths are in m, times in s."""
import ctypes as ct
from pathlib import Path
from functools import lru_cache
import sys
import numpy as np
from trajectory import CYCLES, sample_phases, trajectory

HERE = Path(__file__).resolve().parent
X0 = np.array([.30, .35, .80, .35, .56, .53, .45, .45])
T0 = np.array([1., 1.25, 2.4, 2.4])
NAMES = ['flat', 'ramp15', 'step', 'stairs4','lift']
JOINT = ['roll', 'pitch', 'knee']
LEG = ['RL','RR','FL','FR']
LIB = 'orsted_core.dll' if sys.platform == 'win32' else 'orsted_core.so'
_core = ct.CDLL(str(HERE/LIB)).evaluate
arr = np.ctypeslib.ndpointer(np.float64, flags='C_CONTIGUOUS')
_core.argtypes = [ct.c_int, arr, ct.c_int, arr, arr, ct.c_int, arr, arr, ct.c_double, arr]
_core.restype = ct.c_int

@lru_cache(maxsize=32)
def grid(case, n):
    u=sample_phases(case,n)
    # The normal force can have a narrow local minimum next to lift-off.
    if case<=2:
        delta=np.r_[np.arange(1,31)*.0001,np.arange(7,40)*.0005]
        u=np.unique(np.r_[u,.5-delta,1-delta,delta,.5+delta])
    return u

TRIM0 = (-.00128, -.00529)

def evaluate(case, x, T, u, mu=.8, trim=None):
    """Output: 12 torques, 12 rpm, 12 powers, then 16 diagnostics."""
    x = np.ascontiguousarray(x,dtype=float)
    u = np.asarray(u,dtype=float)
    if (case not in CYCLES or x.shape != (8,) or not np.isfinite(x).all()
        or min(x)<=0 or not 0<T<1e3 or not 0<mu<10 or u.ndim!=1 or not u.size
        or not np.isfinite(u).all() or u.min()< -1e-9 or u.max()>CYCLES[case]+1e-9):
        raise ValueError('Invalid geometry, sample phases, period or friction coefficient')
    q = trajectory(case,x[2],x[3],x[case+3],T,u)
    if case<=2 and trim is not None:
        q['foot'][:,:,0] += trim-TRIM0[case-1]
    keys = ('body','vel','acc','angle','omega','alpha','foot','dfoot','ddfoot','stance')
    data = np.ascontiguousarray(np.column_stack([q[k].reshape(u.size,-1) for k in keys]),float)
    hips,edges,levels = (np.ascontiguousarray(q[k],float) for k in ('hips','edges','levels'))
    if data.shape!=(u.size,55) or hips.shape!=(4,3) or (levels.size and edges.size!=levels.size+1):
        raise ValueError('Invalid trajectory dimensions')
    out = np.empty((u.size,52))
    status = _core(u.size,x,case,data,hips,levels.size,edges,levels,mu,out)
    if status or not np.isfinite(out).all():
        raise ValueError('Singular balance or non-finite result')
    return out

def balance(case,x,T):
    """Match the normal reaction at switch-over to zero, within V10 trim travel."""
    if case>2: return None
    t = TRIM0[case-1]
    def f(t):
        return evaluate(case,x,T,[0.],trim=t)[0,36]
    a,fa=t,f(t)
    b=t+.0001
    for _ in range(7):
        fb=f(b)
        if abs(fb)<1e-8: return float(b)
        if abs(fb-fa)<1e-12: break
        a,fa,b=b,fb,b-fb*(b-a)/(fb-fa)
        if abs(b)>.03: break
    raise ValueError('No valid trim at the contact change')

def summary(case,x,T,u,mu=.8,trim=None):
    out=evaluate(case,x,T,u,mu,trim)
    return summarize_samples(case,T,u,out,trim)

def time_rms(u, values):
    """Time RMS per joint. The phase u=t/T can include extra event samples."""
    u=np.asarray(u,dtype=float)
    dt=np.diff(u)
    if not dt.size or u[-1]<=u[0] or np.any(dt<0):
        raise ValueError('Expected ordered samples spanning a positive duration.')
    w=np.empty_like(u)
    w[0],w[-1]=dt[0],dt[-1]
    w[1:-1]=dt[:-1]+dt[1:]
    w*=.5/(u[-1]-u[0])
    return np.sqrt(np.einsum('i,i...->...',w,np.square(values)))

def summarize_samples(case,T,u,out,trim=None):
    vals=np.abs(out[:,:36]).reshape(-1,3,4,3)
    peak=vals.max(axis=(0,2))
    # Integrate each actuator before selecting the most loaded leg.
    rms=time_rms(u,vals).max(axis=1)
    loc={}
    for i,k in enumerate(('torque','rpm','power')):
        t,l,j=np.unravel_index(vals[:,i].argmax(),vals[:,i].shape)
        loc[k]=dict(value=float(peak[i,j]),time=float(T*u[t]),leg=LEG[l],joint=JOINT[j])
    low=out[:,36:].min(axis=0)
    high=out[:,36:].max(axis=0)
    return dict(case=case,name=NAMES[case-1],trim=trim,period=float(T), samples=len(u),
        torque=peak[0].tolist(),rpm=peak[1].tolist(),power=peak[2].tolist(),peaks=loc,
        torque_rms=rms[0].tolist(),rpm_rms=rms[1].tolist(),power_rms=rms[2].tolist(),
        minFz=float(low[0]),frictionGap=float(high[1]),forceError=float(high[2]),
        momentError=float(high[3]),maxcos3=float(high[4]),minL2=float(low[5]),
        minSin=float(low[6]),penetration=max(0.,float(-low[7])),
        knee=float(low[8]),structure=float(low[9]),corner=float(low[10]) if case in (3,4) else None,
        fkError=float(high[11]),roll=float(high[12]),pitch=float(high[13]),
        kneeSeparation=float(low[14]),footSeparation=float(low[15]))
