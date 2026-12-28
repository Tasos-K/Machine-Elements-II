"""Constrained minimax search. SI throughout. No scipy dependency."""
import json
from concurrent.futures import ProcessPoolExecutor
from itertools import repeat
import numpy as np
from model import X0,T0 as GAIT_T0,HERE,summary,balance,grid
from lift import NOMINAL,evaluate_lift,original,START
T0=np.r_[GAIT_T0,NOMINAL]
from trajectory import KNOTS,CX,CZ

# Adjustable design envelope, not prescribed dimensions.
LINK = (.24,.43)
LENGTH = (.60,1.10)
WIDTH = (.20,.55)
HEIGHT = ((.32,.68),(.30,.65),(.25,.62),(.25,.62))
MIN_ANGLE = 10.      # plan view, degrees from longitudinal axis
COS_MAX = .98
EDGE = .005          # shank centreline to step nose
CLEAR = .02          # knee, upper link, underside of trunk
SEPARATION = .05     # same side feet and knees
FZ_STAIRS = .5       # N, small numerical/design reserve
WORKERS = 4
ROUND = .001         # report dimensions to the millimetre
FINE = 1000          # original V10 temporal resolution per second
def worst(rows,key='torque'):
    return max(max(r[key]) for r in rows)

def simulate(c,x,T,n=None,raw=False):
    if c==5:
        return evaluate_lift(x,T,n or int(np.ceil(T*4000)))
    d=None if raw else balance(c,x,T)
    return summary(c,x,T,grid(c,n or int(np.ceil(T*FINE))),trim=d)

def violations(r,coarse=False):
    """Positive normalized violations. Extra margin during low resolution search."""
    lift=r['case']==5
    stair=r['case'] in (3,4)
    return np.maximum(0.,[
        (r['maxcos3']-COS_MAX+(.002 if coarse else 0))/.01,
        (.0025-r['minL2'])/.001, (r['roll']-55)/5, (r['pitch']-130)/5,
        (max(r['forceError'],r['momentError'],r['frictionGap'])-2e-5)/.001,
        (r['fkError']-1e-7)/.0001, (r['penetration']-1e-7)/.001,
        ((FZ_STAIRS if stair else -1e-6)-r['minFz'])/1.,
        (CLEAR-r['knee'])/.005,
        ((-1e-9 if lift else CLEAR)-r['structure'])/.005,
        (SEPARATION-min(r['kneeSeparation'],r['footSeparation']))/.01,
        (EDGE+(.00035 if coarse else 0)-(r['corner'] if stair else 1.))/.002])

def admissible(r,coarse=False):
    return not violations(r,coarse).any()

# Additional independent reach check in the one-leg crawling.m coordinates.
_u=np.linspace(0,1,2001)
def _pos(C):
    a,b,c,d=C[:,np.searchsorted(KNOTS[1:-1],_u,side='right')]
    return a+_u*(b+_u*(c+_u*d))
_R2=(_pos(CX)-.28125)**2+(.05*np.sin(2*np.pi*_u))**2
_Z=_pos(CZ)
def planar_reach(x):
    a,b=x[:2]
    return np.max(np.abs((_R2+(x[4]-_Z)**2-a*a-b*b)/(2*a*b)))<=COS_MAX

def in_box(x):
    return (len(x)==8 and all(lo<=v<=hi for v,(lo,hi) in zip(x,[LINK,LINK,LENGTH,WIDTH,*HEIGHT]))
            and x[3]<x[2] and np.degrees(np.arctan2(x[3],x[2]))>=MIN_ANGLE
            and abs(x[0]-x[1])<START<x[4]<sum(x[:2])
            and planar_reach(x))

def check(x,periods=T0):
    if len(periods)!=5:raise ValueError("Five durations required")
    if not in_box(x): raise ValueError('Geometry out of bounds')
    rows=[simulate(i+1,x,t) for i,t in enumerate(periods)]
    for r in rows:
        if not admissible(r): raise ValueError((r['name'],violations(r)))
    return rows

def rounded(x):
    return np.round(np.round(x/ROUND)*ROUND,9)

# Search in correlated variables (sum, difference, length, width, heights).
# For stairs the last two variables express h-(l2+l3) in metres.
def decode(y):
    s,d,L,W,h1,h2,e,f=y
    return rounded(np.array([(s-d)*.5,(s+d)*.5,L,W,s*h1,s*h2,s+e,s+f]))
def encode(x):
    a,b,L,W,h1,h2,h3,h4=x
    s=a+b
    return np.array([s,b-a,L,W,h1/s,h2/s,h3-s,h4-s])

def score(x,n):
    if not in_box(x): return (1e9,1e9)
    try:
        rows=[simulate(c,x,T0[c-1],n) for c in (5,4,3,1,2)]
        v=sum(violations(r,True).sum() for r in rows)
        # Lexicographic: every feasible solution beats every infeasible one.
        return (float(v),worst(rows)+1e-5*sum(max(r['torque']) for r in rows))
    except (ValueError,FloatingPointError):
        return (1e8,1e8)

def improve_planes(x):
    # At fixed dimensions, the two heights are separable. Break minimax
    # ties by minimizing the individual torque peak in each plane.
    x=x.copy()
    limit=worst([simulate(c,x,T0[c-1],180) for c in (1,2,3,4,5)])
    for c in (1,2):
        j=3+c
        lo,hi=HEIGHT[c-1]
        T=T0[c-1]
        def trial(h,n):
            z=x.copy()
            z[j]=round(float(h),6)
            if in_box(z):
                try:
                    r=simulate(c,z,T,n)
                    if c==1:
                        lift=simulate(5,z,T0[-1],n)
                        if not admissible(lift) or max(lift['torque'])>limit+1e-7:return np.inf
                    if admissible(r):return max(r['torque'])
                except ValueError: pass
            return np.inf
        cand=np.unique(np.r_[x[j],np.arange(lo,min(sum(x[:2]),hi)+1e-8,.005)])
        cost0=[trial(h,320) for h in cand]
        h=cand[np.argmin(cost0)]
        cand=np.unique(np.r_[x[j],np.arange(h-.006,h+.0061,ROUND),cand[np.argsort(cost0)[:6]]])
        cost=[trial(h,int(FINE*T)) for h in cand]
        if not np.isfinite(min(cost)): raise ValueError('No feasible planar height')
        x[j]=round(cand[np.argmin(cost)],6)
    return x

def search(equal=True,generations=38,popsize=32,seed=164,workers=WORKERS):
    """Differential evolution, local polling, then dense replay."""
    rng=np.random.default_rng(seed+int(equal))
    lo=np.array([.48,-.17,*[LENGTH[0],WIDTH[0]],.54,.50,-.34,-.34])
    hi=np.array([.86, .17,*[LENGTH[1],WIDTH[1]],.93,.89,-.12,-.12])
    if equal:lo[1]=hi[1]=0.
    seeds=[[.323,.323,.746,.427,.559,.536,.467,.460],X0,[.33,.33,.77,.35,.55,.53,.46,.46],
           [.34,.34,.8,.39,.56,.52,.47,.47],[.31,.34,.78,.36,.55,.51,.45,.45],
           [.29,.35,.765,.345,.54,.50,.44,.44],
           [.32,.32,.76,.35,.53,.51,.44,.44],[.35,.35,.8,.35,.56,.52,.50,.50]]
    ys=rng.uniform(lo,hi,(popsize,len(lo)))
    ys[:len(seeds)]=[encode(s) for s in seeds]
    for i in range(len(seeds),2*popsize//3):
        ys[i]=ys[i%len(seeds)]+rng.normal(size=8)*[.026,.03,.03,.04,.025,.025,.009,.009]
    ys=np.clip(ys,lo,hi)
    pool=ProcessPoolExecutor(workers) if workers>1 else None
    cache={}
    def batch(xx,n):
        missing=list(dict.fromkeys(tuple(x) for x in xx if (tuple(x),n) not in cache))
        fn=pool.map if pool else map
        for key,val in zip(missing,fn(score,map(np.array,missing),repeat(n))):cache[key,n]=val
        return [cache[tuple(x),n] for x in xx]
    try:
        for g in range(generations+1):
            n=68 if g<generations*.8 else 144
            values=batch([decode(y) for y in ys],n)
            best=min(range(popsize),key=values.__getitem__)
            if g%10==0 or g==generations:
                print('Equal' if equal else 'Free',g,'max Nm, violation:',round(values[best][1],4),
                      round(values[best][0],5),decode(ys[best]),flush=True)
            nxt=[]
            for i,y in enumerate(ys):
                a,b,c=rng.choice(np.delete(np.arange(popsize),i),3,replace=False)
                base=ys[best] if rng.random()<.54 else ys[a]
                trial=base+rng.uniform(.38,.93)*(ys[b]-ys[c])
                mask=rng.random(8)<.78
                mask[rng.integers(8)]=True
                nxt.append(np.clip(np.where(mask,trial,y),lo,hi))
            new=batch([decode(y) for y in nxt],n)
            for i in range(popsize):
                if new[i]<values[i]: ys[i]=nxt[i]
        xx=[decode(y) for y in ys]
        x=min(zip(batch(xx,180),range(len(xx))))[1]
        x=xx[x]
        # Include directions that move a link and the step heights together.
        directions=list(np.eye(8)[2:])
        for pair in ([(1,1)] if equal else [(1,1),(1,0),(0,1),(-1,1)]):
            for dh in (0,sum(pair)):
                directions.append(np.array([*pair,0,0,0,0,dh,dh]))
        directions+=[np.array([0,0,0,0,0,0,1,1])]
        for step in (4,2,1):
            for _ in range(7):
                xx=[x]+[rounded(x+sign*step*ROUND*d) for d in directions for sign in (-1,1)]
                idx=min(zip(batch(xx,180),range(len(xx))))[1]
                if idx==0:break
                x=xx[idx]
    finally:
        if pool:pool.shutdown()
    # Retain the best previous four-case design if it remains feasible.
    old=tuple(seeds[0])
    incumbent=score(np.array(old),180)
    if incumbent[0]==0:cache[old,180]=incumbent
    order=sorted(((v,k) for (k,n),v in cache.items() if n==180 and v[0]==0))
    for _,k in order[:20]:
        try:
            x=improve_planes(np.array(k))
            rows=check(x)
            print('Validated:',x,round(worst(rows),6),flush=True)
            return dict(equal=equal,x=x.tolist(),rows=rows,maxTorque=worst(rows),evaluations=len(cache))
        except ValueError as ex:print('Rejected in dense replay:',ex,flush=True);continue
    raise RuntimeError('No feasible geometry found. Review the search envelope or increase generations.')

def save(name,data):
    (HERE/name).write_text(json.dumps(data,indent=2,ensure_ascii=False,allow_nan=False),encoding='utf-8')
def stage_one(generations=38,workers=WORKERS):
    initial=[simulate(i+1,X0,t,raw=True) for i,t in enumerate(GAIT_T0)]+[original()]
    save('initial.json',dict(x=X0.tolist(),rows=initial,maxTorque=worst(initial)))
    for equal,name in [(True,'equal.json'),(False,'independent.json')]:
        save(name,search(equal,generations,workers=workers))

if __name__=='__main__':
    stage_one()
