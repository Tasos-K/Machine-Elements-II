"""Vertical start-up. Same height law and leg branch as vaggelis.m."""
import numpy as np
from model import _core, summarize_samples, JOINT, time_rms

START = .080           # hip above ground [m], underside just tangent at t=0
NOMINAL = .600         # duration in the source [s]
THICKNESS = .160       # V10 trunk, centered on hip plane
MASS, LINK_MASS, G = 55., .5, 9.81
FIELDS = ('torque','rpm','power')

def motion(h0,hf,T,u):
    if not (0<h0<hf and T>0):
        raise ValueError('The lift must have positive stroke and duration')
    d=hf-h0
    return (h0+d*u**3*(10+u*(-15+6*u)),
            d*30*u*u*(1-u)**2/T,
            d*60*u*(1-u)*(1-2*u)/T**2)

def planar(a,b,h0,hf,T,u,*,history=False):
    """Solve the planar equations of vaggelis.m for a thigh a and shank b.
    p and q are signed vertical projections above and below the knee.
    They can have opposite signs for unequal links.
    """
    if not abs(a-b)<h0<hf<a+b: raise ValueError('Unreachable vertical lift')
    h,v,acc=motion(h0,hf,T,u)
    p=.5*(h+(a*a-b*b)/h)
    q=h-p
    d=np.sqrt(np.maximum(0.,a*a-p*p))
    if np.min(d)<1e-8: raise ValueError('Singular knee')
    pd=q*v/h
    qd=p*v/h
    pdd=q*acc/h+(a*a-b*b)*v*v/h**3
    qdd=acc-pdd
    dd=-p*pd/d
    w2=pd/d
    w3=-qd/d
    a2=(pdd-dd*w2)/d
    a3=(-qdd-dd*w3)/d
    # Knee K=(-d,q). With the tip fixed, the shank COM is K/2.
    ax=(pd*pd+p*pdd+dd*dd)/d
    ay=qdd
    m=LINK_MASS
    N=MASS*(G+acc)/4
    MB=m*b*b/3*a3+m/2*(d*ay+q*ax)+m*G*d/2-N*d
    fx=-m*ax/2
    fy=N-m*(G+ay/2)
    MA=m*a*a/3*a2-m/2*d*acc+MB+d*fy-p*fx-m*G*d/2
    tau=np.column_stack((np.zeros_like(u),MA,MB))
    speed=np.column_stack((np.zeros_like(u),w2,w3-w2))
    if history:
        return np.stack((tau,speed*30/np.pi,tau*speed),axis=1)
    loc={}
    row=dict(case=5,name='lift',h0=h0,hf=float(hf),period=float(T),samples=len(u),
             trim=None,minFz=float(N.min()),maxFz=float(N.max()),peaks=loc,
             knee=float(q.min()),structure=float(h0-THICKNESS/2),corner=None,
             maxcos3=float(np.max(np.abs((h*h-a*a-b*b)/(2*a*b)))),
             pitch=float(np.degrees(np.arctan2(d,p)).max()))
    for name,val in zip(FIELDS,(tau,speed*30/np.pi,tau*speed)):
        row[name+'_rms']=time_rms(u,val).tolist()
        val=np.abs(val)
        i,j=np.unravel_index(val.argmax(),val.shape)
        row[name]=val.max(axis=0).tolist()
        loc[name]=dict(value=float(val[i,j]),time=float(T*u[i]),leg='all',joint=JOINT[j])
    return row

def spatial(x,h0,hf,T,u,*,history=False):
    """Countercheck the same motion in V10 with all four feet stationary."""
    x=np.ascontiguousarray(x,dtype=float)
    L,W=x[2:4]/2
    hips=np.array([[-L,W,0],[-L,-W,0],[L,W,0],[L,-W,0]])
    feet=hips.copy()
    feet[:,1]+=[.1,-.1,.1,-.1]
    h,v,acc=motion(h0,hf,T,u)
    data=np.zeros((len(u),55))
    data[:,2]=h
    data[:,5]=v
    data[:,8]=acc
    data[:,15:27]=feet.ravel()
    data[:,51:]=1.
    out=np.empty((len(u),52))
    nil=np.empty(0)
    status=_core(len(u),x,1,data,hips,0,nil,nil,.8,out)
    if status or not np.isfinite(out).all():
        raise ValueError('V10 lift balance failed')
    if history:
        return out[:,:36].reshape(-1,3,12)
    return summarize_samples(5,T,u,out)

def evaluate_lift(x,T,n,h0=START):
    # The envelope enforces the limits for each model independently.
    hf=float(x[4])
    u=np.linspace(0.,1.,int(n)+1)
    p=planar(*x[:2],h0,hf,T,u)
    s=spatial(x,h0,hf,T,u)
    row=dict(s,h0=h0,hf=hf,planar=p,v10=s,peaks={},maxFz=p['maxFz'],
             minFz=min(p['minFz'],s['minFz']))
    for name in FIELDS:
        row[name]=np.maximum(p[name],s[name]).tolist()
        rms=name+'_rms'
        row[rms]=np.maximum(p[rms],s[rms]).tolist()
        label='v10' if max(s[name])>max(p[name]) else 'planar'
        row['peaks'][name]=dict(row[label]['peaks'][name],model=label)
    return row

def original():
    return planar(.4,.4,.07,.5,NOMINAL,np.linspace(0,1,2401))
