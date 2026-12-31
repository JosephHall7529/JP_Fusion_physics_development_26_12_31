"""Independent NumPy reference for the Julia GC ensemble; produces a browser demo.
Uses analytic cylindrical derivatives rather than Julia's Cartesian differences.
The RNG and step arithmetic differ; compare statistical quantities, not paths.
Run from any directory: python scripts/verification/reference_ensemble.py
"""
from pathlib import Path
import json
import numpy as np

R0, a, B0, r0, speed, q0, qa = 3., 1., 1., .5, .025, 1., 3.
epsilon, qs = r0/R0, q0+(qa-q0)*(r0/a)**2
N, n, h, stride, batches, ntracks, seed = 256, 4000, .5, 80, 8, 6, 42

def geometry(x):
    """Cylindrical B and exact dB/dR,dB/dZ, all in the local orthonormal basis."""
    X,Y,Z=x.T
    R=np.hypot(X,Y); u=R-R0; s=u*u+Z*Z
    er=np.stack((X/R,Y/R,np.zeros_like(R)),axis=1)
    ep=np.stack((-Y/R,X/R,np.zeros_like(R)),axis=1)
    q=q0+(qa-q0)*s/a**2
    C=B0*R0/(q*np.sqrt(R0**2-s))
    dlogC=- (qa-q0)/(a*a*q)+.5/(R0**2-s)
    A=C/R; dAR=A*(2*u*dlogC-1/R); dAZ=A*2*Z*dlogC
    B=np.stack((-A*Z,B0*R0/R,A*u),axis=1)
    BR=np.stack((-dAR*Z,-B0*R0/R**2,dAR*u+A),axis=1)
    BZ=np.stack((-dAZ*Z-A,np.zeros_like(R),dAZ*u),axis=1)
    return R,er,ep,B,BR,BZ

def rowdot(a,b): return np.sum(a*b,axis=1)
def cart(v,er,ep):
    z=np.zeros_like(er); z[:,2]=v[:,2]
    return v[:,0,None]*er+v[:,1,None]*ep+z

def field(x):
    R,er,ep,B,_,_=geometry(x)
    return cart(B,er,ep)

def derivatives(x):
    R,er,ep,B,BR,BZ=geometry(x)
    mag=np.linalg.norm(B,axis=1); b=B/mag[:,None]
    gR=rowdot(b,BR); gZ=rowdot(b,BZ)
    dR=(BR-b*gR[:,None])/mag[:,None]
    dZ=(BZ-b*gZ[:,None])/mag[:,None]
    curl=np.stack((-dZ[:,1],dZ[:,0]-dR[:,2],dR[:,1]+b[:,1]/R),axis=1)
    G=np.stack((gR,np.zeros_like(R),gZ),axis=1)
    return cart(B,er,ep),mag,cart(G,er,ep),cart(curl,er,ep)

def rhs(y,mu):
    B,mag,G,curl=derivatives(y[:,:3]); b=B/mag[:,None]
    v=y[:,3]; Bs=B+v[:,None]*curl; den=rowdot(b,Bs)
    dx=(v[:,None]*Bs+mu[:,None]*np.cross(b,G))/den[:,None]
    dv=-mu*rowdot(Bs,G)/den
    return np.column_stack((dx,dv))

def validate_derivatives():
    rng=np.random.default_rng(2026)
    th=rng.uniform(0,2*np.pi,100); ph=rng.uniform(0,2*np.pi,100)
    r=rng.uniform(.1,.9,100); R=R0+r*np.cos(th)
    x=np.column_stack((R*np.cos(ph),R*np.sin(ph),r*np.sin(th)))
    _,_,G,curl=derivatives(x)
    d=1e-5; cols=[]; grad=[]
    for e in np.eye(3):
        bp,bm=field(x+d*e),field(x-d*e)
        mp,mm=np.linalg.norm(bp,axis=1),np.linalg.norm(bm,axis=1)
        cols.append((bp/mp[:,None]-bm/mm[:,None])/(2*d))
        grad.append((mp-mm)/(2*d))
    c=np.stack((cols[1][:,2]-cols[2][:,1],cols[2][:,0]-cols[0][:,2],cols[0][:,1]-cols[1][:,0]),axis=1)
    np.testing.assert_allclose(G,np.array(grad).T,atol=2e-9)
    np.testing.assert_allclose(curl,c,atol=2e-9)
    print("Analytic derivatives agree with Cartesian finite differences.",flush=True)

def compact(x):
    """Keep 10 significant digits in serialized floating-point moments."""
    if isinstance(x,list): return [compact(v) for v in x]
    if isinstance(x,float): return float(format(x,".10g"))
    return x

def run(nu_star):
    nu=nu_star*epsilon**1.5*speed/(qs*R0)
    rng=np.random.default_rng(seed)
    th,ph=rng.uniform(0,2*np.pi,(2,N)); R=R0+r0*np.cos(th)
    x=np.column_stack((R*np.cos(ph),R*np.sin(ph),r0*np.sin(th)))
    xi=rng.uniform(-1,1,N); y=np.column_stack((x,speed*xi))
    mu=speed**2*(1-xi**2)/(2*np.linalg.norm(field(x),axis=1))
    t=[0.]; dr=[np.zeros(N)]; tracks=[x[:ntracks].round(6).tolist()]
    energy_error=0.; exit_time=None; n_exited=0
    for i in range(1,n+1):
        k1=rhs(y,mu); k2=rhs(y+h*k1/2,mu); k3=rhs(y+h*k2/2,mu); k4=rhs(y+h*k3,mu)
        y=y+h*(k1+2*k2+2*k3+k4)/6
        x=y[:,:3]; r=np.hypot(np.hypot(x[:,0],x[:,1])-R0,x[:,2])
        if np.any(r>=a):
            exit_time=i*h; n_exited=int(np.sum(r>=a))
            break
        bm=np.linalg.norm(field(x),axis=1)
        v=np.sqrt(y[:,3]**2+2*mu*bm)
        energy_error=max(energy_error,float(np.max(np.abs(v**2/speed**2-1))))
        if nu:
            xi=y[:,3]/v; aa,bb=np.sqrt(nu*h)*rng.normal(size=(2,N)); d=np.hypot(aa,bb)
            xi=np.clip(xi*np.cos(d)+np.sqrt(np.maximum(0,1-xi**2))*aa*np.sinc(d/np.pi),-1,1)
            y[:,3]=v*xi; mu=v*v*(1-xi*xi)/(2*bm)
        if i%stride==0:
            t.append(i*h); dr.append(r-r0); tracks.append(x[:ntracks].round(6).tolist())
    dr=np.array(dr); var=dr.var(axis=1,ddof=1); mean=dr.mean(axis=1); msd=(dr**2).mean(axis=1)
    bv=np.array([dr[:,j::batches].var(axis=1,ddof=1) for j in range(batches)])
    print(nu_star, "samples",len(t),"end",t[-1],"max energy error",energy_error,flush=True)
    return dict(nu_star=nu_star,nu=nu,h=h,t=t,mean_dr=compact(mean.tolist()),variance=compact(var.tolist()),
                msd=compact(msd.tolist()),batch_variance=compact(bv.tolist()),tracks=tracks,first_exit_time=exit_time,
                n_exited=n_exited,energy_error=energy_error,requested_time=n*h,fit=None)

if __name__=="__main__":
    validate_derivatives()
    # Check single-step Lorentz generator moments with seeded independent draws.
    rng=np.random.default_rng(7); xi=.5; nu_h=.01
    aa,bb=np.sqrt(nu_h)*rng.normal(size=(2,200000)); d=np.hypot(aa,bb)
    pitch=xi*np.cos(d)+np.sqrt(1-xi*xi)*aa*np.sinc(d/np.pi)
    assert np.max(np.abs(pitch))<=1+1e-14
    assert abs(pitch.mean()-xi*np.exp(-nu_h))<.001
    assert abs(pitch.var()-nu_h*(1-xi*xi))<.0005
    print("Lorentz scattering moment checks passed.",flush=True)
    cases=[run(x) for x in (0.,.01,.1,1.,10.,30.)]
    data=dict(source="Independent NumPy reference (analytic field derivatives; not Julia output)",
              R0=R0,a=a,B0=B0,r0=r0,q_safety=qs,speed=speed,N=N,seed=seed,
              parallel=True,mirror=True,gradB=True,curvature=True,cases=cases)
    path=Path(__file__).resolve().parents[2]/"laboratory/01_particle_dynamics/ensemble_example.js"
    path.write_text("window.ensembleExample="+json.dumps(data,separators=(",",":"),allow_nan=False)+";\n")
    print("Wrote",path,flush=True)
