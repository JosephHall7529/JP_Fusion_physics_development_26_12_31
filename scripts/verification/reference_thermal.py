"""Independent vectorized NumPy reference; same prescribed field as reference_ensemble.
Unlike Julia's per-marker subcycling, use one conservative global substep per case.
Run from any directory: python scripts/verification/reference_thermal.py
"""
from pathlib import Path
import math
import json
import numpy as np
from reference_ensemble import (R0, a, B0, r0, qs, epsilon, field, rhs,
                                validate_derivatives, compact)
VTH, N, SEED, H, NSTEP, STRIDE, BATCHES, TRACKS = .018, 384, 2027, .5, 4000, 80, 8, 6
EDGES = [0., .5, 1., 2., 4., math.inf]
def kernel(x):
    if x < .2:
        return 2/math.sqrt(math.pi)*(2/3/x**2-2/15+x*x/35-x**4/189+x**6/1188)
    ef=math.erf(x)
    G=(ef-2*x/math.sqrt(math.pi)*math.exp(-x*x))/(2*x*x)
    return (ef-G)/x**3

def run(nu_star, model):
    rng=np.random.default_rng(SEED)
    speeds=VTH*np.linalg.norm(rng.normal(size=(N,3)),axis=1)/math.sqrt(2)
    xenergy=(speeds/VTH)**2
    nu_th=nu_star*epsilon**1.5*VTH/(qs*R0)
    nu=np.full(N,nu_th) if model=="constant" else np.array([nu_th*kernel(v/VTH)/kernel(1.) for v in speeds])
    # Make the same stochastic model explicit without clipping the slow-particle rate.
    sub=max(1,math.ceil(max(nu.max()*H/.04,speeds.max()*H/(.02*a))))
    dt=H/sub
    th,ph=rng.uniform(0,2*np.pi,(2,N)); R=R0+r0*np.cos(th)
    x=np.column_stack((R*np.cos(ph),R*np.sin(ph),r0*np.sin(th)))
    xi=rng.uniform(-1,1,N); y=np.column_stack((x,speeds*xi))
    mu=speeds**2*(1-xi**2)/(2*np.linalg.norm(field(x),axis=1))
    t=[0.]; dr=[np.zeros(N)]; tracks=[x[:TRACKS].round(6).tolist()]
    err=0.; exit_time=None; n_exited=0
    for i in range(1,NSTEP*sub+1):
        k1=rhs(y,mu);k2=rhs(y+dt*k1/2,mu);k3=rhs(y+dt*k2/2,mu);k4=rhs(y+dt*k3,mu)
        y=y+dt*(k1+2*k2+2*k3+k4)/6
        x=y[:,:3]; r=np.hypot(np.hypot(x[:,0],x[:,1])-R0,x[:,2])
        if np.any(r>=a):
            exit_time=i*dt;n_exited=int(np.sum(r>=a));break
        bm=np.linalg.norm(field(x),axis=1)
        v=np.sqrt(y[:,3]**2+2*mu*bm)
        err=max(err,float(np.max(np.abs(v*v/speeds**2-1))))
        if nu_th:
            xi=np.clip(y[:,3]/v,-1,1); aa,bb=np.sqrt(nu*dt)*rng.normal(size=(2,N)); d=np.hypot(aa,bb)
            xi=np.clip(xi*np.cos(d)+np.sqrt(np.maximum(0,1-xi**2))*aa*np.sinc(d/np.pi),-1,1)
            y[:,3]=v*xi;mu=v*v*(1-xi*xi)/(2*bm)
        if i%(STRIDE*sub)==0:
            t.append(i*dt);dr.append(r-r0);tracks.append(x[:TRACKS].round(6).tolist())
    dr=np.array(dr); groups=[]
    for lo,hi in zip(EDGES[:-1],EDGES[1:]):
        ids=np.where((xenergy>=lo)&(xenergy<hi))[0]; n=len(ids)
        if not n:continue
        z=dr[:,ids];e=xenergy[ids];nb=min(BATCHES,n//2)
        groups.append(dict(lo=lo,hi=hi if math.isfinite(hi) else None,N=n,fraction=n/N,
                           energy_fraction=float(e.sum()/xenergy.sum()),mean_x=float(e.mean()),mean_x2=float((e*e).mean()),
                           speed=float(speeds[ids].mean()),speed_min=float(speeds[ids].min()),speed_max=float(speeds[ids].max()),nu=float(nu[ids].mean()),nu_min=float(nu[ids].min()),nu_max=float(nu[ids].max()),
                           mean_dr=compact(z.mean(axis=1).tolist()),
                           variance=compact(z.var(axis=1,ddof=1).tolist()) if n>=2 else None,
                           msd=compact((z*z).mean(axis=1).tolist()),
                           batch_variance=compact([z[:,j::nb].var(axis=1,ddof=1).tolist() for j in range(nb)]) if nb>=2 else []))
    print("nu*",nu_star,model,"substeps",sub,"common time",t[-1],"error",err,flush=True)
    return dict(nu_star=nu_star,model=model,nu_th=nu_th,t=t,groups=groups,
                tracks=tracks,track_energy=compact(xenergy[:TRACKS].tolist()),
                mean_x=float(xenergy.mean()),mean_x2=float((xenergy*xenergy).mean()),
                energy_error=err,first_exit_time=exit_time,n_exited=n_exited,requested_time=NSTEP*H,max_substeps=sub)

if __name__=="__main__":
    validate_derivatives()
    # Maxwellian moment checks using large independent sample.
    x=np.sum(np.random.default_rng(42).normal(size=(200000,3))**2,axis=1)/2
    assert abs(x.mean()-1.5)<.02 and abs((x*x).mean()-3.75)<.05
    assert abs(kernel(.2*(1-1e-8))/kernel(.2)-1)<1e-6
    assert abs(kernel(.001)*.001**2-4/(3*math.sqrt(math.pi)))<1e-6
    assert abs(kernel(100)*100**3-1)<1e-4
    print("Maxwellian moment and Coulomb kernel limits passed.",flush=True)
    cases=[run(0.,"coulomb"),run(1.,"coulomb"),run(10.,"coulomb"),run(10.,"constant")]
    data=dict(source="Independent NumPy reference; not Julia output",R0=R0,a=a,B0=B0,r0=r0,q_safety=qs,
              speed=VTH,N=N,seed=SEED,edges=[0.,.5,1.,2.,4.,None],cases=cases)
    path=Path(__file__).resolve().parents[2]/"laboratory/01_particle_dynamics/thermal_example.js"
    cases=data.pop("cases")
    data["cases"]=[]
    path.write_text("window.thermalExample="+json.dumps(data,separators=(",",":"),allow_nan=False)+";\n")
    for j,c in enumerate(cases):
        path.with_name(f"thermal_case_{j}.js").write_text("window.thermalExample.cases.push("+json.dumps(c,separators=(",",":"),allow_nan=False)+");\n")
    print("Wrote",path,flush=True)
