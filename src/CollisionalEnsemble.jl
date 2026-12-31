module CollisionalEnsemble
using Random, LinearAlgebra, Statistics
include("BananaOrbit.jl")
using .BananaOrbit: gc_rhs
export scatter, ensemble, transport_fit
"""Random rotation of velocity direction: weak first-order approximation to Lorentz scattering.
Preserves speed and pitch bounds without clipping. nu is deflection frequency."""
function scatter(rng,xi,nu,h)
    nu>=0 && h>=0 || throw(ArgumentError("Negative collision frequency or timestep"))
    nu*h<=0.05 || throw(ArgumentError("Resolve collision timescale: nu*h <= 0.05"))
    nu==0 && return xi
    a,b=sqrt(nu*h).*randn(rng,2)
    d=hypot(a,b)
    clamp(xi*cos(d)+sqrt(max(0.,1-xi^2))*a*(d==0 ? 1. : sin(d)/d),-1.,1.)
end
"""Monoenergetic isotropic test particles launched on one circular surface.
No absorbing wall: stop entire run if a particle leaves the specified domain.
Returns radial displacement moments, energy-weighted moments and independent batch variances."""
function ensemble(B;R0=3.,r0=.5,a=1.,q=1.,m=1.,speed=.04,nu=.001,h=.5,n=2000,N=256,stride=20,seed=42,batches=8,delta=1e-5)
    N>=batches>=2 && n>=stride>=1 && h>0 && speed>0 && 0<r0<a<R0 || throw(ArgumentError("Invalid ensemble configuration"))
    nu>=0 && nu*h<=.05 || throw(ArgumentError("Invalid collision step"))
    steps=collect(0:stride:n); K=length(steps)
    dr=zeros(K,N); energies=zeros(K,N)
    Threads.@threads for j in 1:N
        rng=MersenneTwister(seed+j)
        theta=2π*rand(rng); phi=2π*rand(rng)
        R=R0+r0*cos(theta); x=[R*cos(phi),R*sin(phi),r0*sin(theta)]
        xi=2rand(rng)-1; y=[x;speed*xi]
        mu=m*speed^2*(1-xi^2)/(2norm(B(x,0.)))
        energies[1,j]=m*speed^2/2
        k=1
        for i in 1:n
            f(z)=gc_rhs(z,mu,q,m,B;δ=delta)
            k1=f(y); k2=f(y+h/2*k1); k3=f(y+h/2*k2); k4=f(y+h*k3)
            y=y+h/6*(k1+2k2+2k3+k4)
            x=y[1:3]; r=hypot(hypot(x[1],x[2])-R0,x[3])
            r<a || throw(DomainError(r,"Particle left local transport domain; shorten fit window or enlarge domain"))
            bm=norm(B(x,0.)); v=sqrt(y[4]^2+2mu*bm/m)
            xi=scatter(rng,y[4]/v,nu,h); y[4]=v*xi; mu=m*v^2*(1-xi^2)/(2bm)
            if i%stride==0
                k+=1; dr[k,j]=r-r0; energies[k,j]=m*v^2/2
            end
        end
    end
    t=h.*steps
    variance=vec(var(dr;dims=2)); mean_dr=vec(mean(dr;dims=2))
    bv=hcat([vec(var(dr[:,j:batches:N];dims=2)) for j in 1:batches]...)
    (t=t,mean_dr=mean_dr,variance=variance,msd=vec(mean(dr.^2;dims=2)),batch_variance=bv,energy_error=maximum(abs.(energies./(m*speed^2/2).-1)),N=N)
end
function transport_fit(s,tmin,tmax)
    idx=findall(t->tmin<=t<=tmax,s.t); length(idx)>=3 || throw(ArgumentError("Need at least three samples"))
    t=s.t[idx]; x=t.-mean(t); slope(y)=dot(x,y.-mean(y))/dot(x,x)
    D=slope(s.variance[idx])/2
    batchD=[slope(s.batch_variance[idx,j])/2 for j in axes(s.batch_variance,2)]
    (D=D,V=slope(s.mean_dr[idx]),D_se=std(batchD)/sqrt(length(batchD)),tmin=tmin,tmax=tmax)
end
end
