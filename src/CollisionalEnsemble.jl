module CollisionalEnsemble
using Random, LinearAlgebra, Statistics
include("BananaOrbit.jl")
using .BananaOrbit: gc_rhs
export scatter, ensemble, transport_fit, transport_diagnostics

"""Weak first-order Lorentz pitch-angle scattering via tangent-plane rotation."""
function scatter(rng,xi,nu,h)
    abs(xi)<=1 && nu>=0 && h>=0 || throw(ArgumentError("Invalid pitch or collision step"))
    nu*h<=0.05 || throw(ArgumentError("Resolve collision timescale: nu*h <= 0.05"))
    (nu==0 || h==0) && return xi
    a,b=sqrt(nu*h).*randn(rng,2)
    d=hypot(a,b)
    clamp(xi*cos(d)+sqrt(max(0.,1-xi^2))*a*(d==0 ? 1. : sin(d)/d),-1.,1.)
end

"""Local ensemble. Truncate ALL statistics to the last sample before the
first wall crossing; never fit a survivor-only population. Record a small
subset of trajectories at exactly the same times as the moments."""
function ensemble(B;R0=3.,r0=.5,a=1.,q=1.,m=1.,speed=.04,nu=.001,h=.5,n=2000,N=256,stride=20,seed=42,batches=8,delta=1e-5,
                  ntracks=12,parallel=true,mirror=true,gradB=true,curvature=true,
                  particle_speeds=nothing,particle_frequencies=nothing,retain_displacements=false,max_substeps=10000)
    N>=2*batches && batches>=2 && n>=stride>=1 && h>0 && speed>0 && 0<r0<a<R0 &&
        m>0 && q!=0 && delta>0 && 0<=ntracks<=N || throw(ArgumentError("Invalid ensemble configuration"))
    nu>=0 && (particle_frequencies!==nothing || nu*h<=.05) || throw(ArgumentError("Invalid collision step"))
    speeds=particle_speeds===nothing ? fill(Float64(speed),N) : Float64.(particle_speeds)
    frequencies=particle_frequencies===nothing ? fill(Float64(nu),N) : Float64.(particle_frequencies)
    length(speeds)==length(frequencies)==N && all(v->isfinite(v)&&v>0,speeds) &&
        all(v->isfinite(v)&&v>=0,frequencies) || throw(ArgumentError("Invalid particle speeds/frequencies"))
    # Subcycle the entire orbit/collision split for thermal markers, not merely the pitch kick.
    # No low-energy cutoff or collision-frequency cap. Fail explicitly if a requested run is too stiff.
    substeps=ones(Int,N)
    if particle_speeds!==nothing || particle_frequencies!==nothing
        for j in 1:N
            required=max(1.,frequencies[j]*h/.04,speeds[j]*h/(.02*a))
            required<=max_substeps || throw(ArgumentError("Thermal marker needs too many substeps; reduce h"))
            substeps[j]=ceil(Int,required)
        end
    end
    steps=collect(0:stride:n); K=length(steps)
    dr=zeros(K,N); tracks=zeros(K,ntracks,3)
    energy_error=zeros(N); first_exit=fill(n+1,N); exit_time=fill(Inf,N)
    Threads.@threads for j in 1:N
        rng=MersenneTwister(seed+j)
        v0=speeds[j]; nuj=frequencies[j]; dt=h/substeps[j]
        theta=2π*rand(rng); phi=2π*rand(rng)
        R=R0+r0*cos(theta); x=[R*cos(phi),R*sin(phi),r0*sin(theta)]
        xi=2rand(rng)-1; y=[x;v0*xi]
        mu=m*v0^2*(1-xi^2)/(2norm(B(x,0.)))
        j<=ntracks && (tracks[1,j,:]=x)
        k=1; r=r0
        for i in 1:n
            for sub in 1:substeps[j]
                f(z)=gc_rhs(z,mu,q,m,B;δ=delta,parallel=parallel,mirror=mirror,gradB=gradB,curvature=curvature)
                k1=f(y); k2=f(y+dt/2*k1); k3=f(y+dt/2*k2); k4=f(y+dt*k3)
                y=y+dt/6*(k1+2k2+2k3+k4)
                x=y[1:3]; r=hypot(hypot(x[1],x[2])-R0,x[3])
                if r>=a
                    first_exit[j]=i
                    exit_time[j]=(i-1)*h+sub*dt
                    break
                end
                bm=norm(B(x,0.)); v=sqrt(y[4]^2+2mu*bm/m)
                energy_error[j]=max(energy_error[j],abs(v^2/v0^2-1))
                xi=scatter(rng,clamp(y[4]/v,-1.,1.),nuj,dt)
                y[4]=v*xi; mu=m*v^2*(1-xi^2)/(2bm)
            end
            first_exit[j]<=n && break
            if i%stride==0
                k+=1; dr[k,j]=r-r0
                j<=ntracks && (tracks[k,j,:]=x)
            end
        end
    end
    cutoff=minimum(first_exit); keep=findall(<(cutoff),steps)
    dr=dr[keep,:]; t=h.*steps[keep]
    bv=hcat([vec(var(dr[:,j:batches:N];dims=2)) for j in 1:batches]...)
    (t=t,mean_dr=vec(mean(dr;dims=2)),variance=vec(var(dr;dims=2)),
     msd=vec(mean(dr.^2;dims=2)),batch_variance=bv,tracks=tracks[keep,:,:],
     energy_error=maximum(energy_error),N=N,first_exit_time=cutoff<=n ? minimum(exit_time) : nothing,
     n_exited=count(<=(n),first_exit),requested_time=n*h,
     displacements=retain_displacements ? dr : nothing,speeds=speeds,frequencies=frequencies,
     max_substeps=maximum(substeps))
end

function transport_fit(s,tmin,tmax)
    idx=findall(t->tmin<=t<=tmax,s.t)
    length(idx)>=3 || throw(ArgumentError("Need at least three samples"))
    t=s.t[idx]; x=t.-mean(t)
    slope(y)=dot(x,y.-mean(y))/dot(x,x)
    y=s.variance[idx]; D=slope(y)/2
    intercept=mean(y)-2D*mean(t)
    residual=y.-(intercept.+2D.*t)
    ss=dot(y.-mean(y),y.-mean(y))
    R2=ss>0 ? 1-dot(residual,residual)/ss : nothing
    batchD=[slope(s.batch_variance[idx,j])/2 for j in axes(s.batch_variance,2)]
    (D=D,V=slope(s.mean_dr[idx]),D_se=std(batchD)/sqrt(length(batchD)),
     tmin=first(t),tmax=last(t),intercept=intercept,R2=R2,samples=length(t))
end

"""Heuristic diagnostics, not a declaration of convergence. tau_b is
an inverse bounce-frequency scale, not a full bounce period."""
function transport_diagnostics(s,tmin,tmax;nu,epsilon,q_safety,R0,speed,r0,a)
    fit=transport_fit(s,tmin,tmax)
    fit.samples>=6 || throw(ArgumentError("Diagnostics need at least six samples"))
    mid=(fit.tmin+fit.tmax)/2
    early=transport_fit(s,fit.tmin,mid)
    late=transport_fit(s,mid,fit.tmax)
    tau_b=q_safety*R0/(speed*sqrt(epsilon))
    width=fit.tmax-fit.tmin
    excursion=sqrt(maximum(s.msd[findall(t->fit.tmin<=t<=fit.tmax,s.t)]))
    local_ratio=excursion/min(r0,a-r0)
    # These explicitly chosen screening thresholds are not universal physics criteria.
    warnings=String[]
    nu==0 && push!(warnings,"collisionless control")
    fit.tmin<2*tau_b && push!(warnings,"early orbital transient")
    width<2*tau_b && push!(warnings,"short bounce-scale fit")
    nu>0 && nu*width/epsilon<3 && push!(warnings,"few detrapping-scale intervals")
    local_ratio>.25 && push!(warnings,"large radial excursion")
    s.first_exit_time!==nothing && push!(warnings,"run truncated before boundary crossing")
    fit.D<=0 && push!(warnings,"nonpositive slope")
    abs(early.D-late.D)>max(2*fit.D_se,.25*abs(fit.D)) && push!(warnings,"split-window disagreement")
    fit.R2!==nothing && fit.R2<.9 && push!(warnings,"weak linearity")
    fit.D_se>0 && abs(fit.D)<2*fit.D_se && push!(warnings,"slope unresolved by batch error")
    s.energy_error>1e-3 && push!(warnings,"energy drift above 0.1%")
    (;fit...,early_D=early.D,late_D=late.D,tau_b=tau_b,bounce_scales=width/tau_b,
      detrapping_scales=nu*width/epsilon,local_ratio=local_ratio,warnings=warnings)
end
end
