module ThermalEnsemble
using Random, Statistics
include("CollisionalEnsemble.jl")
using .CollisionalEnsemble: ensemble, transport_fit
export maxwellian_speeds, deflection_kernel, deflection_frequency, thermal_ensemble, thermal_moments

"""v_th = sqrt(2 k_B T/m); each Cartesian component has variance v_th^2/2."""
function maxwellian_speeds(rng,N,vth)
    N>0 && isfinite(vth) && vth>0 || throw(ArgumentError("Invalid Maxwellian"))
    [vth/sqrt(2)*sqrt(sum(abs2,randn(rng,3))) for _ in 1:N]
end

"""Same-species Maxwellian background test-particle deflection kernel.
Use the small-x series to avoid subtractive cancellation. x=v/v_th."""
function deflection_kernel(x::Real)
    isfinite(x) && x>0 || throw(ArgumentError("Speed ratio must be positive"))
    x=Float64(x)
    if x<.2
        # (erf(x)-G(x))/x^3 = 2/sqrt(pi) sum_k [(-x^2)^k/k! * 2/((2k+1)(2k+3))]/x^2
        return 2/sqrt(pi)*(2/3/x^2-2/15+x^2/35-x^4/189+x^6/1188)
    end
    ef=ccall((:erf,Base.Math.libm),Cdouble,(Cdouble,),x)
    G=(ef-2x/sqrt(pi)*exp(-x^2))/(2x^2)
    (ef-G)/x^3
end
"""Normalize the Coulomb deflection frequency to nu_th at v=v_th."""
function deflection_frequency(v,vth,nu_th;model=:coulomb)
    v>0 && vth>0 && isfinite(nu_th) && nu_th>=0 || throw(ArgumentError("Invalid scattering input"))
    model in (:coulomb,:constant) || throw(ArgumentError("Unknown scattering model"))
    (model==:constant || nu_th==0) && return Float64(nu_th)
    nu_th*deflection_kernel(v/vth)/deflection_kernel(1.)
end

"""Group markers by their conserved launch energy E/kT=v²/v_th². All groups
share the common pre-first-exit time axis; no filtering by later survival."""
function thermal_ensemble(B;vth=.025,nu_th=.001,N=512,seed=42,batches=8,edges=[0.,.5,1.,2.,4.,Inf],
                          model=:coulomb,kwargs...)
    length(edges)>=2 && first(edges)==0 && last(edges)==Inf && all(diff(edges).>0) ||
        throw(ArgumentError("Energy edges must increase from zero to Inf"))
    speeds=maxwellian_speeds(MersenneTwister(seed),N,vth)
    x=(speeds./vth).^2
    frequencies=[deflection_frequency(v,vth,nu_th;model=model) for v in speeds]
    s=ensemble(B;speed=vth,nu=nu_th,N=N,seed=seed,batches=batches,particle_speeds=speeds,
               particle_frequencies=frequencies,retain_displacements=true,kwargs...)
    groups=NamedTuple[]
    for b in 1:length(edges)-1
        ids=findall(z->edges[b]<=z<edges[b+1],x); count=length(ids)
        count==0 && continue
        dr=s.displacements[:,ids]; xb=x[ids]; nb=min(batches,count÷2)
        variance=count>=2 ? vec(var(dr;dims=2)) : nothing
        bv=nb>=2 ? [vec(var(dr[:,j:nb:count];dims=2)) for j in 1:nb] : Vector{Float64}[]
        push!(groups,(lo=edges[b],hi=isfinite(edges[b+1]) ? edges[b+1] : nothing,
            N=count,fraction=count/N,energy_fraction=sum(xb)/sum(x),mean_x=mean(xb),mean_x2=mean(xb.^2),
            speed=mean(speeds[ids]),speed_min=minimum(speeds[ids]),speed_max=maximum(speeds[ids]),nu=mean(frequencies[ids]),nu_min=minimum(frequencies[ids]),nu_max=maximum(frequencies[ids]),
            mean_dr=vec(mean(dr;dims=2)),variance=variance,msd=vec(mean(dr.^2;dims=2)),batch_variance=bv))
    end
    (ensemble=s,groups=groups,energy=x,mean_x=mean(x),mean_x2=mean(x.^2),edges=edges,
     track_energy=x[1:size(s.tracks,2)],model=String(model),nu_th=nu_th,vth=vth)
end

"""Approximate Maxwellian convolution of piecewise-constant D(E), using the
actual particle energy moments. Missing group fits make the convolution missing."""
function thermal_moments(t,groups,tmin,tmax)
    fits=NamedTuple[]
    for g in groups
        fit=nothing
        if g.N>=4 && length(g.batch_variance)>=2 && count(v->tmin<=v<=tmax,t)>=3
            fit=transport_fit((t=t,mean_dr=g.mean_dr,variance=g.variance,
                batch_variance=hcat(g.batch_variance...)),tmin,tmax)
        end
        push!(fits,(;g...,fit=fit))
    end
    isempty(fits) && return (groups=fits,moments=nothing)
    any(g->g.fit===nothing,fits) && return (groups=fits,moments=nothing)
    L0=sum(g.fraction*g.fit.D for g in fits)
    L1=sum(g.fraction*g.mean_x*g.fit.D for g in fits)
    L2=sum(g.fraction*g.mean_x2*g.fit.D for g in fits)
    mean_x=sum(g.fraction*g.mean_x for g in fits)
    # Q_E is the total kinetic energy flux. This is a hypothetical local diffusion-only closure;
    # neither heat flux after convection subtraction nor ambipolar transport is being solved.
    (groups=fits,moments=(L0=L0,L1=L1,L2=L2,D_energy=L1/mean_x,
        particle_temperature=L1-1.5L0,energy_temperature=L2-1.5L1))
end
end
