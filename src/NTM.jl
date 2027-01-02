module NTM
export Parameters, terms, rate, equilibria, evolve, flattening_width, resonances, fit_saturation
const μ0 = 4π*1e-7
"""SI units. Full island width in m; eta in ohm m; delta in m^-1.
A is dimensionless bootstrap amplitude. Other terms are optional callbacks
returning inverse metres. No claim of experimental calibration."""
Base.@kwdef struct Parameters
    rs::Float64
    eta::Float64
    delta::Float64
    A::Float64
    wd::Float64
end
function terms(w,p::Parameters)
    p.rs>0 && p.eta>0 && p.wd>0 && w>=0 || throw(ArgumentError("invalid physical parameters"))
    (classical=p.delta, bootstrap=p.A*w/(w^2+p.wd^2))
end
function rate(w,p; extra=(w,t)->0.0,t=0.0)
    d=terms(w,p)
    1.22*p.eta/μ0*(d.classical+d.bootstrap+extra(w,t))
end
"""Positive equilibria for the classical/bootstrap-only model."""
function equilibria(p)
    p.delta<0 && p.A>0 || return Float64[]
    b=p.A/(-p.delta)
    d=b^2-4*p.wd^2
    d<0 && return Float64[]
    hi=(b+sqrt(d))/2
    [p.wd^2/hi,hi]
end
function evolve(w0,p;dt=1e-3,steps=1000,extra=(w,t)->0.0)
    w0>=0 && dt>0 && steps>=0 || throw(ArgumentError("invalid integration parameters"))
    t=collect(0:steps).*dt
    w=zeros(steps+1); w[1]=w0
    f(x,t)=rate(max(x,0),p;extra,t)
    for i in 1:steps
        x=w[i]; x==0 && break
        a=f(x,t[i]); b=f(x+dt*a/2,t[i]+dt/2)
        c=f(x+dt*b/2,t[i]+dt/2); d=f(x+dt*c,t[i]+dt)
        w[i+1]=max(0,x+dt*(a+2b+2c+d)/6)
    end
    (;t,w)
end
"""Transport scaling only; C depends on width convention and closure."""
function flattening_width(χperp,χparallel,Ls,ktheta;C=1.0)
    min(χperp,χparallel,Ls,ktheta,C)>0 || throw(ArgumentError("positive inputs required"))
    C*(χperp/χparallel)^0.25*sqrt(Ls/ktheta)
end
"""All crossings of q=m/n on a sampled radial profile, linear interpolation."""
function resonances(r,q,m,n)
    length(r)==length(q) && length(r)>=2 && all(diff(r).>0) && n>0 || throw(ArgumentError("invalid profile"))
    y=q.-m/n; out=Float64[]
    for i in 1:length(r)-1
        y[i]==0 && push!(out,r[i])
        if y[i]*y[i+1]<0
            push!(out,r[i]-y[i]*(r[i+1]-r[i])/(y[i+1]-y[i]))
        end
    end
    y[end]==0 && push!(out,r[end])
    unique(out)
end
"""Infer A/(-delta) from saturation widths with known wd; not independent coefficients."""
function fit_saturation(widths,wd)
    wd>0 && !isempty(widths) && all(widths.>=wd) || throw(ArgumentError("stable branch widths required"))
    sum(widths .+ wd^2 ./ widths)/length(widths)
end
end
