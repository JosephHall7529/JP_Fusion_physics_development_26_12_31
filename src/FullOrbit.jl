module FullOrbit
using LinearAlgebra
export toroidal_field, uniform_field, zero_field, step, solve_orbit, gyrocentre
zero_field(r,t)=zeros(3)
uniform_field(B)=(r,t)->B
function toroidal_field(R0,B0)
    R0>0 || throw(ArgumentError("R0 must be positive"))
    return function(r,t)
        x,y,_=r
        R2=x*x+y*y
        R2>0 || throw(DomainError(R2,"Toroidal field singular on axis"))
        B0*R0/R2*[-y,x,0.]
    end
end
"""Symmetric drift–Boris kick–drift, with fields evaluated at midpoint."""
function step(r,v,q,m,E,B,t,h)
    m>0 || throw(ArgumentError("mass must be positive"))
    rh=r+h/2*v
    e=E(rh,t+h/2); b=B(rh,t+h/2)
    a=q*h/(2m)
    u=v+a*e
    τ=a*b
    σ=2τ/(1+dot(τ,τ))
    vn=u+cross(u+cross(u,τ),σ)+a*e
    return rh+h/2*vn,vn
end
"""Fixed-step full orbit. Stop at first sampled point outside optional circular wall."""
function solve_orbit(r,v,q,m,E,B,h,n;wall=nothing)
    h>0 && n>=0 || throw(ArgumentError("positive step and nonnegative count required"))
    R=zeros(3,n+1); V=similar(R); T=collect(0:n).*h
    R[:,1]=r; V[:,1]=v
    for i in 1:n
        r,v=step(r,v,q,m,E,B,T[i],h)
        R[:,i+1]=r; V[:,i+1]=v
        if wall!==nothing && hypot(hypot(r[1],r[2])-wall[1],r[3])>=wall[2]
            return (t=T[1:i+1],r=R[:,1:i+1],v=V[:,1:i+1],status=:wall)
        end
    end
    return (t=T,r=R,v=V,status=:complete)
end
"""Leading-order local guiding-centre diagnostic, not a reduced solver."""
function gyrocentre(r,v,q,m,b)
    q!=0 && dot(b,b)>0 || throw(ArgumentError("nonzero charge and field required"))
    r+m/q*cross(v,b)/dot(b,b)
end
end
