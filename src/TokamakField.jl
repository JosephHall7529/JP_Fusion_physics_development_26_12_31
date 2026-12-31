module TokamakField
using LinearAlgebra
export tokamak_field, safety_factor, fieldline
safety_factor(r,a,q0,qa)=q0+(qa-q0)*(r/a)^2
"""Circular divergence-free field with prescribed exact field-line safety factor."""
function tokamak_field(R0,a,B0,q0,qa;poloidal=true)
    R0>a>0 && B0>0 && q0>0 && qa>0 || throw(ArgumentError("Invalid geometry or field"))
    function field(x,t)
        X,Y,Z=x; R=hypot(X,Y); R>0 || throw(DomainError(R))
        u=R-R0; r=hypot(u,Z); r<R0 || throw(DomainError(r,"Outside circular coordinate domain"))
        q=safety_factor(r,a,q0,qa)
        q>0 || throw(DomainError(q))
        F=B0*R0
        C=poloidal ? F/(q*sqrt(R0^2-r^2)) : 0.
        er=[X/R,Y/R,0.]; ep=[-Y/R,X/R,0.]
        F/R*ep+C/R*(-Z*er+[0.,0.,u])
    end
end
"""Exact field-line geometry sampled in poloidal angle, with continuous toroidal angle.
Requires nonzero poloidal field and 0<r<R0."""
function fieldline(R0,r,q,theta)
    0<r<R0 && q>0 || throw(ArgumentError("Invalid surface"))
    # unwrap via explicit winding of half-angle phase
    phi=[q*(2atan(sqrt((R0-r)/(R0+r))*sin(mod(t+π,2π)/2-π/2),cos(mod(t+π,2π)/2-π/2))+2π*floor((t+π)/(2π))) for t in theta]
    X=hcat([[ (R0+r*cos(t))*cos(p),(R0+r*cos(t))*sin(p),r*sin(t)] for (t,p) in zip(theta,phi)]...)
    (theta=theta,phi=phi,r=X)
end
end
