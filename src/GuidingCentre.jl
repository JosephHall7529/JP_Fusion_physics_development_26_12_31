module GuidingCentre
using LinearAlgebra
export toroidal_velocity, solve_gc
"""Leading-order guiding centre in vacuum toroidal B, constant vertical E.
SI units; mu is magnetic moment in J/T. Switches are diagnostic ablations."""
function toroidal_velocity(r,vpar,mu,q,m,R0,B0,Ez;parallel=true,electric=true,gradB=true,curvature=true)
    x,y,z=r; R=hypot(x,y)
    R>0 && B0>0 && q!=0 || throw(DomainError(R,"Require R>0, B0>0, nonzero charge"))
    B=B0*R0/R
    er=[x/R,y/R,0.]; b=[-y/R,x/R,0.]
    vz=(gradB ? mu/(q*R) : 0.)+(curvature ? m*vpar^2/(q*B*R) : 0.)
    (parallel ? vpar*b : zeros(3))-(electric ? Ez/B*er : zeros(3))+[0.,0.,vz]
end
"""Fixed-step RK4; vpar and mu constant in this restricted leading-order model."""
function solve_gc(r,vpar,mu,q,m,R0,B0,Ez,h,n;wall=nothing,kwargs...)
    h>0 && n>=0 || throw(ArgumentError("Invalid time grid"))
    f(x)=toroidal_velocity(x,vpar,mu,q,m,R0,B0,Ez;kwargs...)
    X=zeros(3,n+1); X[:,1]=r
    for i in 1:n
        k1=f(r); k2=f(r+h/2*k1); k3=f(r+h/2*k2); k4=f(r+h*k3)
        r=r+h/6*(k1+2k2+2k3+k4); X[:,i+1]=r
        if wall!==nothing && hypot(hypot(r[1],r[2])-R0,r[3])>=wall
            return (t=collect(0:i).*h,r=X[:,1:i+1],status=:wall)
        end
    end
    (t=collect(0:n).*h,r=X,status=:complete)
end
end
