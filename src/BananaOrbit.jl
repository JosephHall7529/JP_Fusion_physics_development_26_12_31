module BananaOrbit
using LinearAlgebra
export gc_rhs, solve_banana
"""First-order Hamiltonian guiding-centre equations, static B, E=0.
State [x,y,z,vparallel]; mu constant. Cartesian central differences."""
function gc_rhs(y,mu,q,m,B;mirror=true,gradB=true,curvature=true,parallel=true,δ=1e-5)
    x=y[1:3]; v=y[4]; bv=B(x,0.); bmag=norm(bv); b=bv/bmag
    G=zeros(3); D=zeros(3,3)
    for j in 1:3
        e=zeros(3); e[j]=δ
        bp=B(x+e,0.); bm=B(x-e,0.)
        G[j]=(norm(bp)-norm(bm))/(2δ)
        D[:,j]=(bp/norm(bp)-bm/norm(bm))/(2δ)
    end
    curlb=[D[3,2]-D[2,3],D[1,3]-D[3,1],D[2,1]-D[1,2]]
    # Bstar formulation retains parallel symplectic correction.
    bs=bv+(curvature ? m*v/q*curlb : zeros(3))
    den=dot(b,bs)
    abs(den)>1e-10*bmag || throw(DomainError(den,"Guiding-centre singularity"))
    dx=(parallel ? v*bs/den : zeros(3))+(gradB ? mu/q*cross(b,G)/den : zeros(3))
    dv=mirror ? -mu/m*dot(bs,G)/den : 0.
    [dx;dv]
end
function solve_banana(y,mu,q,m,B,h,n;wall=nothing,kwargs...)
    h>0 && n>=0 || throw(ArgumentError("Invalid grid"))
    f(y)=gc_rhs(y,mu,q,m,B;kwargs...)
    Y=zeros(4,n+1); Y[:,1]=y
    for i in 1:n
        k1=f(y); k2=f(y+h/2*k1); k3=f(y+h/2*k2); k4=f(y+h*k3)
        y=y+h/6*(k1+2k2+2k3+k4); Y[:,i+1]=y
        if wall!==nothing && hypot(hypot(y[1],y[2])-wall[1],y[3])>=wall[2]
            return (t=collect(0:i).*h,y=Y[:,1:i+1],status=:wall)
        end
    end
    (t=collect(0:n).*h,y=Y,status=:complete)
end
end
