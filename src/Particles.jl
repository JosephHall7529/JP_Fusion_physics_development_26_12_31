module Particles
using LinearAlgebra
export exact_orbit, boris_step, integrate_orbit, kinetic_energy

kinetic_energy(v,m) = m*dot(v,v)/2

"""Exact orbit for constant B along z, E=0; signed cyclotron frequency."""
function exact_orbit(r,v,q,m,B,t)
    Ω=q*B/m
    iszero(Ω) && return (r+t*v,copy(v))
    s,c=sincos(Ω*t)
    vx,vy,vz=v
    return (r+[ (vx*s+vy*(1-c))/Ω, (vy*s-vx*(1-c))/Ω, vz*t ],
            [vx*c+vy*s,vy*c-vx*s,vz])
end

"""Boris rotation with trapezoidal position update; uniform static fields."""
function boris_step(r,v,q,m,E,B,dt)
    a=q*dt/(2m)
    u=v+a*E
    t=a*B
    s=2t/(1+dot(t,t))
    w=u+cross(u,t)
    vn=u+cross(w,s)+a*E
    return r+dt*(v+vn)/2,vn
end

function integrate_orbit(r,v,q,m,E,B,dt,n)
    R=zeros(3,n+1); V=similar(R)
    R[:,1]=r; V[:,1]=v
    for i in 1:n
        r,v=boris_step(r,v,q,m,E,B,dt)
        R[:,i+1]=r; V[:,i+1]=v
    end
    return R,V
end
end
