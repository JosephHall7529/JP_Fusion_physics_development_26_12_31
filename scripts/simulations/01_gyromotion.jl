# Load each solver once per Julia session; qualify its API to avoid conflicting exports.
if !isdefined(@__MODULE__, :Particles)
    include(joinpath(@__DIR__,"..","..","src","Particles.jl"))
end
using LinearAlgebra
# Normalised units: |q|=m=B=1; time in inverse cyclotron frequencies.
r0=zeros(3); v0=[1.,0.,0.25]
q=1.; m=1.; B=[0.,0.,1.]; E=zeros(3)
n=400; dt=4π/n
R,V=Particles.integrate_orbit(r0,v0,q,m,E,B,dt,n)
out=joinpath(@__DIR__,"..","..","data","simulated","gyromotion.csv")
mkpath(dirname(out))
open(out,"w") do io
    println(io,"t,x,y,z,x_exact,y_exact,z_exact,energy")
    for i in 1:n+1
        t=(i-1)*dt
        re,_=Particles.exact_orbit(r0,v0,q,m,B[3],t)
        println(io,join([t;R[:,i];re;Particles.kinetic_energy(V[:,i],m)],","))
    end
end
println("Wrote ",out)
