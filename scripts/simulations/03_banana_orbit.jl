# Load each solver once per Julia session; qualify its API to avoid conflicting exports.
if !isdefined(@__MODULE__, :TokamakField)
    include(joinpath(@__DIR__,"..","..","src","TokamakField.jl"))
end
if !isdefined(@__MODULE__, :BananaOrbit)
    include(joinpath(@__DIR__,"..","..","src","BananaOrbit.jl"))
end
using LinearAlgebra
R0=3.; a=1.; B0=2.; q=1.602176634e-19; m=3.3435837724e-27
B=TokamakField.tokamak_field(R0,a,B0,1.,3.)
x=[3.6,0.,0.]; speed=sqrt(2*5000*q/m); pitch=deg2rad(75.)
mu=m*(speed*sin(pitch))^2/(2norm(B(x,0.)))
sol=BananaOrbit.solve_banana([x;speed*cos(pitch)],mu,q,m,B,1e-7,40000;wall=(R0,a))
out=joinpath(@__DIR__,"..","..","data","simulated","banana_orbit.csv"); mkpath(dirname(out))
open(out,"w") do io
    println(io,"t,x,y,z,vparallel,energy")
    for i in eachindex(sol.t)
        y=sol.y[:,i]
        println(io,join([sol.t[i];y;m*y[4]^2/2+mu*norm(B(y[1:3],0.))],","))
    end
end
println(sol.status,"; wrote ",out)
