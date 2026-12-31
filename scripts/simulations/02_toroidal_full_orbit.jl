include(joinpath(@__DIR__,"..","..","src","FullOrbit.jl"))
using .FullOrbit, LinearAlgebra
# SI units, deuteron in idealised vacuum toroidal field.
q=1.602176634e-19; m=3.3435837724e-27
R0=3.; B0=2.; a=1.
B=toroidal_field(R0,B0); E=zero_field
r0=[R0,0.,0.]; v0=[2e5,4e5,0.]
h=2π*m/(abs(q)*B0)/100
sol=solve_orbit(r0,v0,q,m,E,B,h,20000;wall=(R0,a))
out=joinpath(@__DIR__,"..","..","data","simulated","toroidal_full_orbit.csv")
mkpath(dirname(out))
open(out,"w") do io
    println(io,"t,x,y,z,vx,vy,vz,gcx,gcy,gcz,energy")
    for i in eachindex(sol.t)
        r=sol.r[:,i]; v=sol.v[:,i]
        g=gyrocentre(r,v,q,m,B(r,sol.t[i]))
        println(io,join([sol.t[i];r;v;g;m*dot(v,v)/2],","))
    end
end
println("Status: ",sol.status,"; wrote ",out)
