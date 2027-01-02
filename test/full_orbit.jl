using Test, LinearAlgebra
if !isdefined(@__MODULE__, :FullOrbit)
    include(joinpath(@__DIR__,"..","src","FullOrbit.jl"))
end
@testset "Full orbit" begin
    r=[3.,0.,0.]; v=[.2,.4,.1]; B=FullOrbit.toroidal_field(3.,2.)
    @test B(r,0.)≈[0.,2.,0.]
    @test B([0.,6.,0.],0.)≈[-1.,0.,0.]
    sol=FullOrbit.solve_orbit(r,v,1.,1.,FullOrbit.zero_field,B,.01,1000)
    @test maximum(abs.(sum(abs2,sol.v;dims=1).-dot(v,v)))<1e-12
    rr,vv=FullOrbit.step(r,v,1.,1.,FullOrbit.zero_field,B,0.,.01)
    rb,vb=FullOrbit.step(rr,vv,1.,1.,FullOrbit.zero_field,B,.01,-.01)
    @test rb≈r
    @test vb≈v
    E=FullOrbit.uniform_field([1.,0.,0.]); Z=FullOrbit.uniform_field(zeros(3))
    s=FullOrbit.solve_orbit(r,v,1.,1.,E,Z,.01,100)
    @test s.r[:,end]≈r+v+[.5,0.,0.]
    @test s.v[:,end]≈v+[1.,0.,0.]
    endpoints=[FullOrbit.solve_orbit(r,v,1.,1.,FullOrbit.zero_field,B,1/n,n).r[:,end] for n in (100,200,400,3200)]
    @test norm(endpoints[1]-endpoints[4])/norm(endpoints[2]-endpoints[4])>3.5
    @test norm(endpoints[2]-endpoints[4])/norm(endpoints[3]-endpoints[4])>3.5
end
