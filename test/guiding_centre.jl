using Test
if !isdefined(@__MODULE__, :GuidingCentre)
    include(joinpath(@__DIR__,"..","src","GuidingCentre.jl"))
end
@testset "Toroidal guiding centre" begin
    r=[3.,0.,0.]; q=m=B0=1.; R0=3.; vp=.2; mu=.01
    @test GuidingCentre.toroidal_velocity(r,vp,mu,q,m,R0,B0,0.)≈[0.,vp,(mu+vp^2)/3]
    s=GuidingCentre.solve_gc(r,vp,mu,q,m,R0,B0,0.,.01,100)
    @test s.r[:,end]≈[3cos(vp/3),3sin(vp/3),(mu+vp^2)/3]
    e=GuidingCentre.solve_gc(r,vp,mu,q,m,R0,B0,.03,.01,100;parallel=false,gradB=false,curvature=false)
    @test e.r[:,end]≈[3exp(-.01),0.,0.]
end
