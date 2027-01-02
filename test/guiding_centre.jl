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

@testset "Orbit lab closed-form coupled displacement benchmark" begin
    R0=3.; B0=q=m=1.; vp=.12; vperp=.12; mu=vperp^2/2; E=.005
    r=[R0,0.,vperp]; h=.05; n=1200; t=h*n; k=E/(B0*R0)
    I=expm1(k*t)/k
    coupled=GuidingCentre.solve_gc(r,vp,mu,q,m,R0,B0,E,h,n)
    R=R0*exp(-k*t); phi=vp/R0*I
    @test coupled.r[:,end] ≈ [R*cos(phi),R*sin(phi),vperp+mu*I/R0+vp^2*t/R0] atol=1e-8
    noE=GuidingCentre.solve_gc(r,vp,mu,q,m,R0,B0,E,h,n;electric=false)
    displacement(x)=[R0*atan(x[2],x[1]),hypot(x[1],x[2])-R0,x[3]-vperp]
    # At t=60 the toroidal angle remains below pi, so atan is continuous.
    residual=displacement(coupled.r[:,end]) - (displacement(noE.r[:,end])+[0.,R-R0,0.])
    @test residual ≈ [vp*(I-t),0.,mu/R0*(I-t)] atol=1e-8
end
