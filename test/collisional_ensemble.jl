using Test, Random, Statistics
if !isdefined(@__MODULE__, :CollisionalEnsemble)
    include(joinpath(@__DIR__,"..","src","CollisionalEnsemble.jl"))
end
@testset "Lorentz scattering" begin
    rng=MersenneTwister(42)
    @test CollisionalEnsemble.scatter(rng,.3,0.,1.)==.3
    @test all(abs(CollisionalEnsemble.scatter(rng,1.,.01,1.))<=1 for _ in 1:1000)
    x=[CollisionalEnsemble.scatter(rng,.5,.01,1.) for _ in 1:50000]
    @test abs(mean(x)-.5*exp(-.01))<.002
    @test abs(var(x)-.01*(1-.5^2))<.001
    @test_throws ArgumentError CollisionalEnsemble.scatter(rng,.3,.1,1.)
    # Isotropic distribution stationary under pitch rotations.
    x=[CollisionalEnsemble.scatter(rng,2rand(rng)-1,.03,1.) for _ in 1:50000]
    @test abs(mean(x))<.01
    @test abs(var(x)-1/3)<.01
end
@testset "Transport fit" begin
    t=collect(0.:10.)
    s=(t=t,variance=2*.3*t,mean_dr=.1*t,batch_variance=hcat(2*.29*t,2*.31*t))
    f=CollisionalEnsemble.transport_fit(s,2.,10.)
    @test f.D≈.3
    @test f.V≈.1
    @test f.D_se≈.01
    @test f.R2≈1.
    @test f.intercept≈0. atol=1e-12
    s2=merge(s,(msd=s.variance.+s.mean_dr.^2,first_exit_time=nothing,energy_error=0.))
    d=CollisionalEnsemble.transport_diagnostics(s2,2.,10.;nu=0.,epsilon=.1,q_safety=1.,R0=3.,speed=1.,r0=.5,a=1.)
    @test d.early_D≈d.late_D
    @test "collisionless control" in d.warnings
    @test_throws ArgumentError CollisionalEnsemble.transport_fit(s,0.,1.)
end
@testset "Ensemble bookkeeping" begin
    # Field parallel to the toroidal direction, with B magnitude constant.
    B(x,t)=[-x[2],x[1],0.]/hypot(x[1],x[2])
    s=CollisionalEnsemble.ensemble(B;N=16,batches=4,n=20,stride=5,ntracks=3,speed=.02,nu=0.,h=.2)
    @test size(s.tracks)==(5,3,3)
    @test length(s.t)==5
    @test s.n_exited==0
    @test s.first_exit_time===nothing
    @test maximum(abs.(s.msd.-(15/16 .* s.variance.+s.mean_dr.^2)))<1e-12
    @test s.energy_error<1e-6
    @test_throws ArgumentError CollisionalEnsemble.ensemble(B;N=4,batches=4)
    # A straight field transports some guiding centres through the circular boundary.
    Bz(x,t)=[0.,0.,1.]
    e=CollisionalEnsemble.ensemble(Bz;N=32,batches=4,n=800,stride=5,speed=.1,nu=0.,h=.1,ntracks=2)
    @test e.first_exit_time!==nothing
    @test e.t[end]<e.first_exit_time
    @test size(e.tracks,1)==length(e.t)
    @test e.n_exited>0
end
