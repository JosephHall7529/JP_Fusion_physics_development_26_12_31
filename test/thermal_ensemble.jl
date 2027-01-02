using Test, Random, Statistics
if !isdefined(@__MODULE__, :ThermalEnsemble)
    include(joinpath(@__DIR__,"..","src","ThermalEnsemble.jl"))
end
@testset "Maxwellian distribution" begin
    v=ThermalEnsemble.maxwellian_speeds(MersenneTwister(42),100000,.02)
    x=(v./.02).^2
    @test abs(mean(x)-1.5)<.02
    @test abs(mean(x.^2)-3.75)<.07
    @test all(>(0),v)
    @test_throws ArgumentError ThermalEnsemble.maxwellian_speeds(MersenneTwister(42),0,.02)
end
@testset "Deflection rate" begin
    @test ThermalEnsemble.deflection_frequency(.02,.02,.1)≈.1
    @test ThermalEnsemble.deflection_frequency(.002,.02,.1)>.1
    @test ThermalEnsemble.deflection_frequency(.2,.02,.1)<.1
    @test ThermalEnsemble.deflection_frequency(.002,.02,.1;model=:constant)≈.1
    @test ThermalEnsemble.deflection_frequency(.002,.02,0.)==0.
    @test ThermalEnsemble.deflection_kernel(.001)*.001^2≈4/(3sqrt(pi)) rtol=1e-6
    @test ThermalEnsemble.deflection_kernel(100.)*100^3≈1 rtol=1e-4
    @test ThermalEnsemble.deflection_kernel(.2*(1-1e-8))≈ThermalEnsemble.deflection_kernel(.2) rtol=1e-6
    @test_throws ArgumentError ThermalEnsemble.deflection_frequency(.01,.02,.1;model=:invalid)
end
@testset "Shared thermal orbit integrator" begin
    B(x,t)=[-x[2],x[1],0.]/hypot(x[1],x[2])
    s=ThermalEnsemble.thermal_ensemble(B;N=64,batches=4,n=20,stride=5,ntracks=4,h=.1,vth=.02,nu_th=.03,seed=2027)
    @test sum(g.N for g in s.groups)==64
    @test sum(g.fraction for g in s.groups)≈1
    @test sum(g.energy_fraction for g in s.groups)≈1
    @test size(s.ensemble.tracks)==(5,4,3)
    @test s.ensemble.energy_error<1e-6
    @test length(s.track_energy)==4
    @test all(g.nu_min<=g.nu<=g.nu_max for g in s.groups)
    @test s.ensemble.max_substeps>=1
end
@testset "Thermal convolution" begin
    # Analytic two-bin toy, exact slopes D=1,3; x=1,2; equal weights.
    t=collect(0.:10.)
    g(x,D)=(N=8,fraction=.5,mean_x=x,mean_x2=x^2,mean_dr=zeros(length(t)),variance=2D*t,
        batch_variance=[2D*t,2D*t])
    f=ThermalEnsemble.thermal_moments(t,[g(1.,1.),g(2.,3.)],0.,10.).moments
    @test f.L0≈2
    @test f.L1≈3.5
    @test f.L2≈6.5
    @test f.D_energy≈3.5/1.5
    @test f.particle_temperature≈.5
    @test f.energy_temperature≈1.25
    @test ThermalEnsemble.thermal_moments(t,[g(1.,1.)],0.,1.).moments===nothing
end
