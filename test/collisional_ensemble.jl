using Test, Random, Statistics
include(joinpath(@__DIR__,"..","src","CollisionalEnsemble.jl"))
using .CollisionalEnsemble
@testset "Lorentz scattering" begin
 rng=MersenneTwister(42)
 @test scatter(rng,.3,0.,1.)==.3
 @test all(abs(scatter(rng,1.,.01,1.))<=1 for _ in 1:1000)
 x=[scatter(rng,.5,.01,1.) for _ in 1:50000]
 @test abs(mean(x)-.5*exp(-.01))<.002
 @test abs(var(x)-.01*(1-.5^2))<.001
end
@testset "Transport fit" begin
 t=collect(0.:10.)
 s=(t=t,variance=2*.3*t,mean_dr=.1*t,batch_variance=hcat(2*.29*t,2*.31*t))
 f=transport_fit(s,2.,10.)
 @test f.D≈.3
 @test f.V≈.1
 @test f.D_se≈.01
end
