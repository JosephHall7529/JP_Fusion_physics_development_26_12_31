using Test
using JPFusionPhysics: ReducedInstabilities
const RI = ReducedInstabilities
@testset "Reduced instabilities" begin
    @test RI.hm_frequency(0,1,2) == 1
    @test RI.hm_frequency(0,-1,2) == -1
    @test maximum(real.(RI.hw_modes(0,1,0,1))) < 1e-12
    @test maximum(real.(RI.hw_modes(0,1,1,1))) > 0
    λ = RI.hw_modes(0,1,1,1e5)
    @test imag(λ[argmax(real.(λ))]) ≈ -0.5 atol=1e-5
    @test RI.rutherford_rate(0.01) < 0
    @test RI.rutherford_rate(0.2) > 0
    @test RI.rutherford_rate(2.0) < 0
    @test RI.island_history(0.01).w[end] == 0
    @test RI.island_history(0.2).w[end] ≈ (1+sqrt(0.84))/2 atol=0.01
end
