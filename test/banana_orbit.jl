using Test
if !isdefined(@__MODULE__, :BananaOrbit)
    include(joinpath(@__DIR__, "..", "src", "BananaOrbit.jl"))
end
@testset "Guiding centre in a uniform magnetic field" begin
    B(x,t) = [0., 0., 2.]
    y = [.1, .2, .3, .4]
    # No gradients or curvature: magnetic moment and parallel velocity are constant.
    @test BananaOrbit.gc_rhs(y, .01, 1., 1., B) ≈ [0., 0., .4, 0.]
    sol = BananaOrbit.solve_banana(y, .01, 1., 1., B, .01, 100)
    @test sol.status == :complete
    @test sol.t[end] ≈ 1.
    @test sol.y[:,end] ≈ y + [0., 0., .4, 0.]
end
