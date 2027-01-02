using Test
if !isdefined(@__MODULE__, :ToroidalGeometry)
    include(joinpath(@__DIR__, "..", "src", "ToroidalGeometry.jl"))
end
@testset "Toroidal coordinate mappings" begin
    R0, r = 3., .5
    @test collect(ToroidalGeometry.toroidal_position(R0, r, pi/2, pi/2)) ≈ [0., 3., .5]
    @test collect(ToroidalGeometry.unwrapped_position(R0, r, pi/2, pi/2)) ≈ [3pi/2, 0., .5]
    @test ToroidalGeometry.unwrap_angles([3., -3., -2.8]) ≈ [3., 2pi-3., 2pi-2.8]
    @test isempty(ToroidalGeometry.unwrap_angles(Float64[]))
end
