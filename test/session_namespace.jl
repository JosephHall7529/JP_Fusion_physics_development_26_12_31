using Test

# Simulate a long-lived Julia editor session in which two modules exported
# the same names. The simulation script must not rely on either bare export.
module OrbitSessionRegression
module OtherSolver
export toroidal_field, solve_orbit, gyrocentre, zero_field
toroidal_field(args...) = error("wrong toroidal_field")
solve_orbit(args...; kwargs...) = error("wrong solve_orbit")
gyrocentre(args...) = error("wrong gyrocentre")
zero_field(args...) = error("wrong zero_field")
end
using .OtherSolver
end

@testset "Repeated full-orbit script evaluation with conflicting exports" begin
    mktempdir() do root
        # Run the real script in a temporary tree so its CSV cannot overwrite user data.
        src = joinpath(root, "src")
        scripts = joinpath(root, "scripts", "simulations")
        mkpath(src); mkpath(scripts)
        source = joinpath(src, "FullOrbit.jl")
        script = joinpath(scripts, "02_toroidal_full_orbit.jl")
        cp(joinpath(@__DIR__, "..", "src", "FullOrbit.jl"), source)
        cp(joinpath(@__DIR__, "..", "scripts", "simulations", "02_toroidal_full_orbit.jl"), script)
        Base.include(OrbitSessionRegression, source)
        Core.eval(OrbitSessionRegression, :(using .FullOrbit))
        original = OrbitSessionRegression.FullOrbit
        for _ in 1:2
            Base.include(OrbitSessionRegression, script)
            @test OrbitSessionRegression.FullOrbit === original
            @test Base.invokelatest(OrbitSessionRegression.B, [3., 0., 0.], 0.) ≈ [0., 2., 0.]
            @test length(OrbitSessionRegression.sol.t) > 1
        end
        csv = joinpath(root, "data", "simulated", "toroidal_full_orbit.csv")
        @test isfile(csv)
        @test length(readlines(csv)) == length(OrbitSessionRegression.sol.t) + 1
    end
end
