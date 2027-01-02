using Test
using JPFusionPhysics: Particles, ToroidalGeometry, FullOrbit, GuidingCentre,
                       TokamakField, BananaOrbit, CollisionalEnsemble, ThermalEnsemble, LinearWaves, LinearMHD

# Pkg.test() executes this file. The imports above ensure the individual test
# files exercise the installed package's namespaces rather than re-including
# solver source. Each file also supports independent execution from VSCodium.
@testset "JPFusionPhysics" begin
    include("gyromotion.jl")
    include("geometry.jl")
    include("full_orbit.jl")
    include("guiding_centre.jl")
    include("tokamak_field.jl")
    include("banana_orbit.jl")
    include("collisional_ensemble.jl")
    include("thermal_ensemble.jl")
    include("linear_waves.jl")
    include("linear_mhd.jl")
    include("reduced_instabilities.jl")
    include("ntm.jl")
    include("session_namespace.jl")
end

