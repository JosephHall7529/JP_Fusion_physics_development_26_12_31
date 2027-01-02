module JPFusionPhysics

# Keep the existing solver namespaces intact. Import a specific solver or use
# module-qualified calls; do not re-export similarly named solver functions.
include("Particles.jl")
include("ToroidalGeometry.jl")
include("FullOrbit.jl")
include("GuidingCentre.jl")
include("TokamakField.jl")
include("BananaOrbit.jl")
include("CollisionalEnsemble.jl")
include("ThermalEnsemble.jl")
include("LinearWaves.jl")
include("LinearMHD.jl")
include("ReducedInstabilities.jl")
include("NTM.jl")
export ReducedInstabilities, NTM

export Particles, ToroidalGeometry, FullOrbit, GuidingCentre, TokamakField,
       BananaOrbit, CollisionalEnsemble, ThermalEnsemble, LinearWaves, LinearMHD

end

