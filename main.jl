# Run from VSCodium, or include this file in an existing Julia REPL.
# The path is relative to main.jl, not the REPL's working directory.
using Pkg

## 1. Environment
repo_root = @__DIR__
Pkg.activate(repo_root)
Pkg.instantiate()

## 2. Run configuration
# Edit these flags to choose which sections to execute. The ensemble sweeps
# are considerably more expensive than the single-particle experiments.
run_tests = true
run_gyromotion = true
run_full_orbit = true
run_banana_orbit = true
run_neoclassical_ensemble = true
run_thermal_ensemble = true
run_linear_waves = true
run_linear_mhd = true
run_ntm = true

## 3. Numerical verification
if run_tests
    println("\n=== Running JPFusionPhysics test suite ===")
    # Pkg.test uses a separate test environment/process. If a test fails,
    # including main.jl stops here rather than presenting unverified results.
    @time Pkg.test()
end

## 4. Simulations
simulation_dir = joinpath(repo_root, "scripts", "simulations")
# Individual scripts deliberately use top-level variables for interactive
# work. Keep named snapshots of each experiment before the next overwrites
# shared names (R0, B, q, sol, cases, etc.).
main_results = Dict{Symbol,Any}()

if run_gyromotion
    println("\n=== 01 — Uniform-field gyromotion ===")
    @time include(joinpath(simulation_dir, "01_gyromotion.jl"))
    main_results[:gyromotion] = (t=collect(0:n).*dt, r=R, v=V, output=out)
end

if run_full_orbit
    println("\n=== 02 — Toroidal full orbit ===")
    @time include(joinpath(simulation_dir, "02_toroidal_full_orbit.jl"))
    main_results[:full_orbit] = (solution=sol, output=out)
end

if run_banana_orbit
    println("\n=== 03 — Banana orbit ===")
    @time include(joinpath(simulation_dir, "03_banana_orbit.jl"))
    main_results[:banana_orbit] = (solution=sol, output=out)
end

if run_neoclassical_ensemble
    println("\n=== 04 — Monoenergetic neoclassical ensemble ===")
    @time include(joinpath(simulation_dir, "04_neoclassical_ensemble.jl"))
    main_results[:neoclassical_ensemble] = (dataset=dataset, output=out)
end

if run_thermal_ensemble
    println("\n=== 05 — Maxwellian thermal ensemble ===")
    @time include(joinpath(simulation_dir, "05_thermal_ensemble.jl"))
    main_results[:thermal_ensemble] = (dataset=data, output=out)
end

if run_linear_waves
    println("\n=== 06 — Linear fluid and Alfvén waves ===")
    @time include(joinpath(simulation_dir, "06_linear_waves.jl"))
    main_results[:linear_waves] = (solutions=wave_results, output=wave_output)
end

if run_linear_mhd
    println("\n=== 07 — Oblique linear ideal MHD ===")
    @time include(joinpath(simulation_dir, "07_linear_mhd.jl"))
    main_results[:linear_mhd] = (solutions=mhd_results, output=mhd_output)
end

if run_ntm
    @time include(joinpath(simulation_dir, "08_ntm.jl"))
    main_results[:ntm] = (solutions=ntm_results, output=ntm_output)
end

## 5. Inspect the results
println("\n=== Finished selected experiments ===")
println("Completed simulations: ", length(main_results))
if !isempty(main_results)
    println("Result files: ", joinpath(repo_root, "data", "simulated"))
    println("In-memory results: main_results (keys: ", join(sort!(string.(collect(keys(main_results)))), ", "), ")")
end
# Open index.HTML to explore methods and the interactive laboratories.

