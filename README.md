# JP_Fusion_physics_development_26_12_31

## Run the complete project

Open [main.jl](main.jl) in VSCodium and evaluate the file from top to bottom,
or run this from the Julia prompt in the repository root:

```julia
include("main.jl")
```

The runner activates and instantiates the project using its own file location,
executes the complete Julia test suite, then includes the five numbered
simulation scripts in order. A failing test stops the full run. Each stage is
timed and the results are saved under `data/simulated/` (existing generated
files with the same names are replaced). The ensemble sweeps can take
considerably longer than the single-particle experiments. Set the individual
`run_*` flags in `main.jl` to skip stages or run only the tests. Keep tests
enabled for a full verification run.

The results of each completed experiment are retained in `main_results`,
for example `main_results[:full_orbit].solution` or
`main_results[:thermal_ensemble].dataset`. The scripts still expose their
ordinary variables in the REPL; later scripts reuse many of those names.

## Running the Julia simulations in VSCodium

Open a script in `scripts/simulations/` and evaluate it from top to bottom in the Julia REPL. The scripts intentionally expose the editable parameters and results at top level. They load a solver module only if it is not already defined in the current evaluation module, and use module-qualified names (for example `FullOrbit.toroidal_field`) rather than importing all exports into `Main`. This avoids ambiguous bindings when several experiments are evaluated in one Julia session.

When updating the repository or editing solver source files, **restart the Julia REPL before running the scripts again** to load the latest solver definitions. Alternatively, explicitly reload the edited source (or use an appropriate live-code reload workflow). The include guard deliberately reuses already-loaded modules; it does not detect changed source files.

The [living textbook](index.HTML) links to experiments, methods and source files.

## Julia package and tests

The repository is also a local Julia package called `JPFusionPhysics`. Its
`Project.toml` declares its identity and standard-library dependencies, and
`src/JPFusionPhysics.jl` loads the existing solver namespaces without flattening
their exports. No third-party Julia packages are required by the current solvers.

Open the repository root in VSCodium. At the Julia REPL, press `]` to enter
package mode and run:

```text
activate .
resolve
instantiate
test
```

Or from the normal Julia prompt:

```julia
using Pkg
Pkg.activate(".")
Pkg.resolve()
Pkg.instantiate()
Pkg.test()
```

This runs `test/runtests.jl`, which includes all nine Julia test files (uniform-field
orbits, toroidal geometry, full orbits, guiding centres, tokamak field, banana
integrator, collisional and thermal ensembles, and repeated-session regression).
To run an individual test interactively, for example:

```julia
include("test/full_orbit.jl")
```

To use a solver as a package without evaluating a simulation script:

```julia
using JPFusionPhysics: FullOrbit
B = FullOrbit.toroidal_field(3.0, 2.0)
```

The `scripts/simulations/` files still work individually, using guarded includes.
Restart the Julia session after pulling updated solver code. Separate JavaScript
verification can be run with `node test/thermal_analysis.js`.

If a locally-created untracked `Project.toml` prevents pulling the committed
project file, first back it up or rename it; do not discard any local dependencies
you still need. Resolve the environment after updating the package metadata.
