# JP_Fusion_physics_development_26_12_31

## Running the Julia simulations in VSCodium

Open a script in `scripts/simulations/` and evaluate it from top to bottom in the Julia REPL. The scripts intentionally expose the editable parameters and results at top level. They load a solver module only if it is not already defined in the current evaluation module, and use module-qualified names (for example `FullOrbit.toroidal_field`) rather than importing all exports into `Main`. This avoids ambiguous bindings when several experiments are evaluated in one Julia session.

When updating the repository or editing solver source files, **restart the Julia REPL before running the scripts again** to load the latest solver definitions. Alternatively, explicitly reload the edited source (or use an appropriate live-code reload workflow). The include guard deliberately reuses already-loaded modules; it does not detect changed source files.

Run the namespace regression with `include("test/session_namespace.jl")` from the repository root, or run `include("test/runtests.jl")` for the uniform-field tests and namespace regression.

The [living textbook](index.HTML) links to experiments, methods and source files.
