# JP Fusion Physics Development — handover for a new LLM

**Purpose:** Read this file before changing the project. It complements, rather than replaces, `index.HTML`. The index is the human-facing interactive textbook; this file is the engineering and scientific briefing for a new collaborator. Treat the checked-out Git HEAD, actual source, and freshly run tests as authoritative over any historical statement here. Update this document when the architecture, agreed scientific direction, or verification status materially changes.

## 1. Who we are building this for, and why

Joseph Hall is a fusion-plasma researcher with a particular interest in tokamak energy confinement time, empirical confinement scaling (including ITPA H-mode databases), and the underlying particle and heat transport. The project is a research-learning codebase: understand the physics by implementing and testing it, then make the phenomenon visible and manipulable. Do not treat it as a production-certified reactor prediction tool.

The long-term ambition is a progressively more complete MHD solver reproducing linear and nonlinear wave phenomena, relevant linear turbulence/microinstability approximations, and eventually physically meaningful transport. MHD alone cannot reproduce all kinetic turbulence or neoclassical phenomena. Add the appropriate kinetic, fluid or reduced models where physics requires them. The destination is understanding the energy balance, not a collection of unrelated animations.

The scientific thread is:

1. Individual charged-particle motion and field geometry.
2. Ensembles, distributions, collisions, and radial transport statistics.
3. Moments of the distribution and fluid equations.
4. Linear restoring mechanisms, eigenmodes, dispersion and polarization.
5. Nonlinear coupling, equilibrium and instability.
6. Classical, neoclassical and turbulent fluxes and transport coefficients.
7. Integrated local transport, stored energy, losses, and global energy confinement.

The user's broader research in empirical confinement scaling makes connections to machine size, B, plasma current, density, temperature and power particularly useful. First derive and verify the mechanical connection; do not fit or infer unprovided ITPA data, or substitute empirical scaling for transport physics.

## 2. First actions for a new LLM

- Inspect the repository branch and recent commits, then read the current `index.HTML`, `README.md`, `main.jl`, `Project.toml`, `notes/presentation_conventions.md` and relevant solver/methodology files. The index supplies the complete chapter inventory and navigation. Do not reconstruct the project from this overview alone.
- Check whether Julia, Node, Python and a browser are available; record actual versions and execution outcomes. Prefer extending existing components rather than creating duplicate frameworks. Locate and run relevant existing tests before edits where possible.
- Ask only where a genuine scientific or design choice changes the project direction. In most cases make a small coherent increment: equations → solver → verification → interactive explanation → documentation.
- Keep the existing repository's filename casing: `index.HTML`, `main.jl`, `handover.md`. Commit coherent verified changes; avoid rewriting unrelated work or silently losing earlier content. Do not assume a GitHub update succeeded until verified.

Repository: https://github.com/JosephHall7529/JP_Fusion_physics_development_26_12_31

## 3. Design philosophy: an interactive physics textbook

The user explicitly rejected the look of a collection of dashboards with explanations bolted on. The reader should feel like a modern, readable physics textbook, with a coherent narrative, restrained typography, generous spacing, a small number of central equations and a focused experiment immediately following the concept. Mathematics is a bridge to the visual observation, not decoration or a wall of derivations. Use the existing reader design and local assets. Preserve responsive navigation and the book structure. See `notes/presentation_conventions.md`.

- Explain **why** the motion occurs before asking the reader to manipulate it. A useful figure answers one or two precise questions; add a short guided experiment that tells the reader what to change and what to observe.
- Showcase each physically relevant motion in a synchronized projected 3D tokamak/flux-tube view and an unfolded representation where appropriate. Use the same coordinates/time for both. Make legends, axes, units, signs and scaling explicit. If a visualization is merely a mapping of a local slab or ring, state this visibly; do not imply a globally solved toroidal plasma.
- Support play/pause, restart and time scrubbing using the existing time-based playback helper. Verify controls actually change the physical visualization. Distinguish an instantaneous flow arrow from a displaced parcel or particle trajectory.
- Allow users to add/remove distinct motions or branches and compare isolated and combined cases. Separate genuine physically coupled dynamics from linear superposition, diagnostic decomposition, and deliberately restricted equations. An emergent drift in a full Lorentz solver cannot physically be switched off independently merely by a toggle.
- For every quantitative slider, keep an intuitive range and provide a benchmark where meaningful: reference value, familiar physical scale, dimensionless limit, or physical interpretation. Do NOT expand ranges just to accommodate a benchmark. For magnetic field: Earth's surface field ~25–65 μT, a typical MRI 1.5 T, ITER design toroidal field ~5.3 T. Do not perpetuate the mistaken 1.5 T Earth comparison in the early discussion. State normalization and assumed conditions; distinguish magnification from real changes.
- Primary links open figures and interactive simulations, not raw code. Keep scripts, source, detailed derivations, numerical verification, and published references in accessible resource disclosures at the bottom of sections. Link directly to individual figure anchors and the source that generates them.
- Use native MathML in HTML for a small number of equations, plain accessible labels, and deeper methods in Markdown. Keep the offline/local-file workflow: no mandatory CDN, backend or external rendering library. The shared reader CSS/JS and figure embed helper are the canonical design system.
- Never imply nonlinear interaction, turbulence, experimental validation, or a full solver exists merely because the animation looks impressive. Give honest model-level and solver-level labels.

## 4. Repository architecture and workflow

| Location | Role |
|---|---|
| `index.HTML` | Chapter roadmap, narrative, mathematics, embedded figures, links |
| `laboratory/assets/` | Shared reader/lab styling, reader navigation, figure embedding and conventions |
| `laboratory/01_particle_dynamics/` | Orbit and ensemble browser laboratories and reusable playback helper |
| `laboratory/02_collective_dynamics/` | Linear fluid/plasma and ideal MHD laboratories |
| `src/JPFusionPhysics.jl` | Julia package entry point; exports solver **modules**, not all solver functions |
| `src/*.jl` | Scientific models with small testable interfaces |
| `scripts/simulations/NN_*.jl` | Editable top-level reproduction scripts, intended for Julia/VSCodium |
| `main.jl` | Activate/instantiate local project, run tests, include selected scripts, collect named results |
| `test/` | Julia unit/physics verification, Node numerical/browser contract tests, Python presentation checks |
| `notes/` | Derivations, normalizations, methods, assumptions and reader design conventions |
| `data/simulated/` | Generated simulation products when scripts are run locally; not experimental data |

Julia is the primary language for scientific solvers, substantial numerical analysis and ensemble simulation. Browser JavaScript is for interactive rendering, light analytical references/independent checks and replay of Julia exports. Existing browser ensemble references are pedagogical; do not mistake them for numerical validation of the Julia implementation. Keep the two sources explicit. Prefer standard Julia libraries and small reusable modules where possible.

From repository root:

```sh
julia --project=. -e 'using Pkg; Pkg.instantiate(); Pkg.test()'
julia --project=. main.jl
node --test test/*.test.js
python test/textbook_presentation.py
```

Check the actual test names and requirements at HEAD. Edit run flags in main.jl to avoid repeating costly sweeps. It resolves paths relative to its own directory, runs tests first, and preserves named snapshots of included scripts under `main_results`. Open individual scripts in VSCodium or run them with `julia --project=. scripts/simulations/...`. Package tests must use the named package with UUID in Project.toml. Never remove this metadata. Avoid using several exports with conflicting functions (there was a real `toroidal_field` ambiguity in Main). Prefer `FullOrbit.toroidal_field` or the correct explicitly qualified module; use `using JPFusionPhysics: ModuleName` in package tests; follow guarded module includes in standalone scripts. If an old REPL already has a stale module definition, restart it rather than silently testing old code. Avoid adding global aliases that recreate ambiguous names.

## 5. Current scientific checkpoint

This is a qualitative checkpoint after the oblique ideal-MHD addition, not a substitute for inspecting the live index and solvers.

| Area | Implemented scope | What is not yet established |
|---|---|---|
| Particle motion | Uniform-field gyromotion, toroidal full Lorentz orbit (Boris), guiding-centre diagnostic restrictions, field geometry, poloidal and helical lines, trapped/passing and banana motion | Full self-consistent field evolution, realistic equilibrium and loss predictions |
| Ensembles | Pitch-angle scattering, varying collisionality, monoenergetic and Maxwellian test-particle ensembles; radial displacement/transport diagnostics with reference comparisons | Fully conservative interspecies collisions, validated heat-flux closure, converged reactor transport |
| Local waves | Acoustic, warm Langmuir, parallel shear Alfvén linear periodic Fourier states and RK4 | Kinetic damping, spatially nonuniform equilibrium, full nonlinear dynamics |
| Oblique MHD | Six energy-scaled coupled Fourier states; fast/slow magnetosonic and shear Alfvén branches at arbitrary angle, both propagation directions, standing modes, arbitrary superposition | Nonlinear mode coupling, entropy mode, dissipation, global toroidal modes |
| Transport to confinement | Textbook explains relevant diagnostic distinctions and the roadmap | Integrated predictive profiles, τ_E prediction and experimental comparison |

The exact book roadmap covers 16 chapters from particle dynamics to experimental confinement scaling. Several later chapters are outlines, not completed solvers. Read the index for specific chapter status and modify related status labels when implementation changes. The latest oblique chapter uses `src/LinearMHD.jl`, `scripts/simulations/07_linear_mhd.jl`, `notes/linear_mhd_methodology.md`, and `laboratory/02_collective_dynamics/mhd_waves.html`. A local uniform periodic model uses x=s/Lref and τ=t vref/Lref, no longitudinal magnetic perturbation for nonzero harmonics, and isentropic closure. In the parallel/perpendicular limits, degeneracies and stationary modes are physical; at exact degeneracies the polarization basis is conventional.

## 6. Numerical scientific standards

Every addition should have an explicit governing-model statement, equilibrium/initial and boundary conditions, units and nondimensionalization, discretization/integrator, stability constraints, and meaningful verification. Separate tests of software from tests of the mathematical method, and mathematical verification from validation against physical measurements. Record exact commands and actual outcomes. If Julia is unavailable, state that explicitly; a passing Node analytical check is not a Julia test. Do not present synthetic or analytical browser data as exported numerical results. Use actual CSV metadata, data provenance and independent solutions where possible.

- Particle work: time-step and gyroradius resolution; correct energy and magnetic-moment limits; orbit classification, radial coordinates and wall loss treatment; collision-rate/deflection convention; seeded ensembles and uncertainty; demonstrate diffusive plateau rather than assume it. Distinguish full Lorentz dynamics, guiding centre approximations, and term ablations.
- Linear waves: derive eigenvalues and polarizations; check equation residuals, conservation, endpoint limits, expected order at fixed final time, stability versus accuracy; test multiple harmonics and both signs. Linear addition does not exchange branch energy. See existing wave method notes.
- Nonlinear MHD: conserve mass/momentum/total energy as appropriate and maintain div B; document positivity and CFL control, shock capturing or spectral dealiasing as applicable, numerical vs physical dissipation, and convergence with resolution. Do not label an animation of prescribed waves a nonlinear solver.
- Transport: use ensemble variance with mean removed for D where appropriate, e.g. D_r = 1/2 d Var(Δr)/dt in a demonstrated diffusive regime. Losses, boundaries, ballistic/transient regimes and finite sample effects require care. Include number of particles, fitting window, seed, uncertainty and sensitivity to collisionality. Energy weighting of particle displacement does not by itself establish thermal diffusivity χ. Derive and measure particle and heat flux with consistent profile gradients and closure, separate convective and conductive contributions, and distinguish species energy exchange from loss.
- Confinement: W = volume integral of thermal energy density (specify species and included contributions); τ_E = W/P_loss with consistent time derivative, sources, radiation and boundary flux conventions. For steady balance P_loss equals net heating as defined. A local D or χ cannot alone give global τ_E; solve or justify geometry, profiles, boundary conditions, sources and losses. Compare against analytic diffusion benchmarks before confronting experiments; use published data only with provenance.
- References: link trustworthy published theory and actual model assumptions, not generic citations or invented references. Distinguish simplified numerical teaching model from full model in literature.

## 7. Recommended direction from this point

The current immediate priority is to run the new and older Julia tests in a real Julia environment, regenerate numerical CSVs and inspect the new laboratory in a real browser. Verify the limiting cases and the expected fourth-order convergence. The independent JS reference/tests do not establish Julia execution.

Then progress in coherent increments:

1. General spatially discretized compressible ideal MHD — conservative mass, momentum, total-energy and induction equations with a clearly chosen EOS; divergence handling; periodic smooth waves first. Compare against the six-state local linear solver at small amplitude. Add entropy/contact modes, positivity checks and a validated CFL estimate. Prefer a simple robust finite-volume method with documented Riemann flux and divergence strategy or a properly dealiased smooth spectral prototype, chosen explicitly for the regime. Do not claim a full multidimensional MHD solver until it really exists.
2. Nonlinear effects — steepening, compressive waves, nonlinear interaction and mode energy transfer with conservation checks and exact/benchmark solutions; add diagnostics to distinguish physical from numerical damping. Then extend spatial dimensions and equilibrium. A full solver should permit physics-driven interactions rather than algebraic addition of scripted motions.
3. Toroidal equilibrium and stability — establish flux surfaces, geometry, safety factor and equilibrium profiles; Grad–Shafranov and linear stability where appropriate. Relate local wave models to the geometry with explicit approximation boundaries.
4. Classical and neoclassical transport — revisit collisions and ensemble validation, introduce gradients and flux extraction, regime scans (banana, plateau, Pfirsch–Schlüter) only with justified collisionality convention and a relevant theory comparison. Increase sampling and report uncertainty.
5. Drift waves/microinstabilities, turbulence — choose physics level deliberately (reduced drift-fluid/gyrofluid or kinetic/gyrokinetic where appropriate). Growth rates and linear mode structure are not saturated turbulent transport; validate nonlinear flux separately. Preserve the existing linear benchmark cases.
6. Couple radial fluxes to particle/energy balance and profile evolution. Design controlled numerical experiments that reveal how mechanisms change confinement time and relate to scaling without claiming predictive agreement prematurely.

Keep each addition pedagogically useful today even if the overarching solver is years of work. Preserve previously working examples, avoid unnecessary framework rewrites, and update this handover and textbook when the scientific or design contract changes.


## 8. Pedagogical design contract (2027-01-02)

Physical understanding takes priority over mathematical sophistication. Introduce configuration, mechanism, consequence, governing equation, then numerical experiment. Every figure must answer a named physical question, have a motivating introduction and an interpretation. Prefer a few connected figures over a dashboard of diagnostics. Keep numerical verification, convergence and calibration in expandable technical resources unless directly relevant to physical intuition. Preserve Julia as the scientific solver; lightweight browser correlation experiments are explicitly illustrative.

Chapter 8 now introduces reconnection topology, pressure flattening and bootstrap-current deficit before the dimensional NTM model (src/NTM.jl, scripts/simulations/08_ntm.jl, test/ntm.jl). This model is synthetic and not experimentally calibrated. Chapter 11 introduces radial displacement across a density gradient and an interactive prescribed cross-phase experiment (laboratory/assets/phase-lab.js). With phi=cos(theta), n=cos(theta+delta), ky=1, mean flux=-sin(delta)/2. These figures are conceptual, not equilibrium or turbulence solutions. Julia and browser execution still need verification.

Before adding further closures, audit all chapters for figure purpose, physical interpretation, and placement of verification diagnostics. Retain existing working simulations. Future NTM figures should synchronize toroidal and unfolded topology and derive pressure/current profiles from actual models when available. Future drift-wave figures should show the electron response, propagation and flux before growth-rate spectra. Do not equate prescribed phase with predicted transport.
