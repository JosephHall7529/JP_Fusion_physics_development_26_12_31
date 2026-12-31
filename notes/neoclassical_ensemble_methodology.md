# Monte Carlo radial transport: verification and fitting

## Dynamics
Independent monoenergetic test particles launched isotropically in pitch, uniformly in geometric angles on one circular surface (not a flux-surface-volume-weighted equilibrium). Static prescribed axisymmetric B, no electric field, fixed deflection frequency. RK4 guiding-centre step followed by stochastic Lorentz pitch rotation. Two tangent-plane Gaussian increments of variance νh provide a weak first-order approximation to (ν/2) times the angular Laplacian. Collisions conserve speed; μ is updated. Enforce νh ≤ 0.05 and refine timestep. Each Julia particle has its own seeded stream. Optional mechanism switches are diagnostic interventions, not necessarily consistent Hamiltonian dynamics; energy errors may increase if the mirror and drift terms are disconnected.

## What is actually measured?
For Δr = r(t) − r₀, a reversible banana excursion contributes to MSD, even with no collisions. The centered variance removes mean drift: Var(Δr) = ⟨Δr²⟩ − ⟨Δr⟩² (population); the code uses the unbiased sample variance. Estimate D = slope(Var)/2, V = slope(mean Δr) with free intercept. A fit is restricted to the common sample history before the first crossing of r=a, with no survivor filtering. The reported count of individual exits in Julia is over each independently integrated trajectory; the reference stops when the first occurs and counts simultaneous exits only. Only pre-exit common samples enter either fit. Energy error in Julia is for each trajectory through its own termination. A wall loss model is not implemented.

Independent interleaved particle batches produce slopes D_b. The uncertainty std(D_b)/sqrt(number of batches) measures sampling variability, not systematic bias or independence of the *time samples*. Two particles per batch minimum. Negative values are retained. R² and early/late half-window slopes diagnose finite-time curvature; high R² alone does not establish diffusion.

## Scales and screening
ε=r₀/R₀, q_safety=q(r₀), ν*=ν q_safety R₀/(ε^(3/2)v), using the monoenergetic speed rather than a thermal velocity. τ_b=q_safety R₀/(v sqrt(ε)) is an inverse bounce-frequency scale, not a full bounce period. ε/ν is an approximate detrapping timescale. The diagnostic flags starts earlier than 2τ_b, durations shorter than 2τ_b or 3ε/ν, radial RMS exceeding 25% of min(r₀,a−r₀), boundaries, negative or unresolved slopes, early/late discrepancy > max(2SE,25% of |D|), R²<0.9 and energy drift >0.1%. These thresholds are deliberately conservative adjustable screening choices, not physical constants. Passing them does not establish convergence in N, timestep, derivative spacing, or local-domain size.

The nominal banana, plateau, and frequent-scattering ranges have boundaries near ν*=1 and ν*=ε^(-3/2), but the transition is gradual; prefactors and boundaries depend on definition and species. See the [EPFL thesis, Chapter 3, Figure 3.1 and Eq. 3.5](https://infoscience.epfl.ch/server/api/core/bitstreams/9ff7927d-979b-4966-9fd3-e9abf6c55687/content#page=48) for the qualitative regime diagram. This model omits classical cross-field collisional gyrocentre jumps, energy diffusion, field-particle terms and self-consistent gradients. Do not equate its measured slope with a full neoclassical closure or compare the high-collisionality trend directly to the complete Pfirsch–Schlüter coefficient.

## Reproducible experiments
- Julia: parse scripts/simulations/04_neoclassical_ensemble.jl in VSCodium; set number of Julia threads before startup. The generated data/simulated/neoclassical/ensemble.json can be selected in the HTML laboratory, alongside CSV moments and coefficients.
- Independent Python/NumPy reference: scripts/verification/reference_ensemble.py uses analytic cylindrical derivatives, a separate RNG, identical field and GC equations, and RK4 + pitch rotations. It tests analytical derivatives against Cartesian centered differences and the collision step against leading-order moments. The committed browser example is this independent sample, NOT Julia output. Its six ν* values, N=256, h=.5, duration 2000, seed 42, six displayed tracks and sample stride 80 are deliberately modest. All particles have unit normalized mass and charge, and B₀=1. The reference omits the zero-frequency reconstruction of μ (which is mathematically unchanged).
- The browser computes fit diagnostics on actual stored moments; it does not rerun physics when you change the fitting window or view angle. The sample serves as an illustrated finite-time measurement, not a calibrated prediction.
- Julia runtime verification is pending. Execute test/collisional_ensemble.jl separately. Reproduce the sample statistically, then refine N, h, νh, derivative spacing, duration and orbit width relative to the surface radius. Use several independent seeds. No asymptotic regime recovery is claimed.

## Link to energy confinement
Monoenergetic radial D is not heat diffusivity χ. A thermal distribution, energy-dependent collisions, energy-weighted fluxes and gradient response are required to construct transport coefficients; ultimately solve radial energy balance with geometry and sources to obtain τ_E=W/P_loss. A local diffusion time a²/D is not a measured energy confinement time.

## First reference measurements
Final-half fit (1000–2000 normalized time units, sample spacing 40; all 256 particles retained). Values from the browser reference dataset, not the Julia solver.

| ν* | D (normalized) | batch SE | Screening flags |
|---:|---:|---:|---|
| 0 | 1.574e−6 | 2.386e−7 | Collisionless control |
| 0.01 | 1.363e−6 | 1.519e−7 | Few detrapping intervals |
| 0.1 | 9.980e−7 | 2.031e−7 | Few detrapping intervals |
| 1 | 1.039e−6 | 4.106e−7 | Few detrapping intervals, split-window disagreement |
| 10 | 3.552e−6 | 2.818e−7 | None by the screening rules |
| 30 | 7.191e−6 | 4.238e−7 | Large radial excursion |

The collisionless slope is decidedly nonzero despite the lack of scattering: the initial orbit ensemble has not established a stationary decorrelated phase distribution on this observation window. That is a finite-time measurement, not evidence of collisionless diffusive transport. The low-collisionality cases sample fewer than one detrapping scale; regime slopes cannot be inferred. Even the unflagged ν*=10 result requires timestep, particle count, duration and local-domain convergence. The analytic-derivative comparison and stochastic-moment check passed; the JavaScript fit passed a synthetic known-slope test. A full Julia runtime and visual-browser verification remain pending.
