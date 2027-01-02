# Oblique waves in local linear ideal MHD

## Physical model and normalization

A uniform, stationary, single-fluid equilibrium has mass density `rho0`, magnetic field `B0`, and isentropic pressure closure `delta p = c_sound² delta rho`. Linearize continuity, the ideal momentum equation, and induction:

- ∂t δρ = −ρ₀ ∇·δv
- ρ₀ ∂t δv = −c_sound² ∇δρ + (∇×δB)×B₀/μ₀
- ∂t δB = ∇×(δv×B₀); ∇·δB = 0

Let x = s/Lref, τ = t vref/Lref, c = c_sound/vref, a = B₀/(sqrt(μ₀ρ₀) vref). The periodic domain has normalized length L, with k = 2πm/L for positive integer m. The wavevector points along x, while the background magnetic field lies in the x-y plane at angle θ to x. The plotted torus is only a geometrical mapping of this local periodic coordinate. It is not a solution of a curved equilibrium.

Define U = (p,u_x,u_y,u_z,g_y,g_z), where p = c δρ/ρ₀ (an energy-scaled density, not the physical pressure), u = δv/vref, and g = a δB/B₀. For nonzero Fourier harmonics g_x = 0 exactly. The linear equations are ∂τ U = −A ∂x U, with S = sin θ and C = cos θ:

```text
    [ 0   c    0    0    0     0  ]
    [ c   0    0    0    a S   0  ]
A = [ 0   0    0    0   -a C   0  ]
    [ 0   0    0    0    0    -a C]
    [ 0   a S -a C  0    0     0  ]
    [ 0   0    0   -a C  0     0  ]
```

The symmetry is a consequence of the quadratic energy scaling and is an important numerical check.

## Dispersion and polarizations

For exp(i(kx−ωτ)), (ω/k)U = AU. The out-of-plane pair (u_z,g_z) gives the shear Alfvén speed ±a C, with no density perturbation. Squaring the in-plane block gives the magnetosonic characteristic polynomial

`v⁴ − (c²+a²)v² + c²a² C² = 0`.

Consequently v_fast² = (c²+a² + sqrt((c²−a²)²+4c²a² S²))/2. Compute v_slow = c a C / v_fast, avoiding subtractive cancellation near θ = 90°. The shear speed is a C. At θ = 0 the in-plane branches reduce to the acoustic and transverse magnetic branches; which one is fast depends on c/a. At θ = 90°, fast has speed sqrt(c²+a²) and both slow and shear have zero frequency. The stationary slow basis contains a pressure-balanced perturbation and a transverse velocity degree of freedom. At equal parallel speeds the polarization basis is nonunique; we choose longitudinal fast and transverse slow. Degenerate eigenvalues do not imply mode coupling.

For the in-plane velocity components, the symmetric squared operator is M = F Fᵀ, F = [[c,a S],[0,−a C]]. The fast unit velocity is (cos φ,sin φ), where φ = atan2(−2a²SC, c²+a²(S²−C²))/2; the slow velocity is its orthogonal partner. The fast field pair is Fᵀ v_fast_vector/v_fast. The slow field pair is the reflected orthogonal partner (because det F ≤ 0). This construction avoids division by zero at perpendicular propagation. Combine unit field and velocity vectors with the 1/sqrt(2) factor; reverse velocity for negative propagation. The shear eigenvector is (u_z,g_z) = (±1,−1)/sqrt(2). All six vectors form an orthonormal basis, including the endpoint conventions.

## Time integration and verification

For each harmonic evolve the **full six-component complex state** dU_m/dτ = −ik A U_m with classical explicit RK4. Reconstruct physical real fields as Re Σ U_m exp(ik_m x). Coefficients are peak complex amplitudes, not half-amplitude FFT coefficients. A selectable travelling or standing branch is an initial condition, not a separate solver; arbitrary initial states and several harmonics are supported by the Julia API.

Spatially averaged normalized perturbation energy E = Σ ||U_m||²/4, in units ρ₀ vref². A symmetric A ensures exact energy conservation. Each orthogonal branch's energy (sum of both propagation directions) is separately conserved in the linear system. There is no nonlinear exchange. The spectral representation has no spatial truncation error for the specified harmonics; this does not establish accuracy for general nonlinear or spatially nonuniform systems.

The RK4 stability condition here is max(k) v_fast Δτ < 2 sqrt(2). This is only a stability limit; phase and energy accuracy require smaller steps. Compare with the independent Julia matrix eigendecomposition exp(−ik A τ), use fixed physical end time and halve the time step to verify approximately fourth-order global convergence. The browser independently projects onto the analytical polarization basis and computes the exact oscillatory solution. It loads numerical snapshots without performing RK4.

## Reproduction

- [Julia implementation](../src/LinearMHD.jl)
- [Run script](../scripts/simulations/07_linear_mhd.jl)
- [Julia tests](../test/linear_mhd.jl)
- [Browser laboratory](../laboratory/02_collective_dynamics/mhd_waves.html)
- [Independent browser tests](../test/linear_mhd.test.js)

Run `julia --project=. scripts/simulations/07_linear_mhd.jl`, or enable the corresponding section in `main.jl`. CSVs are generated under `data/simulated/linear_mhd/` for the individual branches, their superposition, and time-step convergence. Import a snapshot file (not convergence.csv) into the laboratory. Tests check eigenvalues, residuals, orthogonality, energy, divergence, limiting cases, multimode convergence, CSV and browser playback. A Julia test existing in the repository is not proof it has executed: run `julia --project=. -e 'using Pkg; Pkg.test()'` on a Julia-enabled machine. The browser reference can be verified separately with Node.

## Boundaries of the model and reading

No entropy mode (isentropic closure), kinetic effects, resistivity, viscosity, damping, nonlinear transfer, trapping, gradients, or global tokamak eigenmodes are modeled. Local normalized phase speed does not determine radial diffusivity or global energy confinement. Strongly amplified perturbations at small c or a can invalidate linearization.

Reference: Richard Fitzpatrick, [MHD Waves](https://farside.ph.utexas.edu/teaching/plasma/lectures/node107.html), University of Texas at Austin. This is a theory reference, not source code or a claim of validation against experiment.
