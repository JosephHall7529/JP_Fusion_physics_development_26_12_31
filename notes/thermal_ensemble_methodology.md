# Maxwellian ensembles and energy-resolved radial transport

## 1. Sampling the velocity distribution
Write T_E=k_B T in energy units and v_th=sqrt(2 T_E/m). Draw three independent standard normal variates Z_i and set v=v_th sqrt((Z_1²+Z_2²+Z_3²)/2). Since the distribution is isotropic, the existing solver draws the pitch ξ uniformly from [-1,1] and independently of v; the gyrophase is averaged out. This is equivalent to sampling a 3D Maxwellian velocity. The dimensionless kinetic energy x=E/T_E=(v/v_th)² has density p(x)=2 sqrt(x) exp(-x)/sqrt(pi), with ⟨x⟩=3/2 and ⟨x²⟩=15/4. The launch surface, uniform geometric angles, static prescribed field, and other limitations are unchanged from the monoenergetic ensemble.

The speed distribution is sampled once per case. Independent random streams determine each marker's angles, pitch and stochastic kicks. Comparisons at a fixed seed use the same initial speed distribution. In the physical deuterium example k_B T=10 keV corresponds to v_th≈9.79e5 m/s. The repo uses normalized speeds rather than SI unless length, time, mass and charge scales are specified. The temperature parameter in the Julia script is v_th²/2 in units of energy for unit mass. Reference ν* and v_th are independent experimental controls here; in a real plasma ν_th depends on density, temperature, species and Coulomb logarithm.

## 2. Coulomb pitch-angle scattering
For this same-species Maxwellian background, use the test-particle deflection frequency
ν_D(v) = ν_th K(v/v_th)/K(1),
K(z) = [erf(z) - G(z)]/z³,
G(z) = [erf(z) - (2z/sqrt(pi))exp(-z²)]/(2z²).
ν_th is thus the actual deflection frequency at v=v_th, not the prefactor in the literature. For z→0, K≈4/(3 sqrt(pi) z²); for large z, K≈z⁻³. A small-speed series avoids cancellation; no arbitrary frequency ceiling is applied. The constant-frequency model is a controlled comparison, not a second Coulomb model.

The same Lorentz pitch-angle rotation and RK4 guiding-centre equations are reused. The launch energy is conserved by pitch rotation, so rates are evaluated from the launch speed. Per-marker orbit and collision updates are subcycled so ν_j Δt≤0.04 and v_j Δt≤0.02a (a screening step-size heuristic); if the required number exceeds max_substeps the Julia code fails explicitly. The independent Python reference uses a conservative common substep. Further timestep and guiding-centre ordering convergence is required. Energy error is recorded relative to each particle's own launch energy.

This is NOT the full linearized Landau operator: slowing down, energy diffusion, field-particle terms, self-consistent radial electric fields and momentum conservation are absent. It therefore preserves a prescribed Maxwellian energy distribution rather than thermalizing an arbitrary distribution. It also excludes classical gyrocentre jumps, finite-Larmor-radius corrections and feedback from the plasma. See [García-Regaña et al., Plasma Phys. Control. Fusion 60 (2018) 104002, Eqs. 9–10](https://pure.mpg.de/rest/items/item_3060674_2/component/file_3060676/content#page=153) and [A reduced kinetic method for investigating non-local ion heat transport in ideal multi-species plasmas (2024), Sec. 2.1, Eqs. 5–6](https://doi.org/10.1088/1361-6587/ad4740), which distinguishes pitch-angle scattering from drag and energy diffusion.

## 3. Energy-bin measurements
Bin launch energies into [0,0.5), [0.5,1), [1,2), [2,4), [4,∞) in E/T_E. Each bin has particle fraction f_b, energy fraction ∑x_b/∑x, mean x_b, mean x_b². The same common time axis (truncated before any boundary crossing) is used for every bin. Compute the centered variance and mean radial displacement of that bin and estimate D_b=½d Var_b(Δr)/dt, V_b=d⟨Δr⟩_b/dt. Within each bin split trajectories into independent batches, requiring at least two particles per batch and at least two batches for an uncertainty estimate. Missing fit → missing convolution; no silent removal of a populated bin. Empty bins contribute no empirical weight but require improved sampling if they represent a meaningful Maxwellian tail. The fit is signed rather than clipped. A broad bin can combine differing speed-dependent drifts, so refine the energy bins (and particle count) to isolate the conditional coefficient.

The laboratory reuses the previous diagnostics, now evaluating the bounce-scale screen using the minimum sampled speed in each bin and the detrapping screen using the minimum deflection frequency. These are conservative representatives of different particles, not an exact kinetic decorrelation model. The observed scattering-rate range is plotted on log₁₀(ν/ν_th) for nonzero ν_th, while the collisionless control is linear at zero. The GUI re-fits existing result data; it does not rerun or rescale physical trajectories. Changing v_th, field, particle count, mechanisms, bin edges or duration requires running 05_thermal_ensemble.jl again and loading its output. The display tracks are only a small subset; all retained particles enter the moments.

## 4. Towards thermal flux
The conditional diffusion approach enables a numerical analogue of a Maxwellian energy convolution. Approximate a smooth local D(x) by a constant D_b in each bin. With empirical weights f_b define
L_0 = Σ f_b D_b,
L_1 = Σ f_b ⟨x⟩_b D_b,
L_2 = Σ f_b ⟨x²⟩_b D_b.
The energy-weighted spreading coefficient D_E=L_1/⟨x⟩ is not a thermal diffusivity: it weights the energy carried by the test particles. In a hypothetical local diffusion-only model for a Maxwellian at fixed velocity,
∂_r f_M = f_M [∂_r ln n + (x−3/2)∂_r ln T_E].
Integrating −D(x)∂_r f_M over velocity gives candidate flux responses
Γ_r = −n [L_0 ∂_r ln n + (L_1−3L_0/2)∂_r ln T_E],
Q_E = −n T_E [L_1 ∂_r ln n + (L_2−3L_1/2)∂_r ln T_E].
Q_E denotes total kinetic-energy flux, not conductive heat flux after subtraction of convection. These formulas are a **conditional local diffusion-only closure** (ignore V_b and the ambipolar field, gradients, interspecies collisions and geometric flux factors); the simulation has no imposed gradients and does not measure these fluxes. The convolution can retain negative finite-time slopes, indicating failure of convergence, not negative physical conductivity. See [Maassberg et al., Density Control Problems in Large Stellarators with Neoclassical Particle Transport, §3, Eqs. 4–5](https://www.jspf.or.jp/JPFRS/PDF/Vol1/jpfrs1998_01-230.pdf#page=2) for the role of energy convolution in neoclassical transport matrix calculations; their stellarator-specific geometry is not the geometry of this experiment.

## 5. First independent reference
The bundled NumPy experiment uses N=384, v_th=.018, R0=3, a=1, r0=.5, B0=1, q(r0)=1.5, seed=2027, macro-step h=.5, 4000 steps, stride 80, 8 batches and six displayed trajectories. Cases: ν_th*=0,1,10 with Coulomb shape and 10 with constant frequency. All retained the full population through t=2000. All measured maximum relative energy errors were below 6e-13 in this independent analytic-field-derivative calculation, which is not the Julia result.

The realized ⟨x⟩=1.627 (target 1.5) and ⟨x²⟩=4.313 (target 3.75), so this sample's tail is noisy; 23 of 384 particles have x≥4 (6.0%) and carry 18.2% of the energy. The independent Maxwellian moment test passed for N=200000; the small/large-speed collision kernel limits and continuity check passed, as did analytic field derivative comparison.

Final-half fits (1000–2000 normalized time), derived from stored reference sample moments:

| ν_th* | scattering | L_0 | D_E | L_2−1.5 L_1 |
|---:|:---|---:|---:|---:|
| 0 | Coulomb (zero) | 1.449e−7 | −5.943e−8 | −1.316e−6 |
| 1 | Coulomb | 7.343e−7 | 9.033e−7 | 1.808e−6 |
| 10 | Coulomb | 1.433e−6 | 1.637e−6 | 2.688e−6 |
| 10 | Constant | 2.814e−6 | 4.633e−6 | 1.460e−5 |

All these estimates have per-bin warnings; in particular the high-energy Coulomb tail has very few scattering-decorrelation intervals and the constant-frequency case has large radial excursions. The apparent finite-time difference is an experiment to refine, **not an established quantitative Coulomb effect**. The collisionless negative energy-weighted value shows why we must screen reversible radial excursions before drawing transport conclusions. Convergence in N, sample duration, bin width, step size, seed and radial window is necessary; the JS laboratory re-fits these data and the synthetic convolution test passed. Julia execution, full browser visual inspection and comparison with published benchmark coefficients remain pending.

## 6. Reproduction
- Julia: parse scripts/simulations/05_thermal_ensemble.jl (change parameters at the top; use Julia threads). Output: data/simulated/thermal/energy_bins.csv, thermal_moments.csv, thermal_ensemble.json. Open the thermal laboratory locally and load the JSON.
- Independent reference: python scripts/verification/reference_thermal.py with NumPy. Its result regenerates the bundled thermal_example.js and thermal_case_*.js files.
- Tests: test/thermal_ensemble.jl checks the Maxwellian moments, Coulomb limits, shared solver bookkeeping, and a known two-bin thermal convolution. Run test/collisional_ensemble.jl as a regression check.
- Next: converge conditional D(x), introduce a controlled gradient response, add energy-changing collisions, and only then construct a radial energy balance or compare against experimental confinement scalings.
