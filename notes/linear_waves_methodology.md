# 06 — Linear acoustic, Langmuir and shear Alfvén waves

## Physical assumptions and connection to confinement

Periodic one-dimensional homogeneous equilibrium with no background flow. The circle rendered in the browser is an illustrative mapping of this coordinate to a toroidal tube: **no toroidal curvature, flux-surface shear, radial dependence, or equilibrium force balance is solved**. These modes are conservative linear benchmarks, not heat-transport or confinement predictions. There is no collision, wave–particle resonance/Landau damping, resistivity, instability, nonlinear coupling, or radial turbulent flux.

Let x=s/L_ref, τ=t_phys v_ref/L_ref, L be the dimensionless period. For a ring of major radius L_ref, L=2π. All speeds are divided by v_ref, frequencies multiplied by L_ref/v_ref. The pedagogical browser reference is L_ref=3 m and v_ref=10^6 m/s; this does not put its low normalized Langmuir frequencies into a reactor-scale regime.

### Acoustic fluid

Source-free continuity ∂t n+∂s(nu)=0, linearized about n0, u0=0, gives ∂τ q=-∂x u with q=δn/n0. Linear momentum with barotropic pressure δp=m n0 c_s² q yields ∂τ u=-c² ∂x q. Here c=c_s/v_ref; if electrons are isothermal and ions cold this can represent the long-wavelength quasineutral ion-acoustic limit c_s≈sqrt(k_B T_e/m_i). No ion kinetic damping or finite Debye length is included.

### Warm Langmuir

Electron fluid of charge −e in a uniform stationary-ion background. Continuity is unchanged. Electron acceleration F=−e E L_ref/(m_e v_ref²), Poisson ∂x F=Ω_p² q, momentum ∂τ u=−c² ∂x q+F. Ω_p=ω_pe L_ref/v_ref, c=√3 v_te/v_ref for the conventional warm long-wavelength closure, v_te=√(k_B T_e/m_e), λ_D=v_te/ω_pe. This gives ω²=Ω_p²+c²k², the normalized Bohm–Gross approximation. In the actual kinetic problem, the real frequency approximation is appropriate for k_phys λ_D≪1 and an imaginary part describes damping. The browser flags kλ_D>0.3 as a heuristic (not a sharp validity boundary).

### Parallel shear Alfvén

Uniform ideal MHD, wavevector parallel to B0 and transverse velocity u=δv_perp/v_ref. Define b=δB_perp/B0. Induction gives ∂τ b=∂x u, and magnetic tension gives ∂τ u=v_A²/v_ref² ∂x b. With q=−b this has the acoustic two-variable structure c=v_A/v_ref, Ω_p=0. Density and pressure perturbations vanish. v_A=B0/√(μ0 ρ0). Magnetosonic waves require coupling of compressive velocity, pressure and magnetic field for oblique propagation; they are not yet integrated.

## Fourier representation and numerical integration

Represent q(x,τ)=Re Σ_m q_m(τ)e^(ik_m x), likewise u. Positive integer harmonics m, k_m=2πm/L; complex values are peak amplitudes, **not** half-sized FFT coefficients. Mean flow and mean density perturbation are excluded (zero harmonic). The spectral derivative is exact on this finite mode set. For all three cases:
- dq_m/dτ = −ik_m u_m
- du_m/dτ = −i ω_m²/k_m q_m
- ω_m=√(c² k_m²+Ω_p²)

The Julia solver advances both differential equations with classical explicit RK4, using a fixed time step h=t_max/N. The imaginary-axis stability interval h max ω_m < 2√2 is enforced; it is **not an accuracy recommendation**. The default script resolves the fastest period with at least 120 steps, repeats a fixed-duration convergence experiment at N=32,64,128,256 and writes the final modal error. At sufficiently small h, fourth-order global convergence implies error reduction near 16 on halving h. No FFT package needed for these explicitly selected Fourier modes. Arbitrary retained sets of distinct positive modes are supported.

The exact independent reference follows M²=−ω² I for the modal matrix M, so exp(Mτ)=cos(ωτ)I+sin(ωτ)M/ω. It is the analytical benchmark, not the numerical integrator. A +x travelling wave starts with u_m=(ω_m/k_m)q_m; a −x wave starts with the opposite sign. A standing wave starts with u_m=0. The optional adjacent harmonic splits the initial amplitude between m and m+1, an elementary two-mode superposition rather than a localized wavepacket. Linear superposition does not create new harmonics; there are no nonlinear energy exchanges.

The normalized mean quadratic energy is Σ_m (|u_m|²+(ω_m/k_m)²|q_m|²)/4; the factor 1/4 results from real peak amplitudes and the usual 1/2 energy density. The Langmuir term includes electric energy F²/(2Ω_p²). This energy is conserved by the exact linear equations; RK4 generally has a small energy and phase error. Energy agreement alone is insufficient for verification. The phase speed and group speed of the positive-frequency branch are ω/k and c²k/ω. At c=0 the Langmuir frequency is independent of k and group speed is zero; in the two nondispersive branches the positive speeds coincide.

The Lagrangian displacement is reconstructed in a linear zero-mean approximation ξ_m=i q_m/k_m, so q=−∂x ξ. It is longitudinal for acoustic/Langmuir and transverse for Alfvén. Fluid markers are exaggerated sixfold on the toroidal geometry, not integrated single-particle trajectories. Color represents density perturbation (acoustic/Langmuir) or transverse magnetic perturbation (Alfvén); the unwrapped plot uses physical sign b=−q and a separate velocity axis.

## Reproducing numerical outputs

Run `include("scripts/simulations/06_linear_waves.jl")` from the repository root or evaluate the script in VSCodium; it also runs from main.jl. Results are named by model in `wave_results` and saved under `data/simulated/linear_waves/`: acoustic.csv, langmuir.csv, alfven.csv and convergence.csv. Import one of the model CSVs into the offline laboratory (open “Compare with the Julia numerical solution”). Imported modal samples are displayed at the nearest stored time without interpolating or rerunning the physics. Changing parameters is disabled until returning to the analytical browser reference. CSV format: model,c,omega_p,L,t,harmonic,q_re,q_im,u_re,u_im. The browser exact reference is independently implemented in JavaScript for responsive parameter exploration and diagnostics, not the primary time integrator.

Run `Pkg.test()` in the Julia environment, or evaluate `test/linear_waves.jl` alone. Tests cover dispersion, directions, conservation, step-halving convergence, stability rejection, and the CSV exporter. Browser tests independently verify the analytic solution, Poisson/continuity, and the CSV import model.

## Further reading

- R. Fitzpatrick, *Plasma Physics*, [Plane Waves in Homogeneous Plasmas](https://farside.ph.utexas.edu/teaching/plasma/lectures/node67.html) — small perturbations and Fourier modes.
- R. Fitzpatrick, [Ion Acoustic Waves](https://farside.ph.utexas.edu/teaching/plasma/lectures/node93.html) — kinetic context for the restricted acoustic limit.
- R. Fitzpatrick, [Landau Damping](https://farside.ph.utexas.edu/teaching/plasma/lectures/node90.html) — warm electrostatic dispersion and kinetic limitations.
- R. Fitzpatrick, [MHD Waves](https://farside.ph.utexas.edu/teaching/plasma/Plasmahtml/node107.html) — shear Alfvén and magnetosonic branches.
