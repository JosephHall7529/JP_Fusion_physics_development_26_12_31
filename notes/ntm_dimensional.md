# Dimensional modified Rutherford laboratory

The introductory normalized model is retained. The new SI model uses full island width W, local resistivity eta and classical delta prime in inverse metres. dW/dt = 1.22 eta/mu0 [delta + A W/(W²+Wd²)]. A is dimensionless. This is a reduced classical/bootstrap closure, not a complete calibrated MRE. The factor 1.22 is a chosen Rutherford convention; verify against the exact width convention of any benchmark.

The example parameters are synthetic. Do not label them AUG measurements. The saturation constraint identifies A/(-delta) = W + Wd²/W, not A and delta separately. The optional extra callback permits independently sourced curvature, polarisation and ECCD terms; none are silently approximated.

Reference starting points: [Urso et al.](https://doi.org/10.1088/1742-6596/25/1/032), [Sauter et al.](https://doi.org/10.1063/1.873240). Verify coefficient conventions against original papers before calibration. Required benchmark inputs: measured width history, uncertainty, q and pressure profiles, resistivity, rotation and ECCD deposition where applicable. The flattening-width helper gives only the transport scaling with explicit unknown prefactor. The resonance finder uses sampled q profiles; it does not solve equilibrium or delta prime.

Run julia --project=. scripts/simulations/08_ntm.jl and julia --project=. -e 'using Pkg; Pkg.test()'. Check timestep convergence before interpreting trajectories.
