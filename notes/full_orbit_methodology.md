# Full-orbit numerical methodology

## Model
Nonrelativistic test particle in prescribed electromagnetic fields; SI units. No collisions, self-consistent fields, radiation, or plasma equilibrium response. The vacuum toroidal field is B=B0 R0/R e_phi, singular at R=0; the circular wall is an optional sampled termination criterion, not an exact event locator.

## Symmetric drift–Boris kick–drift
For step h, drift to r_half=r_n+h v_n/2. Evaluate E and B at (r_half,t_n+h/2). Set a=q h/(2m), u=v_n+a E, tau=a B, sigma=2 tau/(1+tau·tau). Rotate u via u'=u+u×tau and u_plus=u+u'×sigma. Set v_next=u_plus+a E, r_next=r_half+h v_next/2.

This symmetric composition is second-order for smooth prescribed fields. The Cayley rotation preserves speed in magnetic-only fields to roundoff, even for spatially varying B. It is reversible for fixed h with midpoint field evaluation. Energy conservation does not imply accurate gyro-phase or drift. Electric kicks need not conserve kinetic energy; for static electrostatic fields monitor kinetic plus potential energy.

## Resolution and cost
Use h much smaller than the minimum local gyroperiod and resolve field variation along the orbit. Initial choice: 100 steps per reference gyroperiod; verify by halving h at fixed physical end time. The solver uses O(N) field evaluations and O(N) storage for N steps, with constant-size state. No adaptive step or relativistic correction is implemented.

## Diagnostics
Local leading-order gyrocentre r_gc=r+m(v×B)/(q B²); this is a diagnostic, not an independently integrated guiding-centre trajectory. For positive B0, positive charge, pure toroidal field, both grad-B and curvature drift point in +Z: v_d,z=m(v_parallel²+v_perp²/2)/(q B R). Compare gyro-averaged numerical vertical velocity against this prediction only in the small-gyroradius ordering.

## Verification
Tests cover field orientation, magnetic energy, reversibility, uniform electric acceleration and second-order convergence against a finer solution. Further tests should measure drift error, wall event error, gyro-phase and canonical toroidal momentum. Tests have not yet been executed. References: Boris (1970), Relativistic plasma simulation—optimization of a hybrid code; Birdsall and Langdon, Plasma Physics via Computer Simulation. Exact edition passages pending.


## Interactive full-orbit comparison
The full Lorentz mode in `laboratory/01_particle_dynamics/full_orbit.html` uses the independent normalised midpoint Boris algorithm in `orbit_mechanisms.js`, with h ≤ 0.04 in reference inverse gyrofrequency units. The Julia SI solver remains the numerical reference implementation. The user selects a physical field, and a reference (same magnetic field with E=0, toroidal field with the same E, or uniform Cartesian field with the same E). Both use the same r(0), v(0), step size and time grid. Energy residual is max |K(t)-K(0)-q Ez (Z(t)-Z(0))| in normalised units (q=1).

Both trajectories stop at the last common sample inside the circular wall if either reaches the wall; crossing time is sampled, not interpolated. The unwrapped s coordinate uses the continuous accumulated azimuth (R0 Δφ). Radial and vertical changes are measured from each trajectory's launch; the local gyrocentre diagnostic is likewise referenced to its own initial position. Select elapsed time or s for the horizontal axis; a timeline sets the same physical time for all markers. Difference curves represent selected minus reference displacement at the same time and include phase differences, not just drift. The diagnostic model is separate from full Lorentz mode: see [guiding-centre methodology](guiding_centre_methodology.md).

Verification: run `node --test test/orbit_laboratory.test.js` from the repository root. Tests check the playback controller, both pages' event wiring using a lightweight DOM/canvas harness, reduced exact limits and interaction, matching common time and Boris magnetic-only energy conservation. This is not a real browser rendering or Julia runtime test.
