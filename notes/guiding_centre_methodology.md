# Guiding-centre motion in a vacuum toroidal field

The model uses B=B0 R0/R e_phi, constant vertical E, constant parallel velocity and magnetic moment. It retains leading-order parallel streaming, E×B, grad-B and curvature drifts. It neglects higher-order guiding-centre terms, polarization drift, collisions and mirror acceleration (parallel gradient of B vanishes here). The constant parallel velocity approximation neglects higher-order coupling; it is not a general energy-conserving guiding-centre model.

For positive B0, radial E×B velocity is -Ez/B; vertical grad-B velocity is mu/(q R); vertical curvature velocity is m v_parallel²/(q B R). All terms are evaluated at the evolving position. Electric drift changes R and therefore grad-B drift, whereas curvature drift is constant in this particular field for fixed parallel velocity. This is a genuine position-dependent interaction, not an invented cross term.

The integrator is classical RK4: k1=f(r), k2=f(r+h k1/2), k3=f(r+h k2/2), k4=f(r+h k3), r_next=r+h(k1+2k2+2k3+k4)/6. Global error O(h^4) for smooth trajectories. Four velocity evaluations per step; O(N) work and storage. Unlike full orbit, no cyclotron phase must be resolved. Choose h to resolve transit and drift times; halve h for convergence. Wall detection is sampled.

Analytical benchmark: R(t)=R_initial exp(-Ez t/(B0 R0)) when electric drift is enabled. With Ez=0, vertical drift is constant and phi(t)=phi0+v_parallel t/R. Switches are diagnostic ablations. Compare interaction residuals at matched times, before wall loss. Validity requires rho/R << 1, slow field variation and small drift relative to characteristic particle speed. No runtime verification yet.


## Exact restricted model for the interactive comparison laboratory
For the browser teaching experiment (normalised R0=3, a=1, q=m=B0=1), use initial R_i=R0, phi_i=0, Z_i=v_perp, mu=v_perp²/2. This Z_i matches the leading local gyrocentre displacement at the pure toroidal full-orbit launch r=(3,0,0), v=(v_perp,v_parallel,0); the reduced result is not claimed to be the exact full-orbit centre. Let binary switches S, D, G, C enable streaming, E×B, grad-B and curvature, respectively. Define k=D Ez/R0 and I(t)=expm1(kt)/k, or t if k=0. Then

- R(t)=R_i exp(-kt)
- phi(t)=phi_i + S v_parallel I(t)/R_i
- Z(t)=Z_i + G mu I(t)/R_i + C v_parallel² t/R0

This is the closed-form solution of the restricted guiding-centre equations used by the Julia RK4 solver. The browser evaluates it directly (no integration error in that restricted model beyond floating-point arithmetic). The four local velocity terms use the instantaneous R. Switching streaming off leaves the launch parallel speed entering the curvature term unchanged: it is an equation ablation, not a physical change to the launch.

Displacement coordinates X=(R0 Δphi, R-R_i, Z-Z_i) share the same origin. The view shows the combined trajectory, streaming-only reference (stationary if streaming is disabled), and each active drift with the same reference streaming. It can overlay a leave-one-out trajectory; the effect table reports X_selected-X_without at the current time. These effects need not add.

The independent-addition comparison uses X_add=sum of each enabled single-term trajectory's displacement from the same stationary origin, with all other terms switched off. The difference X_selected-X_add diagnoses coordinate-dependent non-additivity. Unlike the visual isolated-drift overlays, the independent terms in X_add do not retain streaming. In this model, positive vertical E produces inward drift and a larger streaming angular velocity and grad-B drift as R falls; curvature is constant. For E=0, all four displacement terms are additive in these coordinates. If only E and curvature are active, their displacement residual is zero. The additive prediction is a coordinate construction, not a trajectory integrated through the fields. All plotted physics trajectories share the interval ending before any sampled comparison wall loss.

This laboratory is collisionless and uses prescribed fields; it does not yet predict self-consistent energy or heat transport. The Julia solver remains available for numerical convergence and SI experiments. Browser analytical limits and playback wiring are tested via Node; the Julia benchmark below is included for independent RK4 comparison, but Julia runtime verification is pending.
